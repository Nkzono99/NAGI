/* Writes files from a background thread.
 *
 * A write to a shared file system can block for seconds, and all ranks then wait for the one that writes.
 * Here the caller leaves a copy of the data in a queue and goes on; the thread writes in the order of the
 * calls, so a file that describes another may be written after it. Rows that gather while a write is held up
 * go out together. If the queue holds much more than one large array, or cannot grow, the caller waits after
 * all. The thread makes no MPI calls. */

#ifdef __linux__
#define _GNU_SOURCE
#else
#define _POSIX_C_SOURCE 200809L
#endif
#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <sched.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

enum { AT_END = -1, WHOLE_FILE = -2 }; /* instead of an offset */
static const size_t MOST_WAITING = (size_t)256 << 20;

typedef struct job {
  struct job *next;
  int64_t offset;
  size_t size;
  char *path; /* after the data */
  char data[];
} job_t;

/* Files that grow stay open: opening one is slow on a parallel file system. */
typedef struct file {
  struct file *next;
  int descriptor;
  char path[];
} file_t;

static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t work = PTHREAD_COND_INITIALIZER, done = PTHREAD_COND_INITIALIZER;
static job_t *first = NULL, *last = NULL; /* the first one is being written */
static size_t waiting = 0;
static int started = 0, have_thread = 0;
static char error_text[1400] = ""; /* set once, with the lock held */

static file_t *files = NULL; /* used only by the one who writes */

#ifdef __linux__
/* OpenMP ties the first thread to one core later on. The writer may use all cores of the rank. */
static cpu_set_t cores;
static int know_cores = 0;
__attribute__((constructor)) static void remember_cores(void) {
  know_cores = sched_getaffinity(0, sizeof cores, &cores) == 0;
}
#endif

static int put(int descriptor, int64_t offset, const char *data, size_t size) {
  while (size > 0) {
    ssize_t n = offset < 0 ? write(descriptor, data, size) : pwrite(descriptor, data, size, (off_t)offset);
    if (n < 0) {
      if (errno == EINTR) continue;
      return errno;
    }
    data += n;
    size -= (size_t)n;
    if (offset >= 0) offset += n;
  }
  return 0;
}

static int replace(const char *path, const char *data, size_t size) {
  int descriptor = open(path, O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0666);
  if (descriptor < 0) return errno;
  int error = put(descriptor, AT_END, data, size);
  if (close(descriptor) != 0 && error == 0) error = errno;
  return error;
}

static int extend(const char *path, int64_t offset, const char *data, size_t size) {
  file_t *f = files;
  while (f && strcmp(f->path, path) != 0) f = f->next;
  if (!f) {
    f = malloc(sizeof *f + strlen(path) + 1);
    if (!f) return ENOMEM;
    f->descriptor = open(path, O_WRONLY | O_CREAT | O_CLOEXEC | (offset == AT_END ? O_APPEND : 0), 0666);
    if (f->descriptor < 0) {
      int error = errno;
      free(f);
      return error;
    }
    strcpy(f->path, path);
    f->next = files;
    files = f;
  }
  return put(f->descriptor, offset, data, size);
}

/* Called without the lock by the thread, or by the caller while the queue is empty. */
static void carry_out(const char *path, int64_t offset, const char *data, size_t size) {
  if (error_text[0]) return; /* nothing after a failed write: a header must not promise what is missing */
  int error = offset == WHOLE_FILE ? replace(path, data, size) : extend(path, offset, data, size);
  if (!error) return;
  pthread_mutex_lock(&lock);
  snprintf(error_text, sizeof error_text, "cannot write %s: %s", path, strerror(error));
  pthread_mutex_unlock(&lock);
}

/* Without the data if there is none. */
static job_t *new_job(const char *path, int64_t offset, const char *data, size_t size) {
  size_t name = strlen(path) + 1;
  job_t *job = malloc(sizeof *job + size + name);
  if (!job) return NULL;
  job->next = NULL;
  job->offset = offset;
  job->size = size;
  job->path = job->data + size;
  if (data) memcpy(job->data, data, size);
  memcpy(job->path, path, name);
  return job;
}

/* Called with the lock held. If the first job adds to the end of a file, make one job of it and the later ones
 * that do so too. These pass only jobs that add to the end of other files. */
static void gather_first(void) {
  size_t size = 0, at = 0;
  job_t *j, *all, **link = &first;
  if (first->offset != AT_END) return;
  for (j = first; j && j->offset == AT_END; j = j->next)
    if (strcmp(j->path, first->path) == 0) size += j->size;
  if (size == first->size || !(all = new_job(first->path, AT_END, NULL, size))) return;
  while ((j = *link) && j->offset == AT_END) {
    if (strcmp(j->path, all->path) == 0) {
      memcpy(all->data + at, j->data, j->size);
      at += j->size;
      *link = j->next;
      free(j);
    } else {
      link = &j->next;
    }
  }
  all->next = first;
  first = all;
  for (last = all; last->next;) last = last->next;
}

static void *writer(void *unused) {
  (void)unused;
  pthread_mutex_lock(&lock);
  for (;;) {
    while (!first) pthread_cond_wait(&work, &lock);
    gather_first();
    job_t *job = first;
    pthread_mutex_unlock(&lock);
    carry_out(job->path, job->offset, job->data, job->size);
    pthread_mutex_lock(&lock);
    first = job->next;
    if (!first) last = NULL;
    waiting -= job->size;
    free(job);
    pthread_cond_broadcast(&done);
  }
  return NULL;
}

static void start(void) {
  pthread_t thread;
  pthread_attr_t attributes;
  sigset_t all, before;
  started = 1;
  if (pthread_attr_init(&attributes) != 0) return;
  pthread_attr_setdetachstate(&attributes, PTHREAD_CREATE_DETACHED);
#ifdef __linux__
  if (know_cores) pthread_attr_setaffinity_np(&attributes, sizeof cores, &cores);
#endif
  sigfillset(&all); /* signals stay with the other threads */
  pthread_sigmask(SIG_SETMASK, &all, &before);
  have_thread = pthread_create(&thread, &attributes, writer, NULL) == 0;
  pthread_sigmask(SIG_SETMASK, &before, NULL);
  pthread_attr_destroy(&attributes);
}

static int state(void) {
  pthread_mutex_lock(&lock);
  int failed = error_text[0] != 0;
  pthread_mutex_unlock(&lock);
  return failed;
}

/* Wait until everything is written. Returns 1 if a write failed. */
int nagi_writer_wait(void) {
  pthread_mutex_lock(&lock);
  while (first) pthread_cond_wait(&done, &lock);
  pthread_mutex_unlock(&lock);
  return state();
}

/* Write size bytes at an offset of a file, at its end, or in place of its contents. Returns 1 if a write,
 * this one or an earlier one, failed. */
int nagi_writer_put(const char *path, int64_t offset, const void *data, int64_t size) {
  size_t n = (size_t)size;
  if (!started) start();
  job_t *job = have_thread ? new_job(path, offset, data, n) : NULL;
  if (!job) {
    nagi_writer_wait();
    carry_out(path, offset, data, n);
    return state();
  }
  pthread_mutex_lock(&lock);
  while (first && waiting + n > MOST_WAITING) pthread_cond_wait(&done, &lock);
  if (last) last->next = job;
  else first = job;
  last = job;
  waiting += n;
  pthread_cond_signal(&work);
  pthread_mutex_unlock(&lock);
  return state();
}

/* The file and the reason of the first failed write, padded with blanks. */
void nagi_writer_error(char *text, int n) {
  pthread_mutex_lock(&lock);
  int k = (int)strlen(error_text);
  if (k > n) k = n;
  memcpy(text, error_text, (size_t)k);
  memset(text + k, ' ', (size_t)(n - k));
  pthread_mutex_unlock(&lock);
}
