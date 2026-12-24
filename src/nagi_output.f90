!> Files: NumPy arrays (one growing file per quantity), CSV tables, JSON metadata, checkpoints.
!>
!> Arrays are stored in Fortran order with x1 first; a growing file has time as its last axis and
!> its header states only complete records. Everything can be read with numpy.load(mmap_mode="r").
!>
!> What rank 0 writes during a run goes through a background thread (nagi_writer.c), in the order of the calls,
!> so that the ranks do not wait for the file system. finish_writing waits until all of it is in the files.
module nagi_output
  use, intrinsic :: iso_c_binding, only: c_int, c_char, c_int64_t, c_null_char, c_ptr, c_loc
  use mpi
  use nagi_base
  use nagi_config
  use nagi_domain
  implicit none
  private
  public :: series_t, open_series, append_series, write_cells, read_cells, table_t, open_table, add_row, flush_table
  public :: replace_text, finish_writing, num, json_text

  integer, parameter :: HEADER_BYTES = 192
  integer, parameter :: PIECE_VALUES = 8388608   ! values that one rank writes or reads at a time

  type :: cells_t
    integer, allocatable :: cell(:)        ! numbers in the block of a rank
    integer, allocatable :: place(:)       ! places in the part of the file that is being moved
    real(dp), allocatable :: a(:, :)
  end type cells_t

  !> A growing .npy file, held by rank 0.
  type :: series_t
    character(PATH_LEN) :: path = ''
    integer, allocatable :: shape(:)
    integer :: count = 0
  end type series_t

  !> A CSV file, held by rank 0. The first column is the step.
  type :: table_t
    character(PATH_LEN) :: path = ''
    character(:), allocatable :: added     ! rows not handed over yet
    integer :: rows = 0                    ! kept from an earlier run
  end type table_t

  interface num
    module procedure num_real, num_int
  end interface

  integer(c_int64_t), parameter :: AT_END = -1, WHOLE_FILE = -2          ! as in nagi_writer.c

  interface
    integer(c_int) function nagi_writer_put(path, offset, data, size) bind(C)
      import :: c_int, c_char, c_int64_t, c_ptr
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int64_t), value :: offset, size
      type(c_ptr), value :: data
    end function nagi_writer_put
    integer(c_int) function nagi_writer_wait() bind(C)
      import :: c_int
    end function nagi_writer_wait
    subroutine nagi_writer_error(text, n) bind(C)
      import :: c_int, c_char
      character(kind=c_char), intent(out) :: text(*)
      integer(c_int), value :: n
    end subroutine nagi_writer_error
  end interface

contains

  function num_real(x) result(s)
    real(dp), intent(in) :: x
    character(:), allocatable :: s
    character(32) :: b
    write (b, '(es24.16e3)') x
    s = trim(adjustl(b))
  end function num_real

  function num_int(i) result(s)
    integer, intent(in) :: i
    character(:), allocatable :: s
    s = itoa(i)
  end function num_int

  pure function json_text(s) result(q)
    character(*), intent(in) :: s
    character(:), allocatable :: q
    integer :: i
    q = '"'
    do i = 1, len_trim(s)
      if (s(i:i) == '"' .or. s(i:i) == '\') q = q//'\'
      if (iachar(s(i:i)) >= 32 .or. iachar(s(i:i)) < 0) q = q//s(i:i)
    end do
    q = q//'"'
  end function json_text

  !> The 192 bytes that describe an array to NumPy.
  function npy_header(descr, shape) result(h)
    character(*), intent(in) :: descr
    integer, intent(in) :: shape(:)
    character(HEADER_BYTES) :: h
    character(:), allocatable :: d
    integer :: i, n
    d = "{'descr': '"//descr//"', 'fortran_order': True, 'shape': ("
    do i = 1, size(shape)
      d = d//itoa(shape(i))//', '
    end do
    d = d//'), }'
    n = HEADER_BYTES - 10
    if (len(d) > n - 1) call fatal('array header too long')
    h = achar(147)//'NUMPY'//achar(1)//achar(0)//achar(mod(n, 256))//achar(n/256)//d
    h(HEADER_BYTES:HEADER_BYTES) = new_line('a')
  end function npy_header

  ! ---- the background thread, used by rank 0 alone -------------------

  subroutine put_text(path, offset, text)
    character(*), intent(in) :: path
    integer(c_int64_t), intent(in) :: offset
    character(*), intent(in), target :: text
    if (len(text) == 0) return
    call check_writer(nagi_writer_put(trim(path)//c_null_char, offset, c_loc(text), int(len(text), c_int64_t)))
  end subroutine put_text

  subroutine put_reals(path, offset, a)
    character(*), intent(in) :: path
    integer(c_int64_t), intent(in) :: offset
    real(sp), intent(in), contiguous, target :: a(:)
    call check_writer(nagi_writer_put(trim(path)//c_null_char, offset, c_loc(a), 4*size(a, kind=c_int64_t)))
  end subroutine put_reals

  !> Give a small file new contents.
  subroutine replace_text(path, text)
    character(*), intent(in) :: path, text
    call put_text(path, WHOLE_FILE, text)
  end subroutine replace_text

  !> Wait until everything handed over so far is written.
  subroutine finish_writing()
    call check_writer(nagi_writer_wait())
  end subroutine finish_writing

  subroutine check_writer(failed)
    integer(c_int), intent(in) :: failed
    character(PATH_LEN + 200) :: text
    if (failed == 0) return
    call nagi_writer_error(text, len(text))
    call fatal(text)
  end subroutine check_writer

  !> Start a series, or go on with the first `keep` records of an existing one.
  subroutine open_series(s, path, shape, keep)
    type(series_t), intent(out) :: s
    character(*), intent(in) :: path
    integer, intent(in) :: shape(:), keep
    logical :: there
    integer :: unit
    s%path = path
    s%shape = pack(shape, shape > 1)
    if (size(s%shape) == 0) s%shape = [1]
    s%count = 0
    inquire (file=path, exist=there)
    if (keep > 0 .and. there) then
      s%count = keep
      open (newunit=unit, file=path, access='stream', form='unformatted', status='old', action='readwrite')
    else
      open (newunit=unit, file=path, access='stream', form='unformatted', status='replace')
    end if
    write (unit, pos=1) npy_header('<f4', [s%shape, s%count])
    close (unit)
  end subroutine open_series

  subroutine append_series(s, a)
    type(series_t), intent(inout) :: s
    real(dp), intent(in) :: a(:)
    call put_reals(s%path, HEADER_BYTES + 4*size(a, kind=c_int64_t)*s%count, real(a, sp))
    s%count = s%count + 1
    call put_text(s%path, 0_c_int64_t, npy_header('<f4', [s%shape, s%count]))
  end subroutine append_series

  ! ---- arrays over all cells, written and read by all ranks ----------

  ! One rank of each node moves a contiguous part of the file; the others send it their cells or get them
  ! from it. (Collective MPI-IO from two nodes took 2 to 60 times as long on the same Lustre storage target.)

  !> a(1:nlead, slot(cell)) -> one file with shape (lead..., x1, x2, x3).
  subroutine write_cells(dom, path, lead, a, slot, single)
    type(domain_t), intent(in) :: dom
    character(*), intent(in) :: path
    integer, intent(in) :: lead(:)
    real(dp), intent(in) :: a(:, :)
    integer, intent(in) :: slot(:)
    logical, intent(in) :: single
    integer :: fh, ierr, nlead, w, me, k, c, i, nreq, stat, worst
    integer(i8) :: lo, hi
    integer, allocatable :: movers(:), req(:)
    type(cells_t), allocatable :: out(:), in(:)
    real(dp), allocatable :: part(:, :)
    nlead = product(lead)
    if (dom%rank == 0) then
      open (newunit=fh, file=path, access='stream', form='unformatted', status='replace')
      write (fh) npy_header(merge('<f4', '<f8', single), [lead, dom%nglob])
      close (fh)
    end if
    call MPI_Barrier(dom%comm, ierr)
    movers = one_per_node(dom)
    me = first_true(movers == dom%rank)
    if (me > 0) call open_part(path, MPI_MODE_WRONLY, fh)
    stat = MPI_SUCCESS
    allocate (out(size(movers)), in(0:merge(dom%nranks, 0, me > 0) - 1), req(size(movers) + dom%nranks))
    do k = 1, rounds(dom, nlead, size(movers))
      nreq = 0
      if (me > 0) then
        call window(dom, nlead, size(movers), me, k, lo, hi)
        do i = 0, dom%nranks - 1
          in(i) = shared_cells(dom, i, lo, hi)
          allocate (in(i)%a(nlead, size(in(i)%cell)))
          if (size(in(i)%a) == 0) cycle
          nreq = nreq + 1
          call MPI_Irecv(in(i)%a, size(in(i)%a), MPI_DOUBLE_PRECISION, i, 32, dom%comm, req(nreq), ierr)
        end do
      end if
      do w = 1, size(movers)
        call window(dom, nlead, size(movers), w, k, lo, hi)
        out(w) = shared_cells(dom, dom%rank, lo, hi)
        allocate (out(w)%a(nlead, size(out(w)%cell)))
        if (size(out(w)%a) == 0) cycle
        !$omp parallel do schedule(static)
        do c = 1, size(out(w)%cell)
          out(w)%a(:, c) = a(1:nlead, slot(out(w)%cell(c)))
        end do
        nreq = nreq + 1
        call MPI_Isend(out(w)%a, size(out(w)%a), MPI_DOUBLE_PRECISION, movers(w), 32, dom%comm, req(nreq), ierr)
      end do
      call MPI_Waitall(nreq, req, MPI_STATUSES_IGNORE, ierr)
      if (me == 0) cycle
      call window(dom, nlead, size(movers), me, k, lo, hi)
      if (hi == lo) cycle
      allocate (part(nlead, hi - lo))
      do i = 0, dom%nranks - 1
        !$omp parallel do schedule(static)
        do c = 1, size(in(i)%cell)
          part(:, in(i)%place(c)) = in(i)%a(:, c)
        end do
      end do
      if (single) then
        call MPI_File_write_at(fh, HEADER_BYTES + 4*nlead*lo, real(part, sp), size(part), MPI_REAL, MPI_STATUS_IGNORE, ierr)
      else
        call MPI_File_write_at(fh, HEADER_BYTES + 8*nlead*lo, part, size(part), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
      end if
      if (ierr /= MPI_SUCCESS) stat = ierr
      deallocate (part)
    end do
    if (me > 0) then
      call MPI_File_close(fh, ierr)
      if (ierr /= MPI_SUCCESS) stat = ierr
    end if
    worst = merge(0, 1, stat == MPI_SUCCESS)
    call MPI_Allreduce(MPI_IN_PLACE, worst, 1, MPI_INTEGER, MPI_MAX, dom%comm, ierr)
    if (worst > 0) call fatal('cannot write '//trim(path)//' (disk full?)')
  end subroutine write_cells

  !> Read back what write_cells wrote in double precision.
  subroutine read_cells(dom, path, lead, a, slot)
    type(domain_t), intent(in) :: dom
    character(*), intent(in) :: path
    integer, intent(in) :: lead(:)
    real(dp), intent(inout) :: a(:, :)
    integer, intent(in) :: slot(:)
    integer :: fh, ierr, nlead, w, me, k, c, i, nreq
    integer(i8) :: lo, hi
    integer(MPI_OFFSET_KIND) :: bytes
    integer, allocatable :: movers(:), req(:)
    type(cells_t), allocatable :: out(:), in(:)
    real(dp), allocatable :: part(:, :)
    nlead = product(lead)
    movers = one_per_node(dom)
    me = first_true(movers == dom%rank)
    if (me > 0) then
      call open_part(path, MPI_MODE_RDONLY, fh)
      call MPI_File_get_size(fh, bytes, ierr)
      if (bytes /= HEADER_BYTES + 8*nlead*product(int(dom%nglob, i8))) call fatal(trim(path)//' does not fit the grid of this run')
    end if
    allocate (in(size(movers)), out(0:merge(dom%nranks, 0, me > 0) - 1), req(size(movers) + dom%nranks))
    do k = 1, rounds(dom, nlead, size(movers))
      nreq = 0
      do w = 1, size(movers)
        call window(dom, nlead, size(movers), w, k, lo, hi)
        in(w) = shared_cells(dom, dom%rank, lo, hi)
        allocate (in(w)%a(nlead, size(in(w)%cell)))
        if (size(in(w)%a) == 0) cycle
        nreq = nreq + 1
        call MPI_Irecv(in(w)%a, size(in(w)%a), MPI_DOUBLE_PRECISION, movers(w), 33, dom%comm, req(nreq), ierr)
      end do
      if (me > 0) then
        call window(dom, nlead, size(movers), me, k, lo, hi)
        allocate (part(nlead, hi - lo))
        call MPI_File_read_at(fh, HEADER_BYTES + 8*nlead*lo, part, size(part), MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
        if (ierr /= MPI_SUCCESS) call fatal('cannot read '//trim(path))
        do i = 0, dom%nranks - 1
          out(i) = shared_cells(dom, i, lo, hi)
          out(i)%a = part(:, out(i)%place)
          if (size(out(i)%a) == 0) cycle
          nreq = nreq + 1
          call MPI_Isend(out(i)%a, size(out(i)%a), MPI_DOUBLE_PRECISION, i, 33, dom%comm, req(nreq), ierr)
        end do
        deallocate (part)
      end if
      call MPI_Waitall(nreq, req, MPI_STATUSES_IGNORE, ierr)
      do w = 1, size(movers)
        do c = 1, size(in(w)%cell)
          a(1:nlead, slot(in(w)%cell(c))) = in(w)%a(:, c)
        end do
      end do
    end do
    if (me > 0) call MPI_File_close(fh, ierr)
  end subroutine read_cells

  !> The first rank of every node.
  function one_per_node(dom) result(movers)
    type(domain_t), intent(in) :: dom
    integer, allocatable :: movers(:)
    integer :: node, first, r, ierr, firsts(0:dom%nranks - 1)
    call MPI_Comm_split_type(dom%comm, MPI_COMM_TYPE_SHARED, dom%rank, MPI_INFO_NULL, node, ierr)
    call MPI_Allreduce(dom%rank, first, 1, MPI_INTEGER, MPI_MIN, node, ierr)
    call MPI_Comm_free(node, ierr)
    call MPI_Allgather(first, 1, MPI_INTEGER, firsts, 1, MPI_INTEGER, dom%comm, ierr)
    movers = pack([(r, r=0, dom%nranks - 1)], firsts == [(r, r=0, dom%nranks - 1)])
  end function one_per_node

  subroutine open_part(path, mode, fh)
    character(*), intent(in) :: path
    integer, intent(in) :: mode
    integer, intent(out) :: fh
    integer :: ierr
    call MPI_File_open(MPI_COMM_SELF, path, mode, MPI_INFO_NULL, fh, ierr)
    if (ierr /= MPI_SUCCESS) call fatal('cannot open '//trim(path))
  end subroutine open_part

  !> The cells lo..hi-1 of the whole grid, counted from 0 in file order, that mover w takes in round k.
  subroutine window(dom, nlead, nmover, w, k, lo, hi)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: nlead, nmover, w, k
    integer(i8), intent(out) :: lo, hi
    integer(i8) :: all_, step
    all_ = product(int(dom%nglob, i8))
    step = max(1, PIECE_VALUES/nlead)
    hi = all_*w/nmover
    lo = min(all_*(w - 1)/nmover + (k - 1)*step, hi)
    hi = min(lo + step, hi)
  end subroutine window

  integer function rounds(dom, nlead, nmover)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: nlead, nmover
    integer(i8) :: step
    step = max(1, PIECE_VALUES/nlead)
    ! The largest part has this many cells or one less.
    rounds = int((product(int(dom%nglob, i8))/nmover + 1 + step - 1)/step)
  end function rounds

  !> The cells of rank r that lie in a window, in file order.
  function shared_cells(dom, r, lo, hi) result(c)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: r
    integer(i8), intent(in) :: lo, hi
    type(cells_t) :: c
    integer :: off(3), n(3), j, k, i, pass, m, a, b
    integer(i8) :: line, plane
    call block_of(dom, r, off, n)
    plane = int(dom%nglob(1), i8)*dom%nglob(2)
    do pass = 1, 2
      m = 0
      do k = max(1, int(lo/plane) + 1 - off(3)), min(n(3), int((hi - 1)/plane) + 1 - off(3))
        do j = 1, n(2)
          line = off(1) + int(dom%nglob(1), i8)*(off(2) + j - 1) + plane*(off(3) + k - 1)
          a = int(max(lo - line, 0_i8))
          b = int(min(hi - line, int(n(1), i8)))
          if (b <= a) cycle
          if (pass == 2) then
            c%cell(m + 1:m + b - a) = [(i, i=a + 1, b)] + n(1)*(j - 1 + n(2)*(k - 1))
            c%place(m + 1:m + b - a) = [(i, i=a + 1, b)] + int(line - lo)
          end if
          m = m + b - a
        end do
      end do
      if (pass == 1) allocate (c%cell(m), c%place(m))
    end do
  end function shared_cells

  ! ---- tables --------------------------------------------------------

  !> Start a table, or go on after the rows up to step `last` of an existing one.
  subroutine open_table(t, path, header, last)
    type(table_t), intent(out) :: t
    character(*), intent(in) :: path, header
    integer, intent(in) :: last            ! < 0: start anew
    character(:), allocatable :: kept(:)
    character(8192) :: line
    integer :: unit, stat, n, i, step
    logical :: there
    t%path = path
    n = 0
    allocate (character(8192) :: kept(0))
    inquire (file=path, exist=there)
    if (last >= 0 .and. there) then
      open (newunit=unit, file=path, status='old', action='read')
      read (unit, '(a)', iostat=stat) line
      do while (stat == 0)
        read (unit, '(a)', iostat=stat) line
        if (stat /= 0) exit
        read (line(1:index(line//',', ',') - 1), *, iostat=i) step
        if (i /= 0 .or. step > last) exit
        n = n + 1
      end do
      rewind (unit)
      deallocate (kept)
      allocate (character(8192) :: kept(n))
      read (unit, '(a)') line
      do i = 1, n
        read (unit, '(a)') kept(i)
      end do
      close (unit)
    end if
    open (newunit=unit, file=path, status='replace', action='write', recl=8192)
    write (unit, '(a)') header
    do i = 1, n
      write (unit, '(a)') trim(kept(i))
    end do
    close (unit)
    t%added = ''
    t%rows = n
  end subroutine open_table

  subroutine add_row(t, row)
    type(table_t), intent(inout) :: t
    character(*), intent(in) :: row
    t%added = t%added//row//new_line('a')
  end subroutine add_row

  !> Have the rows added so far written.
  subroutine flush_table(t)
    type(table_t), intent(inout) :: t
    call put_text(t%path, AT_END, t%added)
    t%added = ''
  end subroutine flush_table

end module nagi_output
