!> Files: NumPy arrays (one growing file per quantity), CSV tables, JSON metadata, checkpoints.
!>
!> Arrays are stored in Fortran order with x1 first; a growing file has time as its last axis and
!> its header states only complete records. Everything can be read with numpy.load(mmap_mode="r").
module nagi_output
  use mpi
  use nagi_base
  use nagi_config
  use nagi_domain
  implicit none
  private
  public :: series_t, open_series, append_series, write_cells, read_cells, table_t, open_table, add_row, flush_table, num, json_text

  integer, parameter :: HEADER_BYTES = 192

  !> A growing .npy file, held by rank 0.
  type :: series_t
    character(PATH_LEN) :: path = ''
    integer, allocatable :: shape(:)
    integer :: count = 0, unit = -1        ! stays open: opening a file is slow on parallel file systems
  end type series_t

  !> A CSV file, held by rank 0. The first column is the step.
  type :: table_t
    character(PATH_LEN) :: path = ''
    integer :: unit = -1
    integer :: rows = 0                    ! kept from an earlier run
  end type table_t

  interface num
    module procedure num_real, num_int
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

  !> Start a series, or go on with the first `keep` records of an existing one.
  subroutine open_series(s, path, shape, keep)
    type(series_t), intent(out) :: s
    character(*), intent(in) :: path
    integer, intent(in) :: shape(:), keep
    logical :: there
    s%path = path
    s%shape = pack(shape, shape > 1)
    if (size(s%shape) == 0) s%shape = [1]
    s%count = 0
    inquire (file=path, exist=there)
    if (keep > 0 .and. there) then
      s%count = keep
      open (newunit=s%unit, file=path, access='stream', form='unformatted', status='old', action='readwrite')
    else
      open (newunit=s%unit, file=path, access='stream', form='unformatted', status='replace')
    end if
    write (s%unit, pos=1) npy_header('<f4', [s%shape, s%count])
    flush (s%unit)
  end subroutine open_series

  subroutine append_series(s, a)
    type(series_t), intent(inout) :: s
    real(dp), intent(in) :: a(:)
    integer(i8) :: at
    at = HEADER_BYTES + 1 + 4_i8*size(a, kind=i8)*s%count
    write (s%unit, pos=at) real(a, sp)
    flush (s%unit)
    s%count = s%count + 1
    write (s%unit, pos=1) npy_header('<f4', [s%shape, s%count])
    flush (s%unit)
  end subroutine append_series

  ! ---- arrays over all cells, written and read by all ranks ----------

  !> a(1:nlead, slot(cell)) -> one file with shape (lead..., x1, x2, x3).
  subroutine write_cells(dom, path, lead, a, slot, single)
    type(domain_t), intent(in) :: dom
    character(*), intent(in) :: path
    integer, intent(in) :: lead(:)
    real(dp), intent(in) :: a(:, :)
    integer, intent(in) :: slot(:)
    logical, intent(in) :: single
    integer :: fh, ierr, element, view, nlead, c, c0, c1, step, rounds, mine, r, base
    integer(MPI_OFFSET_KIND) :: offset
    real(sp), allocatable :: buf(:, :)
    real(dp), allocatable :: whole(:, :)
    nlead = product(lead)
    if (dom%rank == 0) then
      open (newunit=fh, file=path, access='stream', form='unformatted', status='replace')
      write (fh) npy_header(merge('<f4', '<f8', single), [lead, dom%nglob])
      close (fh)
    end if
    call MPI_Barrier(dom%comm, ierr)
    base = merge(MPI_REAL, MPI_DOUBLE_PRECISION, single)
    call cell_types(dom, nlead, base, element, view)
    call MPI_File_open(dom%comm, path, ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), MPI_INFO_NULL, fh, ierr)
    if (ierr /= MPI_SUCCESS) call fatal('cannot write '//trim(path))
    offset = HEADER_BYTES
    call MPI_File_set_view(fh, offset, element, view, 'native', MPI_INFO_NULL, ierr)
    ! At most 256 MiB per rank and call.
    step = max(1, 33554432/nlead)
    mine = (dom%ncell + step - 1)/step
    call MPI_Allreduce(mine, rounds, 1, MPI_INTEGER, MPI_MAX, dom%comm, ierr)
    do r = 1, rounds
      c0 = min((r - 1)*step, dom%ncell)
      c1 = min(r*step, dom%ncell)
      if (single) then
        allocate (buf(nlead, max(c1 - c0, 1)))
        !$omp parallel do schedule(static)
        do c = 1, c1 - c0
          buf(:, c) = real(a(1:nlead, slot(c0 + c)), sp)
        end do
        call MPI_File_write_all(fh, buf, c1 - c0, element, MPI_STATUS_IGNORE, ierr)
        deallocate (buf)
      else
        allocate (whole(nlead, max(c1 - c0, 1)))
        !$omp parallel do schedule(static)
        do c = 1, c1 - c0
          whole(:, c) = a(1:nlead, slot(c0 + c))
        end do
        call MPI_File_write_all(fh, whole, c1 - c0, element, MPI_STATUS_IGNORE, ierr)
        deallocate (whole)
      end if
      if (ierr /= MPI_SUCCESS) call fatal('cannot write '//trim(path)//' (disk full?)')
    end do
    call MPI_File_close(fh, ierr)
    call MPI_Type_free(element, ierr)
    call MPI_Type_free(view, ierr)
  end subroutine write_cells

  !> Read back what write_cells wrote in double precision.
  subroutine read_cells(dom, path, lead, a, slot)
    type(domain_t), intent(in) :: dom
    character(*), intent(in) :: path
    integer, intent(in) :: lead(:)
    real(dp), intent(inout) :: a(:, :)
    integer, intent(in) :: slot(:)
    real(dp), allocatable :: whole(:, :)
    integer :: fh, ierr, element, view, nlead, c, c0, c1, step, rounds, mine, r
    integer(MPI_OFFSET_KIND) :: offset, bytes
    nlead = product(lead)
    call cell_types(dom, nlead, MPI_DOUBLE_PRECISION, element, view)
    call MPI_File_open(dom%comm, path, MPI_MODE_RDONLY, MPI_INFO_NULL, fh, ierr)
    if (ierr /= MPI_SUCCESS) call fatal('cannot read '//trim(path))
    call MPI_File_get_size(fh, bytes, ierr)
    offset = HEADER_BYTES
    if (bytes /= offset + 8_MPI_OFFSET_KIND*nlead*product(int(dom%nglob, MPI_OFFSET_KIND))) &
      call fatal(trim(path)//' does not fit the grid of this run')
    call MPI_File_set_view(fh, offset, element, view, 'native', MPI_INFO_NULL, ierr)
    step = max(1, 33554432/nlead)
    mine = (dom%ncell + step - 1)/step
    call MPI_Allreduce(mine, rounds, 1, MPI_INTEGER, MPI_MAX, dom%comm, ierr)
    do r = 1, rounds
      c0 = min((r - 1)*step, dom%ncell)
      c1 = min(r*step, dom%ncell)
      allocate (whole(nlead, max(c1 - c0, 1)))
      call MPI_File_read_all(fh, whole, c1 - c0, element, MPI_STATUS_IGNORE, ierr)
      if (ierr /= MPI_SUCCESS) call fatal('cannot read '//trim(path))
      do c = 1, c1 - c0
        a(1:nlead, slot(c0 + c)) = whole(:, c)
      end do
      deallocate (whole)
    end do
    call MPI_File_close(fh, ierr)
    call MPI_Type_free(element, ierr)
    call MPI_Type_free(view, ierr)
  end subroutine read_cells

  !> One element is everything stored for one cell, so counts stay small.
  subroutine cell_types(dom, nlead, base, element, view)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: nlead, base
    integer, intent(out) :: element, view
    integer :: ierr
    call MPI_Type_contiguous(nlead, base, element, ierr)
    call MPI_Type_commit(element, ierr)
    call MPI_Type_create_subarray(3, dom%nglob, dom%n, dom%off, MPI_ORDER_FORTRAN, element, view, ierr)
    call MPI_Type_commit(view, ierr)
  end subroutine cell_types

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
    open (newunit=t%unit, file=path, status='replace', action='write', recl=8192)
    write (t%unit, '(a)') header
    do i = 1, n
      write (t%unit, '(a)') trim(kept(i))
    end do
    flush (t%unit)
    t%rows = n
  end subroutine open_table

  subroutine add_row(t, row)
    type(table_t), intent(in) :: t
    character(*), intent(in) :: row
    write (t%unit, '(a)') row
  end subroutine add_row

  !> Hand the rows so far to the file system.
  subroutine flush_table(t)
    type(table_t), intent(in) :: t
    flush (t%unit)
  end subroutine flush_table

end module nagi_output
