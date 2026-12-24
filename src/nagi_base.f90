!> Kinds, constants and error handling shared by every module.
module nagi_base
  use, intrinsic :: iso_fortran_env, only: real64, real32, int64, int8, output_unit, error_unit
  use, intrinsic :: iso_c_binding, only: c_int
  use mpi
  implicit none
  private
  public :: dp, sp, i8, i1, NAME_LEN, PATH_LEN, output_unit, error_unit
  public :: fatal, input_error, wall_time, itoa, make_directory, first_true

  integer, parameter :: dp = real64, sp = real32, i8 = int64, i1 = int8
  integer, parameter :: NAME_LEN = 32, PATH_LEN = 1024

  interface itoa
    module procedure itoa_i4, itoa_i8
  end interface

  interface
    integer(c_int) function nagi_writer_wait() bind(C)
      import :: c_int
    end function nagi_writer_wait
  end interface

contains

  !> Stop every rank. Any rank may call it.
  subroutine fatal(message)
    character(*), intent(in) :: message
    integer :: rank, ierr
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    write (error_unit, '(a,i0,2a)') 'nagi-sim: error (rank ', rank, '): ', trim(message)
    flush (error_unit)
    ierr = nagi_writer_wait()              ! the last rows may tell why
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    stop 1
  end subroutine fatal

  !> Stop on a problem every rank sees (the input file): only rank 0 prints it.
  subroutine input_error(message)
    character(*), intent(in) :: message
    integer :: rank, ierr
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    if (rank == 0) then
      write (error_unit, '(2a)') 'nagi-sim: input error: ', trim(message)
      flush (error_unit)
      call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
    end if
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    stop 2
  end subroutine input_error

  real(dp) function wall_time()
    wall_time = MPI_Wtime()
  end function wall_time

  pure function itoa_i4(i) result(s)
    integer, intent(in) :: i
    character(:), allocatable :: s
    character(24) :: b
    write (b, '(i0)') i
    s = trim(b)
  end function itoa_i4

  pure function itoa_i8(i) result(s)
    integer(i8), intent(in) :: i
    character(:), allocatable :: s
    character(24) :: b
    write (b, '(i0)') i
    s = trim(b)
  end function itoa_i8

  !> Index of the first true element, 0 if there is none (findloc is missing before GCC 9).
  pure integer function first_true(mask) result(k)
    logical, intent(in) :: mask(:)
    do k = 1, size(mask)
      if (mask(k)) return
    end do
    k = 0
  end function first_true

  !> mkdir -p. An existing directory is not an error.
  subroutine make_directory(path)
    use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
    character(*), intent(in) :: path
    interface
      integer(c_int) function c_mkdir(name, mode) bind(C, name='mkdir')
        import :: c_int, c_char
        character(kind=c_char), intent(in) :: name(*)
        integer(c_int), value :: mode
      end function c_mkdir
    end interface
    integer :: i
    integer(c_int) :: rc
    do i = 2, len_trim(path)
      if (path(i:i) == '/') rc = c_mkdir(path(1:i - 1)//c_null_char, int(o'777', c_int))
    end do
    rc = c_mkdir(trim(path)//c_null_char, int(o'777', c_int))
  end subroutine make_directory

end module nagi_base
