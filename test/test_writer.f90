!> Checks of the background writer. A pipe without a reader stands for a file system that does not answer.
!> Usage: test-writer DIRECTORY, which must be empty.
program test_writer
  use, intrinsic :: iso_fortran_env, only: int64
  use nagi_base, only: dp
  use nagi_output
  implicit none
  character(512) :: dir
  type(table_t) :: table, other
  type(series_t) :: series
  integer(int64) :: t0
  integer :: k
  real(dp) :: record(1000)
  character(:), allocatable :: long
  call get_command_argument(1, dir)
  if (dir == '') error stop 'usage: test-writer DIRECTORY'
  call execute_command_line('mkfifo '//trim(dir)//'/pipe')
  call open_table(table, trim(dir)//'/table.csv', 'step', -1)
  call open_table(other, trim(dir)//'/other.csv', 'step', -1)
  call open_series(series, trim(dir)//'/series.npy', [1000], 0)

  ! The caller goes on although the first write hangs, and what comes after it waits its turn.
  call system_clock(t0)
  call replace_text(trim(dir)//'/pipe', 'answer')
  do k = 1, 500
    record = k
    if (mod(k, 100) == 0) call append_series(series, record)
    call add_row(table, num(k))
    call flush_table(table)
    call add_row(other, num(-k))
    call flush_table(other)
  end do
  call check(elapsed(t0) < 1, 'the caller waited for a write that hangs')
  call check(lines(trim(dir)//'/table.csv') == 1, 'rows were written before the text that was handed over first')

  ! finish_writing waits, here for a reader that comes a second later.
  call execute_command_line('(sleep 1; cat '//trim(dir)//'/pipe > '//trim(dir)//'/answer) &')
  call finish_writing()
  call check(elapsed(t0) > 0.9_dp, 'finish_writing did not wait')
  call check(rows_in_order(trim(dir)//'/table.csv', 1), 'the rows of a table are not all there in order')
  call check(rows_in_order(trim(dir)//'/other.csv', -1), 'the rows of the other table are not all there in order')
  call check(bytes(trim(dir)//'/series.npy') == 192 + 4*1000*5, 'records are missing')

  ! The queue holds a limited amount: of these 300 MB the last part has to wait for the reader.
  call execute_command_line('(sleep 1; cat '//trim(dir)//'/pipe > '//trim(dir)//'/answer) &')
  call system_clock(t0)
  call replace_text(trim(dir)//'/pipe', 'answer')
  allocate (character(100000000) :: long)
  long(:) = ' '
  do k = 1, 3
    call replace_text('/dev/null', long)
  end do
  call check(elapsed(t0) > 0.9_dp, 'the queue grew past its limit')
  call finish_writing()

  ! New contents replace the old ones, also when they are shorter.
  call replace_text(trim(dir)//'/text', 'something long')
  call replace_text(trim(dir)//'/text', 'short')
  call finish_writing()
  call check(bytes(trim(dir)//'/text') == 5, 'old text was left')
  print '(a)', 'test_writer: all checks passed'
contains
  real(dp) function elapsed(since)
    integer(int64), intent(in) :: since
    integer(int64) :: now, rate
    call system_clock(now, rate)
    elapsed = real(now - since, dp)/rate
  end function elapsed

  integer function lines(path)
    character(*), intent(in) :: path
    integer :: u, stat
    lines = 0
    open (newunit=u, file=path, status='old', action='read')
    do
      read (u, *, iostat=stat)
      if (stat /= 0) exit
      lines = lines + 1
    end do
    close (u)
  end function lines

  !> The header, then sgn*1 .. sgn*500 and nothing else.
  logical function rows_in_order(path, sgn)
    character(*), intent(in) :: path
    integer, intent(in) :: sgn
    integer :: u, i, step, stat
    rows_in_order = lines(path) == 501
    open (newunit=u, file=path, status='old', action='read')
    read (u, *)
    do i = 1, 500
      read (u, *, iostat=stat) step
      rows_in_order = rows_in_order .and. stat == 0 .and. step == sgn*i
    end do
    close (u)
  end function rows_in_order

  integer function bytes(path)
    character(*), intent(in) :: path
    inquire (file=path, size=bytes)
  end function bytes

  subroutine check(ok, what)
    logical, intent(in) :: ok
    character(*), intent(in) :: what
    if (ok) return
    print '(2a)', 'test_writer: ', what
    error stop 1
  end subroutine check
end program test_writer
