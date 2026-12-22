!> Checks of the one-dimensional advection kernels. Exit code 1 on the first failure.
program test_advect
  use nagi_base, only: dp
  use nagi_advect
  implicit none
  real(dp), parameter :: pi = acos(-1.0_dp)
  integer, parameter :: limiters(3) = [LIMIT_NONE, LIMIT_POSITIVE, LIMIT_MP]
  integer :: k
  do k = 1, size(limiters)
    call whole_cells(limiters(k))
    call order(limiters(k))
    call conservation(limiters(k))
    call block_matches_line(limiters(k))
  end do
  call square_wave()
  print '(a)', 'test_advect: all checks passed'
contains
  subroutine check(ok, what)
    logical, intent(in) :: ok
    character(*), intent(in) :: what
    if (ok) return
    print '(2a)', 'FAILED: ', what
    stop 1
  end subroutine check

  !> A shift by whole cells only relabels them.
  subroutine whole_cells(limiter)
    integer, intent(in) :: limiter
    real(dp) :: f(20), g(20)
    integer :: s
    call random_number(f)
    do s = -5, 5
      g = f
      call advect_line(g, 20, real(s, dp), limiter)
      if (s >= 0) then
        call check(all(g(1 + s:20) == f(1:20 - s)) .and. all(g(1:s) == 0), 'whole cells, forward')
      else
        call check(all(g(1:20 + s) == f(1 - s:20)) .and. all(g(21 + s:20) == 0), 'whole cells, backward')
      end if
    end do
  end subroutine whole_cells

  !> Cell means of a Gaussian after a fixed distance: fifth order.
  subroutine order(limiter)
    integer, intent(in) :: limiter
    real(dp) :: err(2), rate
    integer :: k, n, i, step
    real(dp), allocatable :: f(:), exact(:)
    real(dp) :: dx, a, b
    do k = 1, 2
      n = 64*2**(k - 1)
      dx = 16.0_dp/n
      allocate (f(n), exact(n))
      do i = 1, n
        a = -8 + (i - 1)*dx
        b = a + dx
        f(i) = (erf(b + 1) - erf(a + 1))/dx
        exact(i) = (erf(b - 1) - erf(a - 1))/dx
      end do
      do step = 1, 10*2**(k - 1)     ! the same fraction of a cell on both grids
        call advect_line(f, n, 0.2_dp/dx/2**(k - 1), limiter)
      end do
      err(k) = maxval(abs(f - exact))
      deallocate (f, exact)
    end do
    rate = log(err(1)/err(2))/log(2.0_dp)
    print '(a,i0,a,2es10.2,a,f5.2)', '  limiter ', limiter, ': errors', err, ', order ', rate
    call check(rate > 4.5_dp, 'order of accuracy')
  end subroutine order

  subroutine conservation(limiter)
    integer, intent(in) :: limiter
    real(dp) :: f(60), before
    integer :: i
    f = 0
    call random_number(f(20:40))
    before = sum(f)
    do i = 1, 8
      call advect_line(f, 60, 1.37_dp*(-1)**i, limiter)
    end do
    call check(abs(sum(f) - before) < 1.0e-13_dp*before, 'conservation')
  end subroutine conservation

  !> Lines side by side with different shifts give what each line gives alone.
  subroutine block_matches_line(limiter)
    integer, intent(in) :: limiter
    integer, parameter :: m = 24, n = 30
    real(dp) :: f(m + 3, n), g(m + 3, n), d(m), work(m*(n + 1)), line(n)
    integer :: i
    call random_number(f)
    g = f
    do i = 1, m
      d(i) = -2.7_dp + 0.23_dp*i
    end do
    call advect_block(g, m + 3, m, n, d, limiter, work)
    do i = 1, m
      line = f(i, :)
      call advect_line(line, n, d(i), limiter)
      call check(maxval(abs(line - g(i, :))) < 1.0e-14_dp, 'block against line')
    end do
    call check(all(g(m + 1:, :) == f(m + 1:, :)), 'block leaves its neighbours alone')
  end subroutine block_matches_line

  !> A square wave stays within its bounds.
  subroutine square_wave()
    real(dp) :: f(200)
    integer :: i
    f = 0
    f(40:80) = 1
    do i = 1, 200
      call advect_line(f, 200, 0.33_dp, LIMIT_MP)
      call check(minval(f) >= 0 .and. maxval(f) <= 1 + 1.0e-13_dp, 'monotonicity')
    end do
    f = 0
    f(40:80) = 1
    do i = 1, 200
      call advect_line(f, 200, 0.33_dp, LIMIT_POSITIVE)
      call check(minval(f) >= 0, 'positivity')
    end do
  end subroutine square_wave
end program test_advect
