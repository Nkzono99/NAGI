!> Checks of the one-dimensional advection kernels. Exit code 1 on the first failure.
program test_advect
  use nagi_base, only: dp
  use nagi_advect
  implicit none
  real(dp), parameter :: pi = acos(-1.0_dp)
  integer, parameter :: limiters(3) = [LIMIT_NONE, LIMIT_POSITIVE, LIMIT_MP]
  integer :: k, pass
  ! Twice where nagi_vector.c is in use: with it and without.
  do pass = 1, 2
    allow_vector = pass == 1
    if (pass == 1 .and. .not. has_vector(LIMIT_MP)) cycle
    print '(2a)', merge('AVX-512', 'Fortran', allow_vector), ' kernels'
    do k = 1, size(limiters)
      call whole_cells(limiters(k))
      call order(limiters(k))
      call conservation(limiters(k))
      call block_matches_line(limiters(k))
    end do
    call square_wave()
  end do
  allow_vector = .true.
  if (has_vector(LIMIT_MP)) call kernels_agree()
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

  !> The two versions give the same up to rounding, for random data, sizes, shifts and inflow.
  subroutine kernels_agree()
    integer, parameter :: ld = 45
    real(dp) :: f(ld, ld), g(ld, ld), h(ld, ld), d(ld), work(ld*(ld + 1)), c(ld, NCOEF), r(4), reach
    real(dp) :: q(ld, 0:2*ld), moved(ld, 0:ld + 4), pin(ld, 2), pout(ld, 2)
    real(dp), parameter :: eps = 1.0e-14_dp
    integer :: m, n, i, k, trial, sgn(ld), s(ld), jin(ld), far, src(-ld:ld + 2), dst(ld)
    do trial = 1, 3000
      call random_number(r)
      m = 1 + int(r(1)*(ld - 1))
      n = 1 + int(r(2)*(ld - 1))
      reach = 10.0_dp**(3*r(3) - 1)                ! farthest shift, 0.1 to 100 cells
      call random_number(f)
      if (r(4) < 0.5_dp) f = f**20                 ! steep, so that every bound acts
      if (r(4) < 0.25_dp) f = merge(f, 0.0_dp, f > 1.0e-3_dp)
      call random_number(d)
      d = (2*d - 1)*reach
      if (r(3) < 0.5_dp) d = d(1) + 0.1_dp*d       ! mostly alike, as in a run

      ! f(n, m), contiguous
      g = f
      h = f
      call advect_lines(g, n, m, d, LIMIT_MP)
      allow_vector = .false.
      call advect_lines(h, n, m, d, LIMIT_MP)
      allow_vector = .true.
      call check(maxval(abs(g - h)) < eps, 'lines, AVX-512 against Fortran')
      call check(minval(g) >= 0, 'lines, AVX-512: positivity')

      g = f
      h = f
      call advect_block(g, ld, m, n, d, LIMIT_MP, work)
      allow_vector = .false.
      call advect_block(h, ld, m, n, d, LIMIT_MP, work)
      allow_vector = .true.
      call check(maxval(abs(g - h)) < eps, 'block, AVX-512 against Fortran')

      ! Columns with inflow over the first cells of some values.
      d = mod(abs(d), 8.0_dp)
      call shift_coefs(m, d, sgn, s, c, ld)
      far = maxval(s(:m))
      call random_number(q)
      q = q**4
      src(-2 - far:n + 2) = [(k + 2 + far, k=-2 - far, n + 2)]
      dst(:n) = [(n + 1 - k, k=1, n)]
      jin = -1
      if (r(1) < 0.7_dp) jin(:m) = min(s(:m) + mod(trial, 3) - 1, n)
      g = f
      h = f
      do i = 1, 2
        allow_vector = i == 1
        if (allow_vector) call advect_columns(m, n, far, q, ld, src(-2 - far), s, c, ld, LIMIT_MP, jin, g, ld, dst, &
                                              pin(1, 1), pout(1, 1), moved, ld)
        if (.not. allow_vector) call advect_columns(m, n, far, q, ld, src(-2 - far), s, c, ld, LIMIT_MP, jin, h, ld, dst, &
                                                    pin(1, 2), pout(1, 2), moved, ld)
      end do
      allow_vector = .true.
      call check(maxval(abs(g - h)) < eps, 'columns, AVX-512 against Fortran')
      call check(maxval(abs(pin(:m, 1) - pin(:m, 2))) < eps .and. maxval(abs(pout(:m, 1) - pout(:m, 2))) < eps, &
                 'columns, AVX-512 against Fortran: flux through the ends')
    end do
    print '(a)', '  3000 random cases: both kernels agree'
  end subroutine kernels_agree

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
