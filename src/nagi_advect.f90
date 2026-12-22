!> Conservative semi-Lagrangian advection in one dimension.
!>
!> A value travels D = (integer shift s) + (fraction a) cells. The integer part only
!> relabels cells. The fraction moves the content of [x-a, x] across each face x, taken
!> from the quartic whose cell means match the five cells around the upwind cell
!> (fifth order in space, exact in time for a constant speed). With LIMIT_MP the mean over the
!> swept interval is held in the monotonicity-preserving bounds of Suresh & Huynh (1997) as
!> Tanaka et al. (2017) use them for one-stage schemes, and the flux in [0, upwind content],
!> which keeps f >= 0. Every face value is subtracted from one cell and added to the next,
!> so the sum changes only through the ends.
module nagi_advect
  use nagi_base, only: dp
  implicit none
  private
  public :: LIMIT_NONE, LIMIT_POSITIVE, LIMIT_MP, NCOEF
  public :: split_shift, flux_coefs, advect_run, advect_line, advect_block

  integer, parameter :: LIMIT_NONE = 0, LIMIT_POSITIVE = 1, LIMIT_MP = 2
  integer, parameter :: NCOEF = 7
  integer, parameter :: ZERO_COLUMN = 0

contains

  !> D (cells, signed) -> direction, integer shift and fraction in [0, 1).
  elemental subroutine split_shift(d, sgn, s, a)
    real(dp), intent(in) :: d
    integer, intent(out) :: sgn, s
    real(dp), intent(out) :: a
    sgn = merge(1, -1, d >= 0.0_dp)
    s = int(abs(d))
    a = abs(d) - s
  end subroutine split_shift

  !> c = (a, bound on the upwind slope, weights of the cells -2..2 around the upwind cell).
  pure subroutine flux_coefs(a, c)
    real(dp), intent(in) :: a
    real(dp), intent(out) :: c(NCOEF)
    real(dp) :: x, m3, m2, m1, p1, p2
    x = -a
    m3 = -(x + 2)*(x + 1)*(x - 1)*(x - 2)/120
    m2 = (x + 3)*(x + 1)*(x - 1)*(x - 2)/24
    m1 = -(x + 3)*(x + 2)*(x - 1)*(x - 2)/12
    p1 = -(x + 3)*(x + 2)*(x + 1)*(x - 2)/24
    p2 = (x + 3)*(x + 2)*(x + 1)*(x - 1)/120
    c(1) = a
    c(2) = min(4.0_dp, (1 - a)/max(a, 1.0e-12_dp))
    c(3) = -m3
    c(4) = -(m2 + m3)
    c(5) = -(m1 + m2 + m3)
    c(6) = p1 + p2
    c(7) = p2
  end subroutine flux_coefs

  pure real(dp) function mp_flux(u2, u1, f0, d1, d2, a, amp, k1, k2, k3, k4, k5) result(flux)
    !$omp declare simd(mp_flux)
    !dir$ attributes forceinline :: mp_flux
    real(dp), intent(in) :: u2, u1, f0, d1, d2, a, amp, k1, k2, k3, k4, k5
    real(dp), parameter :: one = 1.0_dp
    real(dp) :: h, dm, du, fmp, ci, cd, cu, s1, s2, s3, s4, p4, m4, ful, fmd, flc, lo, hi, q1, q2
    h = k1*u2 + k2*u1 + k3*f0 + k4*d1 + k5*d2
    dm = f0 - u1
    du = d1 - f0
    ful = f0 + amp*dm
    fmp = f0 + 0.5_dp*(sign(one, du) + sign(one, dm))*min(abs(du), abs(amp*dm))
    ci = d1 - 2*f0 + u1
    cd = d2 - 2*d1 + f0
    cu = f0 - 2*u1 + u2
    q1 = 4*ci - cd
    q2 = 4*cd - ci
    s1 = sign(one, q1); s2 = sign(one, q2); s3 = sign(one, ci); s4 = sign(one, cd)
    p4 = 0.125_dp*(s1 + s2)*abs((s1 + s3)*(s1 + s4))*min(abs(q1), abs(q2), abs(ci), abs(cd))
    q1 = 4*ci - cu
    q2 = 4*cu - ci
    s1 = sign(one, q1); s2 = sign(one, q2); s4 = sign(one, cu)
    m4 = 0.125_dp*(s1 + s2)*abs((s1 + s3)*(s1 + s4))*min(abs(q1), abs(q2), abs(ci), abs(cu))
    fmd = 0.5_dp*(f0 + d1 - p4)
    flc = f0 + 0.5_dp*dm + (4.0_dp/3.0_dp)*m4
    lo = max(min(f0, d1, fmd), min(f0, ful, flc))
    hi = min(max(f0, d1, fmd), max(f0, ful, flc))
    h = merge(min(max(h, lo), hi), h, (h - f0)*(h - fmp) > 0.0_dp)
    flux = min(max(a*h, 0.0_dp), f0)
  end function mp_flux

  !> Flux through one face for m values side by side.
  subroutine face_flux(m, u2, u1, f0, d1, d2, c, ldc, limiter, p)
    integer, intent(in) :: m, ldc, limiter
    real(dp), intent(in) :: u2(m), u1(m), f0(m), d1(m), d2(m), c(ldc, NCOEF)
    real(dp), intent(out) :: p(m)
    integer :: i
    select case (limiter)
    case (LIMIT_MP)
      !$omp simd
      do i = 1, m
        p(i) = mp_flux(u2(i), u1(i), f0(i), d1(i), d2(i), c(i, 1), c(i, 2), &
                       c(i, 3), c(i, 4), c(i, 5), c(i, 6), c(i, 7))
      end do
    case (LIMIT_POSITIVE)
      !$omp simd
      do i = 1, m
        p(i) = min(max(c(i, 1)*(c(i, 3)*u2(i) + c(i, 4)*u1(i) + c(i, 5)*f0(i) + c(i, 6)*d1(i) &
                                + c(i, 7)*d2(i)), 0.0_dp), f0(i))
      end do
    case default
      !$omp simd
      do i = 1, m
        p(i) = c(i, 1)*(c(i, 3)*u2(i) + c(i, 4)*u1(i) + c(i, 5)*f0(i) + c(i, 6)*d1(i) + c(i, 7)*d2(i))
      end do
    end select
  end subroutine face_flux

  !> Advance n cells for m values side by side that share direction and integer shift.
  !> Positions run downstream. src(k) is the column of q that reaches position k (k = -2..n+2),
  !> dst(k) the column of out for position k. Faces 0..jin take their content from an inflow
  !> column (uniform upstream), so their flux is a*f exactly. pin and pout return the fractional
  !> flux through faces 0 and n.
  subroutine advect_run(m, n, q, ldq, src, c, ldc, limiter, jin, out, ldo, dst, pin, pout)
    integer, intent(in) :: m, n, ldq, src(-2:n + 2), ldc, limiter, jin, ldo, dst(n)
    real(dp), intent(in) :: q(ldq, 0:*), c(ldc, NCOEF)
    real(dp), intent(inout) :: out(ldo, *)
    real(dp), intent(out) :: pin(m), pout(m)
    real(dp) :: p(m, 0:1)
    integer :: i, j, now, was, col, to
    now = 0
    do j = 0, n
      if (j <= jin) then
        col = src(j)
        !$omp simd
        do i = 1, m
          p(i, now) = c(i, 1)*q(i, col)
        end do
      else
        call face_flux(m, q(1, src(j - 2)), q(1, src(j - 1)), q(1, src(j)), q(1, src(j + 1)), &
                       q(1, src(j + 2)), c, ldc, limiter, p(1, now))
      end if
      if (j == 0) then
        pin = p(:, now)
      else
        was = 1 - now
        col = src(j)
        to = dst(j)
        !$omp simd
        do i = 1, m
          out(i, to) = (q(i, col) - p(i, now)) + p(i, was)
        end do
      end if
      if (j == n) pout = p(:, now)
      now = 1 - now
    end do
  end subroutine advect_run

  !> Shift one contiguous line by d cells. Nothing enters; what leaves is lost.
  subroutine advect_line(f, n, d, limiter)
    integer, intent(in) :: n, limiter
    real(dp), intent(inout) :: f(n)
    real(dp), intent(in) :: d
    real(dp) :: w(-2:n + 3), p(0:n), c(NCOEF), a
    integer :: sgn, s, i, i0, i1
    call split_shift(d, sgn, s, a)
    call flux_coefs(a, c)
    i0 = max(-2, 1 + sgn*s)
    i1 = min(n + 3, n + sgn*s)
    w = 0.0_dp
    !$omp simd
    do i = i0, i1
      w(i) = f(i - sgn*s)
    end do
    if (sgn > 0) then
      call line_flux(n + 1, w(-2), w(-1), w(0), w(1), w(2), c, limiter, p)
      !$omp simd
      do i = 1, n
        f(i) = (w(i) - p(i)) + p(i - 1)
      end do
    else
      call line_flux(n + 1, w(3), w(2), w(1), w(0), w(-1), c, limiter, p)
      !$omp simd
      do i = 1, n
        f(i) = (w(i) - p(i - 1)) + p(i)
      end do
    end if
  end subroutine advect_line

  subroutine line_flux(m, u2, u1, f0, d1, d2, c, limiter, p)
    integer, intent(in) :: m, limiter
    real(dp), intent(in) :: u2(m), u1(m), f0(m), d1(m), d2(m), c(NCOEF)
    real(dp), intent(out) :: p(m)
    real(dp) :: a, b, k1, k2, k3, k4, k5
    integer :: i
    a = c(1); b = c(2); k1 = c(3); k2 = c(4); k3 = c(5); k4 = c(6); k5 = c(7)
    select case (limiter)
    case (LIMIT_MP)
      !$omp simd
      do i = 1, m
        p(i) = mp_flux(u2(i), u1(i), f0(i), d1(i), d2(i), a, b, k1, k2, k3, k4, k5)
      end do
    case (LIMIT_POSITIVE)
      !$omp simd
      do i = 1, m
        p(i) = min(max(a*(k1*u2(i) + k2*u1(i) + k3*f0(i) + k4*d1(i) + k5*d2(i)), 0.0_dp), f0(i))
      end do
    case default
      !$omp simd
      do i = 1, m
        p(i) = a*(k1*u2(i) + k2*u1(i) + k3*f0(i) + k4*d1(i) + k5*d2(i))
      end do
    end select
  end subroutine line_flux

  !> Shift f(i, j) along j by d(i) cells for i = 1..m; consecutive j are ldf apart in memory.
  !> q is workspace. Nothing enters; what leaves is lost.
  subroutine advect_block(f, ldf, m, n, d, limiter, q)
    integer, intent(in) :: ldf, m, n, limiter
    real(dp), intent(inout) :: f(ldf, n), q(m, 0:n)
    real(dp), intent(in) :: d(m)
    real(dp) :: c(m, NCOEF), a, cc(NCOEF), pin(m), pout(m)
    integer :: sgn(m), s(m), src(-2:n + 2), dst(n), i, j, r0, r1, k
    q(:, ZERO_COLUMN) = 0.0_dp
    do j = 1, n
      !$omp simd
      do i = 1, m
        q(i, j) = f(i, j)
      end do
    end do
    do i = 1, m
      call split_shift(d(i), sgn(i), s(i), a)
      call flux_coefs(a, cc)
      c(i, :) = cc
    end do
    r0 = 1
    do while (r0 <= m)
      r1 = r0
      do while (r1 < m)
        if (sgn(r1 + 1) /= sgn(r0) .or. s(r1 + 1) /= s(r0)) exit
        r1 = r1 + 1
      end do
      do j = -2, n + 2
        k = j - s(r0)
        src(j) = ZERO_COLUMN
        if (k >= 1 .and. k <= n) src(j) = merge(k, n + 1 - k, sgn(r0) > 0)
      end do
      do j = 1, n
        dst(j) = merge(j, n + 1 - j, sgn(r0) > 0)
      end do
      call advect_run(r1 - r0 + 1, n, q(r0, 0), m, src, c(r0, 1), m, limiter, -1, f(r0, 1), ldf, dst, &
                      pin(r0), pout(r0))
      r0 = r1 + 1
    end do
  end subroutine advect_block

end module nagi_advect
