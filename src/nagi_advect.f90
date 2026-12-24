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
!>
!> With LIMIT_MP the work is done by nagi_vector.c on CPUs with AVX-512, and by the code here on others.
module nagi_advect
  use nagi_base, only: dp
  use, intrinsic :: iso_c_binding, only: c_int, c_long, c_double
  implicit none
  private
  public :: LIMIT_NONE, LIMIT_POSITIVE, LIMIT_MP, NCOEF, allow_vector
  public :: shift_coefs, advect_columns, advect_line, advect_lines, advect_block, has_vector

  integer, parameter :: LIMIT_NONE = 0, LIMIT_POSITIVE = 1, LIMIT_MP = 2
  integer, parameter :: NCOEF = 7
  integer, parameter :: ZERO_COLUMN = 0
  integer, parameter :: PAD = 8                    ! loops along a line run to a multiple of this

  logical :: allow_vector = .true.                 ! .false. for the code here on any CPU (the test compares)

  interface
    pure integer(c_int) function nagi_vector_width() bind(c)
      import :: c_int
    end function nagi_vector_width
    subroutine nagi_vector_run(m, n, far, q, ldq, src, s, c, ldc, jin, out, ldo, dst, pin, pout) bind(c)
      import :: c_int, c_long, c_double
      integer(c_int), value :: m, n, far
      integer(c_long), value :: ldq, ldc, ldo
      real(c_double), intent(in) :: q(*), c(*)
      integer(c_int), intent(in) :: src(*), s(*), jin(*), dst(*)
      real(c_double), intent(inout) :: out(*), pin(*), pout(*)
    end subroutine nagi_vector_run
    subroutine nagi_vector_block(m, n, f, ldf, sgn, s, c, ldc, q) bind(c)
      import :: c_int, c_long, c_double
      integer(c_int), value :: m, n
      integer(c_long), value :: ldf, ldc
      real(c_double), intent(inout) :: f(*), q(*)
      integer(c_int), intent(in) :: sgn(*), s(*)
      real(c_double), intent(in) :: c(*)
    end subroutine nagi_vector_block
    subroutine nagi_vector_lines(n, m, f, sgn, s, c, ldc) bind(c)
      import :: c_int, c_long, c_double
      integer(c_int), value :: n, m
      integer(c_long), value :: ldc
      real(c_double), intent(inout) :: f(*)
      integer(c_int), intent(in) :: sgn(*), s(*)
      real(c_double), intent(in) :: c(*)
    end subroutine nagi_vector_lines
  end interface

contains

  !> Whether nagi_vector.c does the work for this limiter.
  pure logical function has_vector(limiter)
    integer, intent(in) :: limiter
    has_vector = allow_vector .and. limiter == LIMIT_MP
    if (has_vector) has_vector = nagi_vector_width() > 0
  end function has_vector

  !> For distances D (cells, signed): direction, integer shift, and
  !> c = (fraction a, bound on the upwind slope, weights of the cells -2..2 around the upwind cell).
  pure subroutine shift_coefs(m, d, sgn, s, c, ldc)
    integer, intent(in) :: m, ldc
    real(dp), intent(in) :: d(m)
    integer, intent(out) :: sgn(m), s(m)
    real(dp), intent(inout) :: c(ldc, NCOEF)
    real(dp) :: a, x, m3, m2, m1, p1, p2
    integer :: i
    !$omp simd private(a, x, m3, m2, m1, p1, p2)
    do i = 1, m
      sgn(i) = merge(1, -1, d(i) >= 0.0_dp)
      s(i) = int(abs(d(i)))
      a = abs(d(i)) - s(i)
      x = -a
      m3 = -(x + 2)*(x + 1)*(x - 1)*(x - 2)/120
      m2 = (x + 3)*(x + 1)*(x - 1)*(x - 2)/24
      m1 = -(x + 3)*(x + 2)*(x - 1)*(x - 2)/12
      p1 = -(x + 3)*(x + 2)*(x + 1)*(x - 2)/24
      p2 = (x + 3)*(x + 2)*(x + 1)*(x - 1)/120
      c(i, 1) = a
      c(i, 2) = min(4.0_dp, (1 - a)/max(a, 1.0e-12_dp))
      c(i, 3) = -m3
      c(i, 4) = -(m2 + m3)
      c(i, 5) = -(m1 + m2 + m3)
      c(i, 6) = p1 + p2
      c(i, 7) = p2
    end do
  end subroutine shift_coefs

  ! LIMIT_MP. The loops below are where a run spends most of its time. Two things keep them fast with
  ! ifx: LESSER and GREATER, which are what one vector instruction computes (min and max take two where
  ! NaN must be respected), and no function calls, whose arguments would pass through memory.
#define LESSER(a, b) merge(a, b, a < b)
#define GREATER(a, b) merge(a, b, a > b)

  !> Bounded curvature on the face between the cells f0 and d1, from their second differences c1 and
  !> c2: the smallest of 4 c1 - c2, 4 c2 - c1, c1 and c2 if they have one sign, otherwise 0.
  subroutine face_curvature(m, u1, f0, d1, d2, curve)
    integer, intent(in) :: m
    real(dp), intent(in) :: u1(m), f0(m), d1(m), d2(m)
    real(dp), intent(out) :: curve(m)
    real(dp) :: c1, c2, q1, q2, a, b, lo, hi
    integer :: i
    !$omp simd private(c1, c2, q1, q2, a, b, lo, hi)
    do i = 1, m
      c1 = d1(i) - 2*f0(i) + u1(i)
      c2 = d2(i) - 2*d1(i) + f0(i)
      q1 = 4*c1 - c2
      q2 = 4*c2 - c1
      a = LESSER(q1, q2)
      b = LESSER(c1, c2)
      lo = LESSER(a, b)
      a = GREATER(q1, q2)
      b = GREATER(c1, c2)
      hi = GREATER(a, b)
      curve(i) = GREATER(lo, 0.0_dp) + LESSER(hi, 0.0_dp)
    end do
  end subroutine face_curvature

  !> Flux through one face for m values side by side: a times the mean over the swept interval, held in
  !> its bounds. up and down are the curvatures on the upwind and the downwind face of the cell f0.
  subroutine bounded_flux(m, u2, u1, f0, d1, d2, up, down, c, ldc, p)
    integer, intent(in) :: m, ldc
    real(dp), intent(in) :: u2(m), u1(m), f0(m), d1(m), d2(m), up(m), down(m), c(ldc, NCOEF)
    real(dp), intent(out) :: p(m)
    real(dp) :: f, d, dm, h, ful, fmd, flc, x, y, lo, hi
    integer :: i
    !$omp simd private(f, d, dm, h, ful, fmd, flc, x, y, lo, hi)
    do i = 1, m
      f = f0(i)
      d = d1(i)
      dm = f - u1(i)
      h = c(i, 3)*u2(i) + c(i, 4)*u1(i) + c(i, 5)*f + c(i, 6)*d + c(i, 7)*d2(i)
      ful = f + c(i, 2)*dm
      fmd = 0.5_dp*(f + d - down(i))
      flc = f + 0.5_dp*dm + (4.0_dp/3.0_dp)*up(i)
      x = LESSER(d, fmd)
      y = LESSER(ful, flc)
      lo = GREATER(x, y)
      lo = LESSER(lo, f)
      x = GREATER(d, fmd)
      y = GREATER(ful, flc)
      hi = LESSER(x, y)
      hi = GREATER(hi, f)
      x = GREATER(h, lo)
      y = c(i, 1)*LESSER(x, hi)
      x = GREATER(y, 0.0_dp)
      p(i) = LESSER(x, f)
    end do
  end subroutine bounded_flux

  !> The same without bounds on the slope.
  subroutine face_flux(m, u2, u1, f0, d1, d2, c, ldc, limiter, p)
    integer, intent(in) :: m, ldc, limiter
    real(dp), intent(in) :: u2(m), u1(m), f0(m), d1(m), d2(m), c(ldc, NCOEF)
    real(dp), intent(out) :: p(m)
    integer :: i
    select case (limiter)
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

  !> Advance n cells for m values side by side that share the direction. Value i travels s(i) <= far whole
  !> cells and a fraction. Positions run downstream: src(k) is the column of q that stands at position k
  !> before the shift (k = -2-far..n+2), the rest is as in advect_run. moved(ldm, 0:n+4) is workspace.
  subroutine advect_columns(m, n, far, q, ldq, src, s, c, ldc, limiter, jin, out, ldo, dst, pin, pout, moved, ldm)
    integer, intent(in) :: m, n, far, ldq, src(-2 - far:n + 2), s(m), ldc, limiter, jin(m), ldo, dst(n), ldm
    real(dp), intent(in) :: q(ldq, 0:*), c(ldc, NCOEF)
    real(dp), intent(inout) :: out(ldo, *), moved(ldm, 0:n + 4)
    real(dp), intent(out) :: pin(m), pout(m)
    integer :: i, k, r0, r1, col
    if (has_vector(limiter)) then
      call nagi_vector_run(m, n, far, q, int(ldq, c_long), src, s, c, int(ldc, c_long), jin, out, int(ldo, c_long), dst, &
                           pin, pout)
    else if (all(s == s(1))) then
      call advect_run(m, n, q, ldq, src(-2 - s(1)), c, ldc, limiter, jin, out, ldo, dst, pin, pout)
    else
      ! Those that travel more whole cells than others are first moved to their places.
      r0 = 1
      do while (r0 <= m)
        r1 = r0
        do while (r1 < m)
          if (s(r1 + 1) /= s(r0)) exit
          r1 = r1 + 1
        end do
        do k = -2, n + 2
          col = src(k - s(r0))
          !$omp simd
          do i = r0, r1
            moved(i, k + 2) = q(i, col)
          end do
        end do
        r0 = r1 + 1
      end do
      call advect_run(m, n, moved, ldm, [(k, k=0, n + 4)], c, ldc, limiter, jin, out, ldo, dst, pin, pout)
    end if
  end subroutine advect_columns

  !> Advance n cells for m values side by side that share direction and integer shift.
  !> Positions run downstream. src(k) is the column of q that reaches position k (k = -2..n+2),
  !> dst(k) the column of out for position k. For value i, faces 0..jin(i) take their content from an
  !> inflow column (uniform upstream), so their flux is a*f exactly. pin and pout return the
  !> fractional flux through faces 0 and n.
  subroutine advect_run(m, n, q, ldq, src, c, ldc, limiter, jin, out, ldo, dst, pin, pout)
    integer, intent(in) :: m, n, ldq, src(-2:n + 2), ldc, limiter, jin(m), ldo, dst(n)
    real(dp), intent(in) :: q(ldq, 0:*), c(ldc, NCOEF)
    real(dp), intent(inout) :: out(ldo, *)
    real(dp), intent(out) :: pin(m), pout(m)
    real(dp) :: p(m, 0:1), curve(m, 0:1)
    integer :: i, j, now, was, col, to, uniform, mixed
    uniform = minval(jin)
    mixed = maxval(jin)
    now = 0
    do j = 0, n
      col = src(j)
      if (j <= uniform) then
        !$omp simd
        do i = 1, m
          p(i, now) = c(i, 1)*q(i, col)
        end do
      else
        if (limiter == LIMIT_MP) then
          if (j == max(uniform + 1, 0)) call face_curvature(m, q(1, src(j - 2)), q(1, src(j - 1)), q(1, col), &
                                                            q(1, src(j + 1)), curve(1, 1 - now))
          call face_curvature(m, q(1, src(j - 1)), q(1, col), q(1, src(j + 1)), q(1, src(j + 2)), curve(1, now))
          call bounded_flux(m, q(1, src(j - 2)), q(1, src(j - 1)), q(1, col), q(1, src(j + 1)), q(1, src(j + 2)), &
                            curve(1, 1 - now), curve(1, now), c, ldc, p(1, now))
        else
          call face_flux(m, q(1, src(j - 2)), q(1, src(j - 1)), q(1, col), q(1, src(j + 1)), &
                         q(1, src(j + 2)), c, ldc, limiter, p(1, now))
        end if
        if (j <= mixed) then
          !$omp simd
          do i = 1, m
            p(i, now) = merge(c(i, 1)*q(i, col), p(i, now), j <= jin(i))
          end do
        end if
      end if
      if (j == 0) then
        pin = p(:, now)
      else
        was = 1 - now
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
    call advect_lines(f, n, 1, [d], limiter)
  end subroutine advect_line

  !> Shift line j of f by d(j) cells, for m lines of n.
  subroutine advect_lines(f, n, m, d, limiter)
    integer, intent(in) :: n, m, limiter
    real(dp), intent(inout) :: f(n, m)
    real(dp), intent(in) :: d(m)
    ! A vector loaded across two that were just stored has to wait for them, so each stage is done for
    ! several lines before the next one reads its results.
    integer, parameter :: BATCH = 8
    real(dp) :: w(-2:n + 2 + PAD, BATCH), p(0:n + PAD, BATCH), curve(-1:n + 2*PAD, BATCH)
    real(dp) :: c(n + PAD, NCOEF), cc(m, NCOEF)
    integer :: sgn(m), s(m), i, j, j0, k, l, lines, faces, i0, i1
    call shift_coefs(m, d, sgn, s, cc, m)
    if (has_vector(limiter)) then
      call nagi_vector_lines(n, m, f, sgn, s, cc, int(m, c_long))
      return
    end if
    ! Faces 0..n, and on to whole vectors: zeros follow the line.
    faces = PAD*(n/PAD + 1)
    do j0 = 0, m - 1, BATCH
      lines = min(BATCH, m - j0)
      ! w(i) is the content that reaches place i, counted downstream.
      do l = 1, lines
        j = j0 + l
        w(:, l) = 0.0_dp
        i0 = max(-2, 1 + s(j))
        i1 = min(n + 2, n + s(j))
        if (sgn(j) > 0) then
          !$omp simd
          do i = i0, i1
            w(i, l) = f(i - s(j), j)
          end do
        else
          !$omp simd
          do i = i0, i1
            w(i, l) = f(n + 1 - i + s(j), j)
          end do
        end if
      end do
      if (limiter == LIMIT_MP) then
        do l = 1, lines
          call face_curvature(PAD, w(-2, l), w(-1, l), w(0, l), w(1, l), curve(-1, l))
          call face_curvature(faces, w(-1, l), w(0, l), w(1, l), w(2, l), curve(0, l))
        end do
      end if
      do l = 1, lines
        j = j0 + l
        if (j == 1 .or. d(max(j - 1, 1)) /= d(j)) then
          do k = 1, NCOEF
            c(:, k) = cc(j, k)
          end do
        end if
        if (limiter == LIMIT_MP) then
          call bounded_flux(faces, w(-2, l), w(-1, l), w(0, l), w(1, l), w(2, l), curve(-1, l), curve(0, l), &
                            c, n + PAD, p(0, l))
        else
          call face_flux(faces, w(-2, l), w(-1, l), w(0, l), w(1, l), w(2, l), c, n + PAD, limiter, p(0, l))
        end if
      end do
      do l = 1, lines
        j = j0 + l
        if (sgn(j) > 0) then
          !$omp simd
          do i = 1, n
            f(i, j) = (w(i, l) - p(i, l)) + p(i - 1, l)
          end do
        else
          !$omp simd
          do i = 1, n
            f(i, j) = (w(n + 1 - i, l) - p(n + 1 - i, l)) + p(n - i, l)
          end do
        end if
      end do
    end do
  end subroutine advect_lines

  !> Shift f(i, j) along j by d(i) cells for i = 1..m; consecutive j are ldf apart in memory.
  !> q is workspace. Nothing enters; what leaves is lost.
  subroutine advect_block(f, ldf, m, n, d, limiter, q)
    integer, intent(in) :: ldf, m, n, limiter
    real(dp), intent(inout) :: f(ldf, n), q(m, 0:n)
    real(dp), intent(in) :: d(m)
    real(dp) :: c(m, NCOEF), pin(m), pout(m)
    integer :: sgn(m), s(m), src(-2:n + 2), dst(n), jin(m), i, j, r0, r1, k
    call shift_coefs(m, d, sgn, s, c, m)
    if (has_vector(limiter)) then
      call nagi_vector_block(m, n, f, int(ldf, c_long), sgn, s, c, int(m, c_long), q)
      return
    end if
    q(:, ZERO_COLUMN) = 0.0_dp
    do j = 1, n
      !$omp simd
      do i = 1, m
        q(i, j) = f(i, j)
      end do
    end do
    jin = -1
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
      call advect_run(r1 - r0 + 1, n, q(r0, 0), m, src, c(r0, 1), m, limiter, jin, f(r0, 1), ldf, dst, &
                      pin(r0), pout(r0))
      r0 = r1 + 1
    end do
  end subroutine advect_block

end module nagi_advect
