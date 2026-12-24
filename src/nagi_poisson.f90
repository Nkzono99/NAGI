!> div(eps grad phi) = -rho/eps0 on cell centres, second order, with bodies in the grid.
!>
!> Surfaces lie on cell faces. A conductor or a domain face with a potential sits half a cell
!> from the neighbouring centre. Charge on an insulator stays on the face where it landed: the
!> face potential is eliminated, which shares the charge between the two cells by permittivity.
!> Every row balances the flux through the faces of one cell, so the matrix is symmetric.
module nagi_poisson
  use mpi
  use nagi_base
  use nagi_config
  use nagi_domain
  use nagi_multigrid
  implicit none
  private
  public :: poisson_t, face_array_t, init_poisson, solve_field, keeps_charge, charge_on

  !> What lies across a face of a cell.
  integer, parameter :: PLAIN = 0, INTERFACE_ = 1, CONDUCTOR = 2, POTENTIAL = 3, FIELD = 4, FLOATING = 5

  type :: face_array_t
    real(dp), allocatable :: a(:, :)     ! (0:n(d), line)
  end type face_array_t

  type :: poisson_t
    real(dp) :: eps0 = 1, tolerance = 1.0e-8_dp
    integer :: max_iterations = 5000
    logical :: singular = .false.
    integer(i1), allocatable :: tag(:, :, :)       ! (side, d, cell)
    integer(i1), allocatable :: neighbour(:, :, :) ! body across the face
    logical, allocatable :: active(:)              ! false inside conductors
    integer(i1), allocatable :: body(:)
    real(dp), allocatable :: eps(:)                ! per cell
    real(dp), allocatable :: g(:, :, :)            ! (side, d, cell) coupling to the neighbour
    real(dp), allocatable :: diag(:)
    type(multigrid_t) :: mg                        ! preconditioner, in two and three dimensions
    real(dp), allocatable :: rhs0(:)               ! from potentials and fields given in the input
    real(dp) :: face_value(2, 3) = 0               ! potential or field given on the domain faces
    real(dp), allocatable :: body_eps(:), v(:)     ! per body: permittivity (-1 conductor), potential
    integer, allocatable :: float(:)               ! bodies that float
    real(dp), allocatable :: unit_phi(:, :), inverse(:, :)
    real(dp), allocatable :: face_e(:, :, :)       ! (side, d, cell) field on the faces, seen from the cell
    real(dp), allocatable :: phi(:), before(:), base(:), base_before(:)
    logical :: warm = .false.
    integer :: iterations = 0
    real(dp) :: residual = 0
  end type poisson_t

contains

  !> Whether charge that lands on this surface stays where it lands.
  pure logical function keeps_charge(cfg, surface)
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: surface
    if (surface <= 6) then
      keeps_charge = cfg%face(2 - mod(surface, 2), (surface + 1)/2)%field == F_FLOATING
    else
      keeps_charge = cfg%body(surface - 6)%material == M_INSULATOR
    end if
  end function keeps_charge

  !> Line and position of cell c along d.
  pure subroutine locate(dom, c, d, i, t)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: c, d
    integer, intent(out) :: i, t
    integer :: k(3)
    k = [mod(c - 1, dom%n(1)), mod((c - 1)/dom%n(1), dom%n(2)), (c - 1)/(dom%n(1)*dom%n(2))]
    i = k(d) + 1
    select case (d)
    case (1); t = k(2) + dom%n(2)*k(3) + 1
    case (2); t = k(1) + dom%n(1)*k(3) + 1
    case default; t = k(1) + dom%n(1)*k(2) + 1
    end select
  end subroutine locate

  subroutine init_poisson(ps, dom, cfg)
    type(poisson_t), intent(out) :: ps
    type(domain_t), intent(in) :: dom
    type(config_t), intent(in) :: cfg
    integer :: c, d, side, idx(3), k(3), nb, b, i, j, ierr
    real(dp) :: anchor, total, sgn
    real(dp), allocatable :: rhs(:), capacity(:, :), wall(:, :)
    ps%eps0 = cfg%units%eps0
    ps%tolerance = cfg%tolerance
    ps%max_iterations = cfg%max_iterations
    ps%face_value = cfg%face%value
    nb = size(cfg%body)
    allocate (ps%body_eps(0:nb), ps%v(0:nb))
    ps%body_eps = 1
    ps%v = 0
    ps%float = pack([(b, b=1, nb)], cfg%body%material == M_CONDUCTOR .and. cfg%body%floating)
    do b = 1, nb
      ps%body_eps(b) = cfg%body(b)%permittivity
      if (cfg%body(b)%material == M_CONDUCTOR) then
        ps%body_eps(b) = -1
        if (.not. cfg%body(b)%floating) ps%v(b) = cfg%body(b)%potential
      end if
    end do
    associate (n => dom%ncell)
      allocate (ps%tag(2, 3, n), ps%neighbour(2, 3, n), ps%active(n), ps%body(n), ps%eps(n), ps%g(2, 3, n))
      allocate (ps%face_e(2, 3, n), ps%diag(n), ps%rhs0(n), ps%phi(n), ps%before(n), rhs(n), wall(3, n))
    end associate
    wall = 0
    ps%tag = PLAIN
    ps%neighbour = 0
    ps%g = 0
    ps%diag = 0
    ps%rhs0 = 0
    ps%face_e = 0
    ps%phi = 0
    ps%before = 0
    anchor = 0
    do c = 1, dom%ncell
      k = [mod(c - 1, dom%n(1)), mod((c - 1)/dom%n(1), dom%n(2)), (c - 1)/(dom%n(1)*dom%n(2))]
      idx = dom%off + 1 + k
      ps%body(c) = dom%solid(idx(1), idx(2), idx(3))
      ps%eps(c) = ps%body_eps(ps%body(c))
      ps%active(c) = ps%eps(c) > 0
      if (.not. ps%active(c)) cycle
      do d = 1, dom%ndim
        do side = 1, 2
          k = idx
          k(d) = k(d) + 2*side - 3
          sgn = merge(1, -1, side == 1)
          if ((k(d) < 1 .or. k(d) > dom%nglob(d)) .and. .not. dom%periodic(d)) then
            select case (cfg%face(side, d)%field)
            case (F_POTENTIAL)
              ps%tag(side, d, c) = POTENTIAL
              wall(d, c) = wall(d, c) + 2*ps%eps(c)/dom%dx(d)**2
              ps%rhs0(c) = ps%rhs0(c) + 2*ps%eps(c)/dom%dx(d)**2*cfg%face(side, d)%value
              anchor = anchor + 1
            case (F_FIELD)
              ps%tag(side, d, c) = FIELD
              ps%rhs0(c) = ps%rhs0(c) + sgn*cfg%face(side, d)%value/dom%dx(d)
            case (F_FLOATING)
              ps%tag(side, d, c) = FLOATING
            end select
            cycle
          end if
          k(d) = modulo(k(d) - 1, dom%nglob(d)) + 1
          b = dom%solid(k(1), k(2), k(3))
          ps%neighbour(side, d, c) = int(b, i1)
          if (ps%body_eps(b) < 0) then
            ps%tag(side, d, c) = CONDUCTOR
            wall(d, c) = wall(d, c) + 2*ps%eps(c)/dom%dx(d)**2
            ps%rhs0(c) = ps%rhs0(c) + 2*ps%eps(c)/dom%dx(d)**2*ps%v(b)
            anchor = anchor + 1
          else
            if (b /= ps%body(c)) ps%tag(side, d, c) = INTERFACE_
            ps%g(side, d, c) = 2*ps%eps(c)*ps%body_eps(b)/(ps%eps(c) + ps%body_eps(b))/dom%dx(d)**2
            ps%diag(c) = ps%diag(c) + ps%g(side, d, c)
          end if
        end do
      end do
      ps%diag(c) = ps%diag(c) + sum(wall(:, c))
    end do
    if (dom%ndim > 1) call init_multigrid(ps%mg, dom, ps%g, wall)
    call MPI_Allreduce(anchor, total, 1, MPI_DOUBLE_PRECISION, MPI_SUM, dom%comm, ierr)
    ps%singular = total == 0
    if (size(ps%float) == 0) return
    allocate (ps%unit_phi(dom%ncell, size(ps%float)), ps%base(dom%ncell), ps%base_before(dom%ncell))
    allocate (capacity(size(ps%float), size(ps%float)))
    ps%base = 0
    ps%base_before = 0
    do i = 1, size(ps%float)
      rhs = 0
      do c = 1, dom%ncell
        if (.not. ps%active(c)) cycle
        do d = 1, dom%ndim
          do side = 1, 2
            if (ps%tag(side, d, c) == CONDUCTOR .and. ps%neighbour(side, d, c) == ps%float(i)) &
              rhs(c) = rhs(c) + 2*ps%eps(c)/dom%dx(d)**2
          end do
        end do
      end do
      ps%unit_phi(:, i) = 0
      call solve(ps, dom, rhs, ps%unit_phi(:, i))
      do j = 1, size(ps%float)
        capacity(j, i) = charge_on(ps, dom, ps%float(j), merge(1.0_dp, 0.0_dp, i == j), ps%unit_phi(:, i))
      end do
    end do
    call invert(capacity, ps%inverse)
  end subroutine init_poisson

  !> Charge on conductor b at potential v, from the field on its faces (Gauss).
  real(dp) function charge_on(ps, dom, b, v, phi) result(q)
    type(poisson_t), intent(in) :: ps
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: b
    real(dp), intent(in) :: v, phi(:)
    integer :: c, d, side, ierr
    real(dp) :: mine
    mine = 0
    do c = 1, dom%ncell
      if (.not. ps%active(c)) cycle
      do d = 1, dom%ndim
        do side = 1, 2
          if (ps%tag(side, d, c) == CONDUCTOR .and. ps%neighbour(side, d, c) == b) &
            mine = mine + ps%eps(c)*(v - phi(c))*2/dom%dx(d)**2
        end do
      end do
    end do
    mine = mine*ps%eps0*dom%volume
    call MPI_Allreduce(mine, q, 1, MPI_DOUBLE_PRECISION, MPI_SUM, dom%comm, ierr)
  end function charge_on

  subroutine invert(a, b)
    real(dp), intent(in) :: a(:, :)
    real(dp), allocatable, intent(out) :: b(:, :)
    real(dp) :: w(size(a, 1), 2*size(a, 1)), row(2*size(a, 1))
    integer :: n, i, j, k
    n = size(a, 1)
    w = 0
    w(:, 1:n) = a
    do i = 1, n
      w(i, n + i) = 1
    end do
    do i = 1, n
      k = i - 1 + maxloc(abs(w(i:n, i)), dim=1)
      if (abs(w(k, i)) <= 1.0e-12_dp*maxval(abs(a))) call input_error('a floating conductor needs a face or a '// &
          'body with a given potential somewhere in the domain')
      row = w(i, :); w(i, :) = w(k, :); w(k, :) = row
      w(i, :) = w(i, :)/w(i, i)
      do j = 1, n
        if (j /= i) w(j, :) = w(j, :) - w(j, i)*w(i, :)
      end do
    end do
    b = w(:, n + 1:)
  end subroutine invert

  !> Potential and cell field from the volume charge rho, the charge kept on faces sigma and
  !> the charge q_body on each body (used for floating conductors).
  subroutine solve_field(ps, dom, rho, sigma, q_body, e, energy)
    type(poisson_t), intent(inout) :: ps
    type(domain_t), intent(in) :: dom
    real(dp), intent(in) :: rho(:), q_body(:)
    type(face_array_t), intent(in) :: sigma(3)
    real(dp), intent(out) :: e(:, :), energy
    real(dp), allocatable :: rhs(:), guess(:), q(:)
    integer :: c, d, side, i, t, j, nf
    allocate (rhs(dom%ncell))
    !$omp parallel do private(d, side, i, t) schedule(static)
    do c = 1, dom%ncell
      rhs(c) = 0
      if (.not. ps%active(c)) cycle
      rhs(c) = ps%rhs0(c) + rho(c)/ps%eps0
      do d = 1, dom%ndim
        do side = 1, 2
          select case (ps%tag(side, d, c))
          case (INTERFACE_)
            call locate(dom, c, d, i, t)
            rhs(c) = rhs(c) + ps%eps(c)/(ps%eps(c) + ps%body_eps(ps%neighbour(side, d, c))) &
                     *sigma(d)%a(i - 2 + side, t)/(ps%eps0*dom%dx(d))
          case (FLOATING)
            call locate(dom, c, d, i, t)
            rhs(c) = rhs(c) + sigma(d)%a(i - 2 + side, t)/(ps%eps0*dom%dx(d))
          end select
        end do
      end do
    end do
    nf = size(ps%float)
    ! The field varies smoothly in time: start from the extrapolated potential.
    if (nf == 0) then
      guess = merge(2*ps%phi - ps%before, ps%phi, ps%warm)
      ps%before = ps%phi
      call solve(ps, dom, rhs, guess)
      ps%phi = guess
    else
      guess = merge(2*ps%base - ps%base_before, ps%base, ps%warm)
      ps%base_before = ps%base
      call solve(ps, dom, rhs, guess)
      ps%base = guess
      allocate (q(nf))
      do i = 1, nf
        q(i) = q_body(ps%float(i)) - charge_on(ps, dom, ps%float(i), 0.0_dp, ps%base)
      end do
      ps%v(ps%float) = matmul(ps%inverse, q)
      ps%before = ps%phi
      ps%phi = ps%base
      do j = 1, nf
        ps%phi = ps%phi + ps%v(ps%float(j))*ps%unit_phi(:, j)
      end do
    end if
    ps%warm = .true.
    where (.not. ps%active) ps%phi = ps%v(ps%body)
    call cell_field(ps, dom, sigma, e, energy)
  end subroutine solve_field

  subroutine cell_field(ps, dom, sigma, e, energy)
    type(poisson_t), intent(inout) :: ps
    type(domain_t), intent(in) :: dom
    type(face_array_t), intent(in) :: sigma(3)
    real(dp), intent(out) :: e(:, :), energy
    real(dp), allocatable :: u(:, :, :)
    real(dp) :: ef(2), other, mine, pf, p0, en(dom%n(2), dom%n(3)), s
    integer :: c, d, side, i, t, i1_, i2, i3, k(3), ierr
    allocate (u(0:dom%n(1) + 1, 0:dom%n(2) + 1, 0:dom%n(3) + 1))
    u = 0
    u(1:dom%n(1), 1:dom%n(2), 1:dom%n(3)) = reshape(ps%phi, dom%n)
    call fill_ghosts(dom, u)
    e = 0
    en = 0
    !$omp parallel do collapse(2) private(i1_, c, d, side, i, t, k, ef, other, p0, pf, s) schedule(static)
    do i3 = 1, dom%n(3)
      do i2 = 1, dom%n(2)
        do i1_ = 1, dom%n(1)
          c = i1_ + dom%n(1)*((i2 - 1) + dom%n(2)*(i3 - 1))
          if (.not. ps%active(c)) cycle
          p0 = u(i1_, i2, i3)
          do d = 1, dom%ndim
            do side = 1, 2
              s = 2*side - 3
              k = [i1_, i2, i3]
              k(d) = k(d) + 2*side - 3
              other = u(k(1), k(2), k(3))
              select case (ps%tag(side, d, c))
              case (PLAIN)
                ef(side) = -s*(other - p0)/dom%dx(d)
              case (INTERFACE_)
                call locate(dom, c, d, i, t)
                associate (en_ => ps%body_eps(ps%neighbour(side, d, c)))
                  pf = (ps%eps(c)*p0 + en_*other + 0.5_dp*dom%dx(d)*sigma(d)%a(i - 2 + side, t)/ps%eps0)/(ps%eps(c) + en_)
                end associate
                ef(side) = -s*(pf - p0)*2/dom%dx(d)
              case (CONDUCTOR)
                ef(side) = -s*(ps%v(ps%neighbour(side, d, c)) - p0)*2/dom%dx(d)
              case (POTENTIAL)
                ef(side) = -s*(ps%face_value(side, d) - p0)*2/dom%dx(d)
              case (FIELD)
                ef(side) = ps%face_value(side, d)
              case (FLOATING)
                call locate(dom, c, d, i, t)
                ef(side) = -s*sigma(d)%a(i - 2 + side, t)/ps%eps0
              end select
            end do
            e(d, c) = 0.5_dp*(ef(1) + ef(2))
            ps%face_e(:, d, c) = ef
            en(i2, i3) = en(i2, i3) + 0.25_dp*ps%eps(c)*(ef(1)**2 + ef(2)**2)
          end do
        end do
      end do
    end do
    mine = sum(en)*ps%eps0*dom%volume
    call MPI_Allreduce(mine, energy, 1, MPI_DOUBLE_PRECISION, MPI_SUM, dom%comm, ierr)
  end subroutine cell_field

  ! ---- linear solvers ------------------------------------------------

  !> A x = b; x holds the first guess. Without any given potential the mean of b and x is removed.
  subroutine solve(ps, dom, b, x)
    type(poisson_t), intent(inout) :: ps
    type(domain_t), intent(in) :: dom
    real(dp), intent(inout) :: b(:), x(:)
    if (ps%singular) then
      ! Twice: the first pass leaves the rounding error of the net charge, which no iteration can reduce
      ! and which may exceed the tolerance when the charge varies little about its mean.
      call remove_mean(ps, dom, b)
      call remove_mean(ps, dom, b)
    end if
    if (dom%ndim == 1) then
      call solve_line(ps, dom, b, x)
      ps%iterations = 0
      ps%residual = 0
    else
      call solve_cg(ps, dom, b, x)
    end if
    if (ps%singular) call remove_mean(ps, dom, x)
  end subroutine solve

  subroutine remove_mean(ps, dom, a)
    type(poisson_t), intent(in) :: ps
    type(domain_t), intent(in) :: dom
    real(dp), intent(inout) :: a(:)
    real(dp) :: s(2), t(2)
    integer :: ierr
    s = [sum(a, mask=ps%active), real(count(ps%active), dp)]
    call MPI_Allreduce(s, t, 2, MPI_DOUBLE_PRECISION, MPI_SUM, dom%comm, ierr)
    where (ps%active) a = a - t(1)/t(2)
  end subroutine remove_mean

  !> One dimension: every rank solves the whole tridiagonal system.
  subroutine solve_line(ps, dom, b, x)
    type(poisson_t), intent(in) :: ps
    type(domain_t), intent(in) :: dom
    real(dp), intent(in) :: b(:)
    real(dp), intent(inout) :: x(:)
    real(dp) :: mine(4, dom%ncell), a(4, dom%nglob(1)), y(dom%nglob(1)), w(dom%nglob(1)), m
    integer :: counts(dom%nranks), offs(dom%nranks), ierr, i, n, k, j, jp
    n = dom%nglob(1)
    do i = 1, dom%ncell
      mine(:, i) = [ps%g(1, 1, i), ps%diag(i), ps%g(2, 1, i), b(i)]
      if (.not. ps%active(i)) mine(:, i) = [0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp]
    end do
    if (dom%nranks == 1) then
      a = mine
    else
      call MPI_Allgather(4*dom%ncell, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, dom%comm, ierr)
      call MPI_Allgather(4*dom%off(1), 1, MPI_INTEGER, offs, 1, MPI_INTEGER, dom%comm, ierr)
      call MPI_Allgatherv(mine, 4*dom%ncell, MPI_DOUBLE_PRECISION, a, counts, offs, MPI_DOUBLE_PRECISION, dom%comm, ierr)
    end if
    ! Start the elimination at a row that knows its value, so a periodic line has no corner terms.
    k = 1
    if (ps%singular) then
      a(:, 1) = [0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp]
    else if (dom%periodic(1)) then
      k = first_true(a(1, :) == 0 .and. a(3, :) == 0)
    end if
    jp = k
    w(jp) = a(3, jp)/a(2, jp)
    y(jp) = a(4, jp)/a(2, jp)
    do i = 1, n - 1
      j = modulo(k + i - 1, n) + 1
      m = a(2, j) - a(1, j)*w(jp)
      w(j) = a(3, j)/m
      y(j) = (a(4, j) + a(1, j)*y(jp))/m
      jp = j
    end do
    do i = n - 2, 0, -1
      j = modulo(k + i - 1, n) + 1
      y(j) = y(j) + w(j)*y(jp)
      jp = j
    end do
    x = y(dom%off(1) + 1:dom%off(1) + dom%ncell)
  end subroutine solve_line

  !> Conjugate gradients, preconditioned by multigrid.
  subroutine solve_cg(ps, dom, b, x)
    type(poisson_t), intent(inout) :: ps
    type(domain_t), intent(in) :: dom
    real(dp), intent(in) :: b(:)
    real(dp), intent(inout) :: x(:)
    real(dp), allocatable :: p(:, :, :), r(:), z(:), ap(:)
    real(dp) :: rz, rz_old, pap, bb, rr, pair(2)
    integer :: it
    allocate (p(0:dom%n(1) + 1, 0:dom%n(2) + 1, 0:dom%n(3) + 1), r(dom%ncell), z(dom%ncell), ap(dom%ncell))
    p = 0
    call put(x)
    call apply(ps, dom, p, ap)
    r = b - ap
    where (.not. ps%active) r = 0
    call dots(dom, r, r, b, b, pair)
    rr = pair(1)
    bb = pair(2)
    ps%iterations = 0
    if (bb == 0) then
      x = 0
      ps%residual = 0
      return
    end if
    rz = 0
    do it = 1, ps%max_iterations
      if (rr <= ps%tolerance**2*bb) exit
      call precondition(ps%mg, r, z)
      rz_old = rz
      call dots(dom, r, z, pair=pair)
      rz = pair(1)
      if (it == 1) then
        call put(z)
      else
        call advance(rz/rz_old)
      end if
      call apply(ps, dom, p, ap)
      call dot_field(dom, p, ap, pap)
      call step(rz/pap)
      call dots(dom, r, r, pair=pair)
      rr = pair(1)
      ps%iterations = it
    end do
    ps%residual = sqrt(rr/bb)
    if (rr > ps%tolerance**2*bb*(1 + 1.0e-6_dp)) call fatal('the Poisson solver did not converge in '// &
        itoa(ps%max_iterations)//' iterations; raise poisson.max_iterations or poisson.tolerance')
  contains
    subroutine put(a)
      real(dp), intent(in) :: a(dom%n(1), dom%n(2), dom%n(3))
      p(1:dom%n(1), 1:dom%n(2), 1:dom%n(3)) = a
    end subroutine put

    subroutine step(alpha)
      real(dp), intent(in) :: alpha
      integer :: i2, i3, c, i
      !$omp parallel do collapse(2) private(c, i) schedule(static)
      do i3 = 1, dom%n(3)
        do i2 = 1, dom%n(2)
          c = dom%n(1)*((i2 - 1) + dom%n(2)*(i3 - 1))
          !$omp simd
          do i = 1, dom%n(1)
            x(c + i) = x(c + i) + alpha*p(i, i2, i3)
            r(c + i) = r(c + i) - alpha*ap(c + i)
          end do
        end do
      end do
    end subroutine step

    subroutine advance(beta)
      real(dp), intent(in) :: beta
      integer :: i2, i3, c, i
      !$omp parallel do collapse(2) private(c, i) schedule(static)
      do i3 = 1, dom%n(3)
        do i2 = 1, dom%n(2)
          c = dom%n(1)*((i2 - 1) + dom%n(2)*(i3 - 1))
          !$omp simd
          do i = 1, dom%n(1)
            p(i, i2, i3) = z(c + i) + beta*p(i, i2, i3)
          end do
        end do
      end do
    end subroutine advance
  end subroutine solve_cg

  subroutine apply(ps, dom, p, ap)
    type(poisson_t), intent(in) :: ps
    type(domain_t), intent(in) :: dom
    real(dp), intent(inout) :: p(0:dom%n(1) + 1, 0:dom%n(2) + 1, 0:dom%n(3) + 1)
    real(dp), intent(out) :: ap(:)
    integer :: i, i2, i3, c
    call fill_ghosts(dom, p)
    !$omp parallel do collapse(2) private(c, i) schedule(static)
    do i3 = 1, dom%n(3)
      do i2 = 1, dom%n(2)
        c = dom%n(1)*((i2 - 1) + dom%n(2)*(i3 - 1))
        !$omp simd
        do i = 1, dom%n(1)
          ap(c + i) = ps%diag(c + i)*p(i, i2, i3) &
                      - ps%g(1, 1, c + i)*p(i - 1, i2, i3) - ps%g(2, 1, c + i)*p(i + 1, i2, i3) &
                      - ps%g(1, 2, c + i)*p(i, i2 - 1, i3) - ps%g(2, 2, c + i)*p(i, i2 + 1, i3) &
                      - ps%g(1, 3, c + i)*p(i, i2, i3 - 1) - ps%g(2, 3, c + i)*p(i, i2, i3 + 1)
        end do
      end do
    end do
  end subroutine apply

  !> Sums a.b and c.d run line by line, so they do not depend on the number of threads.
  subroutine dots(dom, a, b, c, d, pair)
    type(domain_t), intent(in) :: dom
    real(dp), intent(in) :: a(:), b(:)
    real(dp), intent(in), optional :: c(:), d(:)
    real(dp), intent(out) :: pair(2)
    real(dp) :: s(2, dom%nline(1)), mine(2)
    integer :: t, i0, i1_, ierr
    !$omp parallel do private(i0, i1_) schedule(static)
    do t = 1, dom%nline(1)
      i0 = (t - 1)*dom%n(1) + 1
      i1_ = t*dom%n(1)
      s(1, t) = dot_product(a(i0:i1_), b(i0:i1_))
      s(2, t) = 0
      if (present(c)) s(2, t) = dot_product(c(i0:i1_), d(i0:i1_))
    end do
    mine = sum(s, dim=2)
    call MPI_Allreduce(mine, pair, 2, MPI_DOUBLE_PRECISION, MPI_SUM, dom%comm, ierr)
  end subroutine dots

  subroutine dot_field(dom, p, a, total)
    type(domain_t), intent(in) :: dom
    real(dp), intent(in) :: p(0:dom%n(1) + 1, 0:dom%n(2) + 1, 0:dom%n(3) + 1), a(dom%n(1), dom%n(2), dom%n(3))
    real(dp), intent(out) :: total
    real(dp) :: s(dom%n(2), dom%n(3)), mine
    integer :: i2, i3, ierr
    !$omp parallel do collapse(2) schedule(static)
    do i3 = 1, dom%n(3)
      do i2 = 1, dom%n(2)
        s(i2, i3) = dot_product(p(1:dom%n(1), i2, i3), a(:, i2, i3))
      end do
    end do
    mine = sum(s)
    call MPI_Allreduce(mine, total, 1, MPI_DOUBLE_PRECISION, MPI_SUM, dom%comm, ierr)
  end subroutine dot_field

end module nagi_poisson
