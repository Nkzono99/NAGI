!> Distribution functions: storage, initial state, sweeps in space and velocity, moments.
module nagi_kinetic
  use mpi
  use nagi_base
  use nagi_config
  use nagi_advect
  use nagi_domain
  !$ use omp_lib, only: omp_get_max_threads, omp_get_thread_num
  implicit none
  private
  public :: plasma_t, init_plasma, sweep_space, kick, moments, max_shift, kick_t, plan_kick, NMOMENT

  !> Emission from walls of one kind, for one species.
  type :: source_t
    real(dp), allocatable :: profile(:, :)          ! (iv, 6): unit flux through a wall with that normal
    real(dp), allocatable :: amplitude(:, :)        ! (wall, d)
  end type source_t

  type :: plasma_t
    type(species_t) :: cfg
    integer :: nv = 1                               ! velocity cells
    integer :: lead = 1                             ! first dimension of f, at least nv
    integer :: limiter = LIMIT_MP
    real(dp) :: dvol = 1                            ! velocity volume of a cell
    real(dp), allocatable :: v(:, :)                ! (iv, 3) cell centres
    real(dp), allocatable :: f(:, :)                ! (iv, slot of the cell), iv <= nv; the last slot, of solid cells, is 0
    real(dp), allocatable :: reservoir(:)           ! (iv)
    type(source_t), allocatable :: source(:)
    integer, allocatable :: chunk(:)                ! first velocity of each chunk, and nv+1
    real(dp), allocatable :: absorbed(:), emitted(:) ! numbers since the start, by surface
    real(dp), allocatable :: density(:)             ! (cell), as the last sweep in space left it
    logical :: counted = .false.                    ! density belongs to f as it is now
  end type plasma_t

  !> What a sweep reads beyond one end of its lines. A value that travels s cells and a fraction reads
  !> s+3 cells upstream and 2-s downstream, so each layer is needed for one side of the velocity grid
  !> only. The parcel of a line holds pieces of layers, chunk after chunk.
  type :: seam_t
    integer :: n = 0                                ! values per line
    integer, allocatable :: first(:), last(:)       ! velocities of each piece
    integer, allocatable :: layer(:)                ! its distance from the block, 1 for the next cell
    integer, allocatable :: at(:)                   ! values before it in the parcel
    integer, allocatable :: start(:)                ! chunk ic has the pieces start(ic)..start(ic+1)-1
  end type seam_t

  !> Shifts along velocities that advance dv/dt = q/m (E + v x B) over dt.
  type :: kick_t
    integer :: n = 0
    integer :: dim(5) = 0
    real(dp) :: tau(5) = 0                          ! effective time of each shift
  end type kick_t

  integer, parameter :: CHUNK_TARGET = 256
  integer, parameter :: NMOMENT = 8
  ! What lies beyond the end of a line: nothing, its other end, or a parcel (a neighbour's cells or a mirror image).
  integer, parameter :: NOTHING = 0, OTHER_END = 1, PARCEL = 2
  integer, parameter :: MESSAGE_VALUES = 32768, MAX_MESSAGES = 64
  integer, parameter :: TASK_VALUES = 65536         ! cells worth handing to a thread, about 0.1 ms of work

  ! Parcels of the sweep under way. Kept, because fresh pages cost as much as filling them.
  real(dp), allocatable, target :: received(:), sent(:)

contains

  !> Largest number of cells a value travels along d in dt.
  pure real(dp) function max_shift(cfg, d, dt)
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: d
    real(dp), intent(in) :: dt
    integer :: s
    max_shift = 0
    if (d > cfg%ndim) return
    do s = 1, size(cfg%species)
      max_shift = max(max_shift, max(abs(cfg%species(s)%vlo(d)), abs(cfg%species(s)%vhi(d)))*dt/cfg%dx(d))
    end do
  end function max_shift

  subroutine init_plasma(p, is, cfg, dom)
    type(plasma_t), intent(out) :: p
    integer, intent(in) :: is
    type(config_t), intent(in) :: cfg
    type(domain_t), intent(in) :: dom
    integer :: iv, i, j, k, l, c, d, m, nc
    real(dp) :: x(3), g, e
    p%cfg = cfg%species(is)
    p%nv = product(p%cfg%nv)
    p%limiter = cfg%limiter
    p%dvol = product(p%cfg%dv)
    allocate (p%v(p%nv, 3))
    iv = 0
    do k = 1, p%cfg%nv(3)
      do j = 1, p%cfg%nv(2)
        do i = 1, p%cfg%nv(1)
          iv = iv + 1
          p%v(iv, :) = p%cfg%vlo + ([i, j, k] - 0.5_dp)*p%cfg%dv
        end do
      end do
    end do
    allocate (p%reservoir(p%nv))
    p%reservoir = 0
    do m = 1, size(p%cfg%maxwellian)
      call add_maxwellian(p, p%cfg%maxwellian(m), cfg%vdim, p%reservoir)
    end do
    ! Chunks hold whole rows of v1, so sweeps in space work on contiguous velocities.
    m = p%cfg%nv(1)*max(1, CHUNK_TARGET/p%cfg%nv(1))
    nc = (p%nv + m - 1)/m
    allocate (p%chunk(nc + 1))
    p%chunk = [(1 + (i - 1)*m, i=1, nc), p%nv + 1]
    p%lead = spaced(p%nv)
    allocate (p%f(p%lead, dom%nfluid + 1))
    !$omp parallel private(c, i, j, k, x, g, e, m, d, iv)
    !$omp do schedule(static)
    do l = 1, dom%nfluid
      c = dom%order(l)
      i = mod(c - 1, dom%n(1)) + 1
      j = mod((c - 1)/dom%n(1), dom%n(2)) + 1
      k = (c - 1)/(dom%n(1)*dom%n(2)) + 1
      x = dom%off + [i, j, k] - 0.5_dp
      g = 1
      do m = 1, size(p%cfg%perturbation)
        ! Mean of the cosine over the cell.
        e = p%cfg%perturbation(m)%amplitude
        do d = 1, dom%ndim
          e = e*sinc(acos(-1.0_dp)*p%cfg%perturbation(m)%mode(d)/dom%nglob(d))
        end do
        g = g + e*cos(2*acos(-1.0_dp)*sum(p%cfg%perturbation(m)%mode*x/dom%nglob) + p%cfg%perturbation(m)%phase)
      end do
      if (p%cfg%empty) g = 0
      do iv = 1, p%nv
        p%f(iv, l) = g*p%reservoir(iv)
      end do
    end do
    !$omp end do
    !$omp end parallel
    p%f(:, dom%nfluid + 1) = 0
    call init_sources(p, is, cfg, dom)
    allocate (p%absorbed(6 + size(cfg%body)), p%emitted(6 + size(cfg%body)))
    p%absorbed = 0
    p%emitted = 0
    allocate (p%density(dom%ncell))
    p%density = 0
  end subroutine init_plasma

  pure real(dp) function sinc(x)
    real(dp), intent(in) :: x
    sinc = 1
    if (abs(x) > 1.0e-8_dp) sinc = sin(x)/x
  end function sinc

  !> Values at the cell centres, scaled so that the sum over the grid gives the density.
  subroutine add_maxwellian(p, mx, vdim, f)
    type(plasma_t), intent(in) :: p
    type(maxwell_t), intent(in) :: mx
    integer, intent(in) :: vdim
    real(dp), intent(inout) :: f(:)
    real(dp) :: g(size(f)), total
    integer :: d
    g = 0
    do d = 1, vdim
      g = g - 0.5_dp*p%cfg%m*(p%v(:, d) - mx%drift(d))**2/mx%temperature(d)
    end do
    g = exp(max(g, -700.0_dp))
    total = sum(g)*p%dvol
    if (.not. total > 0) call input_error('a Maxwellian of '//trim(p%cfg%name)//' lies outside its velocity grid')
    ! The exact integral, unless the grid is too coarse to sample the Maxwellian.
    f = f + mx%density*g/total
  end subroutine add_maxwellian

  ! ---- emission ------------------------------------------------------

  subroutine init_sources(p, is, cfg, dom)
    type(plasma_t), intent(inout) :: p
    integer, intent(in) :: is
    type(config_t), intent(in) :: cfg
    type(domain_t), intent(in) :: dom
    integer :: k, e, d, w, side, nw
    real(dp) :: cosine, share, x(3), n(3)
    integer :: cell(3), normal
    logical :: curved
    allocate (p%source(count(cfg%emission%species == is)))
    k = 0
    do e = 1, size(cfg%emission)
      if (cfg%emission(e)%species /= is) cycle
      k = k + 1
      nw = maxval(dom%walls%n)
      allocate (p%source(k)%profile(p%nv, 6), p%source(k)%amplitude(max(nw, 1), 3))
      p%source(k)%profile = 0
      p%source(k)%amplitude = 0
      do d = 1, cfg%ndim
        do side = 1, 2
          call half_maxwellian(p, cfg%emission(e)%temperature, d, 2*side - 3, cfg%vdim, p%source(k)%profile(:, 2*(d - 1) + side))
        end do
        associate (wall => dom%walls(d))
          do w = 1, wall%n
            if (wall%surface(w) /= cfg%emission(e)%surface) cycle
            call find_face(dom, d, w, x, cell, normal)
            call surface_normal(dom, cfg, d, wall%surface(w), x, normal, n, curved)
            ! A face normal to d stands for the fraction n_d**2 of the smooth area behind it, which
            ! is n_d times its own area: summed over the staircase this gives the smooth surface.
            share = max(n(d)*normal, 0.0_dp)
            cosine = 1
            if (cfg%emission(e)%directional) then
              cosine = -dot_product(cfg%emission(e)%direction, n)
              if (cosine <= 0) cycle
              ! Light along a face runs between two columns of cells: take that of the body.
              if (curved) cell(d) = cell(d) - normal
              if (shadowed(dom, x, cell, cfg%emission(e)%direction, &
                           merge(wall%surface(w) - body_surface(0), 0, curved))) cycle
            end if
            p%source(k)%amplitude(w, d) = cfg%emission(e)%flux*cosine*share
          end do
        end associate
      end do
    end do
  end subroutine init_sources

  !> exp(-m v^2 / 2T) for velocities leaving a wall (normal along +-d), carrying unit flux.
  subroutine half_maxwellian(p, temperature, d, normal, vdim, g)
    type(plasma_t), intent(in) :: p
    real(dp), intent(in) :: temperature
    integer, intent(in) :: d, normal, vdim
    real(dp), intent(out) :: g(:)
    real(dp) :: flux
    integer :: j
    g = 0
    do j = 1, vdim
      g = g - 0.5_dp*p%cfg%m*p%v(:, j)**2/temperature
    end do
    g = merge(exp(max(g, -700.0_dp)), 0.0_dp, p%v(:, d)*normal > 0)
    flux = sum(abs(p%v(:, d))*g)*p%dvol
    if (flux > 0) g = g/flux
  end subroutine half_maxwellian

  !> Whether a body blocks the light that reaches the face at x (light travels along dir). Body own is
  !> left out, as the steps that stand for a convex body cast no shadow on it; its periodic images do.
  logical function shadowed(dom, x, cell, dir, own)
    type(domain_t), intent(in) :: dom
    real(dp), intent(in) :: x(3), dir(3)
    integer, intent(in) :: cell(3), own
    real(dp) :: step(3), tnext(3), u(3)
    integer :: idx(3), k, b, moves, inc(3), skip
    shadowed = .false.
    if (.not. dom%any_body) return
    idx = cell
    skip = own
    u = -dir/dom%dx                       ! towards the source, in cells
    u(dom%ndim + 1:3) = 0
    do k = 1, 3
      if (u(k) > 0) then
        inc(k) = 1
        step(k) = 1/u(k)
        tnext(k) = (idx(k) - x(k))/u(k)
      else if (u(k) < 0) then
        inc(k) = -1
        step(k) = -1/u(k)
        tnext(k) = (idx(k) - 1 - x(k))/u(k)
      else
        inc(k) = 0
        step(k) = huge(1.0_dp)
        tnext(k) = huge(1.0_dp)
      end if
    end do
    if (all(inc == 0)) return
    ! Light grazing along a periodic direction would run for ever: stop after 1000 domains.
    do moves = 1, 1000*sum(dom%nglob)
      k = minloc(tnext, dim=1)
      idx(k) = idx(k) + inc(k)
      tnext(k) = tnext(k) + step(k)
      if (idx(k) < 1 .or. idx(k) > dom%nglob(k)) then
        if (.not. dom%periodic(k)) return
        idx(k) = modulo(idx(k) - 1, dom%nglob(k)) + 1
        skip = 0
      end if
      b = dom%solid(idx(1), idx(2), idx(3))
      if (b /= 0 .and. b /= skip) then
        shadowed = .true.
        return
      end if
    end do
  end function shadowed

  ! ---- space ---------------------------------------------------------

  !> f(x) <- f(x - v dt) along d. charge(face, line) collects the charge per unit area each
  !> wall gains, for surfaces that keep it where it lands. With count, the density is summed as well.
  subroutine sweep_space(p, dom, d, dt, charge, count)
    type(plasma_t), intent(inout) :: p
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: d
    real(dp), intent(in) :: dt
    real(dp), intent(inout) :: charge(0:, :)
    logical, intent(in) :: count
    real(dp), allocatable :: coef(:, :), gain(:, :), give(:, :), q(:, :, :), moved(:, :, :), part(:, :)
    integer, allocatable :: sgn(:), shift(:), mirror(:), req(:), group(:), missing(:), which(:), ready(:)
    type(seam_t) :: seam(2)
    integer :: beyond(2), h, nl, nc, t, ic, k, w, m, c, i, g, ng, wide, side, nrecv, nsend, left, ndone, me, nthread, some, ierr
    integer(i8) :: n1, n2                          ! values per line beyond the lower and the upper end
    integer(i8) :: upper, above                    ! where parcels of the other end start in received and sent
    real(dp) :: a, unit, area
    logical :: talks, early
    h = dom%h(d)
    nl = dom%nline(d)
    nc = size(p%chunk) - 1
    allocate (coef(spaced(p%nv), NCOEF), sgn(p%nv), shift(p%nv))
    !$omp parallel do private(i, m) schedule(static)
    do ic = 1, nc
      i = p%chunk(ic)
      m = p%chunk(ic + 1) - i
      call shift_coefs(m, p%v(i:i + m - 1, d)*(dt/dom%dx(d)), sgn(i), shift(i), coef(i, 1), size(coef, 1))
    end do
    do side = 1, 2
      if (dom%dims(d) == 1 .and. dom%periodic(d)) then
        beyond(side) = OTHER_END
      else if (dom%nbr(side, d) /= MPI_PROC_NULL .or. dom%reflect(side, d)) then
        beyond(side) = PARCEL
      else
        beyond(side) = NOTHING
      end if
      call plan_seam(seam(side), p, d, h, sgn, shift, side)
    end do
    m = spaced(maxval(p%chunk(2:) - p%chunk(:nc)))
    talks = dom%dims(d) > 1
    n1 = seam(1)%n
    n2 = seam(2)%n
    ! Lines that end at a wall at the border need nothing from beyond it.
    associate (crossing => dom%walls(d)%crossing(nl + 1, :))
      upper = n1*crossing(1)
      above = merge(n2*crossing(1), 0_i8, talks)
      call reserve(received, upper + n2*crossing(2) + 1)
      call reserve(sent, merge(above + n1*crossing(2), 0_i8, talks) + 1)
    end associate
    allocate (gain(nc, dom%walls(d)%n), give(nc, dom%walls(d)%n), part(merge(dom%nfluid, 0, count), nc))
    gain = 0
    give = 0
    allocate (mirror(0))
    if (any(dom%reflect(:, d))) then
      mirror = [(i, i=1, p%nv)]
      i = product(p%cfg%nv(1:d - 1))
      mirror = mirror + (p%cfg%nv(d) - 1 - 2*mod((mirror - 1)/i, p%cfg%nv(d)))*i
    end if
    ! Lines travel in groups, so that work on the first can begin while others are on their way.
    wide = max((nl + MAX_MESSAGES - 1)/MAX_MESSAGES, MESSAGE_VALUES/max(seam(1)%n, seam(2)%n))
    wide = min(wide, nl, huge(1)/max(seam(1)%n, seam(2)%n))
    ng = (nl + wide - 1)/wide
    some = 1 + int(TASK_VALUES/(int(wide, i8)*dom%n(d)*(p%chunk(2) - p%chunk(1))))       ! chunks per task
    allocate (req(4*ng), group(4*ng), which(4*ng), missing(ng))
    missing = 0
    nrecv = 0
    if (talks) then
      do g = 1, ng
        do side = 1, 2
          if (dom%nbr(side, d) == MPI_PROC_NULL .or. crossings(g, side) == 0) cycle
          nrecv = nrecv + 1
          group(nrecv) = g
          missing(g) = missing(g) + 1
          call MPI_Irecv(received(at(first(g), side)), crossings(g, side)*seam(side)%n, MPI_DOUBLE_PRECISION, &
                         dom%nbr(side, d), 40 + side, dom%comm, req(nrecv), ierr)
        end do
      end do
    end if
    nthread = 1
    !$ nthread = omp_get_max_threads()
    ! A lone thread would leave its neighbours waiting while it works on the first lines.
    early = talks .and. nthread > 1
    allocate (q(m, 0:dom%n(d) + 2*h + 6, nthread), moved(m, 0:dom%n(d) + 4, nthread))
    !$omp parallel private(me, t, ic, k)
    me = 1
    !$ me = omp_get_thread_num() + 1
    q(:, :, me) = 0
    if (any(beyond == PARCEL)) then
      !$omp do schedule(static)
      do t = 1, nl
        call fill_parcels(p, dom, d, t, seam, mirror, received(at(t, 1)), received(at(t, 2)), sent(from(t, 1)), sent(from(t, 2)))
      end do
      !$omp end do
    end if
    if (talks) then
      !$omp master
      nsend = 0
      do g = 1, ng
        do side = 1, 2
          if (dom%nbr(side, d) == MPI_PROC_NULL .or. crossings(g, side) == 0) cycle
          nsend = nsend + 1
          call MPI_Isend(sent(from(first(g), side)), crossings(g, side)*seam(3 - side)%n, MPI_DOUBLE_PRECISION, &
                         dom%nbr(side, d), 43 - side, dom%comm, req(nrecv + nsend), ierr)
        end do
      end do
      if (.not. early) call MPI_Waitall(nrecv + nsend, req, MPI_STATUSES_IGNORE, ierr)
      !$omp end master
    end if
    if (early) then
      ! One thread sees to the messages and hands out the lines that have what they need.
      !$omp master
      left = nrecv
      ready = pack([(g, g=1, ng)], missing == 0)
      do
        do i = 1, size(ready)
          g = ready(i)
          do k = 1, nc, some
            !$omp task firstprivate(g, k) private(me, t, ic)
            me = 1
            !$ me = omp_get_thread_num() + 1
            do t = first(g), first(g + 1) - 1
              do ic = k, min(k + some - 1, nc)
                call sweep_line(p, dom, d, t, ic, coef, sgn, shift, seam, beyond, received(at(t, 1)), received(at(t, 2)), &
                                gain, give, q(1, 0, me), moved(1, 0, me), m, count, part)
              end do
            end do
            !$omp end task
          end do
        end do
        if (left == 0) exit
        call MPI_Waitsome(nrecv + nsend, req, ndone, which, MPI_STATUSES_IGNORE, ierr)
        deallocate (ready)
        allocate (ready(0))
        do i = 1, ndone
          if (which(i) > nrecv) cycle
          left = left - 1
          g = group(which(i))
          missing(g) = missing(g) - 1
          if (missing(g) == 0) ready = [ready, g]
        end do
      end do
      call MPI_Waitall(nrecv + nsend, req, MPI_STATUSES_IGNORE, ierr)
      !$omp end master
      !$omp barrier
    else
      ! The threads share the fluid cells of the lines, not the lines.
      do t = 1, nl
        do ic = 1, nc
          if (taker(t, ic) /= me) cycle
          call sweep_line(p, dom, d, t, ic, coef, sgn, shift, seam, beyond, received(at(t, 1)), received(at(t, 2)), &
                          gain, give, q(1, 0, me), moved(1, 0, me), m, count, part)
        end do
      end do
      !$omp barrier
    end if
    if (count) then
      !$omp do private(c) schedule(static)
      do c = 1, dom%nfluid
        p%density(dom%order(c)) = sum(part(c, :))*p%dvol
      end do
      !$omp end do
    end if
    !$omp end parallel
    p%counted = count
    ! f per cell width -> number per unit area; the area is that of a cell face.
    unit = p%dvol*dom%dx(d)
    area = dom%volume/dom%dx(d)
    do w = 1, dom%walls(d)%n
      if (.not. dom%walls(d)%owned(w)) cycle
      associate (s => dom%walls(d)%surface(w))
        a = sum(gain(:, w))*unit
        p%absorbed(s) = p%absorbed(s) + a*area
        p%emitted(s) = p%emitted(s) + sum(give(:, w))*unit*area
        a = (a - sum(give(:, w))*unit)*p%cfg%q
        charge(dom%walls(d)%face(w), dom%walls(d)%line(w)) = charge(dom%walls(d)%face(w), dom%walls(d)%line(w)) + a
      end associate
    end do
  contains
    !> First line of a group; that of group ng+1 is nl+1.
    pure integer function first(g)
      integer, intent(in) :: g
      first = min((g - 1)*wide, nl) + 1
    end function first

    !> Lines of a group that go on beyond an end of the block.
    pure integer function crossings(g, side)
      integer, intent(in) :: g, side
      crossings = dom%walls(d)%crossing(first(g + 1), side) - dom%walls(d)%crossing(first(g), side)
    end function crossings

    !> Where the parcel from beyond an end of line t starts in received.
    pure integer(i8) function at(t, side)
      integer, intent(in) :: t, side
      at = merge(0_i8, upper, side == 1) + merge(n1, n2, side == 1)*dom%walls(d)%crossing(t, side) + 1
    end function at

    !> Where the parcel for the neighbour at an end of line t starts in sent.
    pure integer(i8) function from(t, side)
      integer, intent(in) :: t, side
      from = 1
      if (talks) from = merge(0_i8, above, side == 1) + merge(n2, n1, side == 1)*dom%walls(d)%crossing(t, side) + 1
    end function from

    !> The thread that sweeps chunk ic of line t, 0 if the line has no fluid.
    pure integer function taker(t, ic)
      integer, intent(in) :: t, ic
      taker = 0
      associate (before => dom%walls(d)%before)
        if (before(t + 1) == before(t)) return
        taker = 1 + int(nthread*((before(t) + (before(t + 1) - before(t))*((ic - 0.5_dp)/nc))/before(nl + 1)))
      end associate
    end function taker
  end subroutine sweep_space

  !> The pieces that a sweep reads beyond the lower (side 1) or the upper end of a line.
  subroutine plan_seam(seam, p, d, h, sgn, shift, side)
    type(seam_t), intent(out) :: seam
    type(plasma_t), intent(in) :: p
    integer, intent(in) :: d, h, sgn(:), shift(:), side
    logical :: wanted(p%cfg%nv(d), h)
    integer :: ic, k, j, iv, a, n, np, row, stepv
    row = p%cfg%nv(1)
    stepv = product(p%cfg%nv(1:d - 1))
    do k = 1, h
      do j = 1, p%cfg%nv(d)
        iv = 1 + (j - 1)*stepv
        if (sgn(iv) == merge(1, -1, side == 1)) then
          wanted(j, k) = shift(iv) >= k - 3
        else
          wanted(j, k) = shift(iv) <= 2 - k
        end if
      end do
    end do
    n = h*(p%nv/row)
    allocate (seam%first(n), seam%last(n), seam%layer(n), seam%at(n), seam%start(size(p%chunk)))
    np = 0
    do ic = 1, size(p%chunk) - 1
      seam%start(ic) = np + 1
      do k = 1, h
        do iv = p%chunk(ic), p%chunk(ic + 1) - 1, row
          if (d == 1) then
            ! Velocities rise along the row: those wanted lie side by side.
            n = count(wanted(:, k))
            if (n == 0) exit
            a = iv - 1 + first_true(wanted(:, k))
          else
            if (.not. wanted(mod((iv - 1)/stepv, p%cfg%nv(d)) + 1, k)) cycle
            n = row
            a = iv
          end if
          if (np >= seam%start(ic)) then
            if (seam%layer(np) == k .and. seam%last(np) == a - 1) then
              seam%last(np) = a + n - 1
              seam%n = seam%n + n
              cycle
            end if
          end if
          np = np + 1
          seam%first(np) = a
          seam%last(np) = a + n - 1
          seam%layer(np) = k
          seam%at(np) = seam%n
          seam%n = seam%n + n
        end do
      end do
    end do
    seam%start(size(p%chunk)) = np + 1
  end subroutine plan_seam

  !> Line t: what the neighbours read beyond their ends, and the mirror image beyond a reflecting face.
  subroutine fill_parcels(p, dom, d, t, seam, mirror, below, above, to_below, to_above)
    type(plasma_t), intent(in) :: p
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: d, t, mirror(:)
    type(seam_t), intent(in) :: seam(2)
    real(dp), intent(inout) :: below(*), above(*), to_below(*), to_above(*)
    integer :: k, c, st
    st = dom%stride(d)
    c = dom%line0(t, d)
    if (.not. dom%walls(d)%open(t, 1)) then
      continue
    else if (dom%nbr(1, d) /= MPI_PROC_NULL) then
      do k = 1, size_of(seam(2))
        call copy_piece(seam(2), k, p%f(1, dom%slot(c + (seam(2)%layer(k) - 1)*st)), to_below)
      end do
    else if (dom%reflect(1, d)) then
      do k = 1, size_of(seam(1))
        call copy_mirrored(seam(1), k, p%f(1, dom%slot(c + (seam(1)%layer(k) - 1)*st)), below)
      end do
    end if
    if (.not. dom%walls(d)%open(t, 2)) then
      continue
    else if (dom%nbr(2, d) /= MPI_PROC_NULL) then
      do k = 1, size_of(seam(1))
        call copy_piece(seam(1), k, p%f(1, dom%slot(c + (dom%n(d) - seam(1)%layer(k))*st)), to_above)
      end do
    else if (dom%reflect(2, d)) then
      do k = 1, size_of(seam(2))
        call copy_mirrored(seam(2), k, p%f(1, dom%slot(c + (dom%n(d) - seam(2)%layer(k))*st)), above)
      end do
    end if
  contains
    pure integer function size_of(s)
      type(seam_t), intent(in) :: s
      size_of = s%start(size(s%start)) - 1
    end function size_of

    subroutine copy_piece(s, k, f, a)
      type(seam_t), intent(in) :: s
      integer, intent(in) :: k
      real(dp), intent(in) :: f(*)
      real(dp), intent(inout) :: a(*)
      integer :: i, i0
      i0 = s%at(k) + 1 - s%first(k)
      !$omp simd
      do i = s%first(k), s%last(k)
        a(i0 + i) = f(i)
      end do
    end subroutine copy_piece

    subroutine copy_mirrored(s, k, f, a)
      type(seam_t), intent(in) :: s
      integer, intent(in) :: k
      real(dp), intent(in) :: f(*)
      real(dp), intent(inout) :: a(*)
      integer :: i, i0
      i0 = s%at(k) + 1 - s%first(k)
      !$omp simd
      do i = s%first(k), s%last(k)
        a(i0 + i) = f(mirror(i))
      end do
    end subroutine copy_mirrored
  end subroutine fill_parcels

  !> One line, one chunk of velocities.
  subroutine sweep_line(p, dom, d, t, ic, coef, sgn, shift, seam, beyond, below, above, gain, give, q, moved, ldq, &
                        count, part)
    type(plasma_t), intent(inout) :: p
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: d, t, ic, sgn(:), shift(:), beyond(2), ldq
    type(seam_t), intent(in) :: seam(2)
    logical, intent(in) :: count
    real(dp), intent(in) :: coef(spaced(p%nv), NCOEF), below(*), above(*)
    real(dp), intent(inout) :: gain(:, :), give(:, :), part(:, :)
    real(dp), intent(inout) :: q(ldq, 0:*), moved(ldq, 0:*)     ! workspace
    integer :: n, h, v0, m, i, j, k, c0, st, r, g0, g1, r0, r1, i0, i1, nloc, far
    integer :: up, down, first, last, inflow, outflow          ! the ends as the current velocities see them
    logical :: forward
    real(dp) :: pin(ldq), pout(ldq), total
    integer :: jin(ldq)
    integer :: src(-2 - dom%h(d):dom%n(d) + 2), dst(dom%n(d)), in_lo, in_hi, out_lo, out_hi
    n = dom%n(d)
    h = dom%h(d)
    st = dom%stride(d)
    v0 = p%chunk(ic) - 1
    m = p%chunk(ic + 1) - p%chunk(ic)
    c0 = dom%line0(t, d)
    if (dom%walls(d)%start(t) == dom%walls(d)%start(t + 1)) return
    ! Column h+i holds cell i. Six more columns hold what lies beyond the walls of a run.
    in_lo = n + 2*h + 1
    in_hi = in_lo + 1
    out_lo = in_lo + 2
    out_hi = in_lo + 4
    do k = seam(1)%start(ic), seam(1)%start(ic + 1) - 1
      if (.not. dom%walls(d)%open(t, 1)) exit
      j = seam(1)%layer(k)
      call take_piece(seam(1), k, beyond(1), below, p%f(1, dom%slot(c0 + (n - j)*st)), q(1, h + 1 - j))
    end do
    do k = seam(2)%start(ic), seam(2)%start(ic + 1) - 1
      if (.not. dom%walls(d)%open(t, 2)) exit
      j = seam(2)%layer(k)
      call take_piece(seam(2), k, beyond(2), above, p%f(1, dom%slot(c0 + (j - 1)*st)), q(1, h + n + j))
    end do
    associate (wall => dom%walls(d))
      do r = wall%start(t), wall%start(t + 1) - 1
        i0 = max(wall%a(r), 1)
        i1 = min(wall%b(r), n)
        nloc = i1 - i0 + 1
        do i = i0, i1
          q(1:m, h + i) = p%f(v0 + 1:v0 + m, dom%slot(c0 + (i - 1)*st))
        end do
        if (wall%lo(r) /= 0) then
          call inflow_column(wall%lo(r), q(1:m, in_lo))
          call extrapolate(m, q(1, h + wall%a(r)), q(1, h + min(wall%a(r) + 1, wall%b(r))), &
                           q(1, out_lo), q(1, out_lo + 1))
        end if
        if (wall%hi(r) /= 0) then
          call inflow_column(wall%hi(r), q(1:m, in_hi))
          call extrapolate(m, q(1, h + wall%b(r)), q(1, h + max(wall%b(r) - 1, wall%a(r))), &
                           q(1, out_hi), q(1, out_hi + 1))
        end if
        ! Velocities of one direction go together.
        g0 = 1
        do while (g0 <= m)
          g1 = g0
          do while (g1 < m)
            if (sgn(v0 + g1 + 1) /= sgn(v0 + g0)) exit
            g1 = g1 + 1
          end do
          forward = sgn(v0 + g0) > 0
          ! Positions 1..nloc run downstream; the fluid of this run fills first..last.
          if (forward) then
            first = wall%a(r) - i0 + 1
            last = wall%b(r) - i0 + 1
            up = wall%lo(r); inflow = in_lo
            down = wall%hi(r); outflow = out_hi
          else
            first = i1 - wall%b(r) + 1
            last = i1 - wall%a(r) + 1
            up = wall%hi(r); inflow = in_hi
            down = wall%lo(r); outflow = out_lo
          end if
          do k = 1, nloc
            dst(k) = dom%slot(c0 + (merge(i0 + k - 1, i1 - k + 1, forward) - 1)*st)
          end do
          jin(g0:g1) = -1
          if (up /= 0) jin(g0:g1) = min(first - 1 + shift(v0 + g0:v0 + g1), nloc)
          far = maxval(shift(v0 + g0:v0 + g1))
          do k = -2 - far, nloc + 2
            src(k) = column(k)
          end do
          call advect_columns(g1 - g0 + 1, nloc, far, q(g0, 0), ldq, src(-2 - far), shift(v0 + g0:v0 + g1), &
                              coef(v0 + g0, 1), size(coef, 1), p%limiter, jin(g0), p%f(v0 + g0, 1), p%lead, dst, &
                              pin(g0), pout(g0), moved, ldq)
          if (up /= 0) then
            if (wall%owned(up)) then
              total = 0
              do i = g0, g1
                total = total + (shift(v0 + i) + coef(v0 + i, 1))*q(i, inflow)
              end do
              give(ic, up) = give(ic, up) + total
            end if
          end if
          if (down /= 0) then
            if (wall%owned(down)) then
              total = sum(pout(g0:g1))
              r0 = g0
              do while (r0 <= g1)
                r1 = last_alike(r0, g1)
                do j = 0, shift(v0 + r0) - 1
                  total = total + sum(q(r0:r1, column(nloc - j)))
                end do
                r0 = r1 + 1
              end do
              gain(ic, down) = gain(ic, down) + total
            end if
          end if
          g0 = g1 + 1
        end do
        if (.not. count) cycle
        do i = i0, i1
          total = 0
          !$omp simd reduction(+:total)
          do k = v0 + 1, v0 + m
            total = total + p%f(k, dom%slot(c0 + (i - 1)*st))
          end do
          part(dom%slot(c0 + (i - 1)*st), ic) = total
        end do
      end do
    end associate
  contains
    !> Piece k of a layer into its column, from the parcel or from the cell f at the other end of the line.
    subroutine take_piece(s, k, from, a, f, col)
      type(seam_t), intent(in) :: s
      integer, intent(in) :: k, from
      real(dp), intent(in) :: a(*), f(*)
      real(dp), intent(inout) :: col(*)
      integer :: i, i0
      if (from == PARCEL) then
        i0 = s%at(k) + 1 - s%first(k)
        !$omp simd
        do i = s%first(k), s%last(k)
          col(i - v0) = a(i0 + i)
        end do
      else if (from == OTHER_END) then
        !$omp simd
        do i = s%first(k), s%last(k)
          col(i - v0) = f(i)
        end do
      end if
    end subroutine take_piece

    !> Last of the velocities r0..g1 that travel as many whole cells as r0.
    pure integer function last_alike(r0, g1) result(r1)
      integer, intent(in) :: r0, g1
      r1 = r0
      do while (r1 < g1)
        if (shift(v0 + r1 + 1) /= shift(v0 + r0)) exit
        r1 = r1 + 1
      end do
    end function last_alike

    !> Column of q at position k as the current velocities see it.
    pure integer function column(k)
      integer, intent(in) :: k
      if (k < first .and. up /= 0) then
        column = inflow
      else if (k > last .and. down /= 0) then
        column = outflow + min(k - last, 2) - 1
      else
        column = h + merge(i0 + k - 1, i1 - k + 1, forward)
      end if
    end function column

    subroutine inflow_column(w, col)
      integer, intent(in) :: w
      real(dp), intent(out) :: col(:)
      integer :: k, side, s
      s = dom%walls(d)%surface(w)
      col = 0
      if (s <= 6) then
        if (dom%reservoir(s)) col = p%reservoir(v0 + 1:v0 + m)
      end if
      side = 2*(d - 1) + merge(2, 1, dom%walls(d)%normal(w) > 0)
      do k = 1, size(p%source)
        if (p%source(k)%amplitude(w, d) > 0) &
          col = col + p%source(k)%amplitude(w, d)*p%source(k)%profile(v0 + 1:v0 + m, side)
      end do
    end subroutine inflow_column

    pure subroutine extrapolate(m, q1, q2, e1, e2)
      integer, intent(in) :: m
      real(dp), intent(in) :: q1(m), q2(m)
      real(dp), intent(out) :: e1(m), e2(m)
      e1 = max(0.0_dp, 2*q1 - q2)
      e2 = max(0.0_dp, 3*q1 - 2*q2)
    end subroutine extrapolate
  end subroutine sweep_line

  !> First dimension for columns of n values. Columns a power of two apart fall on the same few places
  !> of the caches and push each other out.
  pure integer function spaced(n)
    integer, intent(in) :: n
    spaced = n
    if (mod(n, 128) == 0) spaced = n + 72
  end function spaced

  !> Make room for n values.
  subroutine reserve(a, n)
    real(dp), allocatable, intent(inout) :: a(:)
    integer(i8), intent(in) :: n
    if (allocated(a)) then
      if (size(a, kind=i8) >= n) return
      deallocate (a)
    end if
    allocate (a(n))
  end subroutine reserve

  ! ---- velocity ------------------------------------------------------

  !> Order and effective times of the shifts. Each shift moves v_i by dt*a_i, and a_i does not
  !> depend on v_i. Around a field along one axis, tan(w dt/2)/w, sin(w dt)/w, tan(w dt/2)/w
  !> make three shifts an exact rotation about the drift velocity (w = qB/m). A field with more
  !> components gets the symmetric order 1 2 3 2 1, which is second order in w dt.
  subroutine plan_kick(plan, s, b, vdim, dt)
    type(kick_t), intent(out) :: plan
    type(species_t), intent(in) :: s
    real(dp), intent(in) :: b(3), dt
    integer, intent(in) :: vdim
    integer :: axis, i, j
    real(dp) :: w, outer, inner
    if (count(b /= 0) == 0) then
      plan%n = vdim
      plan%dim(1:3) = [1, 2, 3]
      plan%tau(1:3) = dt
    else if (count(b /= 0) == 1) then
      axis = first_true(b /= 0)
      w = s%q*b(axis)/s%m
      if (abs(w*dt) >= 0.5_dp*acos(-1.0_dp)) call input_error('species '//trim(s%name)// &
          ' turns by more than 90 degrees in one step; use a smaller dt')
      outer = tan(0.5_dp*w*dt)/w
      inner = sin(w*dt)/w
      i = merge(2, 1, axis == 1)
      j = merge(2, 3, axis == 3)
      plan%dim(1:3) = [i, j, i]
      plan%tau(1:3) = [outer, inner, outer]
      plan%n = 3
      if (vdim == 3) then
        plan%n = 4
        plan%dim(4) = axis
        plan%tau(4) = dt
      end if
    else
      if (norm2(b)*abs(s%q)/s%m*dt > 0.5_dp) call input_error('species '//trim(s%name)// &
          ' turns by more than 0.5 rad in one step; an oblique external.b needs a smaller dt')
      plan%n = 5
      plan%dim = [1, 2, 3, 2, 1]
      plan%tau = dt*[0.5_dp, 0.5_dp, 1.0_dp, 0.5_dp, 0.5_dp]
    end if
  end subroutine plan_kick

  !> Advance the velocities of every fluid cell with its field e(3, cell).
  subroutine kick(p, dom, plan, e, b)
    type(plasma_t), intent(inout) :: p
    type(domain_t), intent(in) :: dom
    type(kick_t), intent(in) :: plan
    real(dp), intent(in) :: e(:, :), b(3)
    real(dp), allocatable :: work(:), v1(:), v2(:), v3(:)
    integer :: c, k, l, n1, n2, n3
    n1 = p%cfg%nv(1)
    n2 = p%cfg%nv(2)
    n3 = p%cfg%nv(3)
    v1 = p%cfg%vlo(1) + ([(k, k=1, n1)] - 0.5_dp)*p%cfg%dv(1)
    v2 = p%cfg%vlo(2) + ([(k, k=1, n2)] - 0.5_dp)*p%cfg%dv(2)
    v3 = p%cfg%vlo(3) + ([(k, k=1, n3)] - 0.5_dp)*p%cfg%dv(3)
    p%counted = .false.
    !$omp parallel private(work, k, c)
    allocate (work(n1*(max(n2, n3) + 1)))
    !$omp do schedule(static)
    do l = 1, dom%nfluid
      c = dom%order(l)
      do k = 1, plan%n
        call kick_cell(p%f(1, l), n1, n2, n3, plan%dim(k), plan%tau(k)*p%cfg%q/p%cfg%m/p%cfg%dv(plan%dim(k)), &
                       e(:, c), b, v1, v2, v3, p%limiter, work)
      end do
    end do
    !$omp end parallel
  end subroutine kick

  subroutine kick_cell(f, n1, n2, n3, dim, s, e, b, v1, v2, v3, limiter, work)
    integer, intent(in) :: n1, n2, n3, dim, limiter
    real(dp), intent(inout) :: f(n1, n2, n3), work(*)
    real(dp), intent(in) :: s, e(3), b(3), v1(n1), v2(n2), v3(n3)
    real(dp) :: d(n1)
    integer :: j2, j3
    select case (dim)
    case (1)
      do j3 = 1, n3
        call advect_lines(f(1, 1, j3), n1, n2, s*(e(1) + v2*b(3) - v3(j3)*b(2)), limiter)
      end do
    case (2)
      do j3 = 1, n3
        d = s*(e(2) + v3(j3)*b(1) - v1*b(3))
        call advect_block(f(1, 1, j3), n1, n1, n2, d, limiter, work)
      end do
    case (3)
      do j2 = 1, n2
        d = s*(e(3) + v1*b(2) - v2(j2)*b(1))
        call advect_block(f(1, j2, 1), n1*n2, n1, n3, d, limiter, work)
      end do
    end select
  end subroutine kick_cell

  ! ---- moments -------------------------------------------------------

  !> Per cell: density (1), flux (2:4), <v_i v_i> times density (5:7) and the integral of f^2 (8).
  subroutine moments(p, dom, a)
    type(plasma_t), intent(in) :: p
    type(domain_t), intent(in) :: dom
    real(dp), intent(out) :: a(:, :)
    integer :: l, iv
    real(dp) :: g, s0, s1, s2, s3, s4, s5, s6, s7
    a = 0
    if (size(a, 1) == 1) then
      !$omp parallel do private(iv, s0) schedule(static)
      do l = 1, dom%nfluid
        s0 = 0
        !$omp simd reduction(+:s0)
        do iv = 1, p%nv
          s0 = s0 + p%f(iv, l)
        end do
        a(1, dom%order(l)) = s0*p%dvol
      end do
      return
    end if
    !$omp parallel do private(iv, g, s0, s1, s2, s3, s4, s5, s6, s7) schedule(static)
    do l = 1, dom%nfluid
      s0 = 0; s1 = 0; s2 = 0; s3 = 0; s4 = 0; s5 = 0; s6 = 0; s7 = 0
      !$omp simd reduction(+:s0, s1, s2, s3, s4, s5, s6, s7) private(g)
      do iv = 1, p%nv
        g = p%f(iv, l)
        s0 = s0 + g
        s1 = s1 + g*p%v(iv, 1)
        s2 = s2 + g*p%v(iv, 2)
        s3 = s3 + g*p%v(iv, 3)
        s4 = s4 + g*p%v(iv, 1)**2
        s5 = s5 + g*p%v(iv, 2)**2
        s6 = s6 + g*p%v(iv, 3)**2
        s7 = s7 + g*g
      end do
      a(:, dom%order(l)) = [s0, s1, s2, s3, s4, s5, s6, s7]*p%dvol
    end do
  end subroutine moments

end module nagi_kinetic
