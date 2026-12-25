!> The spatial grid cut into one block per MPI rank, and the bodies on it.
!>
!> Only space is cut; every rank holds the whole velocity grid of its cells. Cells of a block
!> are numbered c = i1 + n1*((i2-1) + n2*(i3-1)). A line along d is the set of n(d) cells that
!> differ only in i_d; line t = 1..nline(d) starts at cell line0(t, d).
module nagi_domain
  use mpi
  use nagi_base
  use nagi_config
  implicit none
  private
  public :: domain_t, walls_t, init_domain, estimate_halo, fill_ghosts, sync_faces, gather_cells, block_of
  public :: body_surface, surface_name, line_index, find_face, surface_normal

  !> Faces between a fluid cell and a solid (a body, or a domain face that takes particles).
  type :: walls_t
    integer :: n = 0
    integer, allocatable :: id(:, :)      ! (1-h:n+h-1, line): wall on the face above cell i, or 0
    integer, allocatable :: surface(:)    ! 1..6 domain face, 6+b body b
    integer, allocatable :: normal(:)     ! +1 when the fluid lies above the face
    integer, allocatable :: face(:), line(:)
    logical, allocatable :: owned(:)      ! the fluid cell belongs to this rank
    ! Runs of fluid cells that reach this block: line t has the runs start(t)..start(t+1)-1.
    ! A run a..b ends at a wall (lo, hi > 0) or at the end of the ghost layers (0).
    integer, allocatable :: start(:), a(:), b(:), lo(:), hi(:)
    integer, allocatable :: before(:)     ! fluid cells of this block in the lines before line t
    ! Line t goes on beyond the lower (side 1) or upper end of the block, with fluid on both sides of the
    ! border: then open(t, side), and crossing(t, side) such lines come before it.
    logical, allocatable :: open(:, :)
    integer, allocatable :: crossing(:, :)
  end type walls_t

  type :: domain_t
    integer :: comm = MPI_COMM_NULL, rank = 0, nranks = 1
    integer :: ndim = 1
    integer :: dims(3) = 1, coords(3) = 0
    integer :: nglob(3) = 1, n(3) = 1, off(3) = 0, ncell = 1
    integer :: h(3) = 0                   ! ghost cells a sweep along d reads on each side
    integer :: nbr(2, 3) = MPI_PROC_NULL  ! ranks below and above
    logical :: periodic(3) = .true.
    real(dp) :: lo(3) = 0, dx(3) = 1, volume = 1
    integer :: stride(3) = 1, nline(3) = 1
    integer, allocatable :: line0(:, :)
    integer, allocatable :: border(:, :)  ! (0:, d): block k = 0.. along d has the cells border(k)+1..border(k+1)
    integer(i1), allocatable :: solid(:, :, :)   ! whole grid: 0 fluid, b body b
    integer :: nfluid = 0
    integer, allocatable :: order(:)      ! the cells of this block, the nfluid fluid ones first
    integer, allocatable :: slot(:)       ! place of each cell in order; nfluid+1 for all solid cells
    type(walls_t) :: walls(3)
    logical :: any_body = .false.
    logical :: reservoir(6) = .false.     ! domain faces that let the reservoir in
    logical :: reflect(2, 3) = .false.
  end type domain_t

  integer(i1), parameter :: FLUID_WORK = 20, SOLID_WORK = 1

contains

  !> Ghost cells a sweep over dt needs when the fastest value travels dmax cells.
  pure integer function estimate_halo(dmax)
    real(dp), intent(in) :: dmax
    estimate_halo = 3 + int(dmax*(1 + 1.0e-12_dp))
  end function estimate_halo

  pure integer function body_surface(b)
    integer, intent(in) :: b
    body_surface = 6 + b
  end function body_surface

  function surface_name(cfg, id) result(s)
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: id
    character(NAME_LEN) :: s
    if (id <= 6) then
      s = face_name(id)
    else
      s = cfg%body(id - 6)%name
    end if
  end function surface_name

  subroutine init_domain(dom, cfg, h)
    type(domain_t), intent(out) :: dom
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: h(3)
    integer :: d, ierr, i1_, i2, i3, t
    logical :: per(3)
    dom%ndim = cfg%ndim
    dom%nglob = cfg%cells
    dom%h = h
    dom%lo = cfg%lower
    dom%dx = cfg%dx
    dom%volume = product(cfg%dx)
    do d = 1, 3
      dom%periodic(d) = cfg%face(1, d)%particles == P_PERIODIC
      dom%reservoir(2*d - 1:2*d) = cfg%face(:, d)%particles == P_RESERVOIR
      dom%reflect(:, d) = cfg%face(:, d)%particles == P_REFLECT
    end do
    call place_bodies(dom, cfg)
    call cut_grid(dom, cfg)
    per = dom%periodic
    call MPI_Cart_create(MPI_COMM_WORLD, 3, dom%dims, per, .false., dom%comm, ierr)
    call MPI_Comm_rank(dom%comm, dom%rank, ierr)
    call MPI_Cart_coords(dom%comm, dom%rank, 3, dom%coords, ierr)
    do d = 1, 3
      call MPI_Cart_shift(dom%comm, d - 1, 1, dom%nbr(1, d), dom%nbr(2, d), ierr)
      dom%off(d) = dom%border(dom%coords(d), d)
      dom%n(d) = dom%border(dom%coords(d) + 1, d) - dom%off(d)
    end do
    dom%ncell = product(dom%n)
    dom%stride = [1, dom%n(1), dom%n(1)*dom%n(2)]
    dom%nline = dom%ncell/dom%n
    allocate (dom%line0(maxval(dom%nline), 3))
    dom%line0 = 0
    t = 0
    do i3 = 1, dom%n(3)
      do i2 = 1, dom%n(2)
        t = t + 1
        dom%line0(t, 1) = cell(1, i2, i3)
      end do
    end do
    t = 0
    do i3 = 1, dom%n(3)
      do i1_ = 1, dom%n(1)
        t = t + 1
        dom%line0(t, 2) = cell(i1_, 1, i3)
      end do
    end do
    t = 0
    do i2 = 1, dom%n(2)
      do i1_ = 1, dom%n(1)
        t = t + 1
        dom%line0(t, 3) = cell(i1_, i2, 1)
      end do
    end do
    call order_cells(dom)
    do d = 1, cfg%ndim
      call find_walls(dom, cfg, d)
      call find_runs(dom, cfg, d)
      call find_crossings(dom, cfg, d)
    end do
  contains
    pure integer function cell(a, b, c)
      integer, intent(in) :: a, b, c
      cell = a + dom%n(1)*((b - 1) + dom%n(2)*(c - 1))
    end function cell
  end subroutine init_domain

  ! ---- the cut into blocks ------------------------------------------

  !> Choose dims and the borders of the blocks. Work means fluid cells: a sweep passes over solid ones,
  !> which only take part in the field solver.
  subroutine cut_grid(dom, cfg)
    type(domain_t), intent(inout) :: dom
    type(config_t), intent(in) :: cfg
    integer :: a, b, n, k, d, t(3), rank, ierr
    integer, allocatable :: dims(:, :), border(:, :)
    real(dp), allocatable :: cost(:)
    integer(i1), allocatable :: work(:, :, :)
    call MPI_Comm_size(MPI_COMM_WORLD, dom%nranks, ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    n = dom%nranks
    if (all(cfg%ranks(1:cfg%ndim) > 0)) then
      if (product(cfg%ranks) /= n) call input_error('grid.ranks multiply to '//itoa(product(cfg%ranks))// &
          ' but the job has '//itoa(n)//' MPI ranks')
      do d = 1, cfg%ndim
        if (cfg%cells(d)/cfg%ranks(d) < dom%h(d)) call input_error('a block has '//itoa(cfg%cells(d)/cfg%ranks(d))// &
            ' cells along x'//itoa(d)//' but a sweep needs '//itoa(dom%h(d))//'; use fewer ranks or a smaller dt')
      end do
      dims = reshape(cfg%ranks, [3, 1])
    else
      allocate (dims(3, 0))
      do a = 1, n
        if (mod(n, a) /= 0) cycle
        do b = 1, n/a
          if (mod(n/a, b) /= 0) cycle
          t = [a, b, n/a/b]
          if (any(t(cfg%ndim + 1:3) > 1)) cycle
          if (any(cfg%cells(1:cfg%ndim)/t(1:cfg%ndim) < dom%h(1:cfg%ndim))) cycle
          dims = reshape([dims, t], [3, size(dims, 2) + 1])
        end do
      end do
      if (size(dims, 2) == 0) call input_error(itoa(n)//' MPI ranks do not fit the grid: a sweep reads ' &
          //itoa(maxval(dom%h))//' ghost cells, and a block cannot be narrower; use fewer ranks or a smaller dt')
    end if
    allocate (work(dom%nglob(1), dom%nglob(2), dom%nglob(3)), cost(size(dims, 2)))
    work = FLUID_WORK
    if (cfg%balance) where (dom%solid /= 0) work = SOLID_WORK
    ! The ranks try the cuts side by side.
    cost = 0
    if (size(cost) > 1) then
      do k = 1 + rank, size(cost), n
        call place_borders(work, dims(:, k), dom%h, border)
        cost(k) = slowest_block(work, border, dims(:, k), dom%periodic)
      end do
      call MPI_Allreduce(MPI_IN_PLACE, cost, size(cost), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    end if
    k = minloc(cost, dim=1)
    dom%dims = dims(:, k)
    call place_borders(work, dom%dims, dom%h, dom%border)
  end subroutine cut_grid

  !> Work of the block that takes longest: its cells, and what it exchanges with its neighbours. Where a line
  !> crosses a border with fluid on both sides, five values per velocity change hands, whatever the shift.
  !> Counted as six cells in each of the two blocks, the cut was within 17 % of the fastest one measured
  !> in 16 cases from 4 ranks to 112, and within 4 % in 13 of them.
  real(dp) function slowest_block(work, border, dims, periodic)
    integer(i1), intent(in) :: work(:, :, :)
    integer, intent(in) :: border(0:, :), dims(3)
    logical, intent(in) :: periodic(3)
    integer(i8) :: total(dims(1), dims(2), dims(3))
    integer :: block(maxval(shape(work)), 3), i, j, k, d, m, a(3), b(3), next(3)
    do d = 1, 3
      do m = 1, dims(d)
        block(border(m - 1, d) + 1:border(m, d), d) = m
      end do
    end do
    total = 0
    do k = 1, size(work, 3)
      do j = 1, size(work, 2)
        do i = 1, size(work, 1)
          a = [block(i, 1), block(j, 2), block(k, 3)]
          total(a(1), a(2), a(3)) = total(a(1), a(2), a(3)) + work(i, j, k)
          if (work(i, j, k) /= FLUID_WORK) cycle
          do d = 1, 3
            if (dims(d) == 1) cycle
            next = [i, j, k]
            if (next(d) /= border(a(d), d)) cycle
            next(d) = next(d) + 1
            if (next(d) > size(work, d)) then
              if (.not. periodic(d)) cycle
              next(d) = 1
            end if
            if (work(next(1), next(2), next(3)) /= FLUID_WORK) cycle
            b = a
            b(d) = block(next(d), d)
            total(a(1), a(2), a(3)) = total(a(1), a(2), a(3)) + 6*FLUID_WORK
            total(b(1), b(2), b(3)) = total(b(1), b(2), b(3)) + 6*FLUID_WORK
          end do
        end do
      end do
    end do
    slowest_block = real(maxval(total), dp)
  end function slowest_block

  !> Borders that leave the largest block the least work, no block narrower than h. Where borders along
  !> the other directions are given, the best along one can be found; take the directions in turn.
  subroutine place_borders(work, dims, h, border)
    integer(i1), intent(in) :: work(:, :, :)
    integer, intent(in) :: dims(3), h(3)
    integer, allocatable, intent(out) :: border(:, :)
    integer(i8), allocatable :: s(:, :)
    integer, allocatable :: line(:)
    integer :: d, k, pass
    real(dp) :: old, now, largest
    allocate (border(0:maxval(dims), 3))
    do d = 1, 3
      border(:, d) = size(work, d)
      border(0:dims(d), d) = [(even_border(size(work, d), dims(d), k), k=0, dims(d))]
    end do
    if (all(work == FLUID_WORK)) return
    d = maxloc(dims, dim=1)
    call add_up(work, border, dims, d, s)
    largest = heaviest(s, border(0:dims(d), d))
    do pass = 1, 20
      old = largest
      do d = 1, 3
        if (dims(d) == 1) cycle
        call add_up(work, border, dims, d, s)
        call cut_line(s, h(d), border(0:dims(d), d), line)
        now = heaviest(s, line)
        if (now >= largest) cycle
        largest = now
        border(0:dims(d), d) = line
      end do
      if (largest > 0.999_dp*old) exit
    end do
  end subroutine place_borders

  !> Border k of n cells in equal parts; the first parts get the cells left over.
  pure integer function even_border(n, parts, k)
    integer, intent(in) :: n, parts, k
    even_border = k*(n/parts) + min(k, mod(n, parts))
  end function even_border

  !> s(i, row): work in the slices 1..i across d, a row for each block of the other directions.
  subroutine add_up(work, border, dims, d, s)
    integer(i1), intent(in) :: work(:, :, :)
    integer, intent(in) :: border(0:, :), dims(3), d
    integer(i8), allocatable, intent(out) :: s(:, :)
    integer :: i, j, k, e, row(maxval(shape(work)), 3), step
    step = 1
    row = 0
    do e = 1, 3
      if (e == d) cycle
      do k = 1, dims(e)
        row(border(k - 1, e) + 1:border(k, e), e) = (k - 1)*step
      end do
      step = step*dims(e)
    end do
    allocate (s(0:size(work, d), step))
    s = 0
    do k = 1, size(work, 3)
      do j = 1, size(work, 2)
        do i = 1, size(work, 1)
          associate (at => merge(i, merge(j, k, d == 2), d == 1), r => 1 + row(i, 1) + row(j, 2) + row(k, 3))
            s(at, r) = s(at, r) + work(i, j, k)
          end associate
        end do
      end do
    end do
    do i = 1, size(work, d)
      s(i, :) = s(i, :) + s(i - 1, :)
    end do
  end subroutine add_up

  !> Work of the largest block between the borders c.
  pure real(dp) function heaviest(s, c)
    integer(i8), intent(in) :: s(0:, :)
    integer, intent(in) :: c(0:)
    integer :: k
    heaviest = 0
    do k = 1, size(c) - 1
      heaviest = max(heaviest, real(maxval(s(c(k), :) - s(c(k - 1), :)), dp))
    end do
  end function heaviest

  !> Cut a line of slices so that the largest block has the least work, within half a percent. The
  !> borders stay as near to an even cut as this allows.
  subroutine cut_line(s, h, now, c)
    integer(i8), intent(in) :: s(0:, :)
    integer, intent(in) :: h, now(0:)
    integer, allocatable, intent(out) :: c(:)
    integer :: low(0:size(now) - 1), n, p, k, j
    integer(i8) :: lo, hi, mid
    n = ubound(s, 1)
    p = size(now) - 1
    lo = maxval(s(n, :))/p
    hi = nint(heaviest(s, now), i8)
    do while (hi - lo > hi/200)
      mid = (lo + hi)/2
      if (fits(mid)) then
        hi = mid
      else
        lo = mid
      end if
    end do
    allocate (c(0:p))
    c = now
    if (.not. fits(hi)) return
    c(0) = 0
    do k = 1, p - 1
      j = min(c(k - 1) + h, n)
      do while (j < n)
        if (any(s(j + 1, :) - s(c(k - 1), :) > hi)) exit
        j = j + 1
      end do
      c(k) = min(max(even_border(n, p, k), low(k), c(k - 1) + h), j, n - h*(p - k))
    end do
  contains
    !> Whether p blocks of at most this work hold all slices; low: how far down each border can go.
    logical function fits(limit)
      integer(i8), intent(in) :: limit
      integer :: k, j
      fits = .false.
      low(p) = n
      do k = p - 1, 0, -1
        j = low(k + 1)
        do while (j > h*k)
          if (any(s(low(k + 1), :) - s(j - 1, :) > limit)) exit
          j = j - 1
        end do
        if (j > low(k + 1) - h) return
        low(k) = j
      end do
      fits = low(0) == 0
    end function fits
  end subroutine cut_line

  ! ---- bodies --------------------------------------------------------

  subroutine place_bodies(dom, cfg)
    type(domain_t), intent(inout) :: dom
    type(config_t), intent(in) :: cfg
    integer :: b, i, j, k, d, idx(3)
    real(dp) :: x(3), r2
    logical :: inside
    integer(i1), allocatable :: mask(:, :, :)
    allocate (dom%solid(dom%nglob(1), dom%nglob(2), dom%nglob(3)))
    dom%solid = 0
    dom%any_body = size(cfg%body) > 0
    do b = 1, size(cfg%body)
      if (cfg%body(b)%shape == 'mask') call read_mask(cfg%body(b)%file, dom%nglob, mask)
      do k = 1, dom%nglob(3)
        do j = 1, dom%nglob(2)
          do i = 1, dom%nglob(1)
            idx = [i, j, k]
            x = dom%lo + (idx - 0.5_dp)*dom%dx
            associate (o => cfg%body(b))
              select case (o%shape)
              case ('box')
                inside = all(x(1:dom%ndim) > o%lower(1:dom%ndim) .and. x(1:dom%ndim) < o%upper(1:dom%ndim))
              case ('sphere')
                inside = sum((x(1:dom%ndim) - o%center(1:dom%ndim))**2) < o%radius**2
              case ('cylinder')
                r2 = 0
                do d = 1, dom%ndim
                  if (d /= o%axis) r2 = r2 + (x(d) - o%center(d))**2
                end do
                inside = r2 < o%radius**2 .and. &
                         all(x(1:dom%ndim) > o%lower(1:dom%ndim) .and. x(1:dom%ndim) < o%upper(1:dom%ndim))
              case default
                inside = mask(i, j, k) /= 0
              end select
            end associate
            if (inside) dom%solid(i, j, k) = int(b, i1)
          end do
        end do
      end do
    end do
    do b = 1, size(cfg%body)
      if (.not. any(dom%solid == b)) call input_error('body '//trim(cfg%body(b)%name)//' covers no cell of the grid')
    end do
    if (all(dom%solid /= 0)) call input_error('the bodies fill the whole grid')
  end subroutine place_bodies

  subroutine order_cells(dom)
    type(domain_t), intent(inout) :: dom
    integer :: c
    logical :: fluid(dom%ncell)
    fluid = reshape(dom%solid(dom%off(1) + 1:dom%off(1) + dom%n(1), dom%off(2) + 1:dom%off(2) + dom%n(2), &
                              dom%off(3) + 1:dom%off(3) + dom%n(3)) == 0, [dom%ncell])
    dom%nfluid = count(fluid)
    dom%order = [pack([(c, c=1, dom%ncell)], fluid), pack([(c, c=1, dom%ncell)], .not. fluid)]
    allocate (dom%slot(dom%ncell))
    dom%slot(dom%order) = min([(c, c=1, dom%ncell)], dom%nfluid + 1)
  end subroutine order_cells

  !> A NumPy file of 1-byte integers with the shape of the grid (x1 first).
  subroutine read_mask(path, n, mask)
    character(*), intent(in) :: path
    integer, intent(in) :: n(3)
    integer(i1), allocatable, intent(out) :: mask(:, :, :)
    integer :: unit, stat, hlen, i, j, k, got(3), ng, a, b
    integer(i1) :: magic(8), len2(2)
    character(:), allocatable :: head, s
    logical :: fortran
    integer(i1), allocatable :: raw(:)
    allocate (mask(n(1), n(2), n(3)))
    open (newunit=unit, file=path, access='stream', form='unformatted', status='old', action='read', iostat=stat)
    if (stat /= 0) call input_error('cannot open '//trim(path))
    read (unit, iostat=stat) magic, len2
    if (stat /= 0 .or. magic(2) /= iachar('N') .or. magic(7) /= 1) call input_error(trim(path)//' is not a .npy file (version 1)')
    hlen = iand(int(len2(1)), 255) + 256*iand(int(len2(2)), 255)
    allocate (character(hlen) :: head)
    read (unit) head
    if (index(head, '|u1') == 0 .and. index(head, '|i1') == 0 .and. index(head, '|b1') == 0) &
      call input_error(trim(path)//' must hold uint8, int8 or bool')
    fortran = index(head, "'fortran_order': True") > 0
    a = index(head, '(')
    b = index(head, ')')
    s = head(a + 1:b - 1)
    got = 1
    ng = 0
    do while (len_trim(s) > 0 .and. ng < 3)
      i = index(s, ',')
      if (i == 0) i = len(s) + 1
      if (len_trim(s(1:i - 1)) > 0) then
        ng = ng + 1
        read (s(1:i - 1), *) got(ng)
      end if
      if (i >= len(s)) exit
      s = s(i + 1:)
    end do
    if (any(got /= n)) call input_error(trim(path)//' does not have the shape of the grid')
    allocate (raw(product(n)))
    read (unit, iostat=stat) raw
    if (stat /= 0) call input_error(trim(path)//' is truncated')
    close (unit)
    if (fortran) then
      mask = reshape(raw, n)
    else
      do k = 1, n(3)
        do j = 1, n(2)
          do i = 1, n(1)
            mask(i, j, k) = raw(k + n(3)*((j - 1) + n(2)*(i - 1)))
          end do
        end do
      end do
    end if
  end subroutine read_mask

  !> What lies at global index idx: 0 fluid, b > 0 body, -1..-6 beyond a domain face that takes
  !> particles. Periodic faces wrap and reflecting faces mirror.
  pure integer function occupant(dom, cfg, idx)
    type(domain_t), intent(in) :: dom
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: idx(3)
    integer :: i(3), d, side
    i = idx
    occupant = 0
    do d = 1, dom%ndim
      if (i(d) >= 1 .and. i(d) <= dom%nglob(d)) cycle
      side = merge(1, 2, i(d) < 1)
      select case (cfg%face(side, d)%particles)
      case (P_PERIODIC)
        i(d) = modulo(i(d) - 1, dom%nglob(d)) + 1
      case (P_REFLECT)
        i(d) = merge(1 - i(d), 2*dom%nglob(d) + 1 - i(d), side == 1)
      case default
        occupant = -(2*(d - 1) + side)
        return
      end select
    end do
    occupant = dom%solid(i(1), i(2), i(3))
  end function occupant

  subroutine find_walls(dom, cfg, d)
    type(domain_t), intent(inout) :: dom
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: d
    integer :: pass, t, i, n, h, a, b, nw, idx(3), c, solid_side
    n = dom%n(d)
    h = dom%h(d)
    associate (w => dom%walls(d))
      allocate (w%id(1 - h:n + h - 1, dom%nline(d)))
      w%id = 0
      do pass = 1, 2
        nw = 0
        do t = 1, dom%nline(d)
          idx = line_index(dom, d, t)
          idx(d) = dom%off(d) + 1 - h
          b = occupant(dom, cfg, idx)
          do i = 1 - h, n + h - 1
            a = b
            idx(d) = dom%off(d) + i + 1
            b = occupant(dom, cfg, idx)
            if ((a == 0) .eqv. (b == 0)) cycle
            nw = nw + 1
            if (pass == 1) cycle
            w%id(i, t) = nw
            solid_side = merge(b, a, a == 0)
            w%surface(nw) = merge(6 + solid_side, -solid_side, solid_side > 0)
            w%normal(nw) = merge(1, -1, b == 0)
            w%face(nw) = i
            w%line(nw) = t
            c = merge(i + 1, i, b == 0)      ! the fluid cell
            w%owned(nw) = c >= 1 .and. c <= n
          end do
        end do
        if (pass == 1) then
          w%n = nw
          allocate (w%surface(nw), w%normal(nw), w%face(nw), w%line(nw), w%owned(nw))
        end if
      end do
    end associate
  end subroutine find_walls

  !> Global index of the first cell of line t along d.
  pure function line_index(dom, d, t) result(idx)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: d, t
    integer :: idx(3), c
    c = dom%line0(t, d) - 1
    idx = dom%off + 1 + [mod(c, dom%n(1)), mod(c/dom%n(1), dom%n(2)), c/(dom%n(1)*dom%n(2))]
  end function line_index

  !> Where wall w really is: its centre x in cells of the whole grid, the fluid cell in front of it and
  !> its normal. Walls among the ghost cells are images across a periodic seam or a mirror.
  subroutine find_face(dom, d, w, x, cell, normal)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: d, w
    real(dp), intent(out) :: x(3)
    integer, intent(out) :: cell(3), normal
    integer :: face, n
    n = dom%nglob(d)
    face = dom%off(d) + dom%walls(d)%face(w)
    normal = dom%walls(d)%normal(w)
    cell = line_index(dom, d, dom%walls(d)%line(w))
    cell(d) = face + merge(1, 0, normal > 0)
    if (dom%periodic(d)) then
      face = face - n*floor(real(cell(d) - 1, dp)/n)
    else if (cell(d) < 1) then
      face = -face
      normal = -normal
    else if (cell(d) > n) then
      face = 2*n - face
      normal = -normal
    end if
    cell(d) = face + merge(1, 0, normal > 0)
    x = cell - 0.5_dp
    x(d) = face
  end subroutine find_face

  !> Outward normal of the surface that a face stands for: that of the sphere or cylinder on their
  !> curved side, that of the face itself elsewhere. x is the centre of the face in cells.
  subroutine surface_normal(dom, cfg, d, surface, x, normal, n, curved)
    type(domain_t), intent(in) :: dom
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: d, surface, normal
    real(dp), intent(in) :: x(3)
    real(dp), intent(out) :: n(3)
    logical, intent(out) :: curved
    real(dp) :: r(3), front(3)
    integer :: b, nd
    curved = .false.
    n = 0
    n(d) = normal
    b = surface - body_surface(0)
    if (b < 1) return
    associate (o => cfg%body(b))
      if (o%shape /= 'sphere' .and. o%shape /= 'cylinder') return
      nd = dom%ndim
      r = 0
      r(1:nd) = dom%lo(1:nd) + x(1:nd)*dom%dx(1:nd) - o%center(1:nd)
      front = r
      front(d) = front(d) + 0.5_dp*normal*dom%dx(d)
      if (o%shape == 'cylinder') then
        r(o%axis) = 0
        front(o%axis) = 0
      end if
      ! The cell in front of a flat end or cut is within the radius.
      if (sum(front**2) < o%radius**2) return
      n = r/max(norm2(r), tiny(1.0_dp))
      curved = .true.
    end associate
  end subroutine surface_normal

  subroutine find_runs(dom, cfg, d)
    type(domain_t), intent(inout) :: dom
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: d
    integer :: pass, t, i, j, n, h, nr, idx(3)
    n = dom%n(d)
    h = dom%h(d)
    associate (w => dom%walls(d))
      allocate (w%start(dom%nline(d) + 1), w%before(dom%nline(d) + 1))
      do pass = 1, 2
        nr = 0
        do t = 1, dom%nline(d)
          if (pass == 1) w%start(t) = nr + 1
          idx = line_index(dom, d, t)
          i = 1 - h
          do while (i <= n)
            idx(d) = dom%off(d) + i
            if (occupant(dom, cfg, idx) /= 0) then
              i = i + 1
              cycle
            end if
            j = i
            do while (j < n + h)
              if (w%id(j, t) /= 0) exit
              j = j + 1
            end do
            if (j >= 1) then
              nr = nr + 1
              if (pass == 2) then
                w%a(nr) = i
                w%b(nr) = j
                w%lo(nr) = 0
                w%hi(nr) = 0
                if (i > 1 - h) w%lo(nr) = w%id(i - 1, t)
                if (j < n + h) w%hi(nr) = w%id(j, t)
              end if
            end if
            i = j + 1
          end do
        end do
        if (pass == 1) then
          w%start(dom%nline(d) + 1) = nr + 1
          allocate (w%a(nr), w%b(nr), w%lo(nr), w%hi(nr))
        end if
      end do
      w%before(1) = 0
      do t = 1, dom%nline(d)
        w%before(t + 1) = w%before(t)
        do i = w%start(t), w%start(t + 1) - 1
          w%before(t + 1) = w%before(t + 1) + min(w%b(i), n) - max(w%a(i), 1) + 1
        end do
      end do
    end associate
  end subroutine find_runs

  subroutine find_crossings(dom, cfg, d)
    type(domain_t), intent(inout) :: dom
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: d
    integer :: t, side, idx(3), inside, outside
    associate (w => dom%walls(d))
      allocate (w%open(dom%nline(d), 2), w%crossing(dom%nline(d) + 1, 2))
      w%crossing(1, :) = 0
      do side = 1, 2
        do t = 1, dom%nline(d)
          idx = line_index(dom, d, t)
          idx(d) = dom%off(d) + merge(1, dom%n(d), side == 1)
          inside = occupant(dom, cfg, idx)
          idx(d) = idx(d) + 2*side - 3
          outside = occupant(dom, cfg, idx)
          w%open(t, side) = inside == 0 .and. outside == 0
          w%crossing(t + 1, side) = w%crossing(t, side) + merge(1, 0, w%open(t, side))
        end do
      end do
    end associate
  end subroutine find_crossings

  ! ---- communication of spatial arrays -------------------------------

  !> One layer of ghosts on the faces of a scalar.
  subroutine fill_ghosts(dom, u)
    type(domain_t), intent(in) :: dom
    real(dp), intent(inout) :: u(0:dom%n(1) + 1, 0:dom%n(2) + 1, 0:dom%n(3) + 1)
    real(dp) :: sbuf(maxval(dom%nline), 2), rbuf(maxval(dom%nline), 2)
    integer :: d, m, ierr, req(4), nq
    do d = 1, dom%ndim
      m = dom%nline(d)
      if (dom%dims(d) == 1) then
        if (dom%periodic(d)) then
          select case (d)
          case (1); u(0, :, :) = u(dom%n(1), :, :); u(dom%n(1) + 1, :, :) = u(1, :, :)
          case (2); u(:, 0, :) = u(:, dom%n(2), :); u(:, dom%n(2) + 1, :) = u(:, 1, :)
          case (3); u(:, :, 0) = u(:, :, dom%n(3)); u(:, :, dom%n(3) + 1) = u(:, :, 1)
          end select
        end if
        cycle
      end if
      nq = 0
      call MPI_Irecv(rbuf(1, 1), m, MPI_DOUBLE_PRECISION, dom%nbr(1, d), 11, dom%comm, req(1), ierr)
      call MPI_Irecv(rbuf(1, 2), m, MPI_DOUBLE_PRECISION, dom%nbr(2, d), 12, dom%comm, req(2), ierr)
      call copy_face(d, 1, sbuf(:, 1), .true.)
      call copy_face(d, dom%n(d), sbuf(:, 2), .true.)
      call MPI_Isend(sbuf(1, 1), m, MPI_DOUBLE_PRECISION, dom%nbr(1, d), 12, dom%comm, req(3), ierr)
      call MPI_Isend(sbuf(1, 2), m, MPI_DOUBLE_PRECISION, dom%nbr(2, d), 11, dom%comm, req(4), ierr)
      call MPI_Waitall(4, req, MPI_STATUSES_IGNORE, ierr)
      if (dom%nbr(1, d) /= MPI_PROC_NULL) call copy_face(d, 0, rbuf(:, 1), .false.)
      if (dom%nbr(2, d) /= MPI_PROC_NULL) call copy_face(d, dom%n(d) + 1, rbuf(:, 2), .false.)
    end do
  contains
    subroutine copy_face(d, i, buf, out)
      integer, intent(in) :: d, i
      real(dp), intent(inout) :: buf(:)
      logical, intent(in) :: out
      integer :: a, b, k, na, nb
      na = merge(dom%n(2), dom%n(1), d == 1)
      nb = merge(dom%n(2), dom%n(3), d == 3)
      k = 0
      do b = 1, nb
        do a = 1, na
          k = k + 1
          select case (d)
          case (1); if (out) then; buf(k) = u(i, a, b); else; u(i, a, b) = buf(k); end if
          case (2); if (out) then; buf(k) = u(a, i, b); else; u(a, i, b) = buf(k); end if
          case (3); if (out) then; buf(k) = u(a, b, i); else; u(a, b, i) = buf(k); end if
          end select
        end do
      end do
    end subroutine copy_face
  end subroutine fill_ghosts

  !> Values on the faces 0..n of each line along d: add what the neighbour found for the shared face.
  subroutine sync_faces(dom, d, a)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: d
    real(dp), intent(inout) :: a(0:dom%n(d), dom%nline(d))
    real(dp) :: slo(dom%nline(d)), shi(dom%nline(d)), rlo(dom%nline(d)), rhi(dom%nline(d))
    integer :: m, ierr
    m = dom%nline(d)
    slo = a(0, :)
    shi = a(dom%n(d), :)
    rlo = 0
    rhi = 0
    call MPI_Sendrecv(slo, m, MPI_DOUBLE_PRECISION, dom%nbr(1, d), 21, rhi, m, MPI_DOUBLE_PRECISION, dom%nbr(2, d), 21, &
                      dom%comm, MPI_STATUS_IGNORE, ierr)
    call MPI_Sendrecv(shi, m, MPI_DOUBLE_PRECISION, dom%nbr(2, d), 22, rlo, m, MPI_DOUBLE_PRECISION, dom%nbr(1, d), 22, &
                      dom%comm, MPI_STATUS_IGNORE, ierr)
    a(0, :) = a(0, :) + rlo
    a(dom%n(d), :) = a(dom%n(d), :) + rhi
  end subroutine sync_faces

  !> The block of rank r: n cells from off+1 on.
  subroutine block_of(dom, r, off, n)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: r
    integer, intent(out) :: off(3), n(3)
    integer :: c(3), d, ierr
    call MPI_Cart_coords(dom%comm, r, 3, c, ierr)
    do d = 1, 3
      off(d) = dom%border(c(d), d)
      n(d) = dom%border(c(d) + 1, d) - off(d)
    end do
  end subroutine block_of

  !> Collect one value per cell on rank 0.
  subroutine gather_cells(dom, a, whole)
    type(domain_t), intent(in) :: dom
    real(dp), intent(in) :: a(dom%ncell)
    real(dp), intent(out) :: whole(:, :, :)     ! used on rank 0
    integer :: r, ierr, off(3), n(3)
    real(dp), allocatable :: buf(:)
    if (dom%rank /= 0) then
      call MPI_Send(a, dom%ncell, MPI_DOUBLE_PRECISION, 0, 31, dom%comm, ierr)
      return
    end if
    do r = 0, dom%nranks - 1
      call block_of(dom, r, off, n)
      if (r == 0) then
        buf = a
      else
        allocate (buf(product(n)))
        call MPI_Recv(buf, size(buf), MPI_DOUBLE_PRECISION, r, 31, dom%comm, MPI_STATUS_IGNORE, ierr)
      end if
      whole(off(1) + 1:off(1) + n(1), off(2) + 1:off(2) + n(2), off(3) + 1:off(3) + n(3)) = reshape(buf, n)
      deallocate (buf)
    end do
  end subroutine gather_cells

end module nagi_domain
