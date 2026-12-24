!> Charge on curved insulators. The grid turns a sphere into steps, and an insulator would charge each
!> face of a step on its own: the upright faces against the level ones, by about the temperature of the
!> particles they exchange, however small the cells. What lands on a face is therefore shared among the
!> faces around it in proportion to the smooth area each stands for.
module nagi_skin
  use mpi
  use nagi_base
  use nagi_config
  use nagi_domain
  use nagi_poisson, only: face_array_t
  implicit none
  private
  public :: skin_t, init_skin, take_charge, share_charge

  integer, parameter :: REACH = 2              ! cells over which a face shares

  type :: ids_t
    integer, allocatable :: a(:)               ! wall of this rank -> face of the list, or 0
  end type ids_t

  type :: skin_t
    integer :: n = 0                           ! faces of all curved insulators, the same list on every rank
    integer(i8), allocatable :: key(:)         ! ascending
    integer, allocatable :: start(:), to(:)    ! face f gives part(j) of its charge to to(j), j = start(f)..
    real(dp), allocatable :: part(:), q(:)
    type(ids_t) :: wall(3)
  end type skin_t

contains

  subroutine init_skin(skin, dom, cfg)
    type(skin_t), intent(inout) :: skin
    type(domain_t), intent(in) :: dom
    type(config_t), intent(in) :: cfg
    integer :: c(3), d, side, i, j, k, pass, m, w, normal, cell(3)
    real(dp) :: x(3)
    logical :: any_curved
    any_curved = .false.
    do i = 1, size(cfg%body)
      any_curved = any_curved .or. shares(cfg%body(i))
    end do
    if (.not. any_curved) return
    do pass = 1, 2
      m = 0
      do k = 1, dom%nglob(3)
        do j = 1, dom%nglob(2)
          do i = 1, dom%nglob(1)
            if (dom%solid(i, j, k) == 0) cycle
            if (.not. shares(cfg%body(dom%solid(i, j, k)))) cycle
            c = [i, j, k]
            do d = 1, dom%ndim
              do side = 1, 2
                if (.not. area_of(dom, cfg, c, d, side) > 0) cycle
                m = m + 1
                if (pass == 2) skin%key(m) = key_of(dom, c, d, side)
              end do
            end do
          end do
        end do
      end do
      if (pass == 1) allocate (skin%key(m))
    end do
    skin%n = m
    allocate (skin%q(m))
    skin%q = 0
    call find_shares(skin, dom, cfg)
    do d = 1, dom%ndim
      allocate (skin%wall(d)%a(dom%walls(d)%n))
      skin%wall(d)%a = 0
      do w = 1, dom%walls(d)%n
        i = dom%walls(d)%surface(w) - body_surface(0)
        if (i < 1) cycle
        if (dom%walls(d)%face(w) < 0 .or. dom%walls(d)%face(w) > dom%n(d)) cycle
        if (.not. shares(cfg%body(i))) cycle
        call find_face(dom, d, w, x, cell, normal)
        cell(d) = cell(d) - normal
        if (dom%periodic(d)) cell(d) = modulo(cell(d) - 1, dom%nglob(d)) + 1
        skin%wall(d)%a(w) = lookup(skin, key_of(dom, cell, d, merge(2, 1, normal > 0)))
      end do
    end do
  end subroutine init_skin

  logical function shares(b)
    type(body_t), intent(in) :: b
    shares = b%material == M_INSULATOR .and. (b%shape == 'sphere' .or. b%shape == 'cylinder')
  end function shares

  !> A face by the solid cell c behind it and its side (2: normal along +d).
  pure integer(i8) function key_of(dom, c, d, side)
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: c(3), d, side
    key_of = c(1) - 1 + int(dom%nglob(1), i8)*(c(2) - 1 + int(dom%nglob(2), i8)*(c(3) - 1))
    key_of = 6*key_of + 2*(d - 1) + side
  end function key_of

  integer function lookup(skin, key)
    type(skin_t), intent(in) :: skin
    integer(i8), intent(in) :: key
    integer :: lo, hi, mid
    lookup = 0
    lo = 1
    hi = skin%n
    do while (lo <= hi)
      mid = (lo + hi)/2
      if (skin%key(mid) == key) then
        lookup = mid
        return
      else if (skin%key(mid) < key) then
        lo = mid + 1
      else
        hi = mid - 1
      end if
    end do
  end function lookup

  !> Smooth area that a face of solid cell c stands for: n_d**2 times its own. 0 where there is no
  !> plasma in front of it or the surface is flat.
  real(dp) function area_of(dom, cfg, c, d, side)
    type(domain_t), intent(in) :: dom
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: c(3), d, side
    integer :: f(3), normal
    real(dp) :: x(3), n(3)
    logical :: curved
    area_of = 0
    normal = 2*side - 3
    f = c
    f(d) = f(d) + normal
    if (f(d) < 1 .or. f(d) > dom%nglob(d)) then
      if (.not. dom%periodic(d)) return
      f(d) = modulo(f(d) - 1, dom%nglob(d)) + 1
    end if
    if (dom%solid(f(1), f(2), f(3)) /= 0) return
    x = c - 0.5_dp
    x(d) = x(d) + 0.5_dp*normal
    call surface_normal(dom, cfg, d, body_surface(int(dom%solid(c(1), c(2), c(3)))), x, normal, n, curved)
    if (curved) area_of = n(d)**2*dom%volume/dom%dx(d)
  end function area_of

  !> Weights: the smooth area of the receiving face times 1 - distance/REACH, normalised so that all of
  !> the charge is given away. Images in a mirror take part.
  subroutine find_shares(skin, dom, cfg)
    type(skin_t), intent(inout) :: skin
    type(domain_t), intent(in) :: dom
    type(config_t), intent(in) :: cfg
    integer :: f, g, d, side, e, s, r(3), i, j, k, a, pass, m, first
    integer :: c(3), at(3), o(3), body
    real(dp) :: gap(3), near, total
    integer(i8) :: rest
    r = 0
    r(1:dom%ndim) = REACH
    allocate (skin%start(skin%n + 1))
    do pass = 1, 2
      m = 0
      do f = 1, skin%n
        skin%start(f) = m + 1
        first = m + 1
        rest = (skin%key(f) - 1)/6
        d = int(mod(skin%key(f) - 1, 6_i8))/2 + 1
        side = int(mod(skin%key(f) - 1, 2_i8)) + 1
        c(1) = int(mod(rest, int(dom%nglob(1), i8))) + 1
        rest = rest/dom%nglob(1)
        c(2) = int(mod(rest, int(dom%nglob(2), i8))) + 1
        c(3) = int(rest/dom%nglob(2)) + 1
        body = dom%solid(c(1), c(2), c(3))
        do k = -r(3), r(3)
          do j = -r(2), r(2)
            cells: do i = -r(1), r(1)
              o = [i, j, k]
              at = c + o
              do a = 1, dom%ndim
                if (at(a) < 1) then
                  if (.not. dom%reflect(1, a)) cycle cells
                  at(a) = 1 - at(a)
                else if (at(a) > dom%nglob(a)) then
                  if (.not. dom%reflect(2, a)) cycle cells
                  at(a) = 2*dom%nglob(a) + 1 - at(a)
                end if
              end do
              if (any(at < 1) .or. any(at > dom%nglob)) cycle
              if (dom%solid(at(1), at(2), at(3)) /= body) cycle
              do e = 1, dom%ndim
                do s = 1, 2
                  gap = o
                  gap(e) = gap(e) + (s - 1.5_dp)
                  gap(d) = gap(d) - (side - 1.5_dp)
                  near = 1 - norm2(gap)/REACH
                  if (near <= 0) cycle
                  ! The side turns round in a mirror.
                  a = merge(s, 3 - s, at(e) == c(e) + o(e))
                  g = lookup(skin, key_of(dom, at, e, a))
                  if (g == 0) cycle
                  m = m + 1
                  if (pass == 1) cycle
                  skin%to(m) = g
                  skin%part(m) = near*area_of(dom, cfg, at, e, a)
                end do
              end do
            end do cells
          end do
        end do
        if (pass == 2) then
          total = sum(skin%part(first:m))
          skin%part(first:m) = skin%part(first:m)/total
        end if
      end do
      skin%start(skin%n + 1) = m + 1
      if (pass == 1) allocate (skin%to(m), skin%part(m))
    end do
  end subroutine find_shares

  !> Move the charge (per area) that landed on shared faces along d out of the array.
  subroutine take_charge(skin, dom, d, charge)
    type(skin_t), intent(inout) :: skin
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: d
    real(dp), intent(inout) :: charge(0:, :)
    integer :: w, f
    if (skin%n == 0) return
    associate (wall => dom%walls(d))
      do w = 1, wall%n
        f = skin%wall(d)%a(w)
        if (f == 0) cycle
        if (wall%owned(w)) skin%q(f) = skin%q(f) + charge(wall%face(w), wall%line(w))*dom%volume/dom%dx(d)
        charge(wall%face(w), wall%line(w)) = 0
      end do
    end associate
  end subroutine take_charge

  !> Share what was taken and add it to the charge sigma kept on the faces.
  subroutine share_charge(skin, dom, sigma)
    type(skin_t), intent(inout) :: skin
    type(domain_t), intent(in) :: dom
    type(face_array_t), intent(inout) :: sigma(3)
    real(dp) :: q(skin%n), given(skin%n)
    integer :: f, j, d, w, ierr
    if (skin%n == 0) return
    call MPI_Allreduce(skin%q, q, skin%n, MPI_DOUBLE_PRECISION, MPI_SUM, dom%comm, ierr)
    skin%q = 0
    given = 0
    do f = 1, skin%n
      do j = skin%start(f), skin%start(f + 1) - 1
        given(skin%to(j)) = given(skin%to(j)) + skin%part(j)*q(f)
      end do
    end do
    do d = 1, dom%ndim
      associate (wall => dom%walls(d))
        do w = 1, wall%n
          f = skin%wall(d)%a(w)
          if (f > 0) sigma(d)%a(wall%face(w), wall%line(w)) = sigma(d)%a(wall%face(w), wall%line(w)) &
                                                              + given(f)*dom%dx(d)/dom%volume
        end do
      end associate
    end do
  end subroutine share_charge
end module nagi_skin
