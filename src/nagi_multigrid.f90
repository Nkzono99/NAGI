!> Preconditioner of the field solver: one V-cycle of multigrid.
!>
!> The equations are those of nagi_poisson: every cell exchanges flux with its neighbours (g) and with
!> given potentials (wall). A coarse cell stands for up to 2 x 2 x 2 cells. Its equation is the sum of
!> theirs, with the couplings along a halved direction divided by 2, since the centres lie twice as far
!> apart. Only directions with a strong coupling are halved, so cells may be long in one direction.
!> One red-black Gauss-Seidel step before and one, in reverse order, after the coarse correction keep
!> the cycle symmetric and positive, as conjugate gradients need.
!>
!> Each rank halves its own block. Once the grid is small, every rank gets the whole of it and goes on alone.
module nagi_multigrid
  use mpi
  use nagi_base
  use nagi_domain
  implicit none
  private
  public :: multigrid_t, init_multigrid, precondition

  type :: level_t
    type(domain_t) :: dom                       ! only what fill_ghosts reads
    integer :: shade = 0                        ! colour of the first cell
    logical :: cut(3) = .false.                 ! directions halved towards the next level
    logical :: joins = .false.                  ! the next level holds the cells of all ranks
    integer :: origin(3) = 0                    ! where the cells of the level before start in this one
    real(dp), allocatable :: g(:, :, :)         ! (cell, side, d) coupling to the neighbour
    real(dp), allocatable :: inv(:)             ! 1/diagonal, 0 in cells without an equation
    real(dp), allocatable :: x(:, :, :), b(:)
  end type level_t

  type :: multigrid_t
    type(level_t), allocatable :: level(:)
    ! Cells of all ranks, block after block, and their places in the joined grid.
    integer, allocatable :: counts(:), starts(:), place(:)
    real(dp), allocatable :: mine(:), all(:)
  end type multigrid_t

  integer, parameter :: RED = 0, BLACK = 1
  integer, parameter :: MAX_LEVELS = 100
  integer, parameter :: JOIN_BELOW = 4096       ! cells of the whole grid
  integer, parameter :: THREADS_ABOVE = 1000    ! cells of a block worth sharing among threads
  integer, parameter :: LAST_STEPS = 8          ! Gauss-Seidel steps on the coarsest grid, each way

contains

  !> g(side, d, cell) couples to the neighbours, wall(d, cell) to given potentials across a face normal to d.
  subroutine init_multigrid(mg, dom, g, wall)
    type(multigrid_t), intent(out) :: mg
    type(domain_t), intent(in) :: dom
    real(dp), intent(in) :: g(:, :, :), wall(:, :)
    type(level_t), allocatable :: level(:)
    real(dp), allocatable :: w(:, :), wc(:, :), gc(:, :, :), strength(:)
    integer, allocatable :: length(:, :)        ! (coordinate, d) cells of the blocks along d
    integer :: k, d, side, c, nglob(3), ierr, off
    logical :: wide(3)
    allocate (level(MAX_LEVELS), length(0:maxval(dom%dims) - 1, 3), w(dom%ncell, 3))
    length = 0
    do d = 1, 3
      do c = 0, dom%dims(d) - 1
        call block_range(dom%nglob(d), dom%dims(d), c, off, length(c, d))
      end do
    end do
    associate (l => level(1))
      call set_grid(l, dom%n, dom)
      l%dom%dims = dom%dims
      l%shade = mod(sum(dom%off), 2)
      allocate (l%g(dom%ncell, 2, 3))
      do d = 1, 3
        do side = 1, 2
          l%g(:, side, d) = g(side, d, :)
        end do
        w(:, d) = wall(d, :)
      end do
    end associate
    do k = 1, MAX_LEVELS
      associate (l => level(k))
        call finish(l, w)
        nglob = sum(length, dim=1)
        if (product(int(nglob, i8)) <= 2**dom%ndim .and. all(l%dom%dims == 1)) exit
        ! Halve the directions whose cells couple about as strongly as any.
        strength = [(max(maxval(l%g(:, :, d)), maxval(w(:, d))), d=1, 3)]
        call MPI_Allreduce(MPI_IN_PLACE, strength, 3, MPI_DOUBLE_PRECISION, MPI_MAX, dom%comm, ierr)
        wide = nglob > 1
        l%cut = wide .and. strength >= 0.3_dp*maxval(strength, mask=wide)
        call coarsen(l, w, gc, wc)
        where (spread(l%cut, 1, size(length, 1))) length = (length + 1)/2
        nglob = sum(length, dim=1)
        ! Blocks of one cell cannot be halved again.
        l%joins = dom%nranks > 1 .and. any(l%dom%dims > 1) .and. &
                  (product(int(nglob, i8)) <= JOIN_BELOW .or. any(dom%dims > 1 .and. minimum(length, dom%dims) == 1))
      end associate
      associate (l => level(k), next => level(k + 1))
        if (l%joins) then
          call join_blocks(mg, dom, length)
          call set_grid(next, nglob, dom)
          next%dom%dims = 1
          do d = 1, 3
            next%origin(d) = sum(length(0:dom%coords(d) - 1, d))
            length(0, d) = nglob(d)
            length(1:, d) = 0
          end do
          allocate (next%g(product(nglob), 2, 3))
          deallocate (w)
          allocate (w(product(nglob), 3))
          do d = 1, 3
            do side = 1, 2
              call join(mg, dom%comm, gc(:, side, d), next%g(:, side, d))
            end do
            call join(mg, dom%comm, wc(:, d), w(:, d))
          end do
        else
          call set_grid(next, coarse_size(l), dom)
          next%dom%dims = l%dom%dims
          do d = 1, 3
            if (next%dom%dims(d) > 1) next%shade = next%shade + sum(length(0:dom%coords(d) - 1, d))
          end do
          next%shade = mod(next%shade, 2)
          call move_alloc(gc, next%g)
          call move_alloc(wc, w)
        end if
      end associate
    end do
    mg%level = level(:k)
  contains
    pure function minimum(length, dims) result(m)
      integer, intent(in) :: length(0:, :), dims(3)
      integer :: m(3), d
      do d = 1, 3
        m(d) = minval(length(0:dims(d) - 1, d))
      end do
    end function minimum
  end subroutine init_multigrid

  subroutine set_grid(l, n, dom)
    type(level_t), intent(inout) :: l
    integer, intent(in) :: n(3)
    type(domain_t), intent(in) :: dom
    l%dom%ndim = dom%ndim
    l%dom%comm = dom%comm
    l%dom%nbr = dom%nbr
    l%dom%periodic = dom%periodic
    l%dom%n = n
    l%dom%ncell = product(n)
    l%dom%nline = l%dom%ncell/n
  end subroutine set_grid

  subroutine finish(l, wall)
    type(level_t), intent(inout) :: l
    real(dp), intent(in) :: wall(:, :)
    integer :: c
    real(dp) :: diag
    associate (n => l%dom%n)
      allocate (l%x(0:n(1) + 1, 0:n(2) + 1, 0:n(3) + 1), l%b(l%dom%ncell), l%inv(l%dom%ncell))
    end associate
    l%x = 0
    l%inv = 0
    do c = 1, l%dom%ncell
      diag = sum(l%g(c, :, :)) + sum(wall(c, :))
      if (diag > 0) l%inv(c) = 1/diag
    end do
  end subroutine finish

  pure function coarse_size(l) result(n)
    type(level_t), intent(in) :: l
    integer :: n(3)
    n = merge((l%dom%n + 1)/2, l%dom%n, l%cut)
  end function coarse_size

  !> Couplings of the coarse cells of this block.
  subroutine coarsen(l, wall, gc, wc)
    type(level_t), intent(in) :: l
    real(dp), intent(in) :: wall(:, :)
    real(dp), allocatable, intent(out) :: gc(:, :, :), wc(:, :)
    integer :: n(3), nc(3), i(3), j(3), i1, i2, i3, c, cc, d
    logical :: edge(2)
    real(dp) :: scale
    n = l%dom%n
    nc = coarse_size(l)
    allocate (gc(product(nc), 2, 3), wc(product(nc), 3))
    gc = 0
    wc = 0
    c = 0
    do i3 = 1, n(3)
      do i2 = 1, n(2)
        do i1 = 1, n(1)
          c = c + 1
          i = [i1, i2, i3]
          j = merge((i + 1)/2, i, l%cut)
          cc = j(1) + nc(1)*((j(2) - 1) + nc(2)*(j(3) - 1))
          do d = 1, 3
            scale = 1
            edge = .true.
            if (l%cut(d)) then
              scale = 0.5_dp
              edge = [mod(i(d), 2) == 1, mod(i(d), 2) == 0 .or. i(d) == n(d)]
            end if
            where (edge) gc(cc, :, d) = gc(cc, :, d) + scale*l%g(c, :, d)
            wc(cc, d) = wc(cc, d) + scale*wall(c, d)
          end do
        end do
      end do
    end do
  end subroutine coarsen

  ! ---- from blocks to the whole grid ---------------------------------

  subroutine join_blocks(mg, dom, length)
    type(multigrid_t), intent(inout) :: mg
    type(domain_t), intent(in) :: dom
    integer, intent(in) :: length(0:, :)
    integer :: r, d, i1, i2, i3, k, co(3), n(3), off(3), nglob(3), ierr
    nglob = sum(length, dim=1)
    allocate (mg%counts(dom%nranks), mg%starts(dom%nranks), mg%place(product(nglob)), mg%all(product(nglob)))
    k = 0
    do r = 1, dom%nranks
      call MPI_Cart_coords(dom%comm, r - 1, 3, co, ierr)
      do d = 1, 3
        n(d) = length(co(d), d)
        off(d) = sum(length(0:co(d) - 1, d))
      end do
      mg%starts(r) = k
      mg%counts(r) = product(n)
      do i3 = off(3) + 1, off(3) + n(3)
        do i2 = off(2) + 1, off(2) + n(2)
          do i1 = off(1) + 1, off(1) + n(1)
            k = k + 1
            mg%place(k) = i1 + nglob(1)*((i2 - 1) + nglob(2)*(i3 - 1))
          end do
        end do
      end do
    end do
    allocate (mg%mine(mg%counts(dom%rank + 1)))
  end subroutine join_blocks

  subroutine join(mg, comm, mine, whole)
    type(multigrid_t), intent(inout) :: mg
    integer, intent(in) :: comm
    real(dp), contiguous, intent(in) :: mine(:)
    real(dp), contiguous, intent(inout) :: whole(:)
    integer :: k, ierr
    call MPI_Allgatherv(mine, size(mine), MPI_DOUBLE_PRECISION, mg%all, mg%counts, mg%starts, MPI_DOUBLE_PRECISION, comm, ierr)
    do k = 1, size(mg%place)
      whole(mg%place(k)) = mg%all(k)
    end do
  end subroutine join

  ! ---- the cycle -----------------------------------------------------

  !> z = B r, where B is close to the inverse of the matrix.
  subroutine precondition(mg, r, z)
    type(multigrid_t), intent(inout) :: mg
    real(dp), contiguous, intent(in) :: r(:)
    real(dp), contiguous, intent(inout) :: z(:)
    integer :: k, i, last
    last = size(mg%level)
    call copy(size(r), r, mg%level(1)%b)
    do k = 1, last - 1
      associate (l => mg%level(k), next => mg%level(k + 1))
        call relax(l, RED, from_zero=.true.)
        call relax(l, BLACK)
        call fill_ghosts(l%dom, l%x)
        if (l%joins) then
          call restrict(l, coarse_size(l), mg%mine)
          call join(mg, l%dom%comm, mg%mine, next%b)
        else
          call restrict(l, next%dom%n, next%b)
        end if
      end associate
    end do
    associate (l => mg%level(last))
      l%x = 0
      do i = 1, LAST_STEPS
        call relax(l, RED)
        call relax(l, BLACK)
      end do
      do i = 1, LAST_STEPS
        call relax(l, BLACK)
        call relax(l, RED)
      end do
    end associate
    do k = last - 1, 1, -1
      call add_correction(mg%level(k), mg%level(k + 1))
      call relax(mg%level(k), BLACK)
      call relax(mg%level(k), RED)
    end do
    associate (l => mg%level(1))
      call take_inside(l%dom%n, l%x, z)
    end associate
  end subroutine precondition

  subroutine copy(n, a, b)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n)
    real(dp), intent(out) :: b(n)
    integer :: i
    !$omp parallel do simd schedule(static) if(n > THREADS_ABOVE)
    do i = 1, n
      b(i) = a(i)
    end do
  end subroutine copy

  subroutine take_inside(n, x, z)
    integer, intent(in) :: n(3)
    real(dp), intent(in) :: x(0:n(1) + 1, 0:n(2) + 1, 0:n(3) + 1)
    real(dp), intent(out) :: z(n(1), n(2), n(3))
    integer :: i2, i3
    !$omp parallel do collapse(2) schedule(static) if(product(n) > THREADS_ABOVE)
    do i3 = 1, n(3)
      do i2 = 1, n(2)
        z(:, i2, i3) = x(1:n(1), i2, i3)
      end do
    end do
  end subroutine take_inside

  !> Solve for the cells of one colour with the others as they are. From zero, the others become 0.
  subroutine relax(l, colour, from_zero)
    type(level_t), intent(inout) :: l
    integer, intent(in) :: colour
    logical, intent(in), optional :: from_zero
    logical :: fresh
    integer :: i2, i3, c
    fresh = present(from_zero)
    if (.not. fresh) call fill_ghosts(l%dom, l%x)
    associate (n => l%dom%n)
      !$omp parallel do collapse(2) private(c) schedule(static) if(l%dom%ncell > THREADS_ABOVE)
      do i3 = 1, n(3)
        do i2 = 1, n(2)
          c = n(1)*((i2 - 1) + n(2)*(i3 - 1))
          if (fresh) then
            call start_row(n(1), modulo(colour + l%shade + i2 + i3, 2), l%b(c + 1), l%inv(c + 1), l%x(1, i2, i3))
          else
            call relax_row(n, l%dom%ndim, modulo(colour + l%shade + i2 + i3, 2), l%b(c + 1), l%inv(c + 1), &
                           l%g(c + 1, 1, 1), l%dom%ncell, l%x(0, i2 - 1, i3 - 1))
          end if
        end do
      end do
    end associate
  end subroutine relax

  pure subroutine start_row(n, odd, b, inv, x)
    integer, intent(in) :: n, odd
    real(dp), intent(in) :: b(n), inv(n)
    real(dp), intent(inout) :: x(n)
    integer :: i
    !$omp simd
    do i = 1, n
      x(i) = merge(b(i)*inv(i), 0.0_dp, iand(i, 1) == odd)
    end do
  end subroutine start_row

  !> Cells i of a row with mod(i, 2) == odd. The row is x(:, 0, 0).
  pure subroutine relax_row(n, ndim, odd, b, inv, g, ncell, x)
    integer, intent(in) :: n(3), ndim, odd, ncell
    real(dp), intent(in) :: b(n(1)), inv(n(1)), g(ncell, 2, 3)
    real(dp), intent(inout) :: x(0:n(1) + 1, -1:n(2), -1:*)
    real(dp) :: s
    integer :: i
    if (ndim < 3) then
      !$omp simd private(s)
      do i = 1, n(1)
        s = b(i) + g(i, 1, 1)*x(i - 1, 0, 0) + g(i, 2, 1)*x(i + 1, 0, 0) + g(i, 1, 2)*x(i, -1, 0) + g(i, 2, 2)*x(i, 1, 0)
        x(i, 0, 0) = merge(s*inv(i), x(i, 0, 0), iand(i, 1) == odd)
      end do
    else
      !$omp simd private(s)
      do i = 1, n(1)
        s = b(i) + g(i, 1, 1)*x(i - 1, 0, 0) + g(i, 2, 1)*x(i + 1, 0, 0) + g(i, 1, 2)*x(i, -1, 0) + g(i, 2, 2)*x(i, 1, 0) &
            + g(i, 1, 3)*x(i, 0, -1) + g(i, 2, 3)*x(i, 0, 1)
        x(i, 0, 0) = merge(s*inv(i), x(i, 0, 0), iand(i, 1) == odd)
      end do
    end if
  end subroutine relax_row

  !> What is left of the equations, summed over the cells that make a coarse cell.
  subroutine restrict(l, nc, coarse)
    type(level_t), intent(in) :: l
    integer, intent(in) :: nc(3)
    real(dp), intent(out) :: coarse(nc(1), nc(2), nc(3))
    integer :: n(3), j2, j3, i2, i3, c, w(3)
    n = l%dom%n
    w = merge(2, 1, l%cut)
    !$omp parallel do collapse(2) private(i2, i3, c) schedule(static) if(l%dom%ncell > THREADS_ABOVE)
    do j3 = 1, nc(3)
      do j2 = 1, nc(2)
        coarse(:, j2, j3) = 0
        do i3 = w(3)*(j3 - 1) + 1, min(w(3)*j3, n(3))
          do i2 = w(2)*(j2 - 1) + 1, min(w(2)*j2, n(2))
            c = n(1)*((i2 - 1) + n(2)*(i3 - 1))
            call add_row(n, w(1), nc(1), l%b(c + 1), l%inv(c + 1), l%g(c + 1, 1, 1), l%dom%ncell, l%x(0, i2 - 1, i3 - 1), &
                         coarse(1, j2, j3))
          end do
        end do
      end do
    end do
  end subroutine restrict

  pure subroutine add_row(n, w, nc, b, inv, g, ncell, x, coarse)
    integer, intent(in) :: n(3), w, nc, ncell
    real(dp), intent(in) :: b(n(1)), inv(n(1)), g(ncell, 2, 3), x(0:n(1) + 1, -1:n(2), -1:*)
    real(dp), intent(inout) :: coarse(nc)
    real(dp) :: rest(n(1) + 1)
    integer :: i
    !$omp simd
    do i = 1, n(1)
      rest(i) = 0
      if (inv(i) > 0) rest(i) = b(i) - x(i, 0, 0)/inv(i) + g(i, 1, 1)*x(i - 1, 0, 0) + g(i, 2, 1)*x(i + 1, 0, 0) &
                                + g(i, 1, 2)*x(i, -1, 0) + g(i, 2, 2)*x(i, 1, 0) &
                                + g(i, 1, 3)*x(i, 0, -1) + g(i, 2, 3)*x(i, 0, 1)
    end do
    if (w == 1) then
      coarse = coarse + rest(:nc)
    else
      rest(n(1) + 1) = 0
      !$omp simd
      do i = 1, nc
        coarse(i) = coarse(i) + rest(2*i - 1) + rest(2*i)
      end do
    end if
  end subroutine add_row

  subroutine add_correction(l, next)
    type(level_t), intent(inout) :: l
    type(level_t), intent(in) :: next
    integer :: i1, i2, i3, j2, j3, c, w(3)
    w = merge(2, 1, l%cut)
    associate (n => l%dom%n, o => next%origin)
      !$omp parallel do collapse(2) private(i1, j2, j3, c) schedule(static) if(l%dom%ncell > THREADS_ABOVE)
      do i3 = 1, n(3)
        do i2 = 1, n(2)
          c = n(1)*((i2 - 1) + n(2)*(i3 - 1))
          j2 = o(2) + (i2 - 1)/w(2) + 1
          j3 = o(3) + (i3 - 1)/w(3) + 1
          do i1 = 1, n(1)
            if (l%inv(c + i1) > 0) l%x(i1, i2, i3) = l%x(i1, i2, i3) + next%x(o(1) + (i1 - 1)/w(1) + 1, j2, j3)
          end do
        end do
      end do
    end associate
  end subroutine add_correction

end module nagi_multigrid
