!> The time loop.
!>
!> One step: half a step in space, the field, a full step in velocity, half a step in space
!> (Strang). Half steps in space that follow each other are done as one, except where output or a
!> checkpoint needs the state at the end of a step.
module nagi_simulation
  use mpi
  use nagi_base
  use nagi_config
  use nagi_domain
  use nagi_kinetic
  use nagi_poisson
  use nagi_skin
  use nagi_output
  !$ use omp_lib, only: omp_get_max_threads
  implicit none
  private
  public :: simulation_t, setup, run, report_plan, NAGI_VERSION

  character(*), parameter :: NAGI_VERSION = '0.1.0'
  integer, parameter :: T_SPACE = 1, T_FIELD = 2, T_KICK = 3, T_OUTPUT = 4, T_START = 5

  type :: simulation_t
    type(config_t) :: cfg
    type(domain_t) :: dom
    type(plasma_t), allocatable :: plasma(:)
    type(poisson_t) :: ps
    type(kick_t), allocatable :: plan(:)
    type(face_array_t) :: sigma(3)             ! charge per area kept on faces
    type(skin_t) :: skin                       ! faces that share it
    real(dp), allocatable :: q_body(:)         ! charge on each body
    real(dp), allocatable :: number0(:)        ! particles at the start
    real(dp), allocatable :: e(:, :)
    real(dp) :: field_energy = 0
    integer :: step = 0
    logical :: resumed = .false., synced = .true.
    logical :: appends = .false.               ! goes on writing the files of the interrupted run
    integer :: first_step = 0
    real(dp) :: told = 0                       ! when status.json was last written
    integer :: slot = 0
    real(dp) :: seconds(5) = 0, began = 0
    integer(i8) :: updates = 0
    ! Output (rank 0)
    type(table_t) :: history, fluxes, surfaces, steps
    type(series_t), allocatable :: fields(:), phase(:)
    type(table_t), allocatable :: phase_steps(:)
  end type simulation_t

contains

  ! ---- setup ---------------------------------------------------------

  subroutine setup(sim, cfg, resume)
    type(simulation_t), intent(inout) :: sim
    type(config_t), intent(in) :: cfg
    logical, intent(in) :: resume
    integer :: d, s, h(3)
    sim%began = wall_time()
    sim%cfg = cfg
    h = 0
    do d = 1, cfg%ndim
      h(d) = estimate_halo(max_shift(cfg, d, cfg%dt))
    end do
    call init_domain(sim%dom, cfg, h)
    allocate (sim%plasma(size(cfg%species)), sim%plan(size(cfg%species)))
    do s = 1, size(cfg%species)
      call plan_kick(sim%plan(s), cfg%species(s), cfg%b0, cfg%vdim, cfg%dt)
      call init_plasma(sim%plasma(s), s, cfg, sim%dom)
    end do
    do d = 1, 3
      allocate (sim%sigma(d)%a(0:sim%dom%n(d), sim%dom%nline(d)))
      sim%sigma(d)%a = 0
    end do
    call init_skin(sim%skin, sim%dom, cfg)
    allocate (sim%q_body(size(cfg%body)), sim%e(3, sim%dom%ncell))
    sim%q_body = 0
    sim%e = 0
    call init_poisson(sim%ps, sim%dom, cfg)
    call report_cut(sim)
    allocate (sim%number0(size(cfg%species)))
    call count_particles(sim, sim%number0)
    if (sim%dom%rank == 0) call make_directory(trim(cfg%output)//'/fields')
    if (resume) then
      call read_checkpoint(sim, trim(cfg%output)//'/checkpoint')
      sim%appends = .true.
    else if (cfg%resume_from /= '') then
      call read_checkpoint(sim, trim(cfg%resume_from)//'/checkpoint')
      sim%slot = 0
    end if
    sim%first_step = sim%step
    call open_output(sim)
  end subroutine setup

  !> How even the blocks are, and what the fullest rank holds.
  subroutine report_cut(sim)
    type(simulation_t), intent(in) :: sim
    real(dp) :: mine(2), most(2), total
    integer :: ierr, s
    mine = [real(sim%dom%nfluid, dp), 0.0_dp]
    do s = 1, size(sim%plasma)
      mine(2) = mine(2) + 8.0_dp*size(sim%plasma(s)%f, kind=i8)/2.0_dp**30
    end do
    call MPI_Allreduce(mine, most, 2, MPI_DOUBLE_PRECISION, MPI_MAX, sim%dom%comm, ierr)
    call MPI_Allreduce(mine(1), total, 1, MPI_DOUBLE_PRECISION, MPI_SUM, sim%dom%comm, ierr)
    if (sim%dom%rank /= 0 .or. sim%dom%nranks == 1) return
    write (output_unit, '(a,*(i0,:," x "))', advance='no') '  cut into ', sim%dom%dims(1:sim%dom%ndim)
    write (output_unit, '(a,f5.2,a,f9.3,a)') ' blocks; the largest has', most(1)*sim%dom%nranks/total, &
      ' times the mean number of fluid cells and holds', most(2), ' GiB of distribution'
    flush (output_unit)
  end subroutine report_cut

  subroutine count_particles(sim, n)
    type(simulation_t), intent(in) :: sim
    real(dp), intent(out) :: n(:)
    real(dp) :: a(1, sim%dom%ncell), mine(size(n))
    integer :: s, ierr
    do s = 1, size(sim%plasma)
      call moments(sim%plasma(s), sim%dom, a)
      mine(s) = sum(a)*sim%dom%volume
    end do
    call MPI_Allreduce(mine, n, size(n), MPI_DOUBLE_PRECISION, MPI_SUM, sim%dom%comm, ierr)
  end subroutine count_particles

  !> What the run will need, for --check and the start of the log.
  subroutine report_plan(cfg, nranks)
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: nranks
    integer :: d, s
    integer(i8) :: cells, nv, total
    cells = product(int(cfg%cells, i8))
    total = 0
    write (output_unit, '(a)') 'NAGI '//NAGI_VERSION//'  '//trim(cfg%title)
    write (output_unit, '(a,i0,a,i0,a,3(1x,i0))') '  ', cfg%ndim, 'D', cfg%vdim, 'V, space', cfg%cells(1:cfg%ndim)
    do s = 1, size(cfg%species)
      nv = product(int(cfg%species(s)%nv, i8))
      total = total + nv*cells
      write (output_unit, '(3a,3(1x,i0))') '  species ', trim(cfg%species(s)%name), ', velocity', cfg%species(s)%nv(1:cfg%vdim)
    end do
    do d = 1, cfg%ndim
      write (output_unit, '(a,i0,a,f8.3,a,i0)') '  x', d, ': fastest value travels', max_shift(cfg, d, cfg%dt), &
        ' cells per step, ghost cells ', estimate_halo(max_shift(cfg, d, cfg%dt))
    end do
    write (output_unit, '(a,es10.3,a,f10.3,a,i0,a)') '  phase-space cells', real(total, dp), ', distribution', &
      8.0_dp*total/2.0_dp**30, ' GiB in all, ', cfg%steps, ' steps'
    write (output_unit, '(a,i0,a,f10.3,a)') '  on ', nranks, ' MPI ranks:', 8.0_dp*total/2.0_dp**30/nranks, &
      ' GiB per rank, before the ghost buffers'
    flush (output_unit)
  end subroutine report_plan

  ! ---- time loop -----------------------------------------------------

  subroutine run(sim)
    type(simulation_t), intent(inout) :: sim
    integer :: n, ierr
    logical :: due, stopping, tell
    real(dp) :: t0
    associate (cfg => sim%cfg)
      call write_status(sim, 'running')
      if (.not. sim%resumed) then
        call update_field(sim)
        call write_output(sim, .true.)
      end if
      ! Ranks that started late are waited for here, not in the first step.
      call MPI_Barrier(sim%dom%comm, ierr)
      sim%seconds = 0
      sim%seconds(T_START) = wall_time() - sim%began
      stopping = .false.
      do n = sim%step + 1, cfg%steps
        call move_space(sim, merge(0.5_dp, 1.0_dp, sim%synced)*cfg%dt, mod(n, 2) == 0)
        call update_field(sim)
        call move_velocity(sim)
        sim%step = n
        sim%synced = .false.
        if (cfg%walltime > 0) then
          stopping = wall_time() - sim%began > cfg%walltime
          call MPI_Bcast(stopping, 1, MPI_LOGICAL, 0, sim%dom%comm, ierr)
        end if
        due = output_due(sim, n) .or. n == cfg%steps .or. stopping
        if (due) then
          call move_space(sim, 0.5_dp*cfg%dt, mod(n, 2) == 1)
          sim%synced = .true.
          call update_field(sim)
          t0 = wall_time()
          call write_output(sim, n == cfg%steps)
          if (is_due(cfg%checkpoint_every, n) .or. stopping .or. (cfg%checkpoint_every > 0 .and. n == cfg%steps)) &
            call write_checkpoint(sim)
          sim%seconds(T_OUTPUT) = sim%seconds(T_OUTPUT) + wall_time() - t0
          tell = wall_time() - sim%told > 30
          call MPI_Bcast(tell, 1, MPI_LOGICAL, 0, sim%dom%comm, ierr)
          if (tell) call write_status(sim, 'running')
        end if
        if (stopping .and. n < cfg%steps) then
          call write_status(sim, 'stopped')
          return
        end if
      end do
      call write_status(sim, 'completed')
    end associate
  end subroutine run

  pure logical function is_due(every, n)
    integer, intent(in) :: every, n
    is_due = .false.
    if (every > 0) is_due = mod(n, every) == 0
  end function is_due

  pure logical function output_due(sim, n)
    type(simulation_t), intent(in) :: sim
    integer, intent(in) :: n
    integer :: i
    associate (c => sim%cfg)
      output_due = is_due(c%history_every, n) .or. is_due(c%fields_every, n) .or. is_due(c%distribution_every, n) &
                   .or. is_due(c%checkpoint_every, n)
      do i = 1, size(c%phase)
        output_due = output_due .or. is_due(c%phase(i)%every, n)
      end do
    end associate
  end function output_due

  subroutine move_space(sim, dt, reverse)
    type(simulation_t), intent(inout) :: sim
    real(dp), intent(in) :: dt
    logical, intent(in) :: reverse
    real(dp), allocatable :: charge(:, :), q(:), total(:)
    integer :: k, d, s, w, b, ierr
    real(dp) :: t0
    logical :: kept
    t0 = wall_time()
    allocate (q(size(sim%q_body)), total(size(sim%q_body)))
    do k = 1, sim%dom%ndim
      d = merge(sim%dom%ndim + 1 - k, k, reverse)
      allocate (charge(0:sim%dom%n(d), sim%dom%nline(d)))
      charge = 0
      do s = 1, size(sim%plasma)
        call sweep_space(sim%plasma(s), sim%dom, d, dt, charge, count=k == sim%dom%ndim)
        sim%updates = sim%updates + int(sim%plasma(s)%nv, i8)*sim%dom%nfluid
      end do
      ! Charge that landed: on a conductor it joins the body, on an insulator it stays on the face,
      ! on a face with a given potential or field it leaves through the circuit.
      kept = .false.
      do s = 1, 2
        kept = kept .or. sim%cfg%face(s, d)%field == F_FLOATING
      end do
      kept = kept .or. any(sim%cfg%body%material == M_INSULATOR)
      q = 0
      associate (wall => sim%dom%walls(d))
        do w = 1, wall%n
          if (.not. wall%owned(w)) cycle
          b = wall%surface(w) - 6
          if (b > 0) q(b) = q(b) + charge(wall%face(w), wall%line(w))*sim%dom%volume/sim%dom%dx(d)
          if (.not. keeps_charge(sim%cfg, wall%surface(w))) charge(wall%face(w), wall%line(w)) = 0
        end do
      end associate
      if (size(q) > 0) then
        call MPI_Allreduce(q, total, size(q), MPI_DOUBLE_PRECISION, MPI_SUM, sim%dom%comm, ierr)
        sim%q_body = sim%q_body + total
      end if
      if (kept) then
        call take_charge(sim%skin, sim%dom, d, charge)
        call sync_faces(sim%dom, d, charge)
        sim%sigma(d)%a = sim%sigma(d)%a + charge
      end if
      deallocate (charge)
    end do
    call share_charge(sim%skin, sim%dom, sim%sigma)
    sim%seconds(T_SPACE) = sim%seconds(T_SPACE) + wall_time() - t0
  end subroutine move_space

  subroutine charge_density(sim, rho)
    type(simulation_t), intent(in) :: sim
    real(dp), intent(out) :: rho(:)
    real(dp) :: a(1, sim%dom%ncell)
    integer :: s
    rho = merge(sim%cfg%background, 0.0_dp, sim%ps%body == 0)
    do s = 1, size(sim%plasma)
      if (sim%plasma(s)%counted) then
        rho = rho + sim%plasma(s)%cfg%q*sim%plasma(s)%density
      else
        call moments(sim%plasma(s), sim%dom, a)
        rho = rho + sim%plasma(s)%cfg%q*a(1, :)
      end if
    end do
  end subroutine charge_density

  subroutine update_field(sim)
    type(simulation_t), intent(inout) :: sim
    real(dp) :: rho(sim%dom%ncell), t0
    t0 = wall_time()
    call charge_density(sim, rho)
    call solve_field(sim%ps, sim%dom, rho, sim%sigma, sim%q_body, sim%e, sim%field_energy)
    if (sim%field_energy /= sim%field_energy) call fatal('the field is not a number at step '//itoa(sim%step))
    sim%seconds(T_FIELD) = sim%seconds(T_FIELD) + wall_time() - t0
  end subroutine update_field

  subroutine move_velocity(sim)
    type(simulation_t), intent(inout) :: sim
    real(dp) :: e(3, sim%dom%ncell), t0
    integer :: s, c
    t0 = wall_time()
    do c = 1, sim%dom%ncell
      e(:, c) = sim%e(:, c) + sim%cfg%e0
    end do
    do s = 1, size(sim%plasma)
      call kick(sim%plasma(s), sim%dom, sim%plan(s), e, sim%cfg%b0)
      sim%updates = sim%updates + int(sim%plasma(s)%nv, i8)*sim%dom%nfluid*sim%plan(s)%n
    end do
    sim%seconds(T_KICK) = sim%seconds(T_KICK) + wall_time() - t0
  end subroutine move_velocity

  ! ---- output --------------------------------------------------------

  subroutine open_output(sim)
    type(simulation_t), intent(inout) :: sim
    character(:), allocatable :: head, dir, n
    character(NAME_LEN), allocatable :: names(:)
    integer :: s, i, last, unit
    integer, allocatable :: shape(:)
    dir = trim(sim%cfg%output)
    allocate (sim%fields(0), sim%phase(size(sim%cfg%phase)), sim%phase_steps(size(sim%cfg%phase)))
    names = field_names(sim%cfg)
    if (sim%dom%rank /= 0) return
    last = merge(sim%step, -1, sim%appends)
    call copy_text(trim(sim%cfg%path), dir//'/input.toml')
    call write_meta(sim, names)
    open (newunit=unit, file=dir//'/solid.npy', access='stream', form='unformatted', status='replace')
    write (unit) solid_header(sim%dom%nglob), sim%dom%solid
    close (unit)
    head = 'step,time,field_energy,kinetic_energy,phi_min,phi_max,poisson_iterations'
    do s = 1, size(sim%plasma)
      n = trim(sim%plasma(s)%cfg%name)
      head = head//',number_'//n//',p1_'//n//',p2_'//n//',p3_'//n//',kinetic_'//n//',l2_'//n//',lost_'//n
    end do
    call open_table(sim%history, dir//'/history.csv', head, last)
    call open_table(sim%fluxes, dir//'/fluxes.csv', 'step,time,surface,species,absorbed,emitted', last)
    call open_table(sim%surfaces, dir//'/surfaces.csv', 'step,time,surface,potential,charge', last)
    if (sim%cfg%fields_every > 0) then
      call open_table(sim%steps, dir//'/fields/steps.csv', 'step,time', last)
      deallocate (sim%fields)
      allocate (sim%fields(size(names)))
      do i = 1, size(names)
        call open_series(sim%fields(i), dir//'/fields/'//trim(names(i))//'.npy', sim%dom%nglob(1:sim%dom%ndim), &
                         sim%steps%rows)
      end do
    end if
    if (size(sim%phase) > 0) call make_directory(dir//'/phase')
    do i = 1, size(sim%phase)
      associate (ph => sim%cfg%phase(i))
        call open_table(sim%phase_steps(i), dir//'/phase/'//trim(ph%name)//'.csv', 'step,time', last)
        shape = phase_shape(sim, i)
        call open_series(sim%phase(i), dir//'/phase/'//trim(ph%name)//'.npy', shape, sim%phase_steps(i)%rows)
      end associate
    end do
    if (sim%cfg%distribution_every > 0) call make_directory(dir//'/distribution')
  end subroutine open_output

  function solid_header(n) result(h)
    integer, intent(in) :: n(3)
    character(128) :: h
    character(:), allocatable :: d
    d = "{'descr': '|i1', 'fortran_order': True, 'shape': ("//itoa(n(1))//', '//itoa(n(2))//', '//itoa(n(3))//'), }'
    h = achar(147)//'NUMPY'//achar(1)//achar(0)//achar(118)//achar(0)//d
    h(128:128) = new_line('a')
  end function solid_header

  subroutine copy_text(from, to)
    character(*), intent(in) :: from, to
    integer :: a, b, n, stat
    character(:), allocatable :: text
    open (newunit=a, file=from, access='stream', form='unformatted', status='old', action='read', iostat=stat)
    if (stat /= 0) return
    inquire (unit=a, size=n)
    allocate (character(n) :: text)
    read (a) text
    close (a)
    open (newunit=b, file=to, access='stream', form='unformatted', status='replace', iostat=stat)
    if (stat /= 0) call fatal('cannot write '//to)
    write (b) text
    close (b)
  end subroutine copy_text

  function field_names(cfg) result(names)
    type(config_t), intent(in) :: cfg
    character(NAME_LEN + 4), allocatable :: work(:)
    character(NAME_LEN), allocatable :: names(:)
    integer :: s, d
    work = [character(NAME_LEN + 4) :: 'phi', 'rho']
    do d = 1, cfg%ndim
      work = [character(NAME_LEN + 4) :: work, 'e'//itoa(d)]
    end do
    do s = 1, size(cfg%species)
      work = [character(NAME_LEN + 4) :: work, 'n_'//trim(cfg%species(s)%name)]
      do d = 1, cfg%vdim
        work = [character(NAME_LEN + 4) :: work, 'g'//itoa(d)//'_'//trim(cfg%species(s)%name)]
      end do
      do d = 1, cfg%vdim
        work = [character(NAME_LEN + 4) :: work, 'w'//itoa(d)//'_'//trim(cfg%species(s)%name)]
      end do
    end do
    names = work
  end function field_names

  subroutine write_output(sim, final)
    type(simulation_t), intent(inout) :: sim
    logical, intent(in) :: final
    integer :: i
    associate (c => sim%cfg, n => sim%step)
      if (c%history_every > 0 .and. (is_due(c%history_every, n) .or. final)) call write_history(sim)
      if (c%fields_every > 0 .and. (is_due(c%fields_every, n) .or. final)) call write_fields(sim)
      do i = 1, size(c%phase)
        if (is_due(c%phase(i)%every, n) .or. final) call write_phase(sim, i)
      end do
      if (c%distribution_every > 0 .and. (is_due(c%distribution_every, n) .or. final)) then
        do i = 1, size(sim%plasma)
          call write_cells(sim%dom, trim(c%output)//'/distribution/'//trim(sim%plasma(i)%cfg%name)//'_'// &
                           step_name(n)//'.npy', sim%plasma(i)%cfg%nv, sim%plasma(i)%f, sim%dom%slot, .true.)
        end do
      end if
    end associate
  end subroutine write_output

  pure function step_name(n) result(s)
    integer, intent(in) :: n
    character(8) :: s
    write (s, '(i8.8)') n
  end function step_name

  subroutine write_history(sim)
    type(simulation_t), intent(inout) :: sim
    real(dp) :: a(NMOMENT, sim%dom%ncell), mine(NMOMENT), all_(NMOMENT, size(sim%plasma)), kinetic, lost, range(2), r2(2)
    real(dp) :: flux(2, 6 + size(sim%cfg%body), size(sim%plasma)), total(2, 6 + size(sim%cfg%body), size(sim%plasma))
    real(dp) :: volt(2, 6 + size(sim%cfg%body))
    character(:), allocatable :: row, stamp
    integer :: s, k, ierr
    do s = 1, size(sim%plasma)
      call moments(sim%plasma(s), sim%dom, a)
      do k = 1, NMOMENT
        mine(k) = sum(a(k, :))*sim%dom%volume
      end do
      call MPI_Reduce(mine, all_(:, s), NMOMENT, MPI_DOUBLE_PRECISION, MPI_SUM, 0, sim%dom%comm, ierr)
      flux(1, :, s) = sim%plasma(s)%absorbed
      flux(2, :, s) = sim%plasma(s)%emitted
    end do
    call MPI_Reduce(flux, total, size(flux), MPI_DOUBLE_PRECISION, MPI_SUM, 0, sim%dom%comm, ierr)
    range = [maxval(-sim%ps%phi), maxval(sim%ps%phi)]
    call MPI_Reduce(range, r2, 2, MPI_DOUBLE_PRECISION, MPI_MAX, 0, sim%dom%comm, ierr)
    call surface_state(sim, volt)
    if (sim%dom%rank /= 0) return
    stamp = num(sim%step)//','//num(sim%step*sim%cfg%dt)
    kinetic = 0
    do s = 1, size(sim%plasma)
      kinetic = kinetic + 0.5_dp*sim%plasma(s)%cfg%m*sum(all_(5:7, s))
    end do
    row = stamp//','//num(sim%field_energy)//','//num(kinetic)//','//num(-r2(1))//','//num(r2(2))//','//num(sim%ps%iterations)
    do s = 1, size(sim%plasma)
      associate (m => sim%plasma(s)%cfg%m)
        ! Particles that left through the ends of the velocity grid.
        lost = sim%number0(s) + sum(total(2, :, s)) - sum(total(1, :, s)) - all_(1, s)
        row = row//','//num(all_(1, s))//','//num(m*all_(2, s))//','//num(m*all_(3, s))//','//num(m*all_(4, s))//',' &
              //num(0.5_dp*m*sum(all_(5:7, s)))//','//num(all_(8, s))//','//num(lost)
      end associate
    end do
    call add_row(sim%history, row)
    do k = 1, size(volt, 2)
      if (.not. is_surface(sim%cfg, k)) cycle
      call add_row(sim%surfaces, stamp//','//trim(surface_name(sim%cfg, k))//','//num(volt(1, k))//','//num(volt(2, k)))
      do s = 1, size(sim%plasma)
        call add_row(sim%fluxes, stamp//','//trim(surface_name(sim%cfg, k))//','//trim(sim%plasma(s)%cfg%name)//',' &
                     //num(total(1, k, s))//','//num(total(2, k, s)))
      end do
    end do
    call flush_table(sim%history)
    call flush_table(sim%surfaces)
    call flush_table(sim%fluxes)
  end subroutine write_history

  !> Bodies, and domain faces that particles cross.
  pure logical function is_surface(cfg, k)
    type(config_t), intent(in) :: cfg
    integer, intent(in) :: k
    is_surface = k > 6
    if (k <= 6) then
      associate (f => cfg%face(2 - mod(k, 2), (k + 1)/2))
        is_surface = f%particles == P_RESERVOIR .or. f%particles == P_ABSORB
      end associate
    end if
  end function is_surface

  !> Mean potential of each surface where it meets the plasma, and its charge.
  subroutine surface_state(sim, volt)
    type(simulation_t), intent(in) :: sim
    real(dp), intent(out) :: volt(:, :)
    real(dp) :: mine(3, size(volt, 2)), total(3, size(volt, 2)), area, half
    integer :: d, w, s, c, ierr
    mine = 0
    do d = 1, sim%dom%ndim
      area = sim%dom%volume/sim%dom%dx(d)
      half = 0.5_dp*sim%dom%dx(d)
      associate (wall => sim%dom%walls(d))
        do w = 1, wall%n
          if (.not. wall%owned(w)) cycle
          s = wall%surface(w)
          c = sim%dom%line0(wall%line(w), d) + (wall%face(w) + merge(1, 0, wall%normal(w) > 0) - 1)*sim%dom%stride(d)
          mine(1, s) = mine(1, s) + area
          mine(2, s) = mine(2, s) + area*(sim%ps%phi(c) + wall%normal(w)*half*sim%ps%face_e(merge(1, 2, wall%normal(w) > 0), d, c))
          mine(3, s) = mine(3, s) + area*sim%sigma(d)%a(wall%face(w), wall%line(w))
        end do
      end associate
    end do
    total = 0                              ! stays so on every rank but 0
    call MPI_Reduce(mine, total, size(mine), MPI_DOUBLE_PRECISION, MPI_SUM, 0, sim%dom%comm, ierr)
    volt(1, :) = total(2, :)/max(total(1, :), tiny(1.0_dp))
    volt(2, :) = total(3, :)
    do s = 1, size(sim%cfg%body)
      if (sim%cfg%body(s)%material == M_CONDUCTOR) &
        volt(:, 6 + s) = [sim%ps%v(s), charge_on(sim%ps, sim%dom, s, sim%ps%v(s), sim%ps%phi)]
    end do
  end subroutine surface_state

  subroutine write_fields(sim)
    type(simulation_t), intent(inout) :: sim
    real(dp) :: a(NMOMENT, sim%dom%ncell), rho(sim%dom%ncell)
    real(dp), allocatable :: whole(:, :, :)
    integer :: s, d, k
    if (sim%dom%rank == 0) then
      allocate (whole(sim%dom%nglob(1), sim%dom%nglob(2), sim%dom%nglob(3)))
      call add_row(sim%steps, num(sim%step)//','//num(sim%step*sim%cfg%dt))
    else
      allocate (whole(1, 1, 1))
    end if
    k = 0
    call put(sim%ps%phi)
    call charge_density(sim, rho)
    call put(rho)
    do d = 1, sim%dom%ndim
      rho = sim%e(d, :)
      call put(rho)
    end do
    do s = 1, size(sim%plasma)
      call moments(sim%plasma(s), sim%dom, a)
      rho = a(1, :)
      call put(rho)
      do d = 1, sim%cfg%vdim
        rho = a(1 + d, :)
        call put(rho)
      end do
      do d = 1, sim%cfg%vdim
        rho = a(4 + d, :)
        call put(rho)
      end do
    end do
    if (sim%dom%rank == 0) call flush_table(sim%steps)
  contains
    subroutine put(x)
      real(dp), intent(in) :: x(:)
      k = k + 1
      call gather_cells(sim%dom, x, whole)
      if (sim%dom%rank == 0) call append_series(sim%fields(k), reshape(whole, [size(whole)]))
    end subroutine put
  end subroutine write_fields

  !> Sizes in the order x1 x2 x3 v1 v2 v3, 1 for axes summed over.
  function phase_shape(sim, i) result(n)
    type(simulation_t), intent(in) :: sim
    integer, intent(in) :: i
    integer :: n(6)
    associate (ph => sim%cfg%phase(i))
      n = [sim%dom%nglob, sim%plasma(ph%species)%cfg%nv]
      where (.not. [ph%keep(4:6), ph%keep(1:3)]) n = 1
      if (product(int(n, i8)) > 2_i8**28) call input_error('phase output '//trim(ph%name)//' is too large; keep fewer axes')
    end associate
  end function phase_shape

  !> f integrated over the velocities and averaged over the lengths that are not kept.
  subroutine write_phase(sim, i)
    type(simulation_t), intent(inout) :: sim
    integer, intent(in) :: i
    real(dp), allocatable :: a(:), total(:)
    integer :: n(6), step(6), c, l, iv, at, atx, k(3), j(3), ierr, d
    real(dp) :: scale
    associate (p => sim%plasma(sim%cfg%phase(i)%species), dom => sim%dom)
      n = phase_shape(sim, i)
      step(1) = 1
      do d = 2, 6
        step(d) = step(d - 1)*n(d - 1)
      end do
      where (n == 1) step = 0
      allocate (a(product(n)))
      allocate (total(merge(size(a), 1, dom%rank == 0)))
      a = 0
      scale = 1
      do d = 1, 3
        if (n(d) == 1) scale = scale/dom%nglob(d)
        if (n(d + 3) == 1) scale = scale*p%cfg%dv(d)
      end do
      do l = 1, dom%nfluid
        c = dom%order(l)
        k = dom%off + [mod(c - 1, dom%n(1)), mod((c - 1)/dom%n(1), dom%n(2)), (c - 1)/(dom%n(1)*dom%n(2))]
        atx = 1 + sum(k*step(1:3))
        do iv = 1, p%nv
          j = [mod(iv - 1, p%cfg%nv(1)), mod((iv - 1)/p%cfg%nv(1), p%cfg%nv(2)), (iv - 1)/(p%cfg%nv(1)*p%cfg%nv(2))]
          at = atx + sum(j*step(4:6))
          a(at) = a(at) + p%f(iv, l)
        end do
      end do
      a = a*scale
      call MPI_Reduce(a, total, size(a), MPI_DOUBLE_PRECISION, MPI_SUM, 0, dom%comm, ierr)
      if (dom%rank /= 0) return
      call append_series(sim%phase(i), total)
      call add_row(sim%phase_steps(i), num(sim%step)//','//num(sim%step*sim%cfg%dt))
      call flush_table(sim%phase_steps(i))
    end associate
  end subroutine write_phase

  function int_list(a) result(s)
    integer, intent(in) :: a(:)
    character(:), allocatable :: s
    integer :: i
    s = '['
    do i = 1, size(a)
      if (i > 1) s = s//', '
      s = s//num(a(i))
    end do
    s = s//']'
  end function int_list

  function real_list(a) result(s)
    real(dp), intent(in) :: a(:)
    character(:), allocatable :: s
    integer :: i
    s = '['
    do i = 1, size(a)
      if (i > 1) s = s//', '
      s = s//num(a(i))
    end do
    s = s//']'
  end function real_list

  subroutine write_meta(sim, names)
    type(simulation_t), intent(in) :: sim
    character(*), intent(in) :: names(:)
    integer :: u, s, i, threads
    character(1) :: comma
    threads = 1
    !$ threads = omp_get_max_threads()
    open (newunit=u, file=trim(sim%cfg%output)//'/run.json', status='replace', action='write', recl=8192)
    associate (c => sim%cfg, dom => sim%dom)
      write (u, '(a)') '{'
      write (u, '(a)') '  "nagi": "'//NAGI_VERSION//'",'
      write (u, '(a)') '  "title": '//json_text(c%title)//','
      write (u, '(a)') '  "units": {"name": "'//trim(c%units%name)//'", "e": '//num(c%units%e)//', "me": '//num(c%units%me) &
        //', "eps0": '//num(c%units%eps0)//', "temperature": '//num(c%units%kt)//'},'
      write (u, '(a)') '  "ranks": '//int_list(dom%dims)//', "threads": '//num(threads)//','
      write (u, '(a)', advance='no') '  "borders": ['
      do i = 1, dom%ndim
        write (u, '(a)', advance='no') trim(merge(', ', '  ', i > 1))//int_list(dom%border(0:dom%dims(i), i))
      end do
      write (u, '(a)') '],'
      write (u, '(a)') '  "dt": '//num(c%dt)//', "steps": '//num(c%steps)//','
      write (u, '(a)') '  "cells": '//int_list(c%cells(1:c%ndim))//','
      write (u, '(a)') '  "lower": '//real_list(c%lower(1:c%ndim))//','
      write (u, '(a)') '  "upper": '//real_list(c%upper(1:c%ndim))//','
      write (u, '(a)') '  "species": ['
      do s = 1, size(c%species)
        comma = merge(',', ' ', s < size(c%species))
        associate (p => c%species(s))
          write (u, '(a)') '    {"name": '//json_text(p%name)//', "charge": '//num(p%q)//', "mass": '//num(p%m) &
            //', "cells": '//int_list(p%nv(1:c%vdim))//', "lower": '//real_list(p%vlo(1:c%vdim))//', "upper": ' &
            //real_list(p%vhi(1:c%vdim))//'}'//comma
        end associate
      end do
      write (u, '(a)') '  ],'
      write (u, '(a)', advance='no') '  "bodies": ['
      do s = 1, size(c%body)
        if (s > 1) write (u, '(a)', advance='no') ', '
        write (u, '(a)', advance='no') json_text(c%body(s)%name)
      end do
      write (u, '(a)') '],'
      write (u, '(a)', advance='no') '  "fields": ['
      do i = 1, size(names)
        if (i > 1) write (u, '(a)', advance='no') ', '
        write (u, '(a)', advance='no') json_text(names(i))
      end do
      write (u, '(a)') '],'
      write (u, '(a)') '  "phase": ['
      do i = 1, size(c%phase)
        comma = merge(',', ' ', i < size(c%phase))
        write (u, '(a)') '    {"name": '//json_text(c%phase(i)%name)//', "species": ' &
          //json_text(c%species(c%phase(i)%species)%name)//', "axes": '//axes_list(c%phase(i)%keep)//'}'//comma
      end do
      write (u, '(a)') '  ]'
      write (u, '(a)') '}'
    end associate
    close (u)
  end subroutine write_meta

  function axes_list(keep) result(s)
    logical, intent(in) :: keep(6)
    character(:), allocatable :: s
    integer :: k, j
    character(2), parameter :: axis(6) = ['v1', 'v2', 'v3', 'x1', 'x2', 'x3']
    s = '['
    do k = 4, 9
      j = mod(k - 1, 6) + 1
      if (.not. keep(j)) cycle
      if (len(s) > 1) s = s//', '
      s = s//'"'//axis(j)//'"'
    end do
    s = s//']'
  end function axes_list

  !> status.json: the last word on whether a run finished, written after everything else.
  subroutine write_status(sim, state)
    type(simulation_t), intent(inout) :: sim
    character(*), intent(in) :: state
    real(dp) :: seconds(6), slowest(6)
    character(1), parameter :: nl = new_line('a')
    integer(i8) :: updates
    integer :: ierr
    sim%told = wall_time()
    if (state /= 'running' .and. sim%dom%rank == 0) then
      call finish_writing()
      sim%seconds(T_OUTPUT) = sim%seconds(T_OUTPUT) + wall_time() - sim%told
    end if
    seconds = [sim%seconds, wall_time() - sim%began]
    call MPI_Reduce(seconds, slowest, 6, MPI_DOUBLE_PRECISION, MPI_MAX, 0, sim%dom%comm, ierr)
    call MPI_Reduce(sim%updates, updates, 1, MPI_INTEGER8, MPI_SUM, 0, sim%dom%comm, ierr)
    if (sim%dom%rank /= 0) return
    call replace_text(trim(sim%cfg%output)//'/status.json', &
      '{'//nl//'  "status": "'//state//'",'//nl &
      //'  "first_step": '//num(sim%first_step)//', "step": '//num(sim%step)//', "steps": '//num(sim%cfg%steps) &
      //', "time": '//num(sim%step*sim%cfg%dt)//','//nl &
      //'  "seconds": {"start": '//num(slowest(T_START))//', "space": '//num(slowest(T_SPACE)) &
      //', "field": '//num(slowest(T_FIELD))//', "velocity": '//num(slowest(T_KICK))//', "output": '//num(slowest(T_OUTPUT)) &
      //', "total": '//num(slowest(6))//'},'//nl &
      //'  "cell_updates_per_second": '//num(updates/max(slowest(T_SPACE) + slowest(T_KICK), 1.0e-9_dp))//nl//'}'//nl)
    if (state == 'running') return
    call finish_writing()
    write (output_unit, '(a,i0,a,i0,a)') 'nagi-sim: '//state//' at step ', sim%step, ' of ', sim%cfg%steps, '.'
    write (output_unit, '(a,f10.2,a,5(a,f10.2))') '  wall time', slowest(6), ' s:', ' start', slowest(T_START), ' space', &
      slowest(T_SPACE), ' velocity', slowest(T_KICK), ' field', slowest(T_FIELD), ' output', slowest(T_OUTPUT)
    write (output_unit, '(a,f10.1,a)') '  one-dimensional shifts', &
      updates/max(slowest(T_SPACE) + slowest(T_KICK), 1.0e-9_dp)*1.0e-6_dp, ' million cells per second'
  end subroutine write_status

  ! ---- checkpoints ---------------------------------------------------

  !> Two slots take turns, so one complete checkpoint always exists. state.txt goes last.
  subroutine write_checkpoint(sim)
    type(simulation_t), intent(inout) :: sim
    character(:), allocatable :: dir
    real(dp), allocatable :: cells(:, :)
    integer :: s, d, c, u, ierr, n, stat
    real(dp) :: flux(2, 6 + size(sim%cfg%body), size(sim%plasma)), total(2, 6 + size(sim%cfg%body), size(sim%plasma))
    logical :: there
    sim%slot = 3 - max(sim%slot, 1)
    dir = trim(sim%cfg%output)//'/checkpoint/'//merge('a', 'b', sim%slot == 1)
    if (sim%dom%rank == 0) then
      call make_directory(dir)
      inquire (file=dir//'/state.txt', exist=there)
      if (there) then
        open (newunit=u, file=dir//'/state.txt', status='old')
        close (u, status='delete')
      end if
    end if
    call MPI_Barrier(sim%dom%comm, ierr)
    n = 4 + 2*sim%dom%ndim
    allocate (cells(n, sim%dom%ncell))
    cells = 0
    cells(1, :) = sim%ps%phi
    cells(2, :) = sim%ps%before
    if (allocated(sim%ps%base)) then
      cells(3, :) = sim%ps%base
      cells(4, :) = sim%ps%base_before
    end if
    do d = 1, sim%dom%ndim
      do s = 1, sim%dom%nline(d)
        do c = 1, sim%dom%n(d)
          u = sim%dom%line0(s, d) + (c - 1)*sim%dom%stride(d)
          cells(3 + 2*d, u) = sim%sigma(d)%a(c - 1, s)
          cells(4 + 2*d, u) = sim%sigma(d)%a(c, s)
        end do
      end do
    end do
    call write_cells(sim%dom, dir//'/cells.npy', [n], cells, [(c, c=1, sim%dom%ncell)], .false.)
    do s = 1, size(sim%plasma)
      call write_cells(sim%dom, dir//'/f_'//trim(sim%plasma(s)%cfg%name)//'.npy', sim%plasma(s)%cfg%nv, sim%plasma(s)%f, &
                       sim%dom%slot, .false.)
      flux(1, :, s) = sim%plasma(s)%absorbed
      flux(2, :, s) = sim%plasma(s)%emitted
    end do
    call MPI_Reduce(flux, total, size(flux), MPI_DOUBLE_PRECISION, MPI_SUM, 0, sim%dom%comm, ierr)
    if (sim%dom%rank == 0) then
      ! A run that goes on from here finds the tables and the series complete up to this step.
      call finish_writing()
      open (newunit=u, file=dir//'/state.txt', status='replace', action='write', iostat=stat, recl=8192)
      if (stat /= 0) call fatal('cannot write '//dir//'/state.txt')
      write (u, '(a)') 'nagi checkpoint 1'
      write (u, *) sim%step, size(sim%plasma), size(sim%cfg%body), sim%dom%nglob
      write (u, '(*(es25.16e3))') sim%number0
      write (u, '(*(es25.16e3))') [sim%q_body, sim%ps%v]
      write (u, '(*(es25.16e3))') total
      write (u, '(a)') 'end'
      close (u)
    end if
    call MPI_Barrier(sim%dom%comm, ierr)
  end subroutine write_checkpoint

  !> The newer complete slot in `base`.
  subroutine read_checkpoint(sim, base)
    type(simulation_t), intent(inout) :: sim
    character(*), intent(in) :: base
    character(:), allocatable :: dir
    character(32) :: line
    real(dp), allocatable :: cells(:, :), qv(:)
    real(dp) :: total(2, 6 + size(sim%cfg%body), size(sim%plasma))
    integer :: slot, best, step, u, stat, k(5), n, s, d, c
    best = 0
    sim%step = -1
    do slot = 1, 2
      dir = base//'/'//merge('a', 'b', slot == 1)
      open (newunit=u, file=dir//'/state.txt', status='old', action='read', iostat=stat)
      if (stat /= 0) cycle
      read (u, '(a)', iostat=stat) line
      if (stat == 0) read (u, *, iostat=stat) step
      close (u)
      if (stat == 0 .and. step > sim%step) then
        best = slot
        sim%step = step
      end if
    end do
    if (best == 0) call input_error('no complete checkpoint in '//base)
    sim%slot = best
    dir = base//'/'//merge('a', 'b', best == 1)
    open (newunit=u, file=dir//'/state.txt', status='old', action='read', recl=8192)
    read (u, '(a)') line
    read (u, *) step, k
    if (any(k /= [size(sim%plasma), size(sim%cfg%body), sim%dom%nglob])) &
      call input_error('the checkpoint has other species, bodies or cells than the input file')
    allocate (qv(2*size(sim%cfg%body) + 1))
    read (u, *) sim%number0
    read (u, *) qv
    read (u, *) total
    close (u)
    sim%q_body = qv(1:size(sim%q_body))
    ! Potentials given in the input win over the stored ones.
    if (size(sim%ps%float) > 0) sim%ps%v(sim%ps%float) = qv(size(sim%q_body) + 1 + sim%ps%float)
    n = 4 + 2*sim%dom%ndim
    allocate (cells(n, sim%dom%ncell))
    call read_cells(sim%dom, dir//'/cells.npy', [n], cells, [(c, c=1, sim%dom%ncell)])
    sim%ps%phi = cells(1, :)
    sim%ps%before = cells(2, :)
    if (allocated(sim%ps%base)) then
      sim%ps%base = cells(3, :)
      sim%ps%base_before = cells(4, :)
    end if
    sim%ps%warm = .true.
    do d = 1, sim%dom%ndim
      do s = 1, sim%dom%nline(d)
        do c = 1, sim%dom%n(d)
          u = sim%dom%line0(s, d) + (c - 1)*sim%dom%stride(d)
          sim%sigma(d)%a(c - 1, s) = cells(3 + 2*d, u)
          sim%sigma(d)%a(c, s) = cells(4 + 2*d, u)
        end do
      end do
    end do
    do s = 1, size(sim%plasma)
      call read_cells(sim%dom, dir//'/f_'//trim(sim%plasma(s)%cfg%name)//'.npy', sim%plasma(s)%cfg%nv, sim%plasma(s)%f, &
                      sim%dom%slot)
      sim%plasma(s)%f(:, sim%dom%nfluid + 1) = 0
      sim%plasma(s)%absorbed = 0
      sim%plasma(s)%emitted = 0
      if (sim%dom%rank == 0) then
        sim%plasma(s)%absorbed = total(1, :, s)
        sim%plasma(s)%emitted = total(2, :, s)
      end if
    end do
    sim%resumed = .true.
    sim%synced = .true.
    if (sim%dom%rank == 0) write (output_unit, '(a,i0)') 'nagi-sim: resuming after step ', sim%step
  end subroutine read_checkpoint

end module nagi_simulation
