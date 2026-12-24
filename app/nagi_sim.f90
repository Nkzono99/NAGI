!> nagi-sim INPUT.toml [--resume] [--check]
program nagi_sim
  use mpi
  use nagi_base
  use nagi_config
  use nagi_simulation
  implicit none
  integer :: ierr, i, rank, nranks, provided
  type(config_t) :: cfg
  type(simulation_t), allocatable :: sim
  character(PATH_LEN) :: arg, path
  logical :: resume, check, version
  interface
    subroutine nagi_flush_tiny() bind(c)            ! in nagi_vector.c
    end subroutine nagi_flush_tiny
  end interface
  call MPI_Init_thread(MPI_THREAD_FUNNELED, provided, ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nranks, ierr)
  !$omp parallel
  call nagi_flush_tiny()
  !$omp end parallel
  path = ''
  resume = .false.
  check = .false.
  version = .false.
  do i = 1, command_argument_count()
    call get_command_argument(i, arg)
    select case (arg)
    case ('--resume'); resume = .true.
    case ('--check'); check = .true.
    case ('--version'); version = .true.
    case default
      if (arg(1:1) == '-' .or. path /= '') call input_error('usage: nagi-sim INPUT.toml [--resume] [--check] [--version]')
      path = arg
    end select
  end do
  if (version) then
    if (rank == 0) write (output_unit, '(a)') 'nagi-sim '//NAGI_VERSION
  else
    if (path == '') call input_error('usage: nagi-sim INPUT.toml [--resume] [--check] [--version]')
    call read_config(trim(path), cfg)
    if (rank == 0) call report_plan(cfg, nranks)
    if (.not. check) then
      allocate (sim)
      call setup(sim, cfg, resume)
      call run(sim)
    end if
  end if
  call MPI_Finalize(ierr)
end program nagi_sim
