!> The input file (TOML): types, reading and checks. Unknown keys stop the run.
module nagi_config
  use nagi_base
  use nagi_advect, only: LIMIT_NONE, LIMIT_POSITIVE, LIMIT_MP
  use tomlf, only: toml_table, toml_array, toml_error, toml_key, toml_load, get_value, toml_len => len
  implicit none
  private
  public :: config_t, species_t, maxwell_t, perturb_t, face_t, body_t, emission_t, phase_t, units_t
  public :: read_config, face_name, face_index
  public :: P_PERIODIC, P_RESERVOIR, P_ABSORB, P_REFLECT
  public :: F_PERIODIC, F_POTENTIAL, F_FIELD, F_FLOATING
  public :: M_INSULATOR, M_CONDUCTOR

  integer, parameter :: P_PERIODIC = 0, P_RESERVOIR = 1, P_ABSORB = 2, P_REFLECT = 3
  integer, parameter :: F_PERIODIC = 0, F_POTENTIAL = 1, F_FIELD = 2, F_FLOATING = 3
  integer, parameter :: M_INSULATOR = 1, M_CONDUCTOR = 2

  !> Constants of the unit system. Input charge is in e, mass in electron masses.
  type :: units_t
    character(NAME_LEN) :: name = 'normalized'
    real(dp) :: e = 1, me = 1, eps0 = 1, kt = 1   ! kt: energy per unit of input temperature
  end type units_t

  type :: maxwell_t
    real(dp) :: density = 0, drift(3) = 0, temperature(3) = 0
  end type maxwell_t

  type :: perturb_t
    real(dp) :: amplitude = 0, phase = 0
    integer :: mode(3) = 0
  end type perturb_t

  type :: species_t
    character(NAME_LEN) :: name = ''
    real(dp) :: q = 0, m = 0            ! in the unit system
    integer :: nv(3) = 1
    real(dp) :: vlo(3) = -0.5_dp, vhi(3) = 0.5_dp, dv(3) = 1
    logical :: empty = .false.          ! starts empty (the Maxwellians then only feed reservoirs)
    type(maxwell_t), allocatable :: maxwellian(:)
    type(perturb_t), allocatable :: perturbation(:)
  end type species_t

  type :: face_t
    integer :: particles = P_PERIODIC, field = F_PERIODIC
    real(dp) :: value = 0
  end type face_t

  type :: body_t
    character(NAME_LEN) :: name = '', shape = ''
    character(PATH_LEN) :: file = ''
    real(dp) :: lower(3) = -huge(1.0_dp), upper(3) = huge(1.0_dp), center(3) = 0, radius = 0
    integer :: axis = 0, material = M_INSULATOR
    real(dp) :: permittivity = 1, potential = 0
    logical :: floating = .true.
  end type body_t

  type :: emission_t
    integer :: surface = 0              ! 1..6 domain face, 6+b body b
    integer :: species = 0
    real(dp) :: flux = 0, temperature = 0, direction(3) = 0
    logical :: directional = .false.
  end type emission_t

  type :: phase_t
    character(NAME_LEN) :: name = ''
    integer :: species = 0, every = 0
    logical :: keep(6) = .false.        ! v1 v2 v3 x1 x2 x3
  end type phase_t

  type :: config_t
    character(PATH_LEN) :: path = '', input_dir = '', resume_from = ''
    character(256) :: title = ''
    type(units_t) :: units
    integer :: ndim = 1, vdim = 1
    integer :: cells(3) = 1, ranks(3) = 0
    logical :: balance = .true.         ! blocks with equal numbers of fluid cells, not of cells
    real(dp) :: lower(3) = -0.5_dp, upper(3) = 0.5_dp, dx(3) = 1
    real(dp) :: dt = 0
    integer :: steps = 0, limiter = LIMIT_MP
    real(dp) :: walltime = 0            ! s; 0: no limit
    type(face_t) :: face(2, 3)
    real(dp) :: e0(3) = 0, b0(3) = 0, background = 0
    type(species_t), allocatable :: species(:)
    type(body_t), allocatable :: body(:)
    type(emission_t), allocatable :: emission(:)
    type(phase_t), allocatable :: phase(:)
    real(dp) :: tolerance = 1.0e-8_dp
    integer :: max_iterations = 5000
    character(PATH_LEN) :: output = 'output'
    integer :: history_every = 1, fields_every = 0, distribution_every = 0, checkpoint_every = 0
  end type config_t

contains

  pure function face_name(id) result(s)
    integer, intent(in) :: id           ! 1..6
    character(8) :: s
    s = 'x'//itoa((id + 1)/2)//merge('_lower', '_upper', mod(id, 2) == 1)
  end function face_name

  pure integer function face_index(name)
    character(*), intent(in) :: name
    integer :: i
    face_index = 0
    do i = 1, 6
      if (name == face_name(i)) face_index = i
    end do
  end function face_index

  subroutine read_config(path, cfg)
    character(*), intent(in) :: path
    type(config_t), intent(out) :: cfg
    type(toml_table), allocatable :: top
    type(toml_error), allocatable :: error
    integer :: slash
    logical :: there
    cfg%path = path
    slash = index(path, '/', back=.true.)
    cfg%input_dir = '.'
    if (slash > 0) cfg%input_dir = path(1:max(1, slash - 1))
    inquire (file=path, exist=there)
    if (.not. there) call input_error('cannot open '//trim(path))
    call toml_load(top, path, error=error)
    if (allocated(error)) call input_error(new_line('a')//error%message)
    call only(top, '', [character(24) :: 'run', 'grid', 'boundary', 'external', 'species', 'body', 'emission', &
                        'background', 'poisson', 'output'])
    call read_run(top, cfg)
    call read_grid(top, cfg)
    call read_boundary(top, cfg)
    call read_species(top, cfg)
    call read_external(top, cfg)
    call read_bodies(top, cfg)
    call read_emission(top, cfg)
    call read_output(top, cfg)
  end subroutine read_config

  ! ---- sections ------------------------------------------------------

  subroutine read_run(top, cfg)
    type(toml_table), intent(inout) :: top
    type(config_t), intent(inout) :: cfg
    type(toml_table), pointer :: t
    character(:), allocatable :: s
    real(dp) :: end_time
    call need_table(top, 'run', t)
    call only(t, 'run', [character(24) :: 'title', 'units', 'dt', 'steps', 'end_time', 'limiter', 'walltime', &
                         'resume_from'])
    cfg%title = text(t, 'run', 'title', '')
    s = text(t, 'run', 'units', 'normalized')
    select case (s)
    case ('normalized')
    case ('SI')
      cfg%units = units_t('SI', 1.602176634e-19_dp, 9.1093837015e-31_dp, 8.8541878128e-12_dp, 1.602176634e-19_dp)
    case default
      call input_error('run.units must be "normalized" or "SI", not "'//s//'"')
    end select
    cfg%dt = number(t, 'run', 'dt')
    if (.not. cfg%dt > 0) call input_error('run.dt must be positive')
    if (t%has_key('steps') .eqv. t%has_key('end_time')) &
      call input_error('give exactly one of run.steps and run.end_time')
    if (t%has_key('steps')) then
      cfg%steps = whole(t, 'run', 'steps')
    else
      end_time = number(t, 'run', 'end_time')
      cfg%steps = nint(end_time/cfg%dt)
    end if
    if (cfg%steps < 0) call input_error('the number of steps is negative')
    s = text(t, 'run', 'limiter', 'mp')
    select case (s)
    case ('mp'); cfg%limiter = LIMIT_MP
    case ('positive'); cfg%limiter = LIMIT_POSITIVE
    case ('none'); cfg%limiter = LIMIT_NONE
    case default; call input_error('run.limiter must be "mp", "positive" or "none"')
    end select
    cfg%walltime = number(t, 'run', 'walltime', 0.0_dp)
    if (t%has_key('resume_from')) then
      cfg%resume_from = text(t, 'run', 'resume_from')
      if (cfg%resume_from(1:1) /= '/') cfg%resume_from = trim(cfg%input_dir)//'/'//trim(cfg%resume_from)
    end if
  end subroutine read_run

  subroutine read_grid(top, cfg)
    type(toml_table), intent(inout) :: top
    type(config_t), intent(inout) :: cfg
    type(toml_table), pointer :: t
    integer :: n, m
    call need_table(top, 'grid', t)
    call only(t, 'grid', [character(24) :: 'cells', 'lower', 'upper', 'ranks', 'balance'])
    call whole_list(t, 'grid', 'cells', cfg%cells, n)
    cfg%ndim = n
    call number_list(t, 'grid', 'lower', cfg%lower, m)
    if (m /= n) call input_error('grid.lower must have '//itoa(n)//' values')
    call number_list(t, 'grid', 'upper', cfg%upper, m)
    if (m /= n) call input_error('grid.upper must have '//itoa(n)//' values')
    if (any(cfg%cells(1:n) < 6)) call input_error('grid.cells must be at least 6 in every dimension')
    if (any(cfg%upper <= cfg%lower)) call input_error('grid.upper must exceed grid.lower')
    cfg%dx = (cfg%upper - cfg%lower)/cfg%cells
    if (t%has_key('ranks')) then
      call whole_list(t, 'grid', 'ranks', cfg%ranks, m)
      if (m /= n) call input_error('grid.ranks must have '//itoa(n)//' values')
      cfg%ranks(n + 1:3) = 1
    end if
    cfg%balance = flag(t, 'grid', 'balance', .true.)
  end subroutine read_grid

  subroutine read_boundary(top, cfg)
    type(toml_table), intent(inout) :: top
    type(config_t), intent(inout) :: cfg
    type(toml_table), pointer :: t, f
    character(:), allocatable :: s, where
    character(8) :: name
    integer :: d, side
    call need_table(top, 'boundary', t)
    call only(t, 'boundary', [character(24) :: 'x1', 'x2', 'x3', 'x1_lower', 'x1_upper', 'x2_lower', 'x2_upper', &
                              'x3_lower', 'x3_upper'])
    do d = 1, 3
      name = 'x'//itoa(d)
      if (d > cfg%ndim) then
        if (t%has_key(trim(name)) .or. t%has_key(trim(name)//'_lower') .or. t%has_key(trim(name)//'_upper')) &
          call input_error('boundary.'//trim(name)//' is given but the grid has fewer dimensions')
        cycle
      end if
      if (t%has_key(trim(name))) then
        s = text(t, 'boundary', trim(name))
        if (s /= 'periodic') call input_error('boundary.'//trim(name)//' can only be "periodic"; give '// &
                                              trim(name)//'_lower and '//trim(name)//'_upper otherwise')
        if (t%has_key(trim(name)//'_lower') .or. t%has_key(trim(name)//'_upper')) &
          call input_error('boundary.'//trim(name)//' is periodic, so it takes no separate faces')
        cycle
      end if
      do side = 1, 2
        name = face_name(2*(d - 1) + side)
        where = 'boundary.'//trim(name)
        call get_value(t, trim(name), f, requested=.false.)
        if (.not. associated(f)) call input_error('missing '//where//' (or boundary.x'//itoa(d)//' = "periodic")')
        call only(f, where, [character(24) :: 'particles', 'field', 'value'])
        s = text(f, where, 'particles')
        select case (s)
        case ('reservoir'); cfg%face(side, d)%particles = P_RESERVOIR
        case ('absorb'); cfg%face(side, d)%particles = P_ABSORB
        case ('reflect'); cfg%face(side, d)%particles = P_REFLECT
        case default; call input_error(where//'.particles must be "reservoir", "absorb" or "reflect"')
        end select
        s = text(f, where, 'field')
        select case (s)
        case ('potential'); cfg%face(side, d)%field = F_POTENTIAL
        case ('field'); cfg%face(side, d)%field = F_FIELD
        case ('floating'); cfg%face(side, d)%field = F_FLOATING
        case default; call input_error(where//'.field must be "potential", "field" or "floating"')
        end select
        cfg%face(side, d)%value = number(f, where, 'value', 0.0_dp)
        if (cfg%face(side, d)%field == F_FLOATING) then
          if (cfg%face(side, d)%particles /= P_ABSORB) &
            call input_error(where//': field = "floating" collects charge, so it needs particles = "absorb"')
          if (f%has_key('value')) call input_error(where//': field = "floating" takes no value')
        end if
      end do
    end do
  end subroutine read_boundary

  subroutine read_species(top, cfg)
    type(toml_table), intent(inout) :: top
    type(config_t), intent(inout) :: cfg
    type(toml_array), pointer :: list, sub
    type(toml_table), pointer :: t, c
    character(:), allocatable :: where
    integer :: i, j, n, m, k
    real(dp) :: t3(3)
    call get_value(top, 'species', list, requested=.false.)
    if (.not. associated(list)) call input_error('give at least one [[species]]')
    allocate (cfg%species(toml_len(list)))
    if (size(cfg%species) == 0) call input_error('give at least one [[species]]')
    do i = 1, size(cfg%species)
      call get_value(list, i, t)
      where = 'species'//itoa(i)
      associate (s => cfg%species(i))
        s%name = text(t, where, 'name')
        if (verify(trim(s%name), 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-') > 0 &
            .or. len_trim(s%name) == 0) call input_error(where//'.name may use letters, digits, _ and -')
        do j = 1, i - 1
          if (cfg%species(j)%name == s%name) call input_error('two species are named '//trim(s%name))
        end do
        where = 'species '//trim(s%name)
        call only(t, where, [character(24) :: 'name', 'charge', 'mass', 'cells', 'lower', 'upper', 'empty', &
                             'maxwellian', 'perturbation'])
        s%q = number(t, where, 'charge')*cfg%units%e
        s%m = number(t, where, 'mass')*cfg%units%me
        if (.not. s%m > 0) call input_error(where//': mass must be positive')
        call whole_list(t, where, 'cells', s%nv, n)
        call number_list(t, where, 'lower', s%vlo, m)
        if (m /= n) call input_error(where//': lower must have '//itoa(n)//' values')
        call number_list(t, where, 'upper', s%vhi, m)
        if (m /= n) call input_error(where//': upper must have '//itoa(n)//' values')
        if (i > 1 .and. n /= cfg%vdim) call input_error('every species needs the same number of velocity dimensions')
        cfg%vdim = n
        if (any(s%nv(1:n) < 6)) call input_error(where//': cells must be at least 6 in every dimension')
        if (any(s%vhi <= s%vlo)) call input_error(where//': upper must exceed lower')
        s%dv = (s%vhi - s%vlo)/s%nv
        s%empty = flag(t, where, 'empty', .false.)
        k = 0
        call get_value(t, 'maxwellian', sub, requested=.false.)
        if (associated(sub)) k = toml_len(sub)
        allocate (s%maxwellian(k))
        do j = 1, k
          call get_value(sub, j, c)
          call only(c, where//' maxwellian', [character(24) :: 'density', 'drift', 'temperature'])
          s%maxwellian(j)%density = number(c, where//' maxwellian', 'density')
          if (c%has_key('drift')) then
            call number_list(c, where//' maxwellian', 'drift', s%maxwellian(j)%drift, m)
            if (m /= cfg%vdim) call input_error(where//' maxwellian: drift must have '//itoa(cfg%vdim)//' values')
          end if
          t3 = 0
          call scalar_or_list(c, where//' maxwellian', 'temperature', t3, m)
          if (m == 1) t3 = t3(1)
          if (m /= 1 .and. m /= cfg%vdim) &
            call input_error(where//' maxwellian: temperature must have 1 or '//itoa(cfg%vdim)//' values')
          if (any(t3(1:cfg%vdim) <= 0)) call input_error(where//' maxwellian: temperature must be positive')
          s%maxwellian(j)%temperature = t3*cfg%units%kt
        end do
        if (k == 0 .and. .not. s%empty) &
          call input_error(where//': give [[species.maxwellian]], or empty = true')
        k = 0
        call get_value(t, 'perturbation', sub, requested=.false.)
        if (associated(sub)) k = toml_len(sub)
        allocate (s%perturbation(k))
        do j = 1, k
          call get_value(sub, j, c)
          call only(c, where//' perturbation', [character(24) :: 'amplitude', 'mode', 'phase'])
          s%perturbation(j)%amplitude = number(c, where//' perturbation', 'amplitude')
          s%perturbation(j)%phase = number(c, where//' perturbation', 'phase', 0.0_dp)
          call whole_list(c, where//' perturbation', 'mode', s%perturbation(j)%mode, m)
          s%perturbation(j)%mode(m + 1:3) = 0
          if (m /= cfg%ndim) call input_error(where//' perturbation: mode must have '//itoa(cfg%ndim)//' values')
        end do
        do j = 1, 3
          if ((cfg%face(1, j)%particles == P_REFLECT .or. cfg%face(2, j)%particles == P_REFLECT)) then
            if (j > cfg%vdim) cycle
            if (abs(s%vlo(j) + s%vhi(j)) > 1.0e-12_dp*(s%vhi(j) - s%vlo(j))) &
              call input_error(where//': a reflecting face needs a velocity range symmetric about 0')
          end if
        end do
      end associate
    end do
    if (cfg%ndim > cfg%vdim) call input_error('the velocity grid needs at least as many dimensions as space')
  end subroutine read_species

  subroutine read_external(top, cfg)
    type(toml_table), intent(inout) :: top
    type(config_t), intent(inout) :: cfg
    type(toml_table), pointer :: t
    integer :: m, d
    call get_value(top, 'external', t, requested=.false.)
    if (associated(t)) then
      call only(t, 'external', [character(24) :: 'e', 'b'])
      if (t%has_key('e')) then
        call number_list(t, 'external', 'e', cfg%e0, m)
        if (m /= 3) call input_error('external.e must have 3 values')
      end if
      if (t%has_key('b')) then
        call number_list(t, 'external', 'b', cfg%b0, m)
        if (m /= 3) call input_error('external.b must have 3 values')
      end if
      do d = cfg%vdim + 1, 3
        if (cfg%e0(d) /= 0) call input_error('external.e points along a velocity that is not resolved')
      end do
      if (cfg%vdim == 1 .and. any(cfg%b0 /= 0)) &
        call input_error('external.b needs 2 velocity dimensions (b along x3) or 3')
      if (cfg%vdim == 2 .and. any(cfg%b0(1:2) /= 0)) &
        call input_error('with 2 velocity dimensions external.b can only point along x3')
    end if
    call get_value(top, 'background', t, requested=.false.)
    if (associated(t)) then
      call only(t, 'background', [character(24) :: 'charge_density'])
      cfg%background = number(t, 'background', 'charge_density')*cfg%units%e
    end if
    call get_value(top, 'poisson', t, requested=.false.)
    if (associated(t)) then
      call only(t, 'poisson', [character(24) :: 'tolerance', 'max_iterations'])
      cfg%tolerance = number(t, 'poisson', 'tolerance', cfg%tolerance)
      cfg%max_iterations = whole(t, 'poisson', 'max_iterations', cfg%max_iterations)
    end if
  end subroutine read_external

  subroutine read_bodies(top, cfg)
    type(toml_table), intent(inout) :: top
    type(config_t), intent(inout) :: cfg
    type(toml_array), pointer :: list
    type(toml_table), pointer :: t
    character(:), allocatable :: where, s
    integer :: i, j, n, m
    n = 0
    call get_value(top, 'body', list, requested=.false.)
    if (associated(list)) n = toml_len(list)
    if (n > 100) call input_error('at most 100 bodies')
    allocate (cfg%body(n))
    do i = 1, n
      call get_value(list, i, t)
      associate (b => cfg%body(i))
        b%name = text(t, 'body'//itoa(i), 'name')
        where = 'body '//trim(b%name)
        if (face_index(b%name) > 0) call input_error(where//': the name of a domain face is taken')
        do j = 1, i - 1
          if (cfg%body(j)%name == b%name) call input_error('two bodies are named '//trim(b%name))
        end do
        call only(t, where, [character(24) :: 'name', 'shape', 'lower', 'upper', 'center', 'radius', 'axis', 'file', &
                             'material', 'permittivity', 'potential'])
        b%shape = text(t, where, 'shape')
        select case (b%shape)
        case ('box', 'cylinder')
          if (t%has_key('lower')) then
            call number_list(t, where, 'lower', b%lower, m)
            if (m /= cfg%ndim) call input_error(where//': lower must have '//itoa(cfg%ndim)//' values')
          end if
          if (t%has_key('upper')) then
            call number_list(t, where, 'upper', b%upper, m)
            if (m /= cfg%ndim) call input_error(where//': upper must have '//itoa(cfg%ndim)//' values')
          end if
        case ('sphere')
        case ('mask')
          s = text(t, where, 'file')
          if (s(1:1) /= '/') s = trim(cfg%input_dir)//'/'//s
          b%file = s
        case default
          call input_error(where//': shape must be "box", "sphere", "cylinder" or "mask"')
        end select
        if (b%shape == 'sphere' .or. b%shape == 'cylinder') then
          call number_list(t, where, 'center', b%center, m)
          if (m /= cfg%ndim) call input_error(where//': center must have '//itoa(cfg%ndim)//' values')
          b%radius = number(t, where, 'radius')
        end if
        if (b%shape == 'cylinder') then
          b%axis = whole(t, where, 'axis')
          if (b%axis < 1 .or. b%axis > 3) call input_error(where//': axis must be 1, 2 or 3')
        end if
        s = text(t, where, 'material')
        select case (s)
        case ('insulator')
          b%material = M_INSULATOR
          b%permittivity = number(t, where, 'permittivity', 1.0_dp)
          if (.not. b%permittivity > 0) call input_error(where//': permittivity must be positive')
          if (t%has_key('potential')) call input_error(where//': an insulator takes no potential')
        case ('conductor')
          b%material = M_CONDUCTOR
          if (t%has_key('permittivity')) call input_error(where//': a conductor takes no permittivity')
          b%floating = .not. t%has_key('potential')
          if (.not. b%floating) b%potential = number(t, where, 'potential')
        case default
          call input_error(where//': material must be "insulator" or "conductor"')
        end select
      end associate
    end do
  end subroutine read_bodies

  subroutine read_emission(top, cfg)
    type(toml_table), intent(inout) :: top
    type(config_t), intent(inout) :: cfg
    type(toml_array), pointer :: list
    type(toml_table), pointer :: t
    character(:), allocatable :: where, s
    integer :: i, j, n, m, d, side
    n = 0
    call get_value(top, 'emission', list, requested=.false.)
    if (associated(list)) n = toml_len(list)
    allocate (cfg%emission(n))
    do i = 1, n
      call get_value(list, i, t)
      where = 'emission'//itoa(i)
      associate (e => cfg%emission(i))
        call only(t, where, [character(24) :: 'surface', 'species', 'flux', 'temperature', 'direction'])
        s = text(t, where, 'surface')
        e%surface = face_index(s)
        do j = 1, size(cfg%body)
          if (cfg%body(j)%name == s) e%surface = 6 + j
        end do
        if (e%surface == 0) call input_error(where//': surface "'//s//'" is neither a body nor a domain face')
        if (e%surface <= 6) then
          d = (e%surface + 1)/2
          side = 2 - mod(e%surface, 2)
          if (cfg%face(side, d)%particles /= P_ABSORB .or. d > cfg%ndim) &
            call input_error(where//': '//s//' must have particles = "absorb" to emit')
        end if
        s = text(t, where, 'species')
        do j = 1, size(cfg%species)
          if (cfg%species(j)%name == s) e%species = j
        end do
        if (e%species == 0) call input_error(where//': no species "'//s//'"')
        e%flux = number(t, where, 'flux')
        if (e%flux < 0) call input_error(where//': flux must not be negative')
        e%temperature = number(t, where, 'temperature')*cfg%units%kt
        if (.not. e%temperature > 0) call input_error(where//': temperature must be positive')
        e%directional = t%has_key('direction')
        if (e%directional) then
          call number_list(t, where, 'direction', e%direction, m)
          if (m /= 3) call input_error(where//': direction must have 3 values')
          if (.not. norm2(e%direction) > 0) call input_error(where//': direction is zero')
          e%direction = e%direction/norm2(e%direction)
        end if
      end associate
    end do
  end subroutine read_emission

  subroutine read_output(top, cfg)
    type(toml_table), intent(inout) :: top
    type(config_t), intent(inout) :: cfg
    type(toml_table), pointer :: t, p
    type(toml_array), pointer :: list, axes
    character(:), allocatable :: where, s
    integer :: i, j, k, n
    character(2), parameter :: axis(6) = ['v1', 'v2', 'v3', 'x1', 'x2', 'x3']
    n = 0
    call get_value(top, 'output', t, requested=.false.)
    if (associated(t)) then
      call only(t, 'output', [character(24) :: 'directory', 'history_every', 'fields_every', 'distribution_every', &
                              'checkpoint_every', 'phase'])
      cfg%output = text(t, 'output', 'directory', 'output')
      cfg%history_every = whole(t, 'output', 'history_every', 1)
      cfg%fields_every = whole(t, 'output', 'fields_every', 0)
      cfg%distribution_every = whole(t, 'output', 'distribution_every', 0)
      cfg%checkpoint_every = whole(t, 'output', 'checkpoint_every', 0)
      if (min(cfg%history_every, cfg%fields_every, cfg%distribution_every, cfg%checkpoint_every) < 0) &
        call input_error('output intervals must not be negative (0 turns an output off)')
      call get_value(t, 'phase', list, requested=.false.)
      if (associated(list)) n = toml_len(list)
    end if
    ! A relative output directory is relative to the input file.
    if (cfg%output(1:1) /= '/') cfg%output = trim(cfg%input_dir)//'/'//trim(cfg%output)
    allocate (cfg%phase(n))
    do i = 1, n
      call get_value(list, i, p)
      where = 'output.phase'//itoa(i)
      call only(p, where, [character(24) :: 'name', 'species', 'axes', 'every'])
      s = text(p, where, 'species')
      do j = 1, size(cfg%species)
        if (cfg%species(j)%name == s) cfg%phase(i)%species = j
      end do
      if (cfg%phase(i)%species == 0) call input_error(where//': no species "'//s//'"')
      cfg%phase(i)%every = whole(p, where, 'every')
      if (cfg%phase(i)%every < 1) call input_error(where//': every must be positive')
      call get_value(p, 'axes', axes, requested=.false.)
      if (.not. associated(axes)) call input_error(where//': missing axes')
      do j = 1, toml_len(axes)
        call get_value(axes, j, s)
        k = first_true(axis == s)
        if (k == 0) call input_error(where//': axes are named x1 x2 x3 v1 v2 v3')
        if ((k <= 3 .and. k > cfg%vdim) .or. (k > 3 .and. k - 3 > cfg%ndim)) &
          call input_error(where//': the grid does not resolve '//s)
        cfg%phase(i)%keep(k) = .true.
      end do
      s = trim(cfg%species(cfg%phase(i)%species)%name)
      do k = 4, 9
        j = mod(k - 1, 6) + 1             ! x first in the name
        if (cfg%phase(i)%keep(j)) s = s//'_'//axis(j)
      end do
      cfg%phase(i)%name = text(p, where, 'name', s)
      do j = 1, i - 1
        if (cfg%phase(j)%name == cfg%phase(i)%name) call input_error(where//': two phase outputs share a name')
      end do
    end do
  end subroutine read_output

  ! ---- helpers -------------------------------------------------------

  !> Stop on a key outside the list: a misspelled key must not fall back to its default.
  subroutine only(t, where, allowed)
    type(toml_table), intent(inout) :: t
    character(*), intent(in) :: where, allowed(:)
    type(toml_key), allocatable :: keys(:)
    integer :: i
    call t%get_keys(keys)
    do i = 1, size(keys)
      if (any(allowed == keys(i)%key)) cycle
      if (where == '') then
        call input_error('unknown section ['//keys(i)%key//']')
      else
        call input_error('unknown key "'//keys(i)%key//'" in '//where)
      end if
    end do
  end subroutine only

  subroutine need_table(top, key, t)
    type(toml_table), intent(inout) :: top
    character(*), intent(in) :: key
    type(toml_table), pointer, intent(out) :: t
    call get_value(top, key, t, requested=.false.)
    if (.not. associated(t)) call input_error('missing section ['//key//']')
  end subroutine need_table

  function text(t, where, key, default) result(s)
    type(toml_table), intent(inout) :: t
    character(*), intent(in) :: where, key
    character(*), intent(in), optional :: default
    character(:), allocatable :: s
    integer :: stat
    if (.not. t%has_key(key)) then
      if (.not. present(default)) call input_error('missing '//where//'.'//key)
      s = default
      return
    end if
    call get_value(t, key, s, stat=stat)
    if (stat /= 0 .or. .not. allocated(s)) call input_error(where//'.'//key//' must be a string')
    if (len(s) == 0) call input_error(where//'.'//key//' is empty')
  end function text

  real(dp) function number(t, where, key, default)
    type(toml_table), intent(inout) :: t
    character(*), intent(in) :: where, key
    real(dp), intent(in), optional :: default
    integer :: stat
    number = 0
    if (.not. t%has_key(key)) then
      if (.not. present(default)) call input_error('missing '//where//'.'//key)
      number = default
      return
    end if
    call get_value(t, key, number, stat=stat)
    if (stat /= 0) call input_error(where//'.'//key//' must be a number')
  end function number

  integer function whole(t, where, key, default)
    type(toml_table), intent(inout) :: t
    character(*), intent(in) :: where, key
    integer, intent(in), optional :: default
    integer :: stat
    whole = 0
    if (.not. t%has_key(key)) then
      if (.not. present(default)) call input_error('missing '//where//'.'//key)
      whole = default
      return
    end if
    call get_value(t, key, whole, stat=stat)
    if (stat /= 0) call input_error(where//'.'//key//' must be an integer')
  end function whole

  logical function flag(t, where, key, default)
    type(toml_table), intent(inout) :: t
    character(*), intent(in) :: where, key
    logical, intent(in) :: default
    integer :: stat
    flag = default
    if (.not. t%has_key(key)) return
    call get_value(t, key, flag, stat=stat)
    if (stat /= 0) call input_error(where//'.'//key//' must be true or false')
  end function flag

  subroutine number_list(t, where, key, v, n)
    type(toml_table), intent(inout) :: t
    character(*), intent(in) :: where, key
    real(dp), intent(inout) :: v(3)
    integer, intent(out) :: n
    type(toml_array), pointer :: a
    integer :: i, stat
    n = 0
    if (.not. t%has_key(key)) call input_error('missing '//where//'.'//key)
    call get_value(t, key, a, requested=.false., stat=stat)
    if (.not. associated(a)) call input_error(where//'.'//key//' must be a list of numbers')
    n = toml_len(a)
    if (n < 1 .or. n > 3) call input_error(where//'.'//key//' must have 1 to 3 values')
    do i = 1, n
      call get_value(a, i, v(i), stat=stat)
      if (stat /= 0) call input_error(where//'.'//key//' must be a list of numbers')
    end do
  end subroutine number_list

  subroutine whole_list(t, where, key, v, n)
    type(toml_table), intent(inout) :: t
    character(*), intent(in) :: where, key
    integer, intent(inout) :: v(3)
    integer, intent(out) :: n
    type(toml_array), pointer :: a
    integer :: i, stat
    n = 0
    if (.not. t%has_key(key)) call input_error('missing '//where//'.'//key)
    call get_value(t, key, a, requested=.false., stat=stat)
    if (.not. associated(a)) call input_error(where//'.'//key//' must be a list of integers')
    n = toml_len(a)
    if (n < 1 .or. n > 3) call input_error(where//'.'//key//' must have 1 to 3 values')
    do i = 1, n
      call get_value(a, i, v(i), stat=stat)
      if (stat /= 0) call input_error(where//'.'//key//' must be a list of integers')
    end do
  end subroutine whole_list

  subroutine scalar_or_list(t, where, key, v, n)
    type(toml_table), intent(inout) :: t
    character(*), intent(in) :: where, key
    real(dp), intent(inout) :: v(3)
    integer, intent(out) :: n
    integer :: stat
    real(dp) :: x
    n = 1
    if (.not. t%has_key(key)) call input_error('missing '//where//'.'//key)
    call get_value(t, key, x, stat=stat)
    if (stat == 0) then
      v(1) = x
    else
      call number_list(t, where, key, v, n)
    end if
  end subroutine scalar_or_list

end module nagi_config
