!
! Kristinn Torfason
! Reykjavík University Molecular Dynamics code for Electron Emission and Dynamics (RUMDEED)
!
program RUMDEED
! Vacuum
  use, intrinsic :: iso_fortran_env
  use, intrinsic :: iso_c_binding, only: c_int
#if defined(_OPENMP)
  use omp_lib
#endif
  use mod_global
  use mod_verlet
  use mod_photo_emission
  use mod_field_emission
  use mod_field_emission_v2
  use mod_emission_tip
  use mod_field_emission_2D
  use mod_field_thermo_emission
  use mod_polarso
  use mod_cuba_integration, only: cuba_suave_nnew
  !use mod_therminoic_emission
  use mod_cylindrical_tip
  use mod_torus
  use mod_pair
  use mod_tests
  use mod_manual_emission
  implicit none


  integer                 :: i
  integer, dimension(1:9) :: progress
  integer, dimension(8)   :: values ! Date and time

  double precision, dimension(3) :: par_pos, par_vel

  ! Codes returned by Get_Stop_Signal, see stop_signal.c
  integer(c_int), parameter :: STOP_NONE = 0, STOP_SIGINT = 1
  integer(c_int)            :: stop_signal

  interface
    function Install_Stop_Signals() bind(c, name='install_stop_signals') result(status)
      import :: c_int
      implicit none
      integer(c_int) :: status
    end function Install_Stop_Signals

    function Get_Stop_Signal() bind(c, name='get_stop_signal') result(code)
      import :: c_int
      implicit none
      integer(c_int) :: code
    end function Get_Stop_Signal
  end interface

  call date_and_time(VALUES=values)

  ! Print the logo
  !######  #     # #     # ######  ####### ####### ######
  !#     # #     # ##   ## #     # #       #       #     #
  !#     # #     # # # # # #     # #       #       #     #
  !######  #     # #  #  # #     # #####   #####   #     #
  !#   #   #     # #     # #     # #       #       #     #
  !#    #  #     # #     # #     # #       #       #     #
  !#     #  #####  #     # ######  ####### ####### ######

  print '(a)', '  ######  #     # #     # ######  ####### ####### ######  '
  print '(a)', '  #     # #     # ##   ## #     # #       #       #     # '
  print '(a)', '  #     # #     # # # # # #     # #       #       #     # '
  print '(a)', '  ######  #     # #  #  # #     # #####   #####   #     # '
  print '(a)', '  #   #   #     # #     # #     # #       #       #     # '
  print '(a)', '  #    #  #     # #     # #     # #       #       #     # '
  print '(a)', '  #     #  #####  #     # ######  ####### ####### ######  '
  print '(a)', ''

  ! Print the version and date
  print '(a)', 'Reykjavík University Molecular Dynamics code for Electron Emission and Dynamics'
  print '(a, i0.2, a, i0.2, a, i4, a, i0.2, a, i0.2, a, i0.2)', &
        'RUMDEED: Starting (d/m/y) ', values(3), '/', values(2), '/', values(1), &
        ' - (h:m:s) ', values(5), ':', values(6), ':', values(7)

  ! Print the compiler version and options
  print '(4a)', 'This program was compiled by ', &
                compiler_version(), ' using the options ', &
                compiler_options()

#if defined(_TESTING_MODE_) && _TESTING_MODE_ == 1
  print '(a)', 'RUMDEED: **** TESTING MODE ACTIVE ****'
#endif

#if defined(_GIT_VERSION_)
  print '(2a)', 'GIT version: ', _GIT_VERSION_
#endif

#if defined(_OPENMP)
  print '(a)', 'RUMDEED: Using OpenMP'
  nthreads = omp_get_max_threads()
  print '(tr1, a, i0)', 'Number of threads ', nthreads
#else
  print '(a)', 'RUMDEED: Single threaded'
  nthreads = 1
#endif


  print '(a)', 'RUMDEED: Reading input values'
  call Read_Input_Variables()

  print '(a)', 'RUMDEED: Initialzing'
  call Init()

  select case (EMISSION_MODE)
  case(EMISSION_TEST)
    print '(a)', 'RUMDEED: **** DOING UNIT AND INTEGRATION TESTS ****'
    call Init_Test()
  case(EMISSION_PHOTO)
    print '(a)', 'RUMDEED: Doing Photo emission'
    call Init_Photo_Emission()
  case(EMISSION_FIELD)
    print '(a)', 'RUMDEED: Doing Field emission'
    call Init_Field_Emission()
  case(EMISSION_TIP)
    print '(a)', 'RUMDEED: Doing emission from a tip'
    call Init_Emission_Tip()
  case(EMISSION_FIELD_2D_2DEG_C, EMISSION_FIELD_2D_2DEG_NC, EMISSION_FIELD_2D_DIRAC_C, EMISSION_FIELD_2D_DIRAC_NC)
    print '(a)', 'RUMDEED: Doing Field emission from 2D material'
    call Init_Field_Emission_2D()
  case(EMISSION_THERMIONIC)
    ! mod_thermionic_emission.f90 is not built. Reject the mode here instead of
    ! failing later in Check_Pointers with a message about unset pointers.
    print '(a)', 'RUMDEED: ERROR EMISSION_MODE = 4 (thermionic emission) is not implemented'
    print '(a)', 'RUMDEED: Use EMISSION_MODE = 9 (general thermal-field emission) instead'
    error stop 1
  case(EMISSION_FIELD_THERMO)
    print '(a)', 'RUMDEED: Doing General Field+Thermionic emission'
    call Init_Field_Thermo_Emission()
  case(EMISSION_FIELD_V2)
    print '(a)', 'RUMDEED: Doing Field emission V2'
    call Init_Field_Emission_v2()
  case(EMISSION_FIELD_CYL_TIP)
    print '(a)', 'RUMDEED: Doing Field emission from a cylindrical tip'
    call Init_Cylindrical_Tip()
  case(EMISSION_FIELD_TORUS)
    print '(a)', 'RUMDEED: Doing Field emission from a torus'
    call Init_Torus()
  case(EMISSION_MANUAL)
    print '(a)', 'Vacuum: Doing manual emission'
    call Init_Manual()
  case default
    print '(a)', 'RUMDEED: ERROR UNKNOWN EMISSION MODEL'
    print *, EMISSION_MODE
    error stop 1
  end select

  call Check_Pointers()

  print '(tr1, a, i0)', 'Number of emitters ', nrEmit

  print '(a)', 'RUMDEED: Writing out variables'
  call Write_Initial_Variables()

  ! Check if we are doing unit tests. If so, then avoid the main loop.
  if (EMISSION_MODE == EMISSION_TEST) then
    print '(a)', 'RUMDEED: Starting tests'
    call Run_Tests()
  else

    if (use_polarso .eqv. .true.) then
      print '(a)', 'RUMDEED: Using POLARSO'
      call PL_Init_Solver()
    end if

    if (collision_mode /= 0) then
      call Place_Atoms_Cylinder()
    end if

    print '(a)', 'RUMDEED: Starting main loop'
    print '(tr1, a, i0, a, ES12.4, a)', 'Doing ', steps, ' time steps of size ', time_step/1.0E-12, ' ps'

    cur_time = 0.0d0
    call Set_Voltage(0) ! Set voltage for time step 0

    ! print '(a)', 'RUMDEED: Starting main loop'
    do i = 1, steps

      ! print *, Z_eff
      ! print *, N_bind

      if (use_polarso .eqv. .true.) then
        call PL_Calculate_Field()
      end if

      ! Do Emission
      ! print *, 'Emission'
      call ptr_Do_Emission(i)

      ! Update the position of all particles
      ! print *, 'Update position'
      call Update_Position(i)
      call Write_Position(i)
      call Sample_Atom_Position(i)
      call Sample_Elec_Position(i)
      call Write_Particle_Data(i)
      !call Write_Position_XYZ_Step(i)

      ! Remove the particles that left the system, so they take no part in the collisions
      ! print *, 'Remove particles'
      call Remove_Particles(i)

      ! Do Collisions
      ! print *, 'Do Collisions'
      call Do_Collisions(i)

      ! Remove the particles used up in the collisions, so that they are gone
      ! before the next time step and counted in this one
      call Remove_Particles(i)
      call Write_Absorbed(i)

      ! Flush data
      call Flush_Data()

      ! Check the progress, if we are at 10%, 20%, 30%, ...
      ! then print the progress and flush data
      if (any(i == progress) .eqv. .true.) then
        call PrintProgress(nint(i*10.0d0/steps))
        !call Flush_Data()
      end if

      stop_signal = Get_Stop_Signal()
      if (stop_signal /= STOP_NONE) then
        if (stop_signal == STOP_SIGINT) then
          print '(a, i0)', 'RUMDEED: Got signal SIGINT, stopping main loop after time step ', i
        else
          print '(a, i0)', 'RUMDEED: Got signal SIGUSR1, stopping main loop after time step ', i
        end if
        exit
      end if
      if (cought_stop_signal .eqv. .true.) then
        print '(a, i0)', 'RUMDEED: The emission module asked to stop, stopping main loop after time step ', i
        exit
      end if

    end do

    if (i > steps) then ! The loop was not stopped early
      call PrintProgress(10)
    end if
    print '(a)', 'RUMDEED: Main loop finished'


    print '(a)', 'RUMDEED: Writing data'
    call Write_Life_Time()

  end if ! EMISSION_MODE == EMISSION_TEST

  print '(a)', 'RUMDEED: Emission clean up'
  select case (EMISSION_MODE)
  case(EMISSION_TEST)
    call Clean_Up_Test()
  case(EMISSION_PHOTO)
    call Clean_Up_Photo_Emission()
  case(EMISSION_FIELD)
    call Clean_Up_Field_Emission()
  case(EMISSION_TIP)
    call Clean_Up_Emission_Tip()
  case(EMISSION_FIELD_2D_2DEG_C, EMISSION_FIELD_2D_2DEG_NC, EMISSION_FIELD_2D_DIRAC_C, EMISSION_FIELD_2D_DIRAC_NC)
    call Clean_Up_Field_Emission_2D()
  !case(EMISSION_THERMIONIC)
    !call Clean_Up_Thermionic_Emission()
  case(EMISSION_FIELD_THERMO)
    call Clean_Up_Field_Thermo_Emission()
  case(EMISSION_FIELD_V2)
    call Clean_Up_Field_Emission_v2()
  case(EMISSION_FIELD_CYL_TIP)
    call Clean_Up_Cylindrical_Tip()
  case (EMISSION_FIELD_TORUS)
    call Clean_Up_Torus()
  case(EMISSION_MANUAL)
    call Clean_Up_Manual()
  case default
    ! Nothing to clean up
    continue
  end select

  ! Make particles silently refused by Add_Particle visible: if this fires the
  ! run hit MAX_PARTICLES and the emission statistics are missing particles.
  if (nrPart_dropped > 0) then
    print '(a, i0, a)', 'RUMDEED: WARNING ', nrPart_dropped, &
        & ' particles were dropped because MAX_PARTICLES was reached. They are not in the output files'
  end if

  ! The diagnostics that fire per particle or per integrand evaluation are only
  ! counted where they happen, so they are reported once here.
  if (nrSection_clamped > 0) then
    print '(a, i0, a)', 'RUMDEED: WARNING ', nrSection_clamped, &
        & ' particles had their section index clamped to 1:MAX_SECTIONS. Increase MAX_SECTIONS if it was the upper bound'
  end if
  if (nrEmit_index_invalid > 0) then
    print '(a, i0, a)', 'RUMDEED: WARNING ', nrEmit_index_invalid, &
        & ' absorbed electrons carried an emitter index outside 1:MAX_EMITTERS'
  end if
  if (nrCuba_inaccurate > 0) then
    print '(a, i0, a)', 'RUMDEED: WARNING ', nrCuba_inaccurate, &
        & ' integrations of the emission did not reach the requested accuracy'
    print '(a)', 'RUMDEED: Increase CUBA_MAXEVAL, or CUBA_EPSABS and CUBA_EPSREL'
  end if
  if (nrFN_l_clamped > 0) then
    print '(a, i0, a)', 'RUMDEED: NOTE ', nrFN_l_clamped, &
        & ' Fowler-Nordheim image-charge corrections were clamped because l > 1 (y > 1),'
    print '(a)', 'RUMDEED: i.e. the field is high enough that the barrier is below the Fermi level'
  end if
  if (nrWork_emit_type_unknown > 0) then
    print '(a, i0, a)', 'RUMDEED: WARNING ', nrWork_emit_type_unknown, &
        & ' work function lookups had an unknown emitter type and used the first section'
    print '(a)', 'RUMDEED: Check EMITTERS_TYPE in the input file against the manual'
  end if

  print '(a)', 'RUMDEED: Final clean up'
  call Clean_up()
  call date_and_time(VALUES=values)
  print '(a, i0.2, a, i0.2, a, i4, a, i0.2, a, i0.2, a, i0.2)', &
        'RUMDEED: Ended (d/m/y) ', values(3), '/', values(2), '/', values(1), &
        ' - (h:m:s) ', values(5), ':', values(6), ':', values(7)
  print '(a)', 'RUMDEED: Program finished'

  ! If we were running the unit and integration tests, exit with a non-zero
  ! status code when any test failed. This lets automation (e.g. CI) detect
  ! failures, since all clean up has already been done at this point.
  if (EMISSION_MODE == EMISSION_TEST) then
    if (tests_failed > 0) then
      error stop 1
    end if
  end if
contains

  subroutine PrintProgress(i)
    integer, intent(in) :: i

    print '(a, i3, a)', 'RUMDEED: ', (i*10), '% done'
    !print '(tr1, i0, a)', nrPart, ' particles in the system'
    print '(tr2, i0, a, i0, a)', nrElec, ' electrons and ', nrIon, ' ions'
    print *, ''
  end subroutine PrintProgress


  ! ----------------------------------------------------------------------------
  ! A subroutine to read the input variable from the file 'input'
  subroutine Read_Input_Variables()
    integer :: ud_input, IFAIL, emit
    character(len=256) :: iomsg
    double precision, parameter :: NOT_SET = -huge(1.0d0)

    !Open the file 'input' for reading and check for errors
    open(newunit=ud_input, iostat=IFAIL, file='input', status='OLD', action='read')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file input'
      error stop 1
    end if

    allocate(emitters_pos(1:3, 1:MAX_EMITTERS))
    allocate(emitters_dim(1:3, 1:MAX_EMITTERS))
    allocate(emitters_ring(1:3, 1:MAX_EMITTERS))
    allocate(emitters_type(1:MAX_EMITTERS))
    allocate(emitters_delay(1:MAX_EMITTERS))
    allocate(nrElec_remove_top_emit(1:MAX_EMITTERS))
    allocate(ramo_current_emit(1:MAX_SECTIONS, 1:MAX_EMITTERS))

    emitters_dim = 0.0d0
    emitters_ring = 0.0d0
    emitters_pos = 0.0d0
    emitters_type = 0
    emitters_delay = 0
    nrElec_remove_top_emit(1:MAX_EMITTERS) = 0

    ! The required variables have no sensible default. Give them values that the
    ! checks below reject if they are missing from the input file.
    V_s = NOT_SET
    EMISSION_MODE = -1
    box_dim = 0.0d0
    time_step = 0.0d0
    steps = 0
    nrEmit = 0

    ! Read the input file
    ! We read in
    ! V_s: Voltage over the system
    ! box_dim: Size of the system
    ! time_step: Size of the time step, given in ps
    ! steps: Number of time_steps to do
    ! nrEmit: Number of emitters
    ! emitters_pos: Positions of emitters (x and y, z is ignored)
    ! emitters_dim: Dimensions of emitters (x and y, z is ignored)
    ! emittersf_type: Type of emitter (Circle or square)
    ! emitters_delay: When the emitter should start emitting ()
    ! EMISSION_MODE: What emission to do (Photo/CL, Field emission, e.t.c)
    ! An unmatched or malformed namelist item must be reported with the name of
    ! the offending variable, not as a bare Fortran run-time error. Every item
    ! of the input namelist is optional, so a name that is not in the namelist
    ! (a typo, or a keyword from an older version of the code) aborts the read
    ! here with a message instead of taking down the run with a backtrace.
    read(ud_input, NML=input, iostat=IFAIL, iomsg=iomsg)
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR reading the input file'
      print '(a, i0)', 'RUMDEED: iostat = ', IFAIL
      print '(a, a)', 'RUMDEED: ', trim(iomsg)
      print '(a)', 'RUMDEED: Check every keyword against the input file section of the manual'
      close(unit=ud_input, status='keep')
      ! A bad input file is a user error worth a non-zero exit status, so that
      ! job scripts and job arrays notice it.
      error stop 1
    end if

    ! Close the 'input' file
    close(unit=ud_input, status='keep')

    if (V_s <= NOT_SET) then
      print '(a)', 'RUMDEED: ERROR V_S is missing from the input file'
      error stop 1
    end if

    if (EMISSION_MODE == -1) then
      print '(a)', 'RUMDEED: ERROR EMISSION_MODE is missing from the input file'
      error stop 1
    end if

    if (nrEmit < 1) then
      print '(a, i0)', 'RUMDEED: ERROR NREMIT is missing or not positive, NREMIT = ', nrEmit
      error stop 1
    end if

    ! The emitter arrays above are allocated with MAX_EMITTERS, so nrEmit has
    ! to be checked before it is used as an upper bound below.
    if (nrEmit > MAX_EMITTERS) then
      print '(a, i0, a, i0)', 'RUMDEED: ERROR nrEmit = ', nrEmit, &
            & ' is larger than MAX_EMITTERS = ', MAX_EMITTERS
      print '(a)', 'RUMDEED: Increase MAX_EMITTERS in src/mod_global.F90 and recompile'
      error stop 1
    end if

    ! planes_z and planes_ud are sized 1:planes_N_max, guard against overflow
    if (planes_N > planes_N_max) then
      print '(a, i0, a, i0)', 'RUMDEED: ERROR planes_N = ', planes_N, &
            ' exceeds planes_N_max = ', planes_N_max
      error stop 1
    end if

    ! Validate the inputs that are divided by, or that set the size of loops and
    ! arrays, before they are used. Without this a zero gap or time step gives
    ! Inf/NaN that propagates silently through the whole run.
    if (planes_N < 0) then
      print '(a, i0)', 'RUMDEED: ERROR planes_N must not be negative, planes_N = ', planes_N
      error stop 1
    end if

    if (box_dim(3) <= 0.0d0) then
      print '(a, es12.4)', 'RUMDEED: ERROR the gap BOX_DIM(3) must be positive, BOX_DIM(3) = ', box_dim(3)
      error stop 1
    end if

    if (time_step <= 0.0d0) then
      print '(a, es12.4)', 'RUMDEED: ERROR TIME_STEP must be positive, TIME_STEP = ', time_step
      error stop 1
    end if

    if (T_temp <= 0.0d0) then
      print '(a, es12.4)', 'RUMDEED: ERROR T_temp must be positive, T_temp = ', T_temp
      error stop 1
    end if

    if (atom_time_interval < 0) then
      print '(a, i0)', 'RUMDEED: ERROR atom_time_interval must not be negative, atom_time_interval = ', &
            & atom_time_interval
      error stop 1
    end if

    if (any(emitters_dim(1:3, 1:nrEmit) < 0.0d0)) then
      print '(a)', 'RUMDEED: ERROR EMITTERS_DIM must not be negative'
      do emit = 1, nrEmit
        print '(a, i0, a, 3es12.4)', 'RUMDEED: EMITTERS_DIM(1:3, ', emit, ') = ', emitters_dim(1:3, emit)
      end do
      error stop 1
    end if

    call Check_Mode_Variables()

    ! box_dim: Dimensions of the system
    ! d: Gap spacing
    box_dim = box_dim * length_scale
    d = box_dim(3)

    ! V_s: Voltage over the gap, d
    V_d = V_s
    ! Electric field in the system for a planar case
    E_z = -1.0d0*V_d/d

    ! Electric field for unit voltage (See ramo current)
    !E_zunit = -1.0d0/d

    ! Emitters position and dimensions are given in length_scale (nm)
    emitters_dim = emitters_dim * length_scale
    emitters_pos = emitters_pos * length_scale
    do emit=1,nrEmit
      emitters_ring(1,emit) = emitters_dim(1,emit)
      if (emitters_dim(3,emit) == 0.0d0) then
        ! The thickness follows from the gap and voltage, which needs V_s > 0.
        ! Only ring emitters use it, so other emitter types accept any V_s.
        if (V_s > 0.0d0) then
          emitters_ring(3,emit) = sqrt((q_0*d)/(pi*epsilon_0*V_s)) ! Thickness of emitter
        else if (emitters_type(emit) == EMIT_RING) then
          print '(a, i0, a)', 'RUMDEED: ERROR ring emitter ', emit, ' has EMITTERS_DIM(3) = 0, which sets its'
          print '(a, es12.4)', 'RUMDEED: thickness from the voltage, but that needs V_S > 0. V_S = ', V_s
          error stop 1
        else
          emitters_ring(3,emit) = 0.0d0
        end if
      else
        emitters_ring(3,emit) = emitters_dim(3,emit) ! Thickness of emitter
      end if
      emitters_ring(2,emit) = emitters_ring(1,emit) - emitters_ring(3,emit)

      ! EMITTERS_TYPE = 4 means something else for the tip
      if ((emitters_type(emit) == EMIT_RING) .and. (emitters_ring(2,emit) < 0.0d0) .and. &
        & ((EMISSION_MODE == EMISSION_PHOTO) .or. (EMISSION_MODE == EMISSION_FIELD_V2))) then
        print '(a, i0, a)', 'RUMDEED: ERROR ring emitter ', emit, ' is wider than its outer radius'
        print '(a, es12.4, a, es12.4, a)', 'RUMDEED: width = ', emitters_ring(3,emit)/length_scale, &
              & ' nm, outer radius = ', emitters_ring(1,emit)/length_scale, ' nm'
        error stop 1
      end if
    end do

    ! Planes are in length_scale (nm)
    planes_z = planes_z * length_scale

    !time_step: The size of the time step
    time_step = time_step * time_scale
    time_step2 = time_step**2 ! Time_step squared

    ! Temperature, pressure and density
    P_abs = P_abs * P_ntp
    n_d = P_abs/(k_b*T_temp)

    ! steps: Number of time steps that the program will simulate
    if (steps <= 0) then
      print '(a, i0)', 'RUMDEED: ERROR STEPS must be positive, STEPS = ', steps
      error stop 1
    end if

    if (atom_time_interval /= 0) then
      two_time_step = .true.
    else
      two_time_step = .false.
    end if

    call Read_Cross_Section_Data()

    call Read_Polarso_Variables()

    open(newunit=ud_debug, iostat=IFAIL, file='debug.dt', status='replace', action='write')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file debug.dt'
      error stop 1
    end if

    !write(ud_debug, NML=input_test)

    !close(unit=ud_debug, iostat=IFAIL, status='keep')

  end subroutine Read_Input_Variables

  ! ----------------------------------------------------------------------------
  ! Check the input variables that only matter for some emission or collision
  ! modes, or when an option is turned on. Called before they are scaled to SI.
  subroutine Check_Mode_Variables()
    integer :: emit

    ! Size of the emitters. The cylindrical tip and the torus take their geometry
    ! from the source code and the mesh data.
    select case (EMISSION_MODE)
    case (EMISSION_PHOTO, EMISSION_FIELD, EMISSION_FIELD_2D_2DEG_C, EMISSION_FIELD_2D_2DEG_NC, &
        & EMISSION_FIELD_2D_DIRAC_C, EMISSION_FIELD_2D_DIRAC_NC, EMISSION_FIELD_THERMO, EMISSION_FIELD_V2)
      if (any(emitters_dim(1:2, 1:nrEmit) <= 0.0d0)) then
        print '(a)', 'RUMDEED: ERROR EMITTERS_DIM(1:2) must be positive'
        do emit = 1, nrEmit
          print '(a, i0, a, 2es12.4)', 'RUMDEED: EMITTERS_DIM(1:2, ', emit, ') = ', emitters_dim(1:2, emit)
        end do
        error stop 1
      end if
    case (EMISSION_TIP)
      if (any(emitters_dim(1:3, 1) <= 0.0d0)) then
        print '(a)', 'RUMDEED: ERROR EMITTERS_DIM(1:3) must be positive for the tip'
        print '(a, 3es12.4)', 'RUMDEED: EMITTERS_DIM(1:3, 1) = ', emitters_dim(1:3, 1)
        error stop 1
      end if
      ! The field for unit voltage (Ramo current) is the field divided by V_s
      if (abs(V_s) <= 0.0d0) then
        print '(a)', 'RUMDEED: ERROR V_S must not be zero for the tip'
        error stop 1
      end if
    case default
      continue
    end select

    if (P_abs < 0.0d0) then
      print '(a, es12.4)', 'RUMDEED: ERROR P_abs must not be negative, P_abs = ', P_abs
      error stop 1
    end if

    if ((collision_mode < 0) .or. (collision_mode > 4)) then
      print '(a, i0)', 'RUMDEED: ERROR unknown COLLISION_MODE = ', collision_mode
      print '(a)', 'RUMDEED: It must be from 0 (no collisions) to 4'
      error stop 1
    end if

    if (collision_mode /= 0) then
      if (P_abs <= 0.0d0) then
        print '(a)', 'RUMDEED: ERROR P_abs must be positive when COLLISION_MODE is not 0'
        error stop 1
      end if

      if ((ion_atom_ratio < 0.0d0) .or. (ion_atom_ratio > 1.0d0)) then
        print '(a, es12.4)', 'RUMDEED: ERROR ION_ATOM_RATIO must be from 0 to 1, ION_ATOM_RATIO = ', ion_atom_ratio
        error stop 1
      end if

      ! The step an ion is removed in is the current step + ion_life_time
      if ((ion_life_time < 1) .or. (ion_life_time > huge(ion_life_time) - max(steps, 0))) then
        print '(a, i0)', 'RUMDEED: ERROR ION_LIFE_TIME is not positive or too large, ION_LIFE_TIME = ', ion_life_time
        error stop 1
      end if
    end if

    if (N_ic_max < 0) then
      print '(a, i0)', 'RUMDEED: ERROR N_IC_MAX must not be negative, N_IC_MAX = ', N_ic_max
      error stop 1
    end if

    if (((sample_atom_file .eqv. .true.) .and. (sample_atom_rate < 1)) .or. &
      & ((sample_elec_file .eqv. .true.) .and. (sample_elec_rate < 1))) then
      print '(a, i0, a, i0)', 'RUMDEED: ERROR the sampling rates must be positive, SAMPLE_ATOM_RATE = ', &
            & sample_atom_rate, ', SAMPLE_ELEC_RATE = ', sample_elec_rate
      error stop 1
    end if

    if ((cuba_method < cuba_method_suave) .or. (cuba_method > cuba_method_cuhre)) then
      print '(a, i0)', 'RUMDEED: ERROR CUBA_METHOD must be 1, 2 or 3, CUBA_METHOD = ', cuba_method
      error stop 1
    end if

    if ((cuba_epsabs < 0.0d0) .or. (cuba_epsrel < 0.0d0)) then
      print '(a, 2es12.4)', 'RUMDEED: ERROR CUBA_EPSABS and CUBA_EPSREL must not be negative: ', cuba_epsabs, cuba_epsrel
      error stop 1
    end if
    if (max(cuba_epsabs, cuba_epsrel) <= 0.0d0) then
      print '(a)', 'RUMDEED: ERROR CUBA_EPSABS and CUBA_EPSREL are both zero, no integration can reach that accuracy'
      error stop 1
    end if

    if ((cuba_mineval < 0) .or. (cuba_maxeval < 1)) then
      print '(a)', 'RUMDEED: ERROR CUBA_MINEVAL must not be negative and CUBA_MAXEVAL must be positive'
      print '(a, i0, a, i0)', 'RUMDEED: CUBA_MINEVAL = ', cuba_mineval, ', CUBA_MAXEVAL = ', cuba_maxeval
      error stop 1
    end if
    ! Cuba uses 4-byte integers, also in POLARSO builds
    if ((cuba_mineval > cuba_maxeval) .or. (int(cuba_maxeval, kind=8) > 2147483647_int64)) then
      print '(a)', 'RUMDEED: ERROR CUBA_MAXEVAL must be from CUBA_MINEVAL to 2147483647'
      print '(a, i0, a, i0)', 'RUMDEED: CUBA_MINEVAL = ', cuba_mineval, ', CUBA_MAXEVAL = ', cuba_maxeval
      error stop 1
    end if
    if ((cuba_method == cuba_method_suave) .and. (cuba_maxeval < cuba_suave_nnew)) then
      print '(a, i0, a, i0)', 'RUMDEED: ERROR CUBA_MAXEVAL must be at least ', cuba_suave_nnew, &
            & ' with CUBA_METHOD = 1 (Suave), CUBA_MAXEVAL = ', cuba_maxeval
      error stop 1
    end if
  end subroutine Check_Mode_Variables

  ! ----------------------------------------------------------------------------
  ! Initialize the program
  ! allocate and initilize variables, open data files for writing, etc.
  subroutine Init()
    integer :: IFAIL
    character(len=128)  :: filename
    !integer, dimension(:), allocatable :: my_seed

    ! Allocate arrays
    allocate(particles_cur_pos(1:3, 1:MAX_PARTICLES))
    allocate(particles_prev_pos(1:3, 1:MAX_PARTICLES))
    allocate(particles_last_col_pos(1:3, 1:MAX_PARTICLES))
    allocate(particles_cur_vel(1:3, 1:MAX_PARTICLES))
    !allocate(particles_prev_vel(1:3, 1:MAX_PARTICLES))
    allocate(particles_cur_accel(1:3, 1:MAX_PARTICLES))
    allocate(particles_prev_accel(1:3, 1:MAX_PARTICLES))
    allocate(particles_prev2_accel(1:3, 1:MAX_PARTICLES))
    allocate(particles_nearest_dist(1:MAX_PARTICLES))
    allocate(particles_nearest_id(1:MAX_PARTICLES))

    allocate(particles_charge(1:MAX_PARTICLES))
    allocate(particles_species(1:MAX_PARTICLES))
    allocate(particles_mass(1:MAX_PARTICLES))
    allocate(particles_step(1:MAX_PARTICLES))
    allocate(particles_emitter(1:MAX_PARTICLES))
    allocate(particles_section(1:MAX_PARTICLES))
    allocate(particles_life(1:MAX_PARTICLES))
    allocate(particles_id(1:MAX_PARTICLES))

    allocate(particles_mask(1:MAX_PARTICLES))
    allocate(particles_elec_mask(1:MAX_PARTICLES))
    allocate(particles_ion_mask(1:MAX_PARTICLES))
    allocate(particles_atom_mask(1:MAX_PARTICLES))

    allocate(particles_elec_pointer(1:MAX_PARTICLES))
    allocate(particles_ion_pointer(1:MAX_PARTICLES))
    allocate(particles_atom_pointer(1:MAX_PARTICLES))
    allocate(particles_inverse_pointer(1:MAX_PARTICLES))

    allocate(particles_cur_energy(1:MAX_PARTICLES))
    allocate(particles_ion_cross_sec(1:MAX_PARTICLES))
    allocate(particles_ion_cross_rad(1:MAX_PARTICLES))
    allocate(particles_recom_cross_rad(1:MAX_PARTICLES))
    allocate(particles_tot_cross_sec(1:MAX_PARTICLES))

    allocate(life_time(1:MAX_LIFE_TIME, 1:nrSpecies))
    allocate(ramo_current(1:nrSpecies))

    particles_cur_pos      = 0.0d0
    particles_prev_pos     = 0.0d0
    particles_last_col_pos = 0.0d0
    particles_cur_vel      = 0.0d0
    particles_cur_accel    = 0.0d0
    particles_prev_accel   = 0.0d0
    particles_prev2_accel  = 0.0d0
    particles_charge       = 0.0d0
    particles_species      = 0
    particles_mass         = 0.0d0
    particles_step         = 0
    particles_emitter      = 0
    particles_section      = 0
    particles_life         = 0
    particles_mask         = .true.
    particles_elec_mask    = .true.
    particles_ion_mask     = .true.
    particles_atom_mask    = .true.
    particles_id           = 0

    ramo_current = 0.0d0
    ramo_current_emit(1:MAX_SECTIONS, 1:MAX_EMITTERS) = 0.0d0
    life_time = 0

    !V_cur = 0.0d0
    !V_prev = 0.0d0

    ! Start with an empty system
    nrPart      = 0
    nrElec      = 0
    nrIon       = 0
    nrAtom      = 0
    nrElecIon   = 0

    nrPart_remove = 0
    nrElec_remove = 0
    nrIon_remove  = 0
    nrAtom_remove = 0

    nrPart_removed = 0
    nrElec_removed = 0
    nrIon_removed = 0

    nrPart_remove_top = 0
    nrPart_remove_bot = 0
    nrPart_remove_recom = 0
    nrPart_remove_ion = 0
    nrPart_remove_life = 0
    nrElec_remove_top = 0
    nrElec_remove_bot = 0
    nrElec_remove_recom = 0
    nrElec_remove_ion = 0
    nrIon_remove_top  = 0
    nrIon_remove_bot  = 0
    nrIon_remove_recom = 0
    nrIon_remove_life = 0
    nrAtom_remove_ion = 0

    nrPart_dropped = 0
    nrSection_clamped = 0
    nrEmit_index_invalid = 0
    nrFN_l_clamped = 0
    nrCuba_inaccurate = 0
    nrWork_emit_type_unknown = 0

    ! ID starts with 0
    nrID = 0

    !progress(10) = 1.0*steps
    progress(9) = nint(0.9d0*steps)
    progress(8) = nint(0.8d0*steps)
    progress(7) = nint(0.7d0*steps)
    progress(6) = nint(0.6d0*steps)
    progress(5) = nint(0.5d0*steps)
    progress(4) = nint(0.4d0*steps)
    progress(3) = nint(0.3d0*steps)
    progress(2) = nint(0.2d0*steps)
    progress(1) = nint(0.1d0*steps)

    call init_random_seed()

    ! Catch SIGINT (Ctrl+C) and SIGUSR1 (slurm) to end the main loop in order.
    ! The test suite has no main loop, so there the signals keep stopping the program.
    if (EMISSION_MODE /= EMISSION_TEST) then
      if (Install_Stop_Signals() /= 0) then
        print '(a)', 'RUMDEED: WARNING unable to catch the signals SIGINT and SIGUSR1'
      end if
    end if

    ! Create folder for output files
#if defined(__PGI)
    call system('mkdir -p out/')
#else
    call execute_command_line ('mkdir -p out/')
#endif

    ! Set the number of cores Cuba should use to 0, i.e. no parallelization in cuba.
    call cubacores(0, 1000)

    ! Open data file for writing
    open(newunit=ud_pos, iostat=IFAIL, file='out/position.bin', status='REPLACE', action='write', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file position.bin. ABORTING'
      error stop 1
    end if

    ! open(newunit=ud_vel, iostat=IFAIL, file='velocity.dt', status='REPLACE', action='write')
    ! if (IFAIL /= 0) then
    !   print *, 'RUMDEED: Failed to open file velocity.dt. ABORTING'
    !   stop
    ! end if

    open(newunit=ud_emit, iostat=IFAIL, file='out/emitted.dt', status='REPLACE', action='write')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file emitted.dt. ABORTING'
      error stop 1
    end if

    open(newunit=ud_absorb, iostat=IFAIL, file='out/absorbed.dt', status='REPLACE', action='write')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file absorbed.dt. ABORTING'
      error stop 1
    end if

    open(newunit=ud_absorb_top, iostat=IFAIL, file='out/absorbed_top.dt', status='REPLACE', action='write')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file absorbed_top.dt. ABORTING'
      error stop 1
    end if

    open(newunit=ud_absorb_bot, iostat=IFAIL, file='out/absorbed_bot.dt', status='REPLACE', action='write')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file absorbed_bot.dt. ABORTING'
      error stop 1
    end if

    open(newunit=ud_absorb_recom, iostat=IFAIL, file='out/absorbed_recom.dt', status='REPLACE', action='write')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file absorbed_recom.dt. ABORTING'
      error stop 1
    end if

    open(newunit=ud_absorb_life, iostat=IFAIL, file='out/absorbed_life.dt', status='REPLACE', action='write')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file absorbed_life.dt. ABORTING'
      error stop 1
    end if

    open(newunit=ud_ramo, iostat=IFAIL, file='out/ramo_current.dt', status='REPLACE', action='write')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file ramo_current.dt. ABORTING'
      error stop 1
    end if

    open(newunit=ud_ramo_sec, iostat=IFAIL, file='out/ramo_current.bin', status='REPLACE', action='WRITE', &
       & access='STREAM', asynchronous='YES')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file ramo_current.bin. ABORTING'
      error stop 1
    end if

    open(newunit=ud_ionization_data,iostat=IFAIL,file='out/ionization_data.bin',status='REPLACE',action='WRITE', &
      & access='STREAM')
    if (IFAIL /= 0) then
      print*, 'RUMDEED: Failed to open file ionization_data.bin. ABORTING'
      error stop 1
    end if

    open(newunit=ud_recombination_data,iostat=IFAIL,file='out/recombination_data.bin',status='REPLACE',action='WRITE', &
      & access='STREAM')
    if (IFAIL /= 0) then
      print*, 'RUMDEED: Failed to open file recombination_data.bin. ABORTING'
      error stop 1
    end if

    open(newunit=ud_volt, iostat=IFAIL, file='out/volt.dt', status='REPLACE', action='write')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file volt.dt. ABORTING'
      error stop 1
    end if

    open(newunit=ud_field, iostat=IFAIL, file='out/field.dt', status='replace', action='write')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file field.dt'
      error stop 1
    end if

    open(newunit=ud_laplace_average_field, iostat=IFAIL, file='out/laplace_average_field.dt', status='replace', action='write')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file laplace_average_field.dt'
      error stop 1
    end if

    open(newunit=ud_grid, iostat=IFAIL, file='out/laplace_grid.dt', status='replace', action='write')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file laplace_grid.dt'
      error stop 1
    end if

    open(newunit=ud_coll, iostat=IFAIL, file='out/collisions.dt', status='replace', action='write')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file collisions.dt'
      error stop 1
    end if

    open(newunit=ud_integrand, iostat=IFAIL, file='out/integration.dt', status='replace', action='write')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file integration.dt'
      error stop 1
    end if

    open(newunit=ud_gauss, iostat=IFAIL, file='out/gauss.dt', status='replace', action='write')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file gauss.dt'
      error stop 1
    end if

    open(newunit=ud_mh, iostat=IFAIL, file='out/mh.bin', &
    status='REPLACE', action='WRITE', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file mh.bin. ABORTING'
      error stop 1
    end if

    !------------------------------------------------------------------------------------
    ! Emission density
    open(newunit=ud_density_emit, iostat=IFAIL, file='out/density_emit.bin', &
    status='REPLACE', action='WRITE', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file density_emit.bin. ABORTING'
      error stop 1
    end if

    open(newunit=ud_density_emit_ion, iostat=IFAIL, file='out/density_emit_ion.bin', &
    status='REPLACE', action='WRITE', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file density_emit_ion.bin. ABORTING'
      error stop 1
    end if

    open(newunit=ud_density_emit_elec, iostat=IFAIL, file='out/density_emit_elec.bin', &
    status='REPLACE', action='WRITE', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file density_emit_elec.bin. ABORTING'
      error stop 1
    end if

    open(newunit=ud_density_emit_atom, iostat=IFAIL, file='out/density_emit_atom.bin', &
    status='REPLACE', action='WRITE', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file density_emit_atom.bin. ABORTING'
      error stop 1
    end if

    !-------------------------------------------------------------------------------------
    ! Absorbsion density
    open(newunit=ud_density_absorb_top, iostat=IFAIL, file='out/density_absorb_top.bin', &
         status='REPLACE', action='WRITE', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file density_absorb_top.bin. ABORTING'
      error stop 1
    end if

    open(newunit=ud_density_absorb_bot, iostat=IFAIL, file='out/density_absorb_bot.bin', &
         status='REPLACE', action='WRITE', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file density_absorb_bin.dt. ABORTING'
      error stop 1
    end if

    open(newunit=ud_density_absorb_recom, iostat=IFAIL, file='out/density_absorb_recom.bin', &
         status='REPLACE', action='WRITE', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file density_absorb_recom_bin.dt. ABORTING'
      error stop 1
    end if

    !-------------------------------------------------------------------------------------
    ! Files for planes
    do i = 1, planes_N
      if (planes_z(i) > 0.0d0) then
        write(filename, '(a11, i0, a4)') 'out/planes-', i, '.bin'
        open(newunit=planes_ud(i), iostat=IFAIL, file=filename, status='REPLACE', action='WRITE', access='STREAM')
        if (IFAIL /= 0) then
          print *, 'RUMDEED: Failed to open file for planes. ABORTING'
          error stop 1
        end if
      else
        planes_ud(i) = -1
      end if
    end do

  end subroutine Init

  !---------------------------------------------------------------------------------------
  ! Set a random seed to use
  ! Taken from
  ! https://gcc.gnu.org/onlinedocs/gcc-4.7.4/gfortran/RANDOM_005fSEED.html
  subroutine init_random_seed()
    use, intrinsic :: iso_c_binding, only: c_int
    implicit none
    ! POSIX getpid() through C interoperability. This works with every
    ! compiler, unlike the GNU getpid() extension (which needed IFPORT for
    ! Intel and explicit interfaces for nvfortran/PGI and AOCC).
    interface
      integer(c_int) function c_getpid() bind(C, name='getpid')
        import :: c_int
        implicit none
      end function c_getpid
    end interface
    !integer, allocatable :: my_seed(:)
    integer :: i, n, un, istat, dt(8), pid, t(2), s
    integer(8) :: count, tms

    call random_seed(size = n)
    allocate(my_seed(n))
    ! First try if the OS provides a random number generator
    open(newunit=un, file='/dev/urandom', access='stream', &
         form='unformatted', action='read', status='old', iostat=istat)
    if (istat == 0) then
       read(un) my_seed
       close(un)
    else
       ! Fallback to XOR:ing the current time and pid. The PID is
       ! useful in case one launches multiple instances of the same
       ! program in parallel.
       call system_clock(count)
       if (count /= 0) then
          t = transfer(count, t)
       else
          call date_and_time(values=dt)
          tms = (dt(1) - 1970) * 365_int64 * 24 * 60 * 60 * 1000 &
               + dt(2) * 31_int64 * 24 * 60 * 60 * 1000 &
               + dt(3) * 24 * 60 * 60 * 60 * 1000 &
               + dt(5) * 60 * 60 * 1000 &
               + dt(6) * 60 * 1000 + dt(7) * 1000 &
               + dt(8)
          t = transfer(tms, t)
       end if
       s = ieor(t(1), t(2))
       pid = int(c_getpid()) + 1099313 ! Add a prime
       s = ieor(s, pid)
       if (n >= 3) then
          my_seed(1) = t(1) + 36343
          my_seed(2) = t(2) + 72679
          my_seed(3) = pid
          if (n > 3) then
             my_seed(4:) = s + 37 * (/ (i, i = 0, n - 4) /)
          end if
       else
          my_seed = s + 37 * (/ (i, i = 0, n - 1 ) /)
       end if
    end if
    call random_seed(put=my_seed)
  end subroutine init_random_seed

  ! ----------------------------------------------------------------------------
  ! Flush data written to files such that it can be read
  ! subroutine Flush_Data()

  !   flush(ud_emit)
  !   flush(ud_absorb)
  !   flush(ud_volt)
  !   flush(ud_field)
  !   flush(ud_debug)

  !   flush(ud_density_emit)

  !   flush(ud_density_absorb_top)
  !   flush(ud_density_absorb_bot)

  ! end subroutine Flush_Data

  !----------------------------------------------------------------------------
  ! Check that all needed procedure pointers are associated
  ! ptr_Check_Boundary
  ! ptr_Do_Emission
  ! ptr_field_E
  ! ptr_Image_Charge_effect
  ! ptr_E_zunit
  subroutine Check_Pointers()
    implicit none

    if (.not. associated(ptr_Do_Emission)) then
      print *, 'RUMDEED: ERROR ptr_Do_Emission not associated'
      error stop 1
    end if

    if (.not. associated(ptr_field_E)) then
      print *, 'RUMDEED: ERROR ptr_field_E not associated'
      error stop 1
    end if

    if (.not. associated(ptr_Check_Boundary)) then
      print *, 'RUMDEED: ERROR ptr_Check_Boundary not associated'
      error stop 1
    end if

    if (.not. associated(ptr_E_zunit)) then
      print *, 'RUMDEED: ERROR ptr_E_zunit not associated'
      error stop 1
    end if

    if (.not. associated(ptr_Image_Charge_effect)) then
      print *, 'RUMDEED: ERROR ptr_Image_Charge_effect not associated'
      error stop 1
    end if
  end subroutine Check_Pointers


  ! ----------------------------------------------------------------------------
  ! Write out parameters, constants and initial variables used when the program starts
  subroutine Write_Initial_Variables()
    implicit none
    integer                     :: ud_init, IFAIL
    character(len=*), parameter :: fmt_int = '(a, tr8, i8, tr6, a)'
    character(len=*), parameter :: fmt_rel = '(a, tr2, ES16.6, tr2, a)'
    !character(len=*), parameter :: fmt_cmp = "(a, tr2, '(', G16.6, ',', G16.6, ')', tr2, a)"

    ! Open file 'init.dt' for writing
    open(newunit=ud_init, iostat=IFAIL, file='out/init.dt', status='REPLACE', action='write')
    if (IFAIL /= 0) then
      print *, 'Failed to open file init.dt. ABORTING'
      error stop 1
    end if


    write(ud_init, *) 'Vacuum Electronics Molecular Dynamics'
    write(ud_init, *) 'Values used for constans and variables'
    write(ud_init, *)

    write(ud_init, *) '---------------------------------------------------------'
    write(ud_init, '(a)') material
    write(ud_init, fmt_rel) 'epsilon_r  = ', epsilon_r, 'Relative permittivity'
    write(ud_init, fmt_rel) 'm_eeff     = ', m_eeff,    'Effective mass for electrons'
    write(ud_init, fmt_rel) 'm_ieff     = ', m_ieff,    'Effective mass for ions'
    !write(ud_init, fmt_rel) 'm_heff     = ', m_heff,    'Effective mass for holes'
    write(ud_init, *) '---------------------------------------------------------'
    write(ud_init, *)
    write(ud_init, *)

    write(ud_init, *) '---------------------------------------------------------'
    write(ud_init, fmt_rel) 'length_scale    = ', length_scale, 'The length scale used for output (m)'
    write(ud_init, fmt_rel) 'time_scale      = ', time_scale,   'The time scale used for output (s)'
    write(ud_init, fmt_rel) 'vel_scale       = ', vel_scale,    'The velocity scale used for output (m/s)'
    write(ud_init, fmt_rel) 'cur_scale       = ', cur_scale,    'The current scale used for output (A)'
    write(ud_init, fmt_rel) 'time_step       = ', time_step,    'Size of the time_step used in the Verlet integration (s)'
    write(ud_init, fmt_int) 'steps           = ', steps,        'Number of time steps in the Verlet integration'
    write(ud_init, *) '---------------------------------------------------------'
    write(ud_init, *)
    write(ud_init, *)

    !write(ud_init, fmt_rel) 'pre_fac_c     = ', pre_fac_c,     'Coulomb prefactor e_q^2/(4 \pi \epsilon_0 m_e)'
    !write(ud_init, fmt_rel) 'pre_fac_E     = ', pre_fac_E,     'Electric field prefactor q_e/m_e'
    !write(ud_init, *)

    write(ud_init, *) '---------------------------------------------------------'
    write(ud_init, fmt_int) 'MAX_PARTICLES       = ', MAX_PARTICLES, 'Maximum number of electrons in the system'
    !write(ud_init, fmt_int) 'SEED                = ', SEED,          'Seed value used in the random number generator'
    write(ud_init, '(a, tr8, *(i12))') 'my_seed             = ', my_seed(:)
    !write(ud_init, fmt_int) 'MAX_EMISSION_TRY    = ', MAX_EMISSION_TRY,    'Maximum number of failed emission attempts'
    !write(ud_init, fmt_int) 'MAX_TIME_STEP_WRITE = ', MAX_TIME_STEP_WRITE, 'Maximum number of times steps to output data'
    write(ud_init, *) '---------------------------------------------------------'
    write(ud_init, *)
    write(ud_init, *)

    write(ud_init, *) '---------------------------------------------------------'
    write(ud_init, fmt_rel) 'V_s           = ', V_s,        'The Voltage from the source'
    write(ud_init, fmt_rel) 'box_dim_x     = ', box_dim(1), 'System x-length'
    write(ud_init, fmt_rel) 'box_dim_y     = ', box_dim(2), 'System y-length'
    write(ud_init, fmt_rel) 'box_dim_z     = ', box_dim(3), 'System z-length'
    write(ud_init, fmt_rel) 'd             = ', d,          'Gap spacing in the system'
    write(ud_init, fmt_rel) 'E_z           = ', E_z,        'Y-component of the electric field in the system'
    write(ud_init, *) '---------------------------------------------------------'
    !write(ud_init, *)
    !write(ud_init, *)
    write(ud_init, *) '---------------------------------------------------------'
    write(ud_init, fmt_int) 'NrEmit        = ', NrEmit,        'Number of emitters'
    write(ud_init, fmt_int) 'EMISSION_MODE = ', EMISSION_MODE, 'The emission mechanism'
    write(ud_init, *) '---------------------------------------------------------'
    write(ud_init, *) 'GIT VERSION'
#if defined(_GIT_VERSION_)
    write(ud_init, *) _GIT_VERSION_
#endif

    ! Close file 'init.dt'
    close(unit=ud_init, status='keep')

    open(newunit=ud_init, iostat=IFAIL, file='out/init.bin', status='REPLACE', action='write', access='STREAM')
    if (IFAIL /= 0) then
      print *, 'Failed to open file init.dt. ABORTING'
      error stop 1
    end if

    write(unit=ud_init) epsilon_r, m_eeff, m_ieff, length_scale, time_scale, vel_scale, cur_scale, &
                        MAX_PARTICLES, MAX_EMITTERS, MAX_SECTIONS, MAX_LIFE_TIME

    close(unit=ud_init, status='keep')
  end subroutine Write_Initial_Variables


  ! ----------------------------------------------------------------------------
  ! Clean up after the program
  ! Deallocate variables, close files, etc.
  subroutine Clean_up()
    integer :: i

    ! Close file descriptors
    close(unit=ud_pos, status='keep')
    !close(unit=ud_vel, iostat=IFAIL, status='keep')
    close(unit=ud_emit,  status='keep')
    close(unit=ud_absorb,  status='keep')
    close(unit=ud_absorb_top, status='keep')
    close(unit=ud_absorb_bot, status='keep')
    close(unit=ud_absorb_recom, status='keep')
    close(unit=ud_absorb_life, status='keep')
    close(unit=ud_ramo, status='keep')
    close(unit=ud_ramo_sec, status='keep')
    close(unit=ud_ionization_data, status='keep')
    close(unit=ud_recombination_data, status='keep')
    close(unit=ud_volt, status='keep')
    close(unit=ud_field,status='keep')
    close(unit=ud_laplace_average_field,status='keep')
    close(unit=ud_grid,status='keep')
    close(unit=ud_coll,status='keep')
    close(unit=ud_integrand, status='keep')
    close(unit=ud_gauss, status='keep')
    close(unit=ud_mh, status='keep')
    close(unit=ud_debug, status='keep')

    close(unit=ud_density_emit, status='keep')
    close(unit=ud_density_emit_ion, status='keep')
    close(unit=ud_density_emit_elec, status='keep')
    close(unit=ud_density_emit_atom, status='keep')
    close(unit=ud_density_absorb_top, status='keep')
    close(unit=ud_density_absorb_bot, status='keep')
    close(unit=ud_density_absorb_recom, status='keep')

    ! Planes with planes_z <= 0 are disabled and were never opened (see Init).
    ! Test planes_z, not planes_ud: newunit= unit numbers are negative too.
    do i = 1, planes_N
      if (planes_z(i) > 0.0d0) then
        close(unit=planes_ud(i), status='keep')
      end if
    end do

    ! Deallocate arrays
    deallocate(particles_cur_pos)
    deallocate(particles_prev_pos)
    deallocate(particles_last_col_pos)
    deallocate(particles_cur_vel)
    !deallocate(particles_prev_vel)
    deallocate(particles_cur_accel)
    deallocate(particles_prev_accel)
    deallocate(particles_prev2_accel)
    deallocate(particles_charge)
    deallocate(particles_species)
    deallocate(particles_mass)
    deallocate(particles_mask)
    deallocate(particles_elec_mask)
    deallocate(particles_ion_mask)
    deallocate(particles_atom_mask)
    deallocate(particles_emitter)
    deallocate(particles_section)
    deallocate(particles_life)
    deallocate(particles_id)
    deallocate(particles_step)
    deallocate(particles_nearest_dist)
    deallocate(particles_nearest_id)
    deallocate(particles_elec_pointer)
    deallocate(particles_ion_pointer)
    deallocate(particles_atom_pointer)
    deallocate(particles_inverse_pointer)
    deallocate(particles_cur_energy)
    deallocate(particles_ion_cross_sec)
    deallocate(particles_ion_cross_rad)
    deallocate(particles_recom_cross_rad)
    deallocate(particles_tot_cross_sec)

    deallocate(emitters_pos)
    deallocate(emitters_dim)
    deallocate(emitters_ring)
    deallocate(emitters_type)
    deallocate(emitters_delay)
    deallocate(nrElec_remove_top_emit)
    deallocate(ramo_current_emit)

    deallocate(ramo_current)
    deallocate(life_time)

    if (allocated(N2_tot_cross)) deallocate(N2_tot_cross)
    if (allocated(N2_ion_cross)) deallocate(N2_ion_cross)

    deallocate(my_seed)

    call PL_Clean_Up()

  end subroutine Clean_up
end program RUMDEED
