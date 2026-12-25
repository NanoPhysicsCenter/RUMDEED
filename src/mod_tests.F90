!-------------------------------------------!
! Module for unit and integration tests     !
! Kristinn Torfason                         !
! 10.09.17                                  !
!-------------------------------------------!

module mod_tests
  use mod_global
  use mod_pair
  use mod_verlet
  use mod_field_emission_v2
  use mod_work_function
  use mod_collisions, only: normal_dist, folded_normal_dist, folded_normal_max, &
                          & Calculate_Kramers_Cross_Section, Place_Atoms_Cylinder
  use mod_cuba_integration
  use mod_kevin_rjgtf_v2, only: Get_Kevin_Jgtf_v2, oGTF_ns
  use mod_polynomialroots, only: QuarticRoots
  implicit none

  private
  public :: Init_Test, Clean_Up_Test, Run_Tests, tests_passed, tests_failed

  ! ----------------------------------------------------------------------------
  ! Variables
  integer, dimension(:), allocatable :: nrEmitted_emitters
  integer                            :: nrElecEmitAll

  ! Test result counters. These are made public so that the main program can
  ! query them after the tests have run and set a non-zero exit code on failure.
  integer :: tests_passed = 0
  integer :: tests_failed = 0

  ! Constant used in MC integration
  double precision :: time_step_div_q0

  ! Parameters of the Gaussian peak integrand in the Cuba integration test
  double precision, parameter :: cuba_test_sig = 0.1d0
  double precision, parameter :: cuba_test_mu1 = 0.3d0
  double precision, parameter :: cuba_test_mu2 = 0.7d0

  ! Image charge positions cached by Prepare_Image_Charge_Test
  double precision, dimension(1:3, 1:8) :: test_ic_pos

  ! Passed / failed color strings
  character(len=16), parameter :: passed_str = achar(27)//'[32m PASSED'//achar(27)//'[0m'
  character(len=16), parameter :: failed_str = achar(27)//'[31m FAILED'//achar(27)//'[0m'

contains
    !-----------------------------------------------------------------------------
    ! Initialize the Field Emission
  subroutine Init_Test()
    ! Allocate the number of emitters
    nrEmit = 1
    allocate(nrEmitted_emitters(1:nrEmit))

    ! Initialize variables
    nrEmitted_emitters = 0 ! Number of electrons emitted from emitter number i in this time step

    ! Function that checks the boundary conditions for the System
    ptr_Check_Boundary => Check_Boundary_Planar

    ! Function for the electric field in the system
    ptr_field_E => field_E_planar

    ! The function that does the emission
    ptr_Do_Emission => Do_Test_Emission

    ! The function to do image charge effects
    ptr_Image_Charge_effect => Force_Image_charges_v2

    ! The unit electric field used by the Verlet integrator (Ramo current).
    ! Without this the integrator dereferences a null procedure pointer in the
    ! transit time test.
    ptr_E_zunit => E_zunit_planar

    ! Parameters used in the module
    time_step_div_q0 = time_step / q_0

    ! Initialize the Ziggurat algorithm
    !call zigset(my_seed(1))

  end subroutine Init_Test

  subroutine Clean_Up_Test()
    deallocate(nrEmitted_emitters)
  end subroutine Clean_Up_Test

  !-----------------------------------------------------------------------------
  ! Shared assertion helpers
  !
  ! These keep track of how many checks have passed or failed in the module
  ! level counters tests_passed / tests_failed. The main program inspects
  ! tests_failed after the tests have run and sets a non-zero exit code if any
  ! check failed. This is what allows the test suite to gate automation (CI).
  !-----------------------------------------------------------------------------

  ! Assert that a logical condition is true.
  subroutine Assert_True(cond, label)
    logical, intent(in)          :: cond
    character(len=*), intent(in) :: label

    if (cond .eqv. .true.) then
      tests_passed = tests_passed + 1
      print *, trim(label)//passed_str
    else
      tests_failed = tests_failed + 1
      print *, trim(label)//failed_str
    end if
  end subroutine Assert_True

  ! Assert that a scalar value is close to an expected value.
  ! Uses a relative tolerance (tolerance_rel), falling back to an absolute
  ! tolerance (tolerance_abs) when the expected value is (near) zero.
  subroutine Assert_Close(actual, expected, label)
    double precision, intent(in) :: actual, expected
    character(len=*), intent(in) :: label
    logical                      :: ok

    if (abs(expected) < tolerance_abs) then
      ok = (abs(actual - expected) < tolerance_abs)
    else
      ok = (abs(actual - expected)/abs(expected) < tolerance_rel)
    end if

    if (ok .eqv. .true.) then
      tests_passed = tests_passed + 1
      print *, trim(label)//passed_str
    else
      tests_failed = tests_failed + 1
      print *, trim(label)//failed_str
      print *, '  actual   = ', actual
      print *, '  expected = ', expected
    end if
  end subroutine Assert_Close

  ! Assert that a 3-vector is close to an expected 3-vector.
  ! Each component is compared with a relative tolerance (tolerance_rel),
  ! falling back to an absolute tolerance (tolerance_abs) for (near) zero
  ! components. This matches the component-wise idiom used throughout the file.
  subroutine Assert_Close_Vec(actual, expected, label)
    double precision, dimension(1:3), intent(in) :: actual, expected
    character(len=*), intent(in)                 :: label
    logical                                      :: ok
    integer                                      :: k

    ok = .true.
    do k = 1, 3
      if (abs(expected(k)) < tolerance_abs) then
        if (abs(actual(k) - expected(k)) >= tolerance_abs) ok = .false.
      else
        if (abs(actual(k) - expected(k))/abs(expected(k)) >= tolerance_rel) ok = .false.
      end if
    end do

    if (ok .eqv. .true.) then
      tests_passed = tests_passed + 1
      print *, trim(label)//passed_str
    else
      tests_failed = tests_failed + 1
      print *, trim(label)//failed_str
      print *, '  actual   = ', actual
      print *, '  expected = ', expected
    end if
  end subroutine Assert_Close_Vec

    !-----------------------------------------------------------------------------
    ! This subroutine gets called from main when the emitters should emit the electrons
  subroutine Do_Test_Emission(step)
    integer, intent(in)              :: step
    integer                          :: i, emit_step, species
    double precision                 :: cur_time, x, y, z
    integer                          :: ud_file
    double precision, dimension(1:3) :: par_pos, par_vel
    double precision                 :: x_0, y_0, z_0
    double precision                 :: x_1, y_1, z_1

    nrElecEmitAll = 0
    nrEmitted_emitters = 0

    ! open(newunit=ud_file, iostat=IFAIL, file='Test_1.bin', status='OLD', action='READ', access='STREAM')

    ! do
    !   read(unit=ud_file, iostat=IFAIL) x, y, z, emit_step, species
    !   if (IFAIL == 0) then
    !     if (emit_step == step) then
    !       par_pos(1) = x
    !       par_pos(2) = y
    !       par_pos(3) = z
    !       par_vel = 0.0d0

    !       ! Add a particle to the system
    !       call Add_Particle(par_pos, par_vel, species, step, 1, -1, 1)
    !     end if
    !   else
    !     exit
    !   end if
    ! end do

    ! close(unit=ud_file, status='keep')

    ! P1
    x_0 = 5.5d0*length_scale
    y_0 = -70.4d0*length_scale
    z_0 = 36.2d0*length_scale

    par_pos(1) = x_0
    par_pos(2) = y_0
    par_pos(3) = z_0
    par_vel = 0.0d0
    species = species_elec

    call Add_Particle(par_pos, par_vel, species, step, 1, -1, 1)

    ! P2
    x_1 = -33.4d0*length_scale
    y_1 = 4.0d0*length_scale
    z_1 = 45.3d0*length_scale

    par_pos(1) = x_1
    par_pos(2) = y_1
    par_pos(3) = z_1
    par_vel = 0.0d0
    species = species_elec

    call Add_Particle(par_pos, par_vel, species, step, 1, -1, 1)

    cur_time = time_step * step / time_scale ! Scaled in units of time_scale
    write (ud_emit, '(E14.6, *(tr8, i6))') cur_time, step, nrElecEmitAll, nrElec, &
                                                      & (nrEmitted_emitters(i), i = 1, nrEmit)
  end subroutine Do_Test_Emission

  subroutine Run_Tests()
    logical :: fe_v_y_ok

    ! Reset the counters in case the tests are run more than once.
    tests_passed = 0
    tests_failed = 0

    print *, ''
    call Test_Field_Emission_Module(fe_v_y_ok)
    call Assert_True(fe_v_y_ok, 'Field emission v_y')

    print *, ''
    call Test_FN_Functions()

    print *, ''
    call Test_Collision_Math()

    print *, ''
    call Test_Place_Atoms_Cylinder()

    print *, ''
    call Test_Collision_Records()
    call Test_Collision_Removals()
    call Test_Particle_Limit_Collisions()

    print *, ''
    call Test_oGTF()

    print *, ''
    call Test_Cuba_Integration()

    print *, ''
    call Test_Work_Function_Checkerboard()

    print *, ''
    call Test_Acceleration_Without_Image_Charge()

    print *, ''
    call Test_Image_Charge()
#if defined(_POLARSO_)
    call Test_Polarso_Field()
#endif


    print *, ''
    call Test_Particle_Bookkeeping()

    print *, ''
    call Test_Particle_Removal()

    print *, ''
    call Test_Remove_All_Particles()

    print *, ''
    call Test_Pointer_Arrays()

    print *, ''
    call Test_Planar_Field()

    print *, ''
    call Test_Planar_Batch_Field()

    print *, ''
    call Test_Planar_Specialized_Acceleration()
    call Test_Planar_Image_Charge_Pairs()
    call Test_Cached_Image_Charge_Pairs()
    call Test_Torus_Range_Margin()

    print *, ''
    call Test_Beeman_Kinematics()

    print *, ''
    call Test_TTS_Equivalence()

    print *, ''
    call Test_TTS_Staggered()

    print *, ''
    call Test_Transit_Time()

    print *, ''
    call Test_Torus_Boundary()


    print *, ''
    call Test_Tip_Acceleration()
    call Test_Tip_Image_Charge()
    call Test_Tip_Anode()

    ! The two whole-system tests run last: they replace the emission,
    ! boundary and field pointers with the production ones for their
    ! geometry (Init_Field_Emission_v2 / Init_Emission_Tip).
    print *, ''
    call Test_Planar_System()

    print *, ''
    call Test_Ring_Emitter()

    print *, ''
    call Test_Emission_Counters()
    call Test_Particle_Limit_Emission()

    print *, ''
    call Test_Tip_System()

#if defined(_OPENMP)
    print '(a)', 'Do OpenMP test'
#else
    print '(a)', 'Do Serial test'
#endif

    ! Print a summary of the results.
    print *, ''
    print '(a)', '----------------------------------------'
    print '(a, i0, a, i0, a)', 'RUMDEED: Test summary: ', tests_passed, ' passed, ', &
                             & tests_failed, ' failed'
    print '(a, i0)', 'RUMDEED: Total checks: ', (tests_passed + tests_failed)
    if (tests_failed > 0) then
      print *, achar(27)//'[31mRUMDEED: ONE OR MORE TESTS FAILED'//achar(27)//'[0m'
    else
      print *, achar(27)//'[32mRUMDEED: ALL TESTS PASSED'//achar(27)//'[0m'
    end if
    print '(a)', '----------------------------------------'
  end subroutine Run_Tests

  !-----------------------------------------------------------------------------
  ! Initialize an empty system with the given parameters for testing
  subroutine Setup_Test_System(d_test, delta_t_test, steps_test, V_test, use_ic, N_ic)
    double precision, intent(in) :: d_test, delta_t_test, V_test
    integer, intent(in)          :: steps_test, N_ic
    logical, intent(in)          :: use_ic

    ! Clear variables
    particles_cur_pos     = 0.0d0
    particles_prev_pos    = 0.0d0
    particles_cur_vel     = 0.0d0
    particles_cur_accel   = 0.0d0
    particles_prev_accel  = 0.0d0
    particles_prev2_accel = 0.0d0
    particles_charge      = 0.0d0
    particles_species     = 0
    particles_mass        = 0.0d0
    particles_step        = 0
    particles_mask        = .true.
    particles_id          = 0

    ramo_current = 0.0d0
    life_time = 0

    ! Start with an empty system
    nrPart     = 0
    nrElec     = 0
    nrIon      = 0
    nrAtom     = 0
    nrElecIon  = 0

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
    nrIon_remove_top = 0
    nrIon_remove_bot = 0
    nrIon_remove_recom = 0
    nrIon_remove_life = 0
    nrAtom_remove_ion = 0

    nrElec_remove_top_emit = 0

    ! Tests that exercise the two-time-step path set this themselves and are
    ! expected to restore it, but reset it here so a failing test cannot leak
    ! the mode into the tests that follow it.
    two_time_step = .false.

    ! ID starts with 0
    nrID = 0

    ! Set input variables
    box_dim = (/ 100.0d0*length_scale, 100.0d0*length_scale, d_test /)
    time_step = delta_t_test
    steps = steps_test
    V_s = V_test

    ! Init
    d = box_dim(3)
    V_d = V_s
    E_z = -1.0d0*V_d/d
    !E_zunit = -1.0d0/d ! Needs to be updated

    ! Temperature, pressure and density
    P_abs = P_abs * P_ntp
    n_d = P_abs/(k_b*T_temp)

    !time_step: The size of the time step
    !time_step = time_step * time_scale
    time_step2 = time_step**2 ! Time_step squared

    image_charge = use_ic
    N_ic_max = N_ic
  end subroutine Setup_Test_System

#if defined(_POLARSO_)
  !-----------------------------------------------------------------------------
  ! The POLARSO field of one electron at the cathode and the anode, compared to
  ! the image charge series. The first grid fits the gap, the second and third
  ! do not and must still end at the anode. The third is for a ring emitter,
  ! whose EMITTERS_DIM(3) is a width and not a height.
  subroutine Test_Polarso_Field()
    use mod_polarso, only: PL_Init_Solver, PL_Calculate_Field, PL_Calculate_Field_At, PL_Clean_Up
    double precision, parameter              :: d_test = 200.0d0*length_scale, V_test = 400.0d0
    double precision, parameter              :: tolerance = 0.05d0
    double precision, dimension(1:3), parameter :: polarso_steps = (/ 10.0d0, 9.0d0, 9.0d0 /)
    character(len=20), dimension(1:3), parameter :: names = [character(len=20) :: 'fitting grid', &
      & 'rounded grid', 'ring emitter']
    double precision, dimension(1:3)         :: pos, vel, field, dim_save, pos_save
    double precision                         :: exact, error_max
    integer                                  :: k, i, j, type_save

    print '(a)', 'Starting POLARSO field test'

    dim_save = emitters_dim(:, 1)
    pos_save = emitters_pos(:, 1)
    type_save = emitters_type(1)

    do k = 1, size(names)
      call Setup_Test_System(d_test, 0.25d-15, 10, V_test, .true., 0)
      emitters_pos(:, 1) = (/ -50.0d0, -50.0d0, 0.0d0 /)*length_scale
      emitters_dim(:, 1) = (/ 50.0d0, 50.0d0, merge(40.0d0, 0.0d0, k == 3) /)*length_scale
      emitters_ring(1:2, 1) = (/ 50.0d0, 10.0d0 /)*length_scale
      emitters_type(1) = merge(EMIT_RING, EMIT_RECTANGLE, k == 3)

      use_polarso = .true.
      polarso_dim = (/ 500.0d0, 500.0d0, 200.0d0 /)*length_scale
      polarso_pos = (/ -250.0d0, -250.0d0, 0.0d0 /)*length_scale
      polarso_step = polarso_steps(k)*length_scale
      polarso_padding = 0.0d0

      pos = (/ 0.0d0, 0.0d0, 100.0d0 /)*length_scale
      vel = 0.0d0
      call Add_Particle(pos, vel, species_elec, 1, 1, -1)
      call PL_Init_Solver()
      call PL_Calculate_Field()

      do j = 0, 1 ! Cathode and anode
        error_max = 0.0d0
        do i = 0, 6
          ! Just below the anode, roundoff can place it outside of the grid
          pos = (/ 10.0d0*i*length_scale, 0.0d0, j*d_test*(1.0d0 - 1.0d-9) /)
          field = PL_Calculate_Field_At(pos)
          exact = Electron_Field_z(pos(1), pos(3), 0.5d0*d_test, d_test)
          error_max = max(error_max, abs((field(3) + V_test/d_test)/exact - 1.0d0))
        end do
        print '(a, es10.2)', 'POLARSO field test: largest relative error ', error_max
        call Assert_True(error_max < tolerance, 'POLARSO field, '//trim(names(k))//merge(': anode  ', ': cathode', j == 1))
      end do

      call PL_Clean_Up()
      use_polarso = .false.
    end do

    emitters_dim(:, 1) = dim_save
    emitters_pos(:, 1) = pos_save
    emitters_type(1) = type_save
    call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 100, 2.0d3, .true., 0)

    print '(a)', 'POLARSO field test finished'

  contains
    ! z-component of the field a distance rho from an electron at height z_e
    ! between two grounded plates at 0 and gap
    double precision function Electron_Field_z(rho, z, z_e, gap)
      double precision, intent(in) :: rho, z, z_e, gap
      double precision             :: dz
      integer                      :: n

      Electron_Field_z = 0.0d0
      do n = -200, 200
        dz = z - (2.0d0*n*gap + z_e)
        Electron_Field_z = Electron_Field_z - dz/sqrt(rho**2 + dz**2)**3
        dz = z - (2.0d0*n*gap - z_e)
        Electron_Field_z = Electron_Field_z + dz/sqrt(rho**2 + dz**2)**3
      end do
      Electron_Field_z = Electron_Field_z*q_0/(4.0d0*pi*epsilon_0)
    end function Electron_Field_z
  end subroutine Test_Polarso_Field
#endif

  subroutine Test_Acceleration_Without_Image_Charge()
    double precision, dimension(1:3) :: R_1, R_1a, R_1b
    double precision, dimension(1:3) :: R_2, R_2a, R_2b
    double precision, dimension(1:3) :: R_3, R_3a, R_3b
    double precision, dimension(1:3) :: E_test, par_vel, E_pos, E_python, E_F

    double precision, dimension(1:3) :: a_1, a_12, a_13, a_1E, a_1_res
    double precision, dimension(1:3) :: a_2, a_21, a_23, a_2E, a_2_res
    double precision, dimension(1:3) :: a_3, a_31, a_32, a_3E, a_3_res

    double precision, parameter      :: d_test = 100.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d0 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step

    double precision, parameter      :: pre_fac_c_test = q_0**2/(4.0d0*pi*epsilon_0*epsilon_r)
    !double precision, parameter      :: pre_fac_E_test = q_0/m_0

    print *, 'Running test for acceleration without image charge'

    ! Electric field in the system (Planar case)
    E_test = (/ 0.0d0, 0.0d0, -1.0d0*V_test/d_test /)

    !--------------------------------------------------------------------------
    ! Location of particles

    ! Particle 1 with negative charge
    R_1 = (/  3.0d0, -10.0d0, 2.0d0 /) * length_scale

    ! Particle 2 with negative charge
    R_2 = (/ -9.0d0,  26.0d0, 80.0d0 /) * length_scale

    ! Particle 3 with positive charge
    R_3 = (/  6.0d0, -24.0d0, 56.53d0 /) * length_scale

    !--------------------------------------------------------------------------
    ! Calculate the acceleration
    ! Particle 1
    ! Acceleration from other particles
    a_12  = +1.0d0*pre_fac_c_test/m_0 * (R_1 - R_2) / norm2(R_1 - R_2)**3
    a_13  = -1.0d0*pre_fac_c_test/m_0 * (R_1 - R_3) / norm2(R_1 - R_3)**3

    ! Acceleration from the electric field in the diode
    a_1E = -1.0d0*q_0/m_0 * E_test

    ! Total acceleration 1
    a_1 = a_12 + a_13 + a_1E

    ! Particle 2
    ! Acceleration from other particles
    a_21  = +1.0d0*pre_fac_c_test/m_0 * (R_2 - R_1) / norm2(R_2 - R_1)**3
    a_23  = -1.0d0*pre_fac_c_test/m_0 * (R_2 - R_3) / norm2(R_2 - R_3)**3

    ! Acceleration from the electric field in the diode
    a_2E = -1.0d0*q_0/m_0 * E_test

    ! Total aceleration on particle 2
    a_2 = a_21 + a_23 + a_2E

    ! Particle 3
    ! Acceleration from other particles
    a_31  = -1.0d0*pre_fac_c_test/m_N2p * (R_3 - R_1) / norm2(R_3 - R_1)**3
    a_32  = -1.0d0*pre_fac_c_test/m_N2p * (R_3 - R_2) / norm2(R_3 - R_2)**3

    ! Acceleration from the electric field in the diode
    a_3E = +1.0d0*q_0/m_N2p * E_test

    ! Total acceleration on particle 3
    a_3 = a_31 + a_32 + a_3E

    ! Set input variables
    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .false., 0)

    ! Test the field at this location
    par_vel = (/ -4.55, -2.34, 96.44 /) * length_scale
    ! Field without any electrons in the system
    E_F = Calc_Field_at(par_vel)

    ! Add particles
    par_vel = 0.0d0
    call Add_Particle(R_1, par_vel, species_elec, 1, 0, -1)
    call Add_Particle(R_2, par_vel, species_elec, 1, 0, -1)
    call Add_Particle(R_3, par_vel, species_ion, 1, 0, -1)

    ! Add_Particle seeds the Beeman history with the vacuum-field
    ! acceleration. This test calls the acceleration routine directly, which
    ! accumulates on top of particles_cur_accel; clear the history first like
    ! the position update does in a production step.
    particles_cur_accel(:, 1:nrPart)   = 0.0d0
    particles_prev_accel(:, 1:nrPart)  = 0.0d0
    particles_prev2_accel(:, 1:nrPart) = 0.0d0

    call Update_Particle_Acceleration(1)
    ! call Calculate_Acceleration_Particles()

    ! Test the field at this location
    par_vel = (/ -4.55, -2.34, 96.44 /) * length_scale
    E_pos = Calc_Field_at(par_vel)

    ! Results from the acceleration
    a_1_res = particles_cur_accel(:, 1)
    a_2_res = particles_cur_accel(:, 2)
    a_3_res = particles_cur_accel(:, 3)

    call Assert_Close_Vec(a_1_res, a_1, 'Acceleration (no IC) particle 1')
    call Assert_Close_Vec(a_2_res, a_2, 'Acceleration (no IC) particle 2')
    call Assert_Close_Vec(a_3_res, a_3, 'Acceleration (no IC) particle 3')

    call Assert_Close_Vec(E_F, E_test, 'Electric field without particles in planar case')

    E_python = (/ -314559.29097098, 1423979.07058996, -20246038.87978313 /) ! Results from Python script (no image charge)
    call Assert_Close_Vec(E_pos, E_python, 'Electric field with particles')

    print *, 'Acceleration test without image charge finished'
    print *, ''
  end subroutine Test_Acceleration_Without_Image_Charge

  !-----------------------------------------------------------------------------
  ! Test the function Force_Image_charges_v2(pos_1, pos_2)
  subroutine Test_Image_Charge()
    ! Parameters for the test system
    double precision, parameter      :: d_test = 100.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d0 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step

    ! Particles
    double precision, parameter      :: q_1 = -1.0d0*q_0, q_2 = +1.0d0*q_0
    double precision, parameter      :: q_1_ic = -1.0d0*q_1, q_2_ic = -1.0d0*q_2
    double precision, dimension(1:3) :: R_1, R_2, R_1_IC, R_2_IC
    double precision, dimension(1:3) :: R_1_IC_1, R_1_IC_2, R_1_IC_3, R_1_IC_4, R_1_IC_5
    double precision, dimension(1:3) :: R_2_IC_1, R_2_IC_2, R_2_IC_3, R_2_IC_4, R_2_IC_5
    double precision                 :: q_1_IC_1, q_1_IC_2, q_1_IC_3, q_1_IC_4, q_1_IC_5
    double precision                 :: q_2_IC_1, q_2_IC_2, q_2_IC_3, q_2_IC_4, q_2_IC_5

    ! Calculation results
    double precision, dimension(1:3) :: F_R1, F_R2, F_IC_11, F_IC_12, F_IC_21, F_IC_13, F_IC_14, F_IC_15
    double precision, dimension(1:3) :: force_ic_11, force_ic_22, force_ic_12, force_ic_21

    print *, 'Testing image charge function "Force_Image_charges_v2(pos_1, pos_2)"'

    ! Set input variables
    ! The zero at the end means take into account only 1 image charge partner
    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .true., 0)

    ! We have two particles, an electron at,
    R_1 = (/  3.0d0, -10.0d0, 2.0d0 /) * length_scale
    ! and ion at,
    R_2 = (/  6.0d0, -24.0d0, 98.53d0 /) * length_scale

    ! Let's test the self interaction first
    force_ic_11 = q_1**2 * div_fac_c * Force_Image_charges_v2(R_1, R_1)

    ! The force should be given by Coulombs law
    ! F = 1/(4*pi*epsilon_0) * (r - r')/|r - r'|^3
    ! Here r is the location of the particle and r' is the location of the image charge
    ! The image charge is located below emitter. The force should only be in the z-direction,
    ! F_R1 = 1/(4*pi*epsilon_0) * (-q_1)*(+q_1)*(z - z')/|z - z'|^3 .
    ! We know that z' = -z so z - z' = z - (-z) = 2z, or,
    ! F_R1 = -q_1**2/(4*pi*epsilon_0) * 2z/(2z)^3 = -q_1**2/(4*pi*epsilon_0) * 1/(2z)^2

    F_R1 = 0.0d0
    F_R1(3) = -1.0d0*q_1**2/(4.0d0*pi*epsilon_0)*1.0d0/(2.0d0*R_1(3))**2

    call Assert_Close_Vec(force_ic_11, F_R1, 'Self interaction on particle 1')

    force_ic_22 = q_2**2 * div_fac_c * Force_Image_charges_v2(R_2, R_2)

    ! F_R2 = -q_2**2/(4*pi*epsilon_0) * 2z/(2z)^3 = -q_2**2/(4*pi*epsilon_0) * 1/(2z)^2

    F_R2 = 0.0d0
    F_R2(3) = -1.0d0*q_2**2/(4.0d0*pi*epsilon_0)*1.0d0/(2.0d0*R_2(3))**2

    call Assert_Close_Vec(force_ic_22, F_R2, 'Self interaction on particle 2')

    ! Test image charge force on particle 1 from particle 2
    ! Image charge of particle 2 is located at -z
    R_2_IC = R_2
    R_2_IC(3) = -1.0d0*R_2_Ic(3)

    F_IC_12 = q_1*q_2_ic/(4.0d0*pi*epsilon_0) * (R_1 - R_2_IC) / norm2(R_1 - R_2_IC)**3

    force_ic_12 = q_1*q_2 * div_fac_c * Force_Image_charges_v2(R_1, R_2)

    call Assert_Close_Vec(force_ic_12, F_IC_12, 'Image charge interaction on particle 1 from particle 2')

    ! Test image charge force on particle 2 from particle 1
    ! Image charge of particle 1 is located at -z
    R_1_IC = R_1
    R_1_IC(3) = -1.0d0*R_1_Ic(3)

    F_IC_21 = q_2*q_1_ic/(4.0d0*pi*epsilon_0) * (R_2 - R_1_IC) / norm2(R_2 - R_1_IC)**3

    force_ic_21 = q_2*q_1 * div_fac_c * Force_Image_charges_v2(R_2, R_1)

    call Assert_Close_Vec(force_ic_21, F_IC_21, 'Image charge interaction on particle 2 from particle 1')

    !-------------------------------------------------------------------------------------------
    ! Test 5 image charge partners of each particle
    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .true., 1)

    ! Test self interaction of particle 1 (-)
    ! n =  0: z = -z_0 (+)
    ! n = -1: z = -2d-z_0 (+), z = -2d+z_0 (-)
    ! n = +1: z =  2d-z_0 (+), z =  2d+z_0 (-)

    R_1_IC_1 = R_1
    R_1_IC_1(3) = -1.0d0*R_1_IC_1(3)
    q_1_IC_1 = +1.0d0*q_0

    R_1_IC_2 = R_1
    R_1_IC_2(3) = -2.0d0*d_test - R_1_IC_2(3)
    q_1_IC_2 = +1.0d0*q_0

    R_1_IC_3 = R_1
    R_1_IC_3(3) = -2.0d0*d_test + R_1_IC_3(3)
    q_1_IC_3 = -1.0d0*q_0

    R_1_IC_4 = R_1
    R_1_IC_4(3) = 2.0d0*d_test - R_1_IC_4(3)
    q_1_IC_4 = +1.0d0*q_0

    R_1_IC_5 = R_1
    R_1_IC_5(3) = 2.0d0*d_test + R_1_IC_5(3)
    q_1_IC_5 = -1.0d0*q_0

    F_IC_11 = q_1*q_1_IC_1/(4.0d0*pi*epsilon_0) * (R_1 - R_1_IC_1) / norm2(R_1 - R_1_IC_1)**3
    F_IC_12 = q_1*q_1_IC_2/(4.0d0*pi*epsilon_0) * (R_1 - R_1_IC_2) / norm2(R_1 - R_1_IC_2)**3
    F_IC_13 = q_1*q_1_IC_3/(4.0d0*pi*epsilon_0) * (R_1 - R_1_IC_3) / norm2(R_1 - R_1_IC_3)**3
    F_IC_14 = q_1*q_1_IC_4/(4.0d0*pi*epsilon_0) * (R_1 - R_1_IC_4) / norm2(R_1 - R_1_IC_4)**3
    F_IC_15 = q_1*q_1_IC_5/(4.0d0*pi*epsilon_0) * (R_1 - R_1_IC_5) / norm2(R_1 - R_1_IC_5)**3

    F_R1 = F_IC_11 + F_IC_12 + F_IC_13 + F_IC_14 + F_IC_15

    force_ic_11 = q_1**2 * div_fac_c * Force_Image_charges_v2(R_1, R_1)

    call Assert_Close_Vec(force_ic_11, F_R1, 'Self interaction on particle 1 (N_IC_MAX = 1)')

    ! Test self interaction of particle 2 (+)
    ! n =  0: z = -z_0 (-)
    ! n = -1: z = -2d-z_0 (-), z = -2d+z_0 (+)
    ! n = +1: z =  2d-z_0 (-), z =  2d+z_0 (+)

    R_2_IC_1 = R_2
    R_2_IC_1(3) = -1.0d0*R_2_IC_1(3)
    q_2_IC_1 = -1.0d0*q_0

    R_2_IC_2 = R_2
    R_2_IC_2(3) = -2.0d0*d_test - R_2_IC_2(3)
    q_2_IC_2 = -1.0d0*q_0

    R_2_IC_3 = R_2
    R_2_IC_3(3) = -2.0d0*d_test + R_2_IC_3(3)
    q_2_IC_3 = +1.0d0*q_0

    R_2_IC_4 = R_2
    R_2_IC_4(3) = 2.0d0*d_test - R_2_IC_4(3)
    q_2_IC_4 = -1.0d0*q_0

    R_2_IC_5 = R_2
    R_2_IC_5(3) = 2.0d0*d_test + R_2_IC_5(3)
    q_2_IC_5 = +1.0d0*q_0

    F_IC_11 = q_2*q_2_IC_1/(4.0d0*pi*epsilon_0) * (R_2 - R_2_IC_1) / norm2(R_2 - R_2_IC_1)**3
    F_IC_12 = q_2*q_2_IC_2/(4.0d0*pi*epsilon_0) * (R_2 - R_2_IC_2) / norm2(R_2 - R_2_IC_2)**3
    F_IC_13 = q_2*q_2_IC_3/(4.0d0*pi*epsilon_0) * (R_2 - R_2_IC_3) / norm2(R_2 - R_2_IC_3)**3
    F_IC_14 = q_2*q_2_IC_4/(4.0d0*pi*epsilon_0) * (R_2 - R_2_IC_4) / norm2(R_2 - R_2_IC_4)**3
    F_IC_15 = q_2*q_2_IC_5/(4.0d0*pi*epsilon_0) * (R_2 - R_2_IC_5) / norm2(R_2 - R_2_IC_5)**3

    F_R2 = F_IC_11 + F_IC_12 + F_IC_13 + F_IC_14 + F_IC_15

    force_ic_22 = q_2**2 * div_fac_c * Force_Image_charges_v2(R_2, R_2)

    call Assert_Close_Vec(force_ic_22, F_R2, 'Self interaction on particle 2 (N_IC_MAX = 1)')

    !--------------------------------------------------------------------------------------
    ! Testing interaction on particle 1 from particle 2 with N_IC_MAX = 1

    F_IC_11 = q_1*q_2_IC_1/(4.0d0*pi*epsilon_0) * (R_1 - R_2_IC_1) / norm2(R_1 - R_2_IC_1)**3
    F_IC_12 = q_1*q_2_IC_2/(4.0d0*pi*epsilon_0) * (R_1 - R_2_IC_2) / norm2(R_1 - R_2_IC_2)**3
    F_IC_13 = q_1*q_2_IC_3/(4.0d0*pi*epsilon_0) * (R_1 - R_2_IC_3) / norm2(R_1 - R_2_IC_3)**3
    F_IC_14 = q_1*q_2_IC_4/(4.0d0*pi*epsilon_0) * (R_1 - R_2_IC_4) / norm2(R_1 - R_2_IC_4)**3
    F_IC_15 = q_1*q_2_IC_5/(4.0d0*pi*epsilon_0) * (R_1 - R_2_IC_5) / norm2(R_1 - R_2_IC_5)**3

    F_R1 = F_IC_11 + F_IC_12 + F_IC_13 + F_IC_14 + F_IC_15

    force_ic_12 = q_1*q_2 * div_fac_c * Force_Image_charges_v2(R_1, R_2)

    call Assert_Close_Vec(force_ic_12, F_R1, 'Image charge interaction on particle 1 from particle 2 (N_IC_MAX = 1)')

    print *, 'Image charge function "Force_Image_charges_v2(pos_1, pos_2)" test finished'
    print *, ''
  end subroutine Test_Image_Charge


  !-----------------------------------------------------------------------------
  ! We can compute the transit time of a single electron in the system using
  ! Z = Z_0 + V_0*t + 1/2*a*t^2, where a = qV/md, V_0 = 0, Z_0 = 1.0 nm and
  ! Z = d. This gives t = sqrt(2*m*d*(d-z_0)/(q*V)). If we dived this number
  ! with the time step and round up. We should know how many time steps should
  ! pass before the electron is absorbed. This test is to see if the
  ! Verlet algorithm is working properly.
  subroutine Test_Transit_Time()
    double precision, parameter      :: d_test = 1000.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d3 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step

    double precision                 :: time_exp ! Expected time
    integer                          :: steps_exp ! Exptected number of times steps

    integer                          :: i, steps_res

    logical                          :: found_res ! Set to true if
                                                            ! the electron has
                                                            ! been absorbed

    double precision, dimension(1:3) :: R_1, par_vel

    print *, 'Starting transit time test'
    R_1 = (/ 0.0d0, 0.0d0, 1.0d0*length_scale /)

    time_exp = sqrt(2.0d0*d_test*(d_test - R_1(3))*m_0/(q_0*V_test))
    steps_exp = ceiling(time_exp / delta_t_test)

    ! Set input variables
    call Setup_Test_System(d_test, delta_t_test, steps_exp+1000, V_test, .true., 0)

    ! Add particle
    par_vel = 0.0d0
    call Add_Particle(R_1, par_vel, species_elec, 1, 1, -1)

    found_res = .false.
    do i = 1, steps

      ! Do Emission
      !call emission code

      ! Update the position of all particles
      !print *, 'Update position'
      call Update_Position(i)

      ! Remove particles from the system
      call Remove_Particles(i)

      !print *, 'i = ', i
      !print *, 'nrPart = ', nrPart
      if ((nrPart == 0) .and. (found_res .eqv. .false.)) then
        steps_res = i
        found_res = .true.
      end if

    end do

      do i = 1, MAX_LIFE_TIME
        if (life_time(i, species_elec) /= 0) then
          print *, i
          print *, life_time(i, species_elec)
          print *, ''
        end if
      end do

      print *, 'Transit time = ', steps_res
      print *, 'Exptected time = ', steps_exp
      ! The transit time should be within 1% of the expected number of steps.
      call Assert_True((abs(steps_exp - steps_res) < 0.01d0*steps_exp), 'Transit time test')

      print *, 'Transit time test finished'
      print *, ''
  end subroutine Test_Transit_Time

  !-----------------------------------------------------------------------------
  ! The boundary check of the torus must remove particles inside the tube and
  ! only those. The points are constructed just inside and just outside of the
  ! tube surface, from the normal of its elliptic center curve.
  subroutine Test_Torus_Boundary()
    use mod_torus, only: Inside_Torus, Check_Boundary_Torus

    double precision, parameter      :: um = 1.0d-6
    double precision, parameter      :: R_y = 50.0d0*um, R_z = 100.0d0*um, rho = 12.0d0*um ! As in mod_torus
    integer, parameter               :: N_phi = 181, N_theta = 24
    double precision, dimension(1:3) :: center, normal, axis, direc, par_vel
    double precision                 :: phi, theta
    integer                          :: i, j, n_missed, n_wrong, n_missed_deep

    print '(a)', 'Starting torus boundary test'

    axis = (/ 1.0d0, 0.0d0, 0.0d0 /)
    n_missed = 0
    n_missed_deep = 0
    n_wrong = 0
    do i = 1, N_phi
      phi = pi*(i - 1)/(N_phi - 1)
      center = (/ 0.0d0, R_y*cos(phi), R_z*sin(phi) /)
      normal = (/ 0.0d0, R_z*cos(phi), R_y*sin(phi) /)
      normal = normal/norm2(normal)
      do j = 1, N_theta
        theta = 2.0d0*pi*(j - 1)/N_theta
        direc = cos(theta)*normal + sin(theta)*axis
        if (.not. Inside_Torus(center + 0.999d0*rho*direc)) n_missed = n_missed + 1
        if (.not. Inside_Torus(center + 0.3d0*rho*direc)) n_missed_deep = n_missed_deep + 1
        if (Inside_Torus(center + 1.001d0*rho*direc)) n_wrong = n_wrong + 1
      end do
    end do
    call Assert_True(n_missed == 0, 'Torus boundary: points just below the surface are inside')
    call Assert_True(n_missed_deep == 0, 'Torus boundary: points deep in the tube are inside')
    call Assert_True(n_wrong == 0, 'Torus boundary: points just above the surface are outside')
    call Assert_True(.not. (Inside_Torus((/ 0.0d0, 0.0d0, 50.0d0 /)*um) .or. Inside_Torus((/ 0.0d0, 0.0d0, 1.0d0 /)*um)), &
                   & 'Torus boundary: the hole of the loop is outside')

    ! The boundary check itself: in the tube, in the hole and at the two planes
    call Setup_Test_System(400.0d0*um, 0.25d-15, 100, 1.0d3, .false., 0)
    par_vel = 0.0d0
    call Add_Particle((/ 3.0d0*um, R_y*cos(pi/4.0d0), R_z*sin(pi/4.0d0) /), par_vel, species_elec, 1, 1, -1)
    call Add_Particle((/ 0.0d0, 0.0d0, 50.0d0 /)*um, par_vel, species_elec, 1, 1, -1)
    call Add_Particle((/ 0.0d0, 0.0d0, -1.0d0 /)*um, par_vel, species_elec, 1, 1, -1)
    call Add_Particle((/ 0.0d0, 0.0d0, 401.0d0 /)*um, par_vel, species_elec, 1, 1, -1)
    do i = 1, 4
      call Check_Boundary_Torus(i)
    end do
    call Assert_True(all(particles_mask(1:4) .eqv. (/ .false., .true., .false., .false. /)), &
                   & 'Torus boundary: only the particle in the hole is kept')
    call Remove_Particles(1)

    print '(a)', 'Torus boundary test finished'
  end subroutine Test_Torus_Boundary

  !-----------------------------------------------------------------------------
  ! Test the acceleration and the batched field evaluation for the
  ! hyperboloid tip geometry (field_E_Hyperboloid + Sphere_IC_field).
  ! The expected values are computed here on the host with the same pair
  ! loop as the generic OpenMP version of Calculate_Acceleration_Particles,
  ! using direct calls to the geometry functions. In OpenACC builds
  ! Calculate_Acceleration_Particles and Calc_Field_at_Batch dispatch to the
  ! GPU kernels for this geometry, so this test verifies the device code
  ! against the host functions.
  subroutine Test_Tip_Acceleration()
    use mod_emission_tip, only: Init_Emission_Tip

    double precision, dimension(1:3)      :: par_vel
    double precision, dimension(1:3, 1:3) :: R, a_expected
    double precision, dimension(1:3)      :: pos_1, pos_2, diff, force_c, force_ic, force_ic_N
    double precision                      :: r_dis, inv_r3, pre_fac_c
    double precision, dimension(1:3, 1:4) :: field_pos, field_batch
    double precision, dimension(1:3)      :: field_single
    integer                               :: i, j, k
    character(len=64)                     :: label

    print '(a)', 'Starting hyperboloid tip test'

    ! d = 1000 nm gap with a 100 nm high tip: d_tip = 900 nm to the anode,
    ! base radius 100 nm.
    call Setup_Test_System(1000.0d0*length_scale, 0.25d-3*time_scale, 100, 2.0d3, .true., 0)
    emitters_dim(1:3, 1) = (/ 900.0d0, 100.0d0, 100.0d0 /) * length_scale
    emitters_pos(1:3, 1) = 0.0d0

    ! Sets the tip geometry pointers and computes the tip parameters
    ! (a_foci, eta_1, r_tip, shift_z, pre_fac_E_tip, ...).
    call Init_Emission_Tip()

    ! Three particles just above the tip apex (apex at z = h_tip = 100 nm).
    ! They are placed close to the tip and to each other on purpose: there
    ! the sphere image charge force is a large fraction of the total force,
    ! so the test is sensitive to errors in the image charge parameters
    ! (sphere center and radius) used by the OpenACC kernels.
    R(:, 1) = (/   2.0d0,   1.0d0, 103.0d0 /) * length_scale
    R(:, 2) = (/  -2.0d0,   2.5d0, 106.0d0 /) * length_scale
    R(:, 3) = (/   1.5d0,  -3.0d0, 110.0d0 /) * length_scale

    par_vel = 0.0d0
    call Add_Particle(R(:, 1), par_vel, species_elec, 1, 0, -1)
    call Add_Particle(R(:, 2), par_vel, species_elec, 1, 0, -1)
    call Add_Particle(R(:, 3), par_vel, species_ion, 1, 0, -1)

    ! Expected accelerations: the same pair loop as the OpenMP version of
    ! Calculate_Acceleration_Particles, using the geometry pointers directly.
    a_expected = 0.0d0
    do i = 1, 3
      pos_1 = particles_cur_pos(:, i)

      do j = i+1, 3
        pos_2 = particles_cur_pos(:, j)
        pre_fac_c = particles_charge(i) * particles_charge(j) * div_fac_c

        diff = pos_1 - pos_2
        r_dis = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, as in the pair loop
        inv_r3 = 1.0d0 / (r_dis*r_dis*r_dis)
        force_c = (pre_fac_c*inv_r3) * diff

        ! The sphere has no mirror symmetry, so each particle of the pair
        ! needs its own evaluation of the image charge force.
        force_ic   = pre_fac_c * ptr_Image_Charge_effect(pos_1, pos_2)
        force_ic_N = pre_fac_c * ptr_Image_Charge_effect(pos_2, pos_1)

        a_expected(:, j) = a_expected(:, j) + (force_ic_N - force_c) / particles_mass(j)
        a_expected(:, i) = a_expected(:, i) + (force_c + force_ic) / particles_mass(i)
      end do

      a_expected(:, i) = a_expected(:, i) &
                     & + particles_charge(i) * ptr_field_E(pos_1) / particles_mass(i)
    end do

    ! Add_Particle seeds the Beeman history with the vacuum-field
    ! acceleration; the CPU pair loops accumulate on top of
    ! particles_cur_accel, so clear the history first like the position
    ! update does in a production step.
    particles_cur_accel(:, 1:nrPart)   = 0.0d0
    particles_prev_accel(:, 1:nrPart)  = 0.0d0
    particles_prev2_accel(:, 1:nrPart) = 0.0d0

    ! The acceleration from the kernel (GPU in OpenACC builds)
    call Calculate_Acceleration_Particles()

    do i = 1, 3
      write(label, '(a, i0)') 'Tip acceleration particle ', i
      call Assert_Close_Vec(particles_cur_accel(:, i), a_expected(:, i), trim(label))
    end do

    ! Batched field evaluation against the point-by-point Calc_Field_at
    field_pos(:, 1) = (/   0.0d0,   0.0d0, 102.0d0 /) * length_scale
    field_pos(:, 2) = (/  30.0d0, -10.0d0, 130.0d0 /) * length_scale
    field_pos(:, 3) = (/ -50.0d0,  40.0d0, 300.0d0 /) * length_scale
    field_pos(:, 4) = (/  15.0d0,   8.0d0, 500.0d0 /) * length_scale

    call Calc_Field_at_Batch(4, field_pos, field_batch)

    do k = 1, 4
      field_single = Calc_Field_at(field_pos(:, k))
      write(label, '(a, i0)') 'Tip batched field point ', k
      call Assert_Close_Vec(field_batch(:, k), field_single, trim(label))
    end do

    print '(a)', 'Hyperboloid tip test finished'
  end subroutine Test_Tip_Acceleration

  !-----------------------------------------------------------------------------
  ! Test the physics of the tip image charge, independent of the formula in
  ! Sphere_IC_field: the sphere at the top of the tip is a grounded conductor,
  ! so on its surface the field of a particle together with its image charge
  ! must be along the surface normal. A wrong prefactor, swapped arguments or
  ! a direct Coulomb term counted twice all leave a tangential component.
  ! Also checks that the pair loops give each particle the force that
  ! Calc_Field_at predicts from the other one, with one time step and with two.
  subroutine Test_Tip_Image_Charge()
    use mod_emission_tip, only: Init_Emission_Tip
    use mod_hyperboloid_tip, only: r_tip

    double precision, dimension(1:3, 1:2) :: R, a_expected
    double precision, dimension(1:3)      :: par_vel, center, normal, pos, field, field_t
    double precision                      :: theta, phi, q_save
    integer                               :: i, k, interval
    character(len=64)                     :: label

    print '(a)', 'Starting tip image charge test'

    ! The same tip as in Test_Tip_Acceleration
    call Setup_Test_System(1000.0d0*length_scale, 0.25d-3*time_scale, 100, 2.0d3, .true., 0)
    emitters_dim(1:3, 1) = (/ 900.0d0, 100.0d0, 100.0d0 /) * length_scale
    emitters_pos(1:3, 1) = 0.0d0
    call Init_Emission_Tip()
    center = (/ 0.0d0, 0.0d0, emitters_dim(3, 1) - r_tip /)

    ! Two particles at different heights and off the axis, so that nothing
    ! is hidden by symmetry
    R(:, 1) = (/   4.0d0,   1.0d0, 103.0d0 /) * length_scale
    R(:, 2) = (/ -12.0d0,   5.0d0, 115.0d0 /) * length_scale
    par_vel = 0.0d0
    call Add_Particle(R(:, 1), par_vel, species_elec, 1, 0, -1)

    ! One particle: no tangential field on the sphere
    do k = 1, 4
      theta = 0.3d0*k
      phi = 1.1d0*k
      normal = (/ sin(theta)*cos(phi), sin(theta)*sin(phi), cos(theta) /)
      pos = center + r_tip*normal
      field = Calc_Field_at(pos) - ptr_field_E(pos)
      field_t = field - dot_product(field, normal)*normal
      write(label, '(a, i0)') 'Tip image charge: no tangential field, point ', k
      call Assert_True(norm2(field_t) < 1.0d-3*norm2(field), trim(label))
    end do

    ! Two particles: the force on each one from the field at its position. Its
    ! own charge is turned off, because the pair loops leave out the self
    ! interaction with its own image charge.
    call Add_Particle(R(:, 2), par_vel, species_elec, 1, 0, -1)
    do i = 1, 2
      q_save = particles_charge(i)
      particles_charge(i) = 0.0d0
      a_expected(:, i) = q_save*Calc_Field_at(R(:, i)) / particles_mass(i)
      particles_charge(i) = q_save
    end do
    particles_charge_rev = particles_charge_rev + 1

    do interval = 0, 1
      atom_time_interval = interval
      two_time_step = (interval /= 0)
      particles_cur_accel(:, 1:nrPart) = 0.0d0
      if (two_time_step .eqv. .true.) then
        call Update_Elec_Acceleration()
      else
        call Calculate_Acceleration_Particles()
      end if
      do i = 1, 2
        write(label, '(a, i0, a, i0)') 'Tip image charge: force on particle ', i, ', atom_time_interval = ', interval
        call Assert_True(norm2(particles_cur_accel(:, i) - a_expected(:, i)) < 1.0d-9*norm2(a_expected(:, i)), trim(label))
      end do
    end do
    atom_time_interval = 0
    two_time_step = .false.

    print '(a)', 'Tip image charge test finished'
  end subroutine Test_Tip_Image_Charge

  !-----------------------------------------------------------------------------
  ! The anode of the hyperboloid tip is the plane eta = 0 at z = d_tip + h_tip.
  ! Particles must be absorbed there, whatever BOX_DIM(3) is: with it below and
  ! above the anode. The field must also give the whole voltage between the apex
  ! and that plane, so that an absorbed electron has gained the energy q_0*V_s.
  subroutine Test_Tip_Anode()
    use mod_emission_tip, only: Init_Emission_Tip
    use mod_hyperboloid_tip, only: eta_coor

    double precision, parameter                 :: V_test = 1.0d3
    double precision, parameter                 :: z_anode = 1500.0d0*length_scale
    double precision, parameter                 :: h_test = 500.0d0*length_scale
    double precision, dimension(1:2), parameter :: box_z = (/ 1000.0d0, 2000.0d0 /)*length_scale
    ! On the axis and off it: between BOX_DIM(3) and the anode, 1 nm below the
    ! anode and 1 nm above it
    double precision, dimension(1:3, 1:6), parameter :: R = reshape( &
      & (/ 0.0d0, 0.0d0, 1200.0d0,   0.0d0, 0.0d0, 1499.0d0,   0.0d0, 0.0d0, 1501.0d0, &
      &  300.0d0, 0.0d0, 1200.0d0, 300.0d0, 400.0d0, 1499.0d0, 300.0d0, 400.0d0, 1501.0d0 /), (/ 3, 6 /))*length_scale
    logical, dimension(1:6), parameter          :: keep = (/ .true., .true., .false., .true., .true., .false. /)
    integer, parameter                          :: n_int = 20000 ! Points in the integral of the field
    double precision, dimension(1:3)            :: pos, field
    double precision                            :: voltage, dz
    integer                                     :: i, k
    character(len=64)                           :: label

    print '(a)', 'Starting tip anode test'

    do k = 1, size(box_z)
      call Setup_Test_System(box_z(k), 0.25d-3*time_scale, 100, V_test, .true., 0)
      emitters_dim(1:3, 1) = (/ 1000.0d0, 250.0d0, 500.0d0 /)*length_scale
      emitters_pos(1:3, 1) = 0.0d0
      call Init_Emission_Tip()

      do i = 1, size(keep)
        call Add_Particle(R(:, i), (/ 0.0d0, 0.0d0, 0.0d0 /), species_elec, 1, 1, -1)
      end do
      do i = 1, size(keep)
        call ptr_Check_Boundary(i)
        write(label, '(a, i0, a, i0)') 'Tip anode: absorbed only above the anode, box ', k, ', particle ', i
        call Assert_True((particles_mask(i) .eqv. keep(i)), trim(label))
      end do
      call Assert_True((nrElec_remove_top == count(.not. keep)), 'Tip anode: counted as absorbed at the anode')
      call Assert_True((nrElec_remove_bot == 0), 'Tip anode: nothing absorbed at the tip')
      call Remove_Particles(1)
    end do

    call Assert_True((abs(eta_coor(300.0d0*length_scale, 400.0d0*length_scale, z_anode)) < 1.0d-12), &
                   & 'Tip anode: the anode is the plane eta = 0')

    ! Midpoint rule along the axis, from the apex to the anode
    dz = (z_anode - h_test)/n_int
    voltage = 0.0d0
    do i = 1, n_int
      pos = (/ 0.0d0, 0.0d0, h_test + (i - 0.5d0)*dz /)
      field = ptr_field_E(pos)
      voltage = voltage - field(3)*dz
    end do
    call Assert_Close(voltage, V_test, 'Tip anode: voltage between the apex and the anode')

    print '(a)', 'Tip anode test finished'
  end subroutine Test_Tip_Anode


  !-----------------------------------------------------------------------------
  ! Test the particle bookkeeping in mod_pair.
  ! Add a known mix of electrons and ions to an empty system and check that the
  ! particle counters (nrElec, nrIon, nrElecIon, nrPart) are updated correctly.
  subroutine Test_Particle_Bookkeeping()
    double precision, parameter      :: d_test = 100.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d0 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step
    double precision, dimension(1:3) :: R, par_vel

    print *, 'Starting particle bookkeeping test'

    ! Start with an empty system
    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .false., 0)
    call Assert_True((nrPart == 0), 'Bookkeeping: empty system has no particles')

    par_vel = 0.0d0

    ! Add two electrons
    R = (/  3.0d0, -10.0d0,  2.0d0 /) * length_scale
    call Add_Particle(R, par_vel, species_elec, 1, 0, -1)
    R = (/ -9.0d0,  26.0d0, 80.0d0 /) * length_scale
    call Add_Particle(R, par_vel, species_elec, 1, 0, -1)

    ! Add one ion
    R = (/  6.0d0, -24.0d0, 56.53d0 /) * length_scale
    call Add_Particle(R, par_vel, species_ion, 1, 0, -1)

    call Assert_True((nrElec == 2),    'Bookkeeping: electron count')
    call Assert_True((nrIon == 1),     'Bookkeeping: ion count')
    call Assert_True((nrElecIon == 3), 'Bookkeeping: electron + ion count')
    call Assert_True((nrPart == 3),    'Bookkeeping: total particle count')

    print *, 'Particle bookkeeping test finished'
    print *, ''
  end subroutine Test_Particle_Bookkeeping

  !-----------------------------------------------------------------------------
  ! Test the planar electric field with an empty system.
  ! For a planar diode the field is uniform and given by E = -V/d in the
  ! z-direction with no x or y component.
  subroutine Test_Planar_Field()
    double precision, parameter      :: d_test = 100.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d0 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step
    double precision, dimension(1:3) :: pos, E_res, E_expected

    print *, 'Starting planar field test'

    ! Empty system, no image charge
    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .false., 0)

    ! Evaluate the field at an arbitrary point inside the diode
    pos = (/ -4.55d0, -2.34d0, 96.44d0 /) * length_scale
    E_res = Calc_Field_at(pos)

    E_expected = (/ 0.0d0, 0.0d0, -1.0d0*V_test/d_test /)
    call Assert_Close_Vec(E_res, E_expected, 'Planar field with empty system')

    print *, 'Planar field test finished'
    print *, ''
  end subroutine Test_Planar_Field

  !-----------------------------------------------------------------------------
  ! Constant work function used by the tests below. Matches the Work_fun
  ! abstract interface in mod_work_function.
  double precision function Const_Work_Fun_Test(pos, emit, sec)
    double precision, dimension(1:3), intent(in) :: pos
    integer, intent(in)                          :: emit
    integer, intent(out), optional               :: sec

    if (present(sec) .eqv. .true.) sec = 1
    Const_Work_Fun_Test = 4.7d0
  end function Const_Work_Fun_Test

  !-----------------------------------------------------------------------------
  ! Count the number of particles whose species pointer arrays are
  ! inconsistent. For every particle i the inverse pointer k must map back to
  ! i through the pointer array of its own species (see Check_Pointer_Arrays
  ! in mod_pair). Returns 0 when the bookkeeping is consistent.
  integer function Count_Pointer_Mismatches()
    integer :: i, k, j

    Count_Pointer_Mismatches = 0
    do i = 1, nrPart
      k = particles_inverse_pointer(i)
      j = -1
      select case (particles_species(i))
        case (species_elec)
          if ((k >= 1) .and. (k <= nrElec)) j = particles_elec_pointer(k)
        case (species_ion)
          if ((k >= 1) .and. (k <= nrIon)) j = particles_ion_pointer(k)
        case (species_atom)
          if ((k >= 1) .and. (k <= nrAtom)) j = particles_atom_pointer(k)
        case default
          continue ! j = -1 is a mismatch
      end select
      if (j /= i) Count_Pointer_Mismatches = Count_Pointer_Mismatches + 1
    end do
  end function Count_Pointer_Mismatches

  !-----------------------------------------------------------------------------
  ! Test Mark_Particles_Remove and Remove_Particles in mod_pair.
  ! A known mix of electrons and ions is added, three particles are marked for
  ! removal (top, bottom and top) and removed. The test checks the removal
  ! counters, that the compaction (compact_array_*) keeps the data of the
  ! survivors intact and in order, that the life time histogram is recorded,
  ! and that the masks are reset afterwards.
  subroutine Test_Particle_Removal()
    double precision, parameter      :: d_test = 100.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d0 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step

    integer, parameter                    :: n_add = 7
    double precision, dimension(1:3, 1:n_add) :: R, R_prev, Vel
    integer, dimension(1:n_add)           :: spc
    integer, dimension(1:4)               :: keep, expect_spc, expect_id
    character(len=64)                     :: label
    integer                               :: i, k

    print *, 'Starting particle removal test'

    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .false., 0)

    ! Electrons everywhere except ions at 3 and 6
    spc = species_elec
    spc(3) = species_ion
    spc(6) = species_ion

    do i = 1, n_add
      ! Distinct data for every particle so the compaction can be checked
      R(:, i)   = (/ 1.0d0*i, -2.0d0*i, 10.0d0*i /) * length_scale
      Vel(:, i) = (/ 100.0d0*i, -50.0d0*i, 25.0d0*i /)
      call Add_Particle(R(:, i), Vel(:, i), spc(i), 1, 1, -1)

      ! Overwrite the previous position with a distinct value as well, so a
      ! second 2D array with different content goes through the compaction.
      R_prev(:, i) = R(:, i) + 0.5d0*length_scale
      particles_prev_pos(:, i) = R_prev(:, i)
    end do

    call Assert_True((nrPart == 7) .and. (nrElec == 5) .and. (nrIon == 2), &
                   & 'Removal: system before removal')

    ! Mark an electron at the top, an electron at the bottom and an ion at the
    ! top. Particle 2 is marked twice: the second call must be a no-op.
    call Mark_Particles_Remove(2, remove_top)
    call Mark_Particles_Remove(2, remove_top)
    call Mark_Particles_Remove(4, remove_bot)
    call Mark_Particles_Remove(6, remove_top)

    call Assert_True((nrPart_remove == 3), 'Removal: marked count (double mark is a no-op)')
    call Assert_True((nrElec_remove == 2) .and. (nrIon_remove == 1), &
                   & 'Removal: marked count per species')
    call Assert_True((nrElec_remove_top == 1) .and. (nrElec_remove_bot == 1) &
                   & .and. (nrIon_remove_top == 1), 'Removal: marked count per boundary')
    call Assert_True((particles_charge(2) == 0.0d0), 'Removal: marked particle is neutralized')

    ! Particles were added at step 1 and are removed at step 11:
    ! life time = 10 steps.
    call Remove_Particles(11)

    call Assert_True((nrPart == 4), 'Removal: total count after removal')
    call Assert_True((nrElec == 3) .and. (nrIon == 1) .and. (nrElecIon == 4), &
                   & 'Removal: species counts after removal')

    ! The survivors are the old particles 1, 3, 5 and 7 in that order
    keep       = (/ 1, 3, 5, 7 /)
    expect_spc = (/ species_elec, species_ion, species_elec, species_elec /)
    expect_id  = (/ 0, 2, 4, 6 /) ! IDs are assigned 0, 1, 2, ... in Add_Particle

    do k = 1, 4
      i = keep(k)
      write(label, '(a, i0)') 'Removal: position of survivor ', k
      call Assert_Close_Vec(particles_cur_pos(:, k)/length_scale, R(:, i)/length_scale, trim(label))
      write(label, '(a, i0)') 'Removal: prev position of survivor ', k
      call Assert_Close_Vec(particles_prev_pos(:, k)/length_scale, R_prev(:, i)/length_scale, trim(label))
      write(label, '(a, i0)') 'Removal: velocity of survivor ', k
      call Assert_Close_Vec(particles_cur_vel(:, k), Vel(:, i), trim(label))
    end do

    call Assert_True(all(particles_species(1:4) == expect_spc), 'Removal: species of survivors')
    call Assert_True(all(particles_id(1:4) == expect_id), 'Removal: IDs of survivors')
    call Assert_True(all(particles_emitter(1:4) == 1) .and. all(particles_section(1:4) == 1), &
                   & 'Removal: emitter and section of survivors')

    ! Charge and mass of the survivors (scaled to O(1) numbers so that the
    ! relative tolerance in Assert_Close applies)
    call Assert_Close(particles_charge(1)/q_0, -1.0d0, 'Removal: charge of surviving electron')
    call Assert_Close(particles_charge(2)/q_0, +1.0d0, 'Removal: charge of surviving ion')
    call Assert_Close(particles_mass(1)/m_0, m_eeff, 'Removal: mass of surviving electron')
    call Assert_Close(particles_mass(2)/m_N2p, 1.0d0, 'Removal: mass of surviving ion')

    ! Life times: two electrons and one ion lived 10 steps
    call Assert_True((life_time(10, species_elec) == 2), 'Removal: electron life time recorded')
    call Assert_True((life_time(10, species_ion) == 1), 'Removal: ion life time recorded')

    ! The masks over the old live range must be reset and the counters cleared
    call Assert_True(all(particles_mask(1:7)), 'Removal: masks reset after removal')
    call Assert_True((nrPart_remove == 0) .and. (nrElec_remove == 0) .and. (nrIon_remove == 0), &
                   & 'Removal: remove counters cleared')

    print *, 'Particle removal test finished'
    print *, ''
  end subroutine Test_Particle_Removal

  !-----------------------------------------------------------------------------
  ! Remove every particle in the system. This takes the branch in
  ! Remove_Particles that skips the compaction entirely, which the test above
  ! does not reach. Afterwards the system must be empty and usable again.
  subroutine Test_Remove_All_Particles()
    double precision, parameter      :: d_test = 100.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d0 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step
    double precision, dimension(1:3) :: R, par_vel

    print *, 'Starting remove-all-particles test'

    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .false., 0)

    par_vel = 0.0d0
    R = (/  3.0d0, -10.0d0,  2.0d0 /) * length_scale
    call Add_Particle(R, par_vel, species_elec, 1, 1, -1)
    R = (/ -9.0d0,  26.0d0, 80.0d0 /) * length_scale
    call Add_Particle(R, par_vel, species_elec, 1, 1, -1)

    call Mark_Particles_Remove(1, remove_top)
    call Mark_Particles_Remove(2, remove_top)
    call Remove_Particles(21)

    call Assert_True((nrPart == 0) .and. (nrElec == 0), 'Remove all: system is empty')
    call Assert_True((nrPart_remove == 0), 'Remove all: remove counters cleared')
    call Assert_True((life_time(20, species_elec) == 2), 'Remove all: life times recorded')
    call Assert_True(all(particles_mask(1:2)), 'Remove all: masks reset')

    ! The system must accept new particles again
    R = (/ 5.0d0, 6.0d0, 50.0d0 /) * length_scale
    call Add_Particle(R, par_vel, species_elec, 2, 1, -1)
    call Assert_True((nrPart == 1) .and. (nrElec == 1), 'Remove all: particle added to empty system')
    call Assert_Close_Vec(particles_cur_pos(:, 1)/length_scale, R/length_scale, &
                        & 'Remove all: position of new particle')

    print *, 'Remove-all-particles test finished'
    print *, ''
  end subroutine Test_Remove_All_Particles

  !-----------------------------------------------------------------------------
  ! Test the species pointer bookkeeping through a removal in two-time-step
  ! mode. In that mode Remove_Particles rebuilds the pointer arrays
  ! (Update_Pointer_Arrays_parallel) before compacting them, and the
  ! two-time-step integrator and the POLARSO solver rely on the result. The
  ! test adds electrons, ions and an atom, removes one of each species and
  ! checks that every pointer round trip (particle -> inverse pointer ->
  ! species pointer -> particle) is consistent afterwards.
  subroutine Test_Pointer_Arrays()
    double precision, parameter      :: d_test = 100.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d0 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step

    integer, parameter               :: n_add = 7
    integer, dimension(1:n_add)      :: spc
    integer, dimension(1:4)          :: expect_spc, expect_id
    double precision, dimension(1:3) :: R, par_vel
    integer                          :: i

    print *, 'Starting pointer array test'

    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .false., 0)
    two_time_step = .true. ! Take the pointer rebuild path in Remove_Particles

    spc = (/ species_elec, species_ion, species_elec, species_atom, &
           & species_elec, species_ion, species_atom /)

    par_vel = 0.0d0
    do i = 1, n_add
      R = (/ 2.0d0*i, -1.0d0*i, 5.0d0*i /) * length_scale
      call Add_Particle(R, par_vel, spc(i), 1, 1, -1)
    end do

    call Assert_True((nrElec == 3) .and. (nrIon == 2) .and. (nrAtom == 2), &
                   & 'Pointers: counts after adding')
    call Assert_True((Count_Pointer_Mismatches() == 0), 'Pointers: consistent after adding')

    ! Remove one particle of each species
    call Mark_Particles_Remove(3, remove_top) ! electron
    call Mark_Particles_Remove(2, remove_bot) ! ion
    call Mark_Particles_Remove(7, remove_ion) ! atom
    call Remove_Particles(31)

    call Assert_True((nrPart == 4) .and. (nrElec == 2) .and. (nrIon == 1) .and. (nrAtom == 1), &
                   & 'Pointers: counts after removal')

    ! Survivors are the old particles 1 (e), 4 (a), 5 (e) and 6 (i)
    expect_spc = (/ species_elec, species_atom, species_elec, species_ion /)
    expect_id  = (/ 0, 3, 4, 5 /)
    call Assert_True(all(particles_species(1:4) == expect_spc), 'Pointers: species of survivors')
    call Assert_True(all(particles_id(1:4) == expect_id), 'Pointers: IDs of survivors')

    call Assert_True((Count_Pointer_Mismatches() == 0), 'Pointers: consistent after removal')

    ! With no marked particles the pointer rebuild must be a no-op
    call Update_Pointer_Arrays_sequential()
    call Assert_True((Count_Pointer_Mismatches() == 0), 'Pointers: sequential rebuild is a no-op')

    ! --- Parallel vs sequential rebuild on a mixed population (audit M-7) ---
    ! Update_Pointer_Arrays_parallel splits the work into per-thread chunks
    ! whose bases come from an exclusive prefix sum; it is only correct if
    ! the team size matches the array sizes. Compare it against the
    ! sequential twin on a mixed elec/ion/atom population with removals
    ! scattered across the whole index range.
    block
      integer, allocatable :: svElec(:), svIon(:), svAtom(:), svInv(:)
      integer, allocatable :: parElec(:), parIon(:), parAtom(:), parInv(:)
      integer :: nrMarked

      ! Extend to a larger mixed population (three species interleaved)
      do i = 1, 60
        R = (/ dble(i), dble(2*i), dble(3*i) /) * length_scale
        select case (mod(i, 3))
          case (0)
            call Add_Particle(R, par_vel, species_elec, 31, 1, -1)
          case (1)
            call Add_Particle(R, par_vel, species_ion, 31, 1, -1)
          case default
            call Add_Particle(R, par_vel, species_atom, 31, 1, -1)
        end select
      end do

      ! Mark a scattered subset for removal (every third particle). Atoms
      ! only accept remove_ion as a removal reason in Mark_Particles_Remove.
      nrMarked = 0
      do i = 2, nrPart, 3
        if (particles_mask(i)) then
          select case (particles_species(i))
            case (species_elec)
              call Mark_Particles_Remove(i, remove_top)
            case (species_ion)
              call Mark_Particles_Remove(i, remove_bot)
            case (species_atom)
              call Mark_Particles_Remove(i, remove_ion)
            case default
              error stop 'RUMDEED: ERROR unknown particle species'
          end select
          nrMarked = nrMarked + 1
        end if
      end do
      call Assert_True((nrMarked > 0), 'Pointers: scattered removals marked')

      ! Snapshot the pre-rebuild state, run the sequential rebuild and
      ! snapshot its result, restore the pre-rebuild state, then run the
      ! parallel twin on the identical input and snapshot its result.
      allocate(svElec(lbound(particles_elec_pointer, 1):ubound(particles_elec_pointer, 1)))
      allocate(svIon(lbound(particles_ion_pointer, 1):ubound(particles_ion_pointer, 1)))
      allocate(svAtom(lbound(particles_atom_pointer, 1):ubound(particles_atom_pointer, 1)))
      allocate(svInv(lbound(particles_inverse_pointer, 1):ubound(particles_inverse_pointer, 1)))
      allocate(parElec(lbound(particles_elec_pointer, 1):ubound(particles_elec_pointer, 1)))
      allocate(parIon(lbound(particles_ion_pointer, 1):ubound(particles_ion_pointer, 1)))
      allocate(parAtom(lbound(particles_atom_pointer, 1):ubound(particles_atom_pointer, 1)))
      allocate(parInv(lbound(particles_inverse_pointer, 1):ubound(particles_inverse_pointer, 1)))

      svElec = particles_elec_pointer
      svIon  = particles_ion_pointer
      svAtom = particles_atom_pointer
      svInv  = particles_inverse_pointer

      call Update_Pointer_Arrays_sequential()
      parElec = particles_elec_pointer
      parIon  = particles_ion_pointer
      parAtom = particles_atom_pointer
      parInv  = particles_inverse_pointer

      ! Restore the pre-rebuild state for the parallel run
      particles_elec_pointer    = svElec
      particles_ion_pointer     = svIon
      particles_atom_pointer    = svAtom
      particles_inverse_pointer = svInv

      call Update_Pointer_Arrays_parallel()
      svElec = particles_elec_pointer
      svIon  = particles_ion_pointer
      svAtom = particles_atom_pointer
      svInv  = particles_inverse_pointer

      call Assert_True(all(parElec == svElec), 'Pointers: parallel elec pointers == sequential')
      call Assert_True(all(parIon  == svIon),  'Pointers: parallel ion pointers == sequential')
      call Assert_True(all(parAtom == svAtom), 'Pointers: parallel atom pointers == sequential')
      call Assert_True(all(parInv  == svInv),  'Pointers: parallel inverse pointers == sequential')
      ! Note: no Count_Pointer_Mismatches check here. The rebuild writes the
      ! pointer arrays at the pre-compaction slots and only becomes a
      ! consistent index map once Remove_Particles compacts them; comparing
      ! the two implementations on identical input is the invariant that
      ! matters (and what the per-thread prefix sums in the parallel version
      ! must get right).

      deallocate(svElec, svIon, svAtom, svInv)
      deallocate(parElec, parIon, parAtom, parInv)
    end block

    two_time_step = .false.

    print *, 'Pointer array test finished'
    print *, ''
  end subroutine Test_Pointer_Arrays

  !-----------------------------------------------------------------------------
  ! Test the Beeman integrator and the Ramo current with a single electron in
  ! a uniform field, where every step can be written down exactly.
  ! The electron starts at rest in z with a transverse drift velocity v_x.
  ! Add_Particle seeds the acceleration history with the vacuum-field
  ! acceleration, which for a uniform field is the exact constant
  ! a = q V / (m d) — the Beeman scheme is then exact and after three steps:
  !   z3 - z0 = 9/2 a dt^2,   v_z3 = 3 a dt,   x3 - x0 = 3 v_x dt
  ! and the Ramo current of the last step is I = q_0 v_z3 / d.
  subroutine Test_Beeman_Kinematics()
    double precision, parameter      :: d_test = 1000.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d3 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step
    double precision, parameter      :: v_x0 = 1.0d3 ! Transverse drift velocity (m/s)

    double precision, dimension(1:3) :: R_0, par_vel
    double precision                 :: a_z, v_z_exp, dz_exp, dx_exp, ramo_exp
    integer                          :: i

    print *, 'Starting Beeman kinematics test'

    call Setup_Test_System(d_test, delta_t_test, 10, V_test, .false., 0)

    ! Make sure the planar geometry is active
    ptr_field_E => field_E_planar
    ptr_Image_Charge_effect => Force_Image_charges_v2
    ptr_Check_Boundary => Check_Boundary_Planar
    ptr_E_zunit => E_zunit_planar

    R_0 = (/ 0.0d0, 0.0d0, 500.0d0*length_scale /)
    par_vel = (/ v_x0, 0.0d0, 0.0d0 /)
    call Add_Particle(R_0, par_vel, species_elec, 1, 1, -1)

    do i = 1, 3
      call Update_Position(i)
    end do

    ! Expected values, see the header of this subroutine
    a_z      = q_0*V_test/(m_0*d_test)
    dz_exp   = 4.5d0*a_z*delta_t_test**2
    v_z_exp  = 3.0d0*a_z*delta_t_test
    dx_exp   = 3.0d0*v_x0*delta_t_test
    ramo_exp = q_0*v_z_exp/d_test

    call Assert_Close((particles_cur_pos(3, 1) - R_0(3))/length_scale, dz_exp/length_scale, &
                    & 'Beeman: z-displacement after 3 steps')
    call Assert_Close(particles_cur_vel(3, 1), v_z_exp, 'Beeman: z-velocity after 3 steps')
    call Assert_Close((particles_cur_pos(1, 1) - R_0(1))/length_scale, dx_exp/length_scale, &
                    & 'Beeman: transverse drift after 3 steps')
    call Assert_Close(particles_cur_vel(1, 1), v_x0, 'Beeman: transverse velocity is unchanged')
    call Assert_Close((particles_cur_pos(2, 1) - R_0(2))/length_scale, 0.0d0, &
                    & 'Beeman: no drift in y')
    ! Scaled to nA so that the relative tolerance in Assert_Close applies
    call Assert_Close(ramo_current(species_elec)*1.0d9, ramo_exp*1.0d9, &
                    & 'Beeman: Ramo current of a single electron')

    print *, 'Beeman kinematics test finished'
    print *, ''
  end subroutine Test_Beeman_Kinematics

  !-----------------------------------------------------------------------------
  ! The two-time-step integrator with atom_time_interval = 1 must reproduce
  ! the standard integrator: every species is then updated on every step with
  ! the same Beeman formulas, only through the species pointer lists instead
  ! of one loop over all particles. The same three-particle system is run for
  ! three steps in both modes and the trajectories, the Ramo current and
  ! Calc_Field_at (which dispatches to Calc_Field_at_tts) are compared.
  subroutine Test_TTS_Equivalence()
    double precision, parameter      :: d_test = 1000.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d3 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step

    double precision, dimension(1:3, 1:3) :: R_0, V_0, pos_ref, vel_ref
    double precision, dimension(1:3)      :: probe, E_ots, E_tts
    double precision, dimension(1:2)      :: ramo_ref
    integer, dimension(1:3)               :: spc
    character(len=64)                     :: label
    integer                               :: i, run

    print *, 'Starting two-time-step equivalence test'

    ! Two electrons and one ion a few nm apart: the pair forces are a large
    ! part of the acceleration, so the test is sensitive to the pair loops of
    ! the two-time-step routines, not only to the vacuum field.
    R_0(:, 1) = (/  1.0d0, -2.0d0, 500.0d0 /) * length_scale
    R_0(:, 2) = (/  3.0d0,  4.0d0, 503.0d0 /) * length_scale
    R_0(:, 3) = (/ -2.0d0,  1.0d0, 505.0d0 /) * length_scale
    V_0(:, 1) = (/  1.0d3,  0.0d0, 0.0d0 /)
    V_0(:, 2) = (/  0.0d0, -1.0d3, 0.0d0 /)
    V_0(:, 3) = 0.0d0
    spc = (/ species_elec, species_elec, species_ion /)

    probe = (/ 0.0d0, 1.0d0, 502.0d0 /) * length_scale

    do run = 1, 2
      call Setup_Test_System(d_test, delta_t_test, 10, V_test, .true., 0)

      ! Make sure the planar geometry is active
      ptr_field_E => field_E_planar
      ptr_Image_Charge_effect => Force_Image_charges_v2
      ptr_Check_Boundary => Check_Boundary_Planar
      ptr_E_zunit => E_zunit_planar

      if (run == 2) then
        two_time_step = .true.
        atom_time_interval = 1 ! Update ions on every step
      end if

      do i = 1, 3
        call Add_Particle(R_0(:, i), V_0(:, i), spc(i), 1, 1, -1)
      end do

      if (run == 1) then
        ! The field summed over the species pointer lists must equal the
        ! field summed over all particles.
        E_ots = Calc_Field_at(probe)
        two_time_step = .true.
        E_tts = Calc_Field_at(probe)
        two_time_step = .false.
        call Assert_Close_Vec(E_tts, E_ots, 'TTS: field equals the standard field')
      end if

      do i = 1, 3
        call Update_Position(i)
      end do

      if (run == 1) then
        pos_ref = particles_cur_pos(:, 1:3)
        vel_ref = particles_cur_vel(:, 1:3)
        ramo_ref(1) = ramo_current(species_elec)
        ramo_ref(2) = ramo_current(species_ion)
      else
        do i = 1, 3
          write(label, '(a, i0)') 'TTS: trajectory of particle ', i
          call Assert_Close_Vec(particles_cur_pos(:, i)/length_scale, &
                              & pos_ref(:, i)/length_scale, trim(label))
          write(label, '(a, i0)') 'TTS: velocity of particle ', i
          call Assert_Close_Vec(particles_cur_vel(:, i), vel_ref(:, i), trim(label))
        end do
        ! Scaled to nA so that the relative tolerance in Assert_Close applies
        call Assert_Close(ramo_current(species_elec)*1.0d9, ramo_ref(1)*1.0d9, &
                        & 'TTS: electron Ramo current')
        call Assert_Close(ramo_current(species_ion)*1.0d9, ramo_ref(2)*1.0d9, &
                        & 'TTS: ion Ramo current')
      end if
    end do

    two_time_step = .false.

    print *, 'Two-time-step equivalence test finished'
    print *, ''
  end subroutine Test_TTS_Equivalence

  !-----------------------------------------------------------------------------
  ! The two-time-step integrator with atom_time_interval > 1 -- the staggered
  ! cadence that Test_TTS_Equivalence (atom_time_interval = 1) cannot see.
  !
  ! Between two ion steps the electron->ion force must reach the ion as one
  ! velocity impulse a*dt per electron step (the impulse multiple-time-step
  ! method), the ion Beeman acceleration arrays must hold only the slow
  ! ion-ion + vacuum field forces, and the ion Shockley-Ramo current must be
  ! recorded on every step. The first step of the staggered run checks each
  ! of those properties against values computed here from the same formulas.
  !
  ! The staggered run (atom_time_interval = 4) is then integrated over the
  ! same physical time as an atom_time_interval = 1 reference (which
  ! Test_TTS_Equivalence pins to the standard integrator) and the ion
  ! trajectory and time-summed ion Ramo current are compared. The bugs this
  ! test was written against showed up here as a factor ~atom_time_interval
  ! error in both: the accumulated electron->ion samples entered the ion
  ! Beeman update ~n times too strongly, and the ion Ramo current was only
  ! recorded on every n-th step.
  subroutine Test_TTS_Staggered()
    double precision, parameter :: d_test = 1000.0d0*length_scale
    double precision, parameter :: V_test = 200.0d0 ! V
    double precision, parameter :: delta_t_test = 0.25d-15 ! Time step
    integer, parameter          :: n_int = 4  ! atom_time_interval of the staggered run
    integer, parameter          :: n_steps = 80 ! Multiple of n_int: both runs end on an ion step

    double precision, dimension(1:3) :: R_e, R_i, V_e, V_i
    double precision, dimension(1:3) :: v_before, v_expect, a_seed, diff, force_c, E_zu
    double precision, dimension(1:3) :: pos_ref_i, vel_ref_i, pos_ref_e, vel_ref_e
    double precision                 :: r, inv_r3, pre_fac_c, ramo_expect, ramo_ion_sum, ramo_ion_sum_ref
    integer                          :: i, run, idx_e, idx_i

    print *, 'Starting two-time-step staggered cadence test'

    ! One electron and one ion a few nm apart: the electron->ion pair force
    ! is the only source of ion x/y velocity, so those components measure the
    ! fast-force treatment directly. The ion starts with v_z = 1 km/s so the
    ! per-step ion Ramo current is well above the absolute tolerance.
    R_e = (/  1.0d0, -2.0d0, 500.0d0 /) * length_scale
    R_i = (/ -2.0d0,  2.0d0, 506.0d0 /) * length_scale
    V_e = (/  1.0d3,  0.0d0, 0.0d0 /)
    V_i = (/  0.0d0,  0.0d0, 1.0d3 /)

    do run = 1, 2
      ! Image charge off: the expected impulse below is then the bare
      ! Coulomb force, written out with the same formulas the pair loop uses
      call Setup_Test_System(d_test, delta_t_test, n_steps, V_test, .false., 0)

      ptr_field_E => field_E_planar
      ptr_Image_Charge_effect => Force_Image_charges_v2
      ptr_Check_Boundary => Check_Boundary_Planar
      ptr_E_zunit => E_zunit_planar

      two_time_step = .true.
      if (run == 1) then
        atom_time_interval = 1     ! Reference: every step is an ion step
      else
        atom_time_interval = n_int ! Staggered cadence
      end if

      call Add_Particle(R_e, V_e, species_elec, 1, 1, -1)
      call Add_Particle(R_i, V_i, species_ion, 1, 1, -1)
      idx_e = particles_elec_pointer(1)
      idx_i = particles_ion_pointer(1)

      ! Vacuum-field Beeman seed of the ion (see Add_Particle)
      a_seed = particles_cur_accel(:, idx_i)
      v_before = particles_cur_vel(:, idx_i)

      ramo_ion_sum = 0.0d0
      do i = 1, n_steps
        call Update_Position(i)
        ramo_ion_sum = ramo_ion_sum + ramo_current(species_ion)

        if ((run == 2) .and. (i == 1)) then
          ! Step 1 is not an ion step (mod(1, 4) /= 0). The ion must not
          ! have moved ...
          call Assert_Close_Vec(particles_cur_pos(:, idx_i)/length_scale, R_i/length_scale, &
                              & 'TTS stagger: ion position frozen between ion steps')

          ! ... its Beeman acceleration must still be the untouched vacuum
          ! field seed (the fast force stays out of the slow-force arrays) ...
          call Assert_Close_Vec(particles_cur_accel(:, idx_i), a_seed, &
                              & 'TTS stagger: ion Beeman accel holds only slow forces')

          ! ... its velocity must carry exactly one impulse a_fast*dt of the
          ! electron->ion Coulomb force, evaluated at the post-step
          ! positions like the pair loop in Update_Elec_Acceleration does ...
          diff = particles_cur_pos(:, idx_e) - particles_cur_pos(:, idx_i)
          r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, as in the pair loop
          inv_r3 = 1.0d0 / (r*r*r)
          pre_fac_c = particles_charge(idx_e) * div_fac_c * particles_charge(idx_i)
          force_c = (pre_fac_c*inv_r3) * diff ! Force on the electron; the ion gets -force_c
          v_expect = v_before - force_c/particles_mass(idx_i)*time_step
          call Assert_Close_Vec(particles_cur_vel(:, idx_i), v_expect, &
                              & 'TTS stagger: e->ion impulse on the ion velocity')

          ! ... and its Ramo current must be recorded although no ion Beeman
          ! step ran on this step. Scaled to pA so that the relative
          ! tolerance in Assert_Close applies.
          E_zu = E_zunit_planar(particles_cur_pos(:, idx_i))
          ramo_expect = particles_charge(idx_i) * dot_product(particles_cur_vel(:, idx_i), E_zu)
          call Assert_Close(ramo_current(species_ion)*1.0d12, ramo_expect*1.0d12, &
                          & 'TTS stagger: ion Ramo current between ion steps')
        end if
      end do

      if (run == 1) then
        pos_ref_i = particles_cur_pos(:, idx_i)
        vel_ref_i = particles_cur_vel(:, idx_i)
        pos_ref_e = particles_cur_pos(:, idx_e)
        vel_ref_e = particles_cur_vel(:, idx_e)
        ramo_ion_sum_ref = ramo_ion_sum
      else
        ! The staggered run must reproduce the reference over the same
        ! physical time. The comparison is physical, not bitwise: the
        ! impulse treatment of the fast force differs from the reference
        ! Beeman weighting by an O(dt) boundary (half-step phase) term.
        ! Measured deviation with these parameters: 1.1% on the pure
        ! fast-force ion velocity components (x, y), deterministic, vs the
        ! 2% assert tolerance -- while the factor ~atom_time_interval
        ! errors this test guards against are far outside it. If this
        ! assert ever trips after a parameter change, check the deviation
        ! before loosening anything: it scales like 0.5/n_steps.
        call Assert_Close_Vec(particles_cur_vel(:, idx_i), vel_ref_i, &
                            & 'TTS stagger: ion velocity matches interval-1 reference')
        call Assert_Close_Vec(particles_cur_pos(:, idx_i)/length_scale, pos_ref_i/length_scale, &
                            & 'TTS stagger: ion position matches interval-1 reference')
        call Assert_Close_Vec(particles_cur_vel(:, idx_e), vel_ref_e, &
                            & 'TTS stagger: electron velocity matches interval-1 reference')
        call Assert_Close_Vec(particles_cur_pos(:, idx_e)/length_scale, pos_ref_e/length_scale, &
                            & 'TTS stagger: electron position matches interval-1 reference')
        call Assert_Close(ramo_ion_sum*1.0d12, ramo_ion_sum_ref*1.0d12, &
                        & 'TTS stagger: time-summed ion Ramo current matches reference')
      end if
    end do

    two_time_step = .false.
    atom_time_interval = 0

    print *, 'Two-time-step staggered cadence test finished'
    print *, ''
  end subroutine Test_TTS_Staggered

  !-----------------------------------------------------------------------------
  ! Test the batched field evaluation for the planar geometry against the
  ! point-by-point Calc_Field_at, with image charge partners enabled
  ! (N_IC_MAX = 1 exercises the image charge series). In OpenACC builds
  ! Calc_Field_at_Batch dispatches to the planar GPU kernel, so this verifies
  ! the device code against the host functions; the hyperboloid tip geometry
  ! has the same check in Test_Tip_Acceleration.
  subroutine Test_Planar_Batch_Field()
    double precision, parameter      :: d_test = 100.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d0 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step

    double precision, dimension(1:3, 1:4) :: field_pos, field_batch
    double precision, dimension(1:3)      :: R, par_vel, field_single, E_vac
    character(len=64)                     :: label
    integer                               :: k

    print *, 'Starting planar batched field test'

    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .true., 1)

    ! Make sure the planar geometry is active
    ptr_field_E => field_E_planar
    ptr_Image_Charge_effect => Force_Image_charges_v2

    field_pos(:, 1) = (/   0.0d0,   0.0d0, 10.0d0 /) * length_scale
    field_pos(:, 2) = (/  12.0d0,  -4.0d0, 21.0d0 /) * length_scale
    field_pos(:, 3) = (/ -20.0d0,  30.0d0, 80.0d0 /) * length_scale
    field_pos(:, 4) = (/  40.0d0,  40.0d0, 95.0d0 /) * length_scale

    ! Empty system: the batch must return the vacuum field at every point
    E_vac = (/ 0.0d0, 0.0d0, -1.0d0*V_test/d_test /)
    call Calc_Field_at_Batch(4, field_pos, field_batch)
    do k = 1, 4
      write(label, '(a, i0)') 'Planar batched vacuum field point ', k
      call Assert_Close_Vec(field_batch(:, k), E_vac, trim(label))
    end do

    ! Add particles, point 2 is close to the first electron on purpose
    par_vel = 0.0d0
    R = (/  10.0d0, -5.0d0, 20.0d0 /) * length_scale
    call Add_Particle(R, par_vel, species_elec, 1, 1, -1)
    R = (/ -15.0d0,  8.0d0, 60.0d0 /) * length_scale
    call Add_Particle(R, par_vel, species_elec, 1, 1, -1)
    R = (/   5.0d0, 25.0d0, 40.0d0 /) * length_scale
    call Add_Particle(R, par_vel, species_ion, 1, 1, -1)
    ! A neutral atom next to point 3. Calc_Field_at skips atoms by species, the
    ! OpenACC batch kernel sums over every particle and relies on the atom's
    ! zero charge; both must give the same field.
    R = (/ -19.0d0, 29.0d0, 79.0d0 /) * length_scale
    call Add_Particle(R, par_vel, species_atom, 1, 1, -1)

    call Calc_Field_at_Batch(4, field_pos, field_batch)
    do k = 1, 4
      field_single = Calc_Field_at(field_pos(:, k))
      write(label, '(a, i0)') 'Planar batched field point ', k
      call Assert_Close_Vec(field_batch(:, k), field_single, trim(label))
    end do

    ! The serial twin (for use inside parallel regions, audit M-5) must match
    ! the parallel entry point up to floating-point rounding: the reduction
    ! over particles sums in a different order.
    do k = 1, 4
      field_single = Calc_Field_at_serial(field_pos(:, k))
      write(label, '(a, i0)') 'Planar serial field matches parallel at point ', k
      call Assert_Close_Vec(field_single, Calc_Field_at(field_pos(:, k)), trim(label))
    end do

    print *, 'Planar batched field test finished'
    print *, ''
  end subroutine Test_Planar_Batch_Field

  !-----------------------------------------------------------------------------
  ! The planar-specialized pair loop (Calculate_Acceleration_Particles_Planar,
  ! inlined field and image charge math) must reproduce the generic pair loop
  ! (Calculate_Acceleration_Particles_Generic, procedure pointers) up to
  ! floating-point rounding, with the image charge series on and off.
  subroutine Test_Planar_Specialized_Acceleration()
    integer, parameter :: N_test = 40
    double precision, parameter      :: d_test = 1000.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d3 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step

    double precision, dimension(1:3, 1:N_test) :: a_gen
    double precision, dimension(1:3)           :: par_pos, par_vel
    double precision                           :: max_dev, dev_scale
    integer                                    :: i, pass, spc

    print *, 'Starting planar specialized pair loop test'

    do pass = 1, 2
      if (pass == 1) then
        ! Image charge series on, with two extra partner pairs
        call Setup_Test_System(d_test, delta_t_test, 10, V_test, .true., 2)
      else
        ! Image charge off: Coulomb and vacuum field only
        call Setup_Test_System(d_test, delta_t_test, 10, V_test, .false., 0)
      end if

      ! Make sure the planar geometry is active
      ptr_field_E => field_E_planar
      ptr_Image_Charge_effect => Force_Image_charges_v2
      ptr_Check_Boundary => Check_Boundary_Planar
      ptr_E_zunit => E_zunit_planar

      ! Deterministic quasi-random positions spread over the box, with every
      ! fifth particle an ion
      par_vel = 0.0d0
      do i = 1, N_test
        par_pos(1) = (0.5d0 + 0.45d0*sin(1.7d0*i)) * box_dim(1)
        par_pos(2) = (0.5d0 + 0.45d0*cos(2.3d0*i)) * box_dim(2)
        par_pos(3) = (0.5d0 + 0.45d0*sin(3.1d0*i + 0.5d0)) * box_dim(3)
        if (mod(i, 5) == 0) then
          spc = species_ion
        else
          spc = species_elec
        end if
        call Add_Particle(par_pos, par_vel, spc, 1, 1, -1)
      end do

      ! Generic pair loop
      particles_cur_accel(:, 1:nrPart)   = 0.0d0
      particles_prev_accel(:, 1:nrPart)  = 0.0d0
      particles_prev2_accel(:, 1:nrPart) = 0.0d0
      call Calculate_Acceleration_Particles_Generic()
      a_gen(:, 1:nrPart) = particles_cur_accel(:, 1:nrPart)

      ! Specialized pair loop on the identical system
      particles_cur_accel(:, 1:nrPart) = 0.0d0
      call Calculate_Acceleration_Particles_Planar()

      ! Compare the accelerations relative to their magnitude
      max_dev = 0.0d0
      do i = 1, nrPart
        dev_scale = max(norm2(a_gen(:, i)), 1.0d0)
        max_dev = max(max_dev, norm2(particles_cur_accel(:, i) - a_gen(:, i))/dev_scale)
      end do

      if (pass == 1) then
        call Assert_True(max_dev < 1.0d-10, 'Planar specialized pair loop (image charge on)')
      else
        call Assert_True(max_dev < 1.0d-10, 'Planar specialized pair loop (image charge off)')
      end if
    end do

    print *, 'Planar specialized pair loop test finished'
    print *, ''
  end subroutine Test_Planar_Specialized_Acceleration

  !-----------------------------------------------------------------------------
  ! Every planar pair loop must give each particle the force from the image
  ! charge partners of the others. The pair loops get the force on both
  ! particles of a pair from one pass over the partners, where the same charge
  ! partners (N_IC_MAX > 0) have opposite signs in z on the two particles. The
  ! expected force is summed here partner by partner, independent of the
  ! functions in mod_verlet.
  subroutine Test_Planar_Image_Charge_Pairs()
    integer, parameter          :: N_par = 4
    double precision, parameter :: d_test = 100.0d0*length_scale
    double precision, parameter :: V_test = 2.0d0 ! V
    character(len=*), parameter :: loop_name(1:4) = (/ 'default       ', 'generic       ', &
                                                     & 'specialized   ', 'two time steps' /)

    double precision, dimension(1:3, 1:N_par) :: R, a_expected
    double precision, dimension(1:3)          :: par_vel, field
    double precision                          :: max_dev
    integer, dimension(1:N_par)               :: species
    integer                                   :: i, j, n, Nic, loop
    character(len=64)                         :: label

    print '(a)', 'Starting planar image charge pair test'

    ! Spread over the gap, where the same charge partners matter the most. Both
    ! species, so that all the pair loops of the two-time-step mode are used.
    R(:, 1) = (/  0.0d0,  0.0d0, 20.0d0 /) * length_scale
    R(:, 2) = (/ 10.0d0, -4.0d0, 80.0d0 /) * length_scale
    R(:, 3) = (/ -7.0d0, 12.0d0, 45.0d0 /) * length_scale
    R(:, 4) = (/  5.0d0,  9.0d0, 93.0d0 /) * length_scale
    species = (/ species_elec, species_elec, species_ion, species_ion /)
    par_vel = 0.0d0

    do Nic = 0, 2
      call Setup_Test_System(d_test, 0.25d-15, 100, V_test, .true., Nic)
      ptr_field_E => field_E_planar
      ptr_Image_Charge_effect => Force_Image_charges_v2
      do i = 1, N_par
        call Add_Particle(R(:, i), par_vel, species(i), 1, 1, -1)
      end do

      do i = 1, N_par
        field = (/ 0.0d0, 0.0d0, -1.0d0*V_test/d_test /)
        do j = 1, N_par
          if (j == i) cycle
          ! n = 0 is the particle itself and its partner below the cathode
          do n = -Nic, Nic
            field = field + Point_Charge_Field(R(3, j) + 2.0d0*n*d_test, particles_charge(j))
            field = field + Point_Charge_Field(2.0d0*n*d_test - R(3, j), -1.0d0*particles_charge(j))
          end do
        end do
        a_expected(:, i) = particles_charge(i)*field/particles_mass(i)
      end do

      do loop = 1, 4
        particles_cur_accel(:, 1:nrPart) = 0.0d0
        select case (loop)
        case (1) ! The OpenACC kernel in OpenACC builds
          call Calculate_Acceleration_Particles()
        case (2)
          call Calculate_Acceleration_Particles_Generic()
        case (3)
          call Calculate_Acceleration_Particles_Planar()
        case default
          atom_time_interval = 1
          two_time_step = .true.
          call Update_Elec_Acceleration()
          call Update_Ion_Acceleration()
          atom_time_interval = 0
          two_time_step = .false.
        end select

        max_dev = 0.0d0
        do i = 1, N_par
          max_dev = max(max_dev, norm2(particles_cur_accel(:, i) - a_expected(:, i))/norm2(a_expected(:, i)))
        end do
        write(label, '(a, i0, a)') 'Planar image charge pairs: N_IC_MAX = ', Nic, ', '//trim(loop_name(loop))
        call Assert_True(max_dev < 1.0d-9, trim(label))
      end do
    end do

    print '(a)', 'Planar image charge pair test finished'

  contains

    ! Field at particle i from a charge q at the height z_q, at the x and y
    ! coordinates of particle j
    function Point_Charge_Field(z_q, q) result(E)
      double precision, intent(in)     :: z_q, q
      double precision, dimension(1:3) :: E, diff

      diff = R(:, i) - (/ R(1, j), R(2, j), z_q /)
      E = q/(4.0d0*pi*epsilon_0*epsilon_r) * diff/sqrt(sum(diff**2) + coulomb_softening**2)**3
    end function Point_Charge_Field
  end subroutine Test_Planar_Image_Charge_Pairs

  !-----------------------------------------------------------------------------
  ! The cylindrical tip and the torus serve the image charges in the pair loops
  ! by particle index, from a cache that is filled once per call. Both particles
  ! of a pair must get the force from the image charge of the other one. The
  ! real geometries need large data files, so this uses the image charge of a
  ! grounded sphere next to the particles, which has no mirror symmetry either.
  subroutine Test_Cached_Image_Charge_Pairs()
    integer, parameter :: N_par = 4

    double precision, dimension(1:3, 1:N_par) :: R, a_expected
    double precision, dimension(1:3)          :: par_vel
    double precision                          :: q_save, max_dev
    integer, dimension(1:N_par)               :: species
    integer                                   :: i, interval
    character(len=64)                         :: label

    print '(a)', 'Starting cached image charge pair test'

    call Setup_Test_System(100.0d0*length_scale, 0.25d-15, 100, 2.0d0, .true., 0)
    ptr_field_E => field_E_planar
    ptr_Image_Charge_effect => Image_Charge_Test
    ptr_Image_Charge_effect_idx => Image_Charge_Test_idx
    ptr_Image_Charge_Prepare => Prepare_Image_Charge_Test

    R(:, 1) = (/  0.0d0,  0.0d0, 20.0d0 /) * length_scale
    R(:, 2) = (/ 10.0d0, -4.0d0, 30.0d0 /) * length_scale
    R(:, 3) = (/ -7.0d0, 12.0d0, 45.0d0 /) * length_scale
    R(:, 4) = (/  5.0d0,  9.0d0, 13.0d0 /) * length_scale
    species = (/ species_elec, species_elec, species_ion, species_ion /)
    par_vel = 0.0d0
    do i = 1, N_par
      call Add_Particle(R(:, i), par_vel, species(i), 1, 1, -1)
    end do

    ! Expected force from the field at each particle, with its own charge
    ! turned off (the pair loops have no self interaction)
    do i = 1, N_par
      q_save = particles_charge(i)
      particles_charge(i) = 0.0d0
      a_expected(:, i) = q_save*Calc_Field_at(R(:, i)) / particles_mass(i)
      particles_charge(i) = q_save
    end do
    particles_charge_rev = particles_charge_rev + 1

    do interval = 0, 1
      atom_time_interval = interval
      two_time_step = (interval /= 0)
      test_ic_pos = 0.0d0 ! The pair loops have to fill the cache
      particles_cur_accel(:, 1:nrPart) = 0.0d0
      if (two_time_step .eqv. .true.) then
        call Update_Elec_Acceleration()
        test_ic_pos = 0.0d0
        call Update_Ion_Acceleration()
      else
        call Calculate_Acceleration_Particles()
      end if

      max_dev = 0.0d0
      do i = 1, N_par
        max_dev = max(max_dev, norm2(particles_cur_accel(:, i) - a_expected(:, i))/norm2(a_expected(:, i)))
      end do
      write(label, '(a, i0)') 'Cached image charge pairs: atom_time_interval = ', interval
      call Assert_True(max_dev < 1.0d-9, trim(label))
    end do

    ! Back to the planar geometry for the tests that follow
    atom_time_interval = 0
    two_time_step = .false.
    ptr_Image_Charge_effect => Force_Image_charges_v2
    ptr_Image_Charge_effect_idx => null()
    ptr_Image_Charge_Prepare => null()

    print '(a)', 'Cached image charge pair test finished'
  end subroutine Test_Cached_Image_Charge_Pairs

  !-----------------------------------------------------------------------------
  ! The margin around the image charge table of the torus must widen the range
  ! for limits of either sign. All the z-coordinates in the table are positive.
  subroutine Test_Torus_Range_Margin()
    use mod_torus, only: Add_Range_Margin

    double precision :: min_val, max_val

    print '(a)', 'Starting torus range margin test'

    min_val = 100.0d0
    max_val = 120.0d0
    call Add_Range_Margin(min_val, max_val)
    call Assert_Close(min_val, 90.0d0, 'Torus range margin: positive minimum')
    call Assert_Close(max_val, 132.0d0, 'Torus range margin: positive maximum')

    min_val = -20.0d0
    max_val = -10.0d0
    call Add_Range_Margin(min_val, max_val)
    call Assert_Close(min_val, -22.0d0, 'Torus range margin: negative minimum')
    call Assert_Close(max_val, -9.0d0, 'Torus range margin: negative maximum')

    print '(a)', 'Torus range margin test finished'
  end subroutine Test_Torus_Range_Margin

  ! Position of the image charge used in Test_Cached_Image_Charge_Pairs: the
  ! source at pos inverted in a sphere (the charge is kept at -1).
  pure function Image_Position_Test(pos) result(pos_ic)
    double precision, dimension(1:3), intent(in) :: pos
    double precision, dimension(1:3)             :: pos_ic
    double precision, dimension(1:3), parameter  :: center = (/ -30.0d0, 10.0d0, 5.0d0 /) * length_scale
    double precision, parameter                  :: radius = 12.0d0*length_scale

    pos_ic = center + radius**2/sum((pos - center)**2) * (pos - center)
  end function Image_Position_Test

  function Image_Charge_Test(pos_1, pos_2)
    double precision, dimension(1:3)             :: Image_Charge_Test
    double precision, dimension(1:3), intent(in) :: pos_1, pos_2
    double precision, dimension(1:3)             :: diff

    diff = pos_1 - Image_Position_Test(pos_2)
    Image_Charge_Test = -1.0d0*diff/sqrt(sum(diff**2) + coulomb_softening**2)**3
  end function Image_Charge_Test

  function Image_Charge_Test_idx(pos_1, idx_2)
    double precision, dimension(1:3)             :: Image_Charge_Test_idx
    double precision, dimension(1:3), intent(in) :: pos_1
    integer, intent(in)                          :: idx_2
    double precision, dimension(1:3)             :: diff

    diff = pos_1 - test_ic_pos(:, idx_2)
    Image_Charge_Test_idx = -1.0d0*diff/sqrt(sum(diff**2) + coulomb_softening**2)**3
  end function Image_Charge_Test_idx

  subroutine Prepare_Image_Charge_Test()
    integer :: i

    do i = 1, nrPart
      test_ic_pos(:, i) = Image_Position_Test(particles_cur_pos(:, i))
    end do
  end subroutine Prepare_Image_Charge_Test

  !-----------------------------------------------------------------------------
  ! Test the Fowler-Nordheim functions v_y, t_y and Escape_Prob in
  ! mod_field_emission_v2 against reference values computed independently
  ! (Python) with the same physical constants, for a constant work function
  ! of 4.7 eV. Also checks the identities v_y = t_y = 1 without image charge
  ! and the clamping of l = y^2 to 1 for very strong fields.
  subroutine Test_FN_Functions()
    double precision, parameter      :: d_test = 1000.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d3 ! V
    double precision, parameter      :: delta_t_test = 0.25d-15 ! Time step

    double precision, dimension(1:3) :: pos
    double precision                 :: F
    integer(kind=8)                  :: nr_clamp_before
    integer                          :: printed_before

    print *, 'Starting Fowler-Nordheim function test'

    call Setup_Test_System(d_test, delta_t_test, 100, V_test, .false., 0)

    ! Constant work function of 4.7 eV
    ptr_Work_fun => Const_Work_Fun_Test

    pos = 0.0d0

    ! Without the image charge effect both correction factors are exactly 1
    F = -2.0d9 ! V/m
    call Assert_Close(v_y(F, pos, 1), 1.0d0, 'FN: v_y = 1 without image charge')
    call Assert_Close(t_y(F, pos, 1), 1.0d0, 'FN: t_y = 1 without image charge')

    ! With the image charge effect, compare against the reference values
    image_charge = .true.

    F = -2.0d9 ! V/m, l = 0.13037...
    call Assert_Close(v_y(F, pos, 1), 0.8253581935658024d0, 'FN: v_y at F = -2 GV/m')
    call Assert_Close(t_y(F, pos, 1), 1.0292422630703880d0, 'FN: t_y at F = -2 GV/m')
    ! The escape probability itself (3.354e-13) is below the absolute
    ! tolerance of Assert_Close, so compare its logarithm instead.
    call Assert_Close(log(Escape_Prob(F, pos, 1)), -28.723444978828507d0, &
                    & 'FN: log escape probability at F = -2 GV/m')

    F = -4.0d9 ! V/m, l = 0.26074...
    call Assert_Close(v_y(F, pos, 1), 0.6808388366998485d0, 'FN: v_y at F = -4 GV/m')
    call Assert_Close(t_y(F, pos, 1), 1.0484437096180323d0, 'FN: t_y at F = -4 GV/m')
    call Assert_Close(log(Escape_Prob(F, pos, 1)), -11.846999895226958d0, &
                    & 'FN: log escape probability at F = -4 GV/m')

    ! For fields so strong that l = y^2 > 1 (barrier fully suppressed) v_y
    ! clamps l to 1, and v_y = 1 - 1 + 1/6 * 1 * log(1) = 0
    F = -1.0d12 ! V/m
    call Assert_Close(v_y(F, pos, 1), 0.0d0, 'FN: v_y clamps to 0 above the barrier maximum')

    ! t_y clamps l the same way: t_y = 1 + 1*(1/9 - 1/18*log(1)) = 10/9. Every
    ! clamp is counted, but only the first one of the run is printed live
    ! (FN_l_Clamp_First). Save and restore the run-wide state so the test does
    ! not show up in the end-of-run clamp report.
    nr_clamp_before = nrFN_l_clamped
    printed_before = fn_l_clamp_printed
    fn_l_clamp_printed = 0
    call Assert_Close(t_y(F, pos, 1), 10.0d0/9.0d0, 'FN: t_y clamps to 10/9 above the barrier maximum')
    call Assert_True((fn_l_clamp_printed == 1), 'FN: the first l > 1 clamp is printed')
    call Assert_True((.not. FN_l_Clamp_First()), 'FN: later l > 1 clamps are not printed')
    call Assert_True((nrFN_l_clamped == nr_clamp_before + 2), 'FN: every l > 1 clamp is counted')
    nrFN_l_clamped = nr_clamp_before
    fn_l_clamp_printed = printed_before

    image_charge = .false.

    print *, 'Fowler-Nordheim function test finished'
    print *, ''
  end subroutine Test_FN_Functions

  !-----------------------------------------------------------------------------
  ! Test the statistical helper functions and the Kramers recombination cross
  ! section in mod_collisions against reference values computed independently
  ! (Python) with the same physical constants.
  subroutine Test_Collision_Math()
    double precision :: fmax, f, x
    logical          :: envelope_ok
    integer          :: k

    print *, 'Starting collision math test'

    ! Normal distribution
    call Assert_Close(normal_dist(0.0d0, 1.0d0, 0.0d0), 0.3989422804014327d0, &
                    & 'Collisions: standard normal at 0')
    call Assert_Close(normal_dist(5.0d0, 25.0d0, 12.5d0), 0.015255512618420964d0, &
                    & 'Collisions: normal distribution')

    ! Folded normal distribution: reference value and the identity
    ! f(x; mu, sigma) = N(x; mu, sigma) + N(x; -mu, sigma)
    call Assert_Close(folded_normal_dist(5.0d0, 25.0d0, 30.0d0), 0.015667927606195526d0, &
                    & 'Collisions: folded normal distribution')
    call Assert_Close(folded_normal_dist(12.0d0, 40.0d0, 77.0d0), &
                    & normal_dist(12.0d0, 40.0d0, 77.0d0) + normal_dist(-12.0d0, 40.0d0, 77.0d0), &
                    & 'Collisions: folded normal sum identity')

    ! folded_normal_max is used as the envelope constant in the
    ! acceptance-rejection sampling of the scattering angle: it must bound the
    ! distribution on the angular domain [0, 180].
    fmax = folded_normal_max(5.0d0, 25.0d0)
    envelope_ok = .true.
    do k = 0, 180
      x = 1.0d0*k
      f = folded_normal_dist(5.0d0, 25.0d0, x)
      if (f > fmax*(1.0d0 + 1.0d-12)) envelope_ok = .false.
    end do
    call Assert_True(envelope_ok, 'Collisions: folded normal max bounds the distribution')

    ! Kramers cross section. The values (~1e-26 m^2) are far below the
    ! absolute tolerance of Assert_Close, so compare them scaled to O(1).
    call Assert_Close(Calculate_Kramers_Cross_Section(10.0d0)*1.0d26, 3.995353707087291d0, &
                    & 'Collisions: Kramers cross section at 10 eV')
    call Assert_Close(Calculate_Kramers_Cross_Section(100.0d0)*1.0d28, 8.842728751351863d0, &
                    & 'Collisions: Kramers cross section at 100 eV')
    call Assert_True(Calculate_Kramers_Cross_Section(10.0d0) > Calculate_Kramers_Cross_Section(100.0d0), &
                   & 'Collisions: Kramers cross section decreases with energy')

    ! QuarticRoots, four real roots (outputCode 31). SelectSort used the
    ! MINLOC index on the section a(j:) as an absolute index, so for j >= 2
    ! it swapped the wrong element and the roots came back unsorted, e.g.
    ! (1,3,4,2). The discrete recombination/ionization callers take the first
    ! root with 0 < t <= time_step and rely on ascending order (audit H-5).
    call Check_Quartic_Ascending((/ 24.0d0, -50.0d0, 35.0d0, -10.0d0, 1.0d0 /), &
                               & (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0 /), '(x-1)(x-2)(x-3)(x-4)')
    call Check_Quartic_Ascending((/ 60.0d0, 116.0d0, 71.0d0, 16.0d0, 1.0d0 /), &
                               & (/ -10.0d0, -3.0d0, -2.0d0, -1.0d0 /), '(x+1)(x+2)(x+3)(x+10)')

    print *, 'Collision math test finished'
    print *, ''
  end subroutine Test_Collision_Math

  !-----------------------------------------------------------------------------
  ! Place_Atoms_Cylinder must put the gas in a cylinder of radius
  ! EMITTERS_DIM(1,1) centred on emitter 1, filling the gap in z. For circle
  ! emitters EMITTERS_POS is the corner of the bounding box (centre pos + R),
  ! for rectangles it is the corner of the rectangle (centre pos + dim/2).
  subroutine Test_Place_Atoms_Cylinder()
    double precision, parameter      :: d_test = 100.0d0*length_scale
    double precision, parameter      :: delta_t_test = 0.25d-15
    double precision, parameter      :: R_cyl = 50.0d0*length_scale
    double precision, dimension(1:3) :: dim_save, pos_save
    double precision                 :: n_d_save, ratio_save, n_gas
    integer                          :: mode_save, type_save

    print *, 'Starting gas cylinder placement test'

    dim_save = emitters_dim(:, 1)
    pos_save = emitters_pos(:, 1)
    type_save = emitters_type(1)
    mode_save = collision_mode
    n_d_save = n_d
    ratio_save = ion_atom_ratio

    collision_mode = 3
    ion_atom_ratio = 0.0d0
    ! About 400 atoms in a cylinder of radius 50 nm and height 100 nm. Set as
    ! n_d in Check_Gas_Cylinder, as Setup_Test_System recomputes n_d.
    n_gas = 400.0d0/(pi*R_cyl**2*d_test)

    ! Rectangle 100 x 100 nm with its corner at (-50, -50): centre (0, 0)
    emitters_type(1) = EMIT_RECTANGLE
    emitters_dim(:, 1) = (/ 2.0d0*R_cyl, 2.0d0*R_cyl, 0.0d0 /)
    emitters_pos(:, 1) = (/ -R_cyl, -R_cyl, 0.0d0 /)
    call Check_Gas_Cylinder((/ 0.0d0, 0.0d0 /), 2.0d0*R_cyl, 'rectangle')

    ! Circle of radius 50 nm with its bounding box corner at (100, 20):
    ! centre (150, 70) nm
    emitters_type(1) = EMIT_CIRCLE
    emitters_dim(:, 1) = (/ R_cyl, R_cyl, 0.0d0 /)
    emitters_pos(:, 1) = (/ 100.0d0, 20.0d0, 0.0d0 /)*length_scale
    call Check_Gas_Cylinder((/ 150.0d0, 70.0d0 /)*length_scale, R_cyl, 'circle')

    emitters_dim(:, 1) = dim_save
    emitters_pos(:, 1) = pos_save
    emitters_type(1) = type_save
    collision_mode = mode_save
    n_d = n_d_save
    ion_atom_ratio = ratio_save

    print *, 'Gas cylinder placement test finished'
    print *, ''

  contains

    ! Place the gas in an empty system and check that every atom lies in the
    ! cylinder of radius R around center, and that the mean position is
    ! close to the centre.
    subroutine Check_Gas_Cylinder(center, R, label)
      double precision, dimension(1:2), intent(in) :: center
      double precision, intent(in)                 :: R
      character(len=*), intent(in)                 :: label
      double precision, dimension(1:2)             :: mean_xy
      double precision                             :: r_max, z_min, z_max
      integer                                      :: i

      call Setup_Test_System(d_test, delta_t_test, 100, 2.0d0, .false., 0)
      n_d = n_gas
      call Place_Atoms_Cylinder()

      call Assert_True((nrAtom > 300) .and. (nrAtom == nrPart), 'Gas cylinder ('//label//'): atoms placed')
      if (nrPart < 1) return

      mean_xy = 0.0d0
      r_max = 0.0d0
      z_min = huge(1.0d0)
      z_max = -huge(1.0d0)
      do i = 1, nrPart
        mean_xy = mean_xy + particles_cur_pos(1:2, i)
        r_max = max(r_max, norm2(particles_cur_pos(1:2, i) - center))
        z_min = min(z_min, particles_cur_pos(3, i))
        z_max = max(z_max, particles_cur_pos(3, i))
      end do
      mean_xy = mean_xy/nrPart

      call Assert_True(r_max <= R, 'Gas cylinder ('//label//'): all atoms within the radius')
      ! The standard error of the mean is about R/(2*sqrt(N)) ~ 0.025 R
      call Assert_True(norm2(mean_xy - center) < 0.2d0*R, 'Gas cylinder ('//label//'): centred on the emitter')
      call Assert_True((z_min >= 0.0d0) .and. (z_max <= d_test), 'Gas cylinder ('//label//'): atoms inside the gap')
    end subroutine Check_Gas_Cylinder
  end subroutine Test_Place_Atoms_Cylinder

  !-----------------------------------------------------------------------------
  ! Regression test of the oGTF thermal-field emission model. The reference
  ! values are from the implementation that was checked bitwise against Kevin
  ! Jensen's Matlab code (FUNgtfns.m) under Octave. The points cover the three
  ! regimes: field (n > 1), thermal (n < 1) and intermediate (n = 1).
  subroutine Test_oGTF()
    double precision, parameter :: phi = 4.5d0, chem = 7.0d0
    double precision, parameter :: F_ref(1:5) = (/ 5.0d0, 0.5d0, 2.0d0, 3.0d0, 1.0d0 /)       ! eV/nm
    double precision, parameter :: T_ref(1:5) = (/ 300.0d0, 2000.0d0, 1500.0d0, 1000.0d0, 1800.0d0 /) ! K
    double precision, parameter :: J_ref(1:5) = (/ 3.8839820256153127d+05, 3.4412007626228558d-01, &
                                                 & 2.4188196737781089d+00, 8.0749582474153172d+01, &
                                                 & 3.6497076537298484d-01 /) ! A/cm^2
    double precision, parameter :: n_ref(1:5) = (/ 8.3950426321162368d+00, 2.7673419203805272d-01, &
                                                 & 1.0d0, 1.5370926796150834d+00, 5.1712175569540342d-01 /)
    double precision, parameter :: s_ref(1:5) = (/ 7.6054477142769850d+00, 7.6560199003542365d+01, &
                                                 & 2.1652361502689164d+01, 1.5904980704649935d+01, &
                                                 & 4.1141227005659161d+01 /)
    double precision, parameter :: tol = 1.0d-10 ! relative
    double precision            :: J, n, s
    character(len=64)           :: label
    integer                     :: k

    print *, 'Starting oGTF test'

    do k = 1, size(F_ref)
      call oGTF_ns(F_ref(k), T_ref(k), phi, chem, J, n, s)
      write(label, '(a, f3.1, a, f6.1, a)') 'oGTF F = ', F_ref(k), ' eV/nm, T = ', T_ref(k), ' K'
      call Assert_True(abs(J/J_ref(k) - 1.0d0) < tol, trim(label)//': J')
      call Assert_True(abs(n/n_ref(k) - 1.0d0) < tol, trim(label)//': n')
      call Assert_True(abs(s/s_ref(k) - 1.0d0) < tol, trim(label)//': s')
    end do

    ! The wrapper takes V/m (either sign) and returns A/m^2
    J = Get_Kevin_Jgtf_v2(-3.0d9, 1000.0d0, phi)
    call Assert_True(abs(J/(J_ref(4)*1.0d4) - 1.0d0) < tol, 'oGTF wrapper: units and field sign')

    ! No field, no emission
    call Assert_True(Get_Kevin_Jgtf_v2(0.0d0, 1000.0d0, phi) == 0.0d0, 'oGTF wrapper: zero field gives zero current')

    print *, 'oGTF test finished'
    print *, ''
  end subroutine Test_oGTF

  ! Solve the quartic with coefficients a (constant term first) and check that
  ! QuarticRoots reports four real roots, returned in ascending order.
  subroutine Check_Quartic_Ascending(a, expect, label)
    double precision, dimension(1:5), intent(in) :: a
    double precision, dimension(1:4), intent(in) :: expect
    character(len=*), intent(in)                 :: label
    complex(kind=8), dimension(1:4)              :: z
    integer                                      :: code, k
    logical                                      :: roots_ok

    call QuarticRoots(a, z, code)
    call Assert_True((code == 31), 'Collisions: quartic ' // label // ' has four real roots')
    roots_ok = .true.
    do k = 1, 4
      if (abs(z(k) - expect(k)) > 1.0d-8) roots_ok = .false.
    end do
    call Assert_True(roots_ok, 'Collisions: quartic ' // label // ' roots in ascending order')
  end subroutine Check_Quartic_Ascending

  !-----------------------------------------------------------------------------
  ! Unit tests for Cuba_Integrate in mod_cuba_integration.
  ! Integrates functions with known analytic values over the unit square with
  ! all three methods (Suave, Divonne, Cuhre) and checks convergence, the
  ! result, the error estimate, the userdata passing and that the vectorized
  ! (nvec > 1) block delivery reproduces the scalar result. The last check
  ! guards the production setup, where Cuba hands the planar supply integrand
  ! blocks of 256 points for the batched (GPU) field evaluation.
  subroutine Test_Cuba_Integration()
    integer, parameter :: poly_ud = 7 ! Arbitrary userdata; the polynomial integrand scales with it
    character(len=7), dimension(1:3), parameter :: mname = (/ 'Suave  ', 'Divonne', 'Cuhre  ' /)

    double precision, dimension(1:1) :: integral, error_out, prob
    double precision                 :: ref_scalar, exact_gauss
    integer                          :: nregions, neval, fail, m, k

    ! Saved global integration settings
    integer          :: method_save, mineval_save, maxeval_save
    double precision :: epsabs_save, epsrel_save

    print *, 'Starting Cuba integration test'

    method_save  = cuba_method
    epsabs_save  = cuba_epsabs
    epsrel_save  = cuba_epsrel
    mineval_save = cuba_mineval
    maxeval_save = cuba_maxeval

    ! The test integrals are O(0.1) to O(10), so the production tolerances
    ! (half an electron) are meaningless here. Ask for 0.01% relative error.
    cuba_epsabs  = 1.0d-6
    cuba_epsrel  = 1.0d-4
    cuba_mineval = 1000
    cuba_maxeval = 5000000

    ! Analytic value of the Gaussian peak integrand: the product of two 1D
    ! integrals expressed with the error function.
    exact_gauss = Gauss_Column_Integral(cuba_test_mu1) * Gauss_Column_Integral(cuba_test_mu2)

    do m = cuba_method_suave, cuba_method_cuhre
      cuba_method = m

      ! Smooth polynomial with exact integral 3*userdata: checks convergence,
      ! the result and that userdata reaches the integrand.
      call Cuba_Integrate(test_integrand_poly, 1, poly_ud, integral, error_out, prob, &
                        & nregions, neval, fail)
      call Assert_True(fail == 0, 'Cuba '//trim(mname(m))//': polynomial converged')
      call Assert_Close(integral(1), 3.0d0*poly_ud, 'Cuba '//trim(mname(m))//': polynomial integral')
      ref_scalar = integral(1)

      ! The same integrand delivered in blocks of 64 points: the integration
      ! points do not depend on nvec, so the result must match the scalar one.
      call Cuba_Integrate(test_integrand_poly_v, 64, poly_ud, integral, error_out, prob, &
                        & nregions, neval, fail)
      call Assert_True(abs(integral(1) - ref_scalar) <= 1.0d-8*abs(ref_scalar), &
                     & 'Cuba '//trim(mname(m))//': vectorized matches scalar')

      ! Gaussian peak with a known value: adaptive refinement and an honest
      ! error estimate.
      call Cuba_Integrate(test_integrand_gauss, 1, 0, integral, error_out, prob, &
                        & nregions, neval, fail)
      call Assert_True(fail == 0, 'Cuba '//trim(mname(m))//': Gaussian peak converged')
      call Assert_Close(integral(1), exact_gauss, 'Cuba '//trim(mname(m))//': Gaussian peak integral')
      call Assert_True(abs(integral(1) - exact_gauss) <= 10.0d0*error_out(1) + 1.0d-8, &
                     & 'Cuba '//trim(mname(m))//': true error within 10x the estimate')

      ! A NaN or an infinity anywhere must give an invalid result, and leave
      ! Cuba usable. This stops the program in Cuba_Integrate, so call Cuba directly.
      do k = 1, 2
        call Cuba_Call(test_integrand_bad_v, 64, k, integral, error_out, prob, nregions, neval, fail)
        call Assert_True(Cuba_Status(integral(1), error_out(1), prob(1), neval, fail) == cuba_invalid, &
                       & 'Cuba '//trim(mname(m))//': '//trim(merge('NaN     ', 'infinity', k == 1))//' is an invalid result')
      end do
      call Cuba_Integrate(test_integrand_poly, 1, poly_ud, integral, error_out, prob, nregions, neval, fail)
      call Assert_True(abs(integral(1) - ref_scalar) <= 1.0d-8*abs(ref_scalar), &
                     & 'Cuba '//trim(mname(m))//': works after an aborted integration')

      ! Far too few evaluations for the narrow peak
      cuba_mineval = 0
      cuba_maxeval = merge(int(cuba_suave_nnew), 100, m == cuba_method_suave)
      call Cuba_Call(test_integrand_gauss, 1, 0, integral, error_out, prob, nregions, neval, fail)
      call Assert_True(Cuba_Status(integral(1), error_out(1), prob(1), neval, fail) == cuba_inaccurate, &
                     & 'Cuba '//trim(mname(m))//': too few evaluations are inaccurate')
      cuba_mineval = 1000
      cuba_maxeval = 5000000
    end do

    ! The limits, with a requested error of 0.01 for an integral of 100
    call Assert_True(Cuba_Status(100.0d0, 0.0100d0, 0.5d0, 1000, 0) == cuba_ok, 'Cuba status: converged')
    call Assert_True(Cuba_Status(100.0d0, 0.0104d0, 0.5d0, 1000, 1) == cuba_ok, 'Cuba status: nearly converged')
    call Assert_True(Cuba_Status(100.0d0, 0.0106d0, 0.5d0, 1000, 1) == cuba_inaccurate, 'Cuba status: not converged')
    call Assert_True(Cuba_Status(100.0d0, 0.0d0, -999.0d0, 1000, 872) == cuba_inaccurate, 'Cuba status: no main integration')
    call Assert_True(Cuba_Status(100.0d0, 99.0d0, 0.5d0, 1000, 1) == cuba_inaccurate, 'Cuba status: error below the integral')
    call Assert_True(Cuba_Status(100.0d0, 101.0d0, 0.5d0, 1000, 1) == cuba_unusable, 'Cuba status: error above the integral')
    call Assert_True(Cuba_Status(100.0d0, 101.0d0, -999.0d0, 1000, 872) == cuba_unusable, &
                   & 'Cuba status: error above the integral without main integration')
    call Assert_True(Cuba_Status(0.1d0, 0.9d0, 0.5d0, 1000, 1) == cuba_inaccurate, 'Cuba status: error below one electron')
    call Assert_True(Cuba_Status(100.0d0, 0.0d0, 0.5d0, 1000, -1) == cuba_invalid, 'Cuba status: Cuba error')
    call Assert_True(Cuba_Status(0.0d0, 0.0d0, 0.0d0, 0, 0) == cuba_invalid, 'Cuba status: no evaluations')

    cuba_method  = method_save
    cuba_epsabs  = epsabs_save
    cuba_epsrel  = epsrel_save
    cuba_mineval = mineval_save
    cuba_maxeval = maxeval_save

    print *, 'Cuba integration test finished'
    print *, ''
  end subroutine Test_Cuba_Integration

  ! One column of the Gaussian test integrand integrated over [0, 1]
  double precision function Gauss_Column_Integral(mu)
    double precision, intent(in) :: mu

    Gauss_Column_Integral = cuba_test_sig*sqrt(0.5d0*pi) &
      & * (erf((1.0d0 - mu)/(cuba_test_sig*sqrt(2.0d0))) + erf(mu/(cuba_test_sig*sqrt(2.0d0))))
  end function Gauss_Column_Integral

  ! Cuba test integrand: smooth polynomial scaled by userdata.
  ! The integral over the unit square is 3*userdata.
  ! The test integrands are called from the C Cuba library: their integer
  ! arguments and results must be integer(c_int) (see mod_cuba_integration)
  integer(c_int) function test_integrand_poly(ndim, xx, ncomp, ff, userdata)
    use, intrinsic :: iso_c_binding, only: c_int
    integer(c_int), intent(in) :: ndim, ncomp, userdata
    double precision, intent(in), dimension(1:ndim)   :: xx
    double precision, intent(out), dimension(1:ncomp) :: ff

    ff(1) = dble(userdata) * (1.0d0 + 8.0d0*xx(1)*xx(2))
    test_integrand_poly = 0
  end function test_integrand_poly

  ! Vectorized form of test_integrand_poly (blocks of up to nvec points)
  integer(c_int) function test_integrand_poly_v(ndim, xx, ncomp, ff, userdata, nvec)
    use, intrinsic :: iso_c_binding, only: c_int
    integer(c_int), intent(in) :: ndim, ncomp, userdata, nvec
    double precision, intent(in), dimension(1:ndim, 1:nvec)   :: xx
    double precision, intent(out), dimension(1:ncomp, 1:nvec) :: ff
    integer :: k

    do k = 1, nvec
      ff(1, k) = dble(userdata) * (1.0d0 + 8.0d0*xx(1, k)*xx(2, k))
    end do
    test_integrand_poly_v = 0
  end function test_integrand_poly_v

  ! Cuba test integrand: 1, but NaN (userdata = 1) or infinity (userdata = 2) in the corner
  integer(c_int) function test_integrand_bad_v(ndim, xx, ncomp, ff, userdata, nvec)
    use, intrinsic :: iso_c_binding, only: c_int
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    integer(c_int), intent(in) :: ndim, ncomp, userdata, nvec
    double precision, intent(in), dimension(1:ndim, 1:nvec)   :: xx
    double precision, intent(out), dimension(1:ncomp, 1:nvec) :: ff
    integer :: k

    ff = 1.0d0
    do k = 1, nvec
      if (all(xx(:, k) > 0.8d0)) then
        if (userdata == 1) then
          ff(1, k) = ieee_value(1.0d0, ieee_quiet_nan)
        else
          ff(1, k) = ieee_value(1.0d0, ieee_positive_inf)
        end if
      end if
    end do
    test_integrand_bad_v = 0
  end function test_integrand_bad_v

  ! Cuba test integrand: Gaussian peak at (mu1, mu2). The analytic value is
  ! computed in Test_Cuba_Integration with Gauss_Column_Integral.
  integer(c_int) function test_integrand_gauss(ndim, xx, ncomp, ff, userdata)
    use, intrinsic :: iso_c_binding, only: c_int
    integer(c_int), intent(in) :: ndim, ncomp, userdata
    double precision, intent(in), dimension(1:ndim)   :: xx
    double precision, intent(out), dimension(1:ncomp) :: ff

    ff(1) = exp(-((xx(1) - cuba_test_mu1)**2 + (xx(2) - cuba_test_mu2)**2)/(2.0d0*cuba_test_sig**2))
    test_integrand_gauss = 0
  end function test_integrand_gauss

  !-----------------------------------------------------------------------------
  ! Test the checkerboard work function model in mod_work_function with a
  ! 2x2 pattern on a 100x100 nm emitter: the value lookup (with the reversed
  ! y-direction in the matrix), the section numbering and the clamping of
  ! positions outside the emitter.
  subroutine Test_Work_Function_Checkerboard()
    double precision, dimension(1:3) :: pos
    integer                          :: sec, i

    print *, 'Starting checkerboard work function test'

    ! A single 100 x 100 nm rectangular emitter centered at the origin of the
    ! unit square mapping (emitters_pos is the lower left corner).
    nrEmit = 1
    emitters_Type(1) = EMIT_RECTANGLE
    emitters_pos(1:3, 1) = 0.0d0
    emitters_dim(1:3, 1) = (/ 100.0d0, 100.0d0, 0.0d0 /) * length_scale

    ! 2x2 checkerboard. Row 1 of the matrix is the TOP row of the pattern
    ! (the y-direction is reversed in the array).
    x_num = 2
    y_num = 2
    x_len = 1.0d0/x_num
    y_len = 1.0d0/y_num
    if (allocated(w_theta_arr)) deallocate(w_theta_arr)
    allocate(w_theta_arr(1:y_num, 1:x_num))
    w_theta_arr(1, 1:2) = (/ 4.10d0, 4.20d0 /) ! Top row
    w_theta_arr(2, 1:2) = (/ 4.30d0, 4.40d0 /) ! Bottom row

    ptr_Work_fun => w_theta_checkerboard

    ! Centers of the four sections. The section numbering starts at the
    ! bottom left and runs row-wise:  | 3 4 |
    !                                 | 1 2 |
    pos = (/ 25.0d0, 25.0d0, 0.0d0 /) * length_scale ! Bottom left
    call Assert_Close(w_theta_xy(pos, 1, sec), 4.30d0, 'Work function: bottom left value')
    call Assert_True((sec == 1), 'Work function: bottom left section')

    pos = (/ 75.0d0, 25.0d0, 0.0d0 /) * length_scale ! Bottom right
    call Assert_Close(w_theta_xy(pos, 1, sec), 4.40d0, 'Work function: bottom right value')
    call Assert_True((sec == 2), 'Work function: bottom right section')

    pos = (/ 25.0d0, 75.0d0, 0.0d0 /) * length_scale ! Top left
    call Assert_Close(w_theta_xy(pos, 1, sec), 4.10d0, 'Work function: top left value')
    call Assert_True((sec == 3), 'Work function: top left section')

    pos = (/ 75.0d0, 75.0d0, 0.0d0 /) * length_scale ! Top right
    call Assert_Close(w_theta_xy(pos, 1, sec), 4.20d0, 'Work function: top right value')
    call Assert_True((sec == 4), 'Work function: top right section')

    ! Positions outside the emitter clamp to the nearest section
    pos = (/ 150.0d0, 25.0d0, 0.0d0 /) * length_scale ! Right of the emitter
    call Assert_Close(w_theta_xy(pos, 1, sec), 4.40d0, 'Work function: clamped in x')
    call Assert_True((sec == 2), 'Work function: clamped section in x')

    pos = (/ -10.0d0, 130.0d0, 0.0d0 /) * length_scale ! Left of and above the emitter
    call Assert_Close(w_theta_xy(pos, 1, sec), 4.10d0, 'Work function: clamped in x and y')
    call Assert_True((sec == 3), 'Work function: clamped section in x and y')

    ! The dimensions of a circle and a ring are the radius, and the pattern
    ! covers the enclosing square. Points inside the emitter, 45 nm from the
    ! center in x and y, for a radius of 100 nm and a center at (150, 80) nm.
    emitters_pos(1:3, 1) = (/ 50.0d0, -20.0d0, 0.0d0 /) * length_scale
    do i = 1, 2
      if (i == 1) then
        emitters_type(1) = EMIT_CIRCLE
        emitters_dim(1:3, 1) = (/ 100.0d0, 100.0d0, 0.0d0 /) * length_scale
      else
        emitters_type(1) = EMIT_RING
        emitters_dim(1:3, 1) = (/ 100.0d0, 100.0d0, 50.0d0 /) * length_scale
      end if

      pos = (/ 105.0d0, 35.0d0, 0.0d0 /) * length_scale
      call Assert_Close(w_theta_xy(pos, 1, sec), 4.30d0, 'Work function: circle or ring, bottom left value')
      call Assert_True((sec == 1), 'Work function: circle or ring, bottom left section')

      pos = (/ 195.0d0, 35.0d0, 0.0d0 /) * length_scale
      call Assert_Close(w_theta_xy(pos, 1, sec), 4.40d0, 'Work function: circle or ring, bottom right value')
      call Assert_True((sec == 2), 'Work function: circle or ring, bottom right section')

      pos = (/ 105.0d0, 125.0d0, 0.0d0 /) * length_scale
      call Assert_Close(w_theta_xy(pos, 1, sec), 4.10d0, 'Work function: circle or ring, top left value')
      call Assert_True((sec == 3), 'Work function: circle or ring, top left section')

      pos = (/ 195.0d0, 125.0d0, 0.0d0 /) * length_scale
      call Assert_Close(w_theta_xy(pos, 1, sec), 4.20d0, 'Work function: circle or ring, top right value')
      call Assert_True((sec == 4), 'Work function: circle or ring, top right section')

      ! Two Voronoi sites, with the border at the center of the emitter
      num_vor_sites = 2
      vor_sites_x = (/ 0.25d0, 0.75d0 /)
      vor_sites_y = (/ 0.50d0, 0.50d0 /)
      vor_w_theta = (/ 4.5d0, 4.7d0 /)
      vor_sec     = (/ 1, 2 /)
      call Scale_Voronoi_Sites()

      pos = (/ 145.0d0, 80.0d0, 0.0d0 /) * length_scale
      call Assert_Close(w_theta_voronoi(pos, 1, sec), 4.5d0, 'Voronoi: circle or ring, left of the center')
      pos = (/ 155.0d0, 80.0d0, 0.0d0 /) * length_scale
      call Assert_Close(w_theta_voronoi(pos, 1, sec), 4.7d0, 'Voronoi: circle or ring, right of the center')
      deallocate(vor_sites_x, vor_sites_y, vor_w_theta, vor_sec)

      ! Thermal-field emission treats every emitter as a rectangle
      EMISSION_MODE = 9
      pos = (/ 145.0d0, 75.0d0, 0.0d0 /) * length_scale
      call Assert_Close(w_theta_xy(pos, 1, sec), 4.20d0, 'Work function: emitter type ignored in mode 9')
      EMISSION_MODE = 0
    end do

    ! Leave a valid work function behind for any test that runs after this one
    deallocate(w_theta_arr)
    ptr_Work_fun => Const_Work_Fun_Test

    print *, 'Checkerboard work function test finished'
    print *, ''
  end subroutine Test_Work_Function_Checkerboard

  !-----------------------------------------------------------------------------
  ! Seed the random number generator with a fixed seed so that the system
  ! tests below are reproducible from run to run (they are still not bitwise
  ! identical across compilers, whose RANDOM_NUMBER generators differ; the
  ! assertions use invariants and generous bands for that reason).
  subroutine Seed_RNG_Deterministic()
    integer                            :: n, i
    integer, dimension(:), allocatable :: seed

    call random_seed(size=n)
    allocate(seed(1:n))
    do i = 1, n
      seed(i) = 12345 + 37*(i - 1)
    end do
    call random_seed(put=seed)
    deallocate(seed)
  end subroutine Seed_RNG_Deterministic

  !-----------------------------------------------------------------------------
  ! Whole system test for the planar diode: run the production field emission
  ! (Init_Field_Emission_v2 / Do_Field_Emission with the Cuba supply integral
  ! and Metropolis-Hastings sampling, using the work function read from the
  ! file 'work') together with the integrator and the absorption for a few
  ! hundred steps, exactly like the main loop does. The checks are physical
  ! invariants:
  !   * charge bookkeeping: emitted = absorbed + still in flight (exact)
  !   * particles never end up outside the gap and positions stay finite
  !   * Ramo charge accounting: the time-integrated Ramo current must equal
  !     q_0/d times the total z-displacement of all electrons (Shockley-Ramo
  !     theorem), which is known from the absorption counts and the positions
  !     of the electrons still in flight
  !   * the steady-state current lies in a band around the value this diode
  !     (1 kV over 500 nm, 100x100 nm emitter, 2.0 eV) is known to give
  subroutine Test_Planar_System()
    double precision, parameter :: d_test = 500.0d0*length_scale
    double precision, parameter :: V_test = 1.0d3 ! V
    double precision, parameter :: delta_t_test = 0.25d-15 ! Time step
    integer, parameter          :: n_steps = 250
    double precision, parameter :: z_emit = 1.0d0*length_scale ! Emission height used by Do_Field_Emission

    ! Band for the steady-state current (second half of the run). The value
    ! is stochastic (Metropolis-Hastings) and the RNG differs between
    ! compilers, so the band is generous.
    double precision, parameter :: I_low  = 0.5d-3 ! A
    double precision, parameter :: I_high = 4.0d-3 ! A

    integer          :: i, n_before, n_emit_tot, n_abs_top, n_abs_bot, n_peak
    double precision :: Q_ramo, Q_ramo_ss, Q_exp, I_avg_ss, sum_z
    logical          :: bounds_ok, finite_ok

    print *, 'Starting planar field emission system test'

    call Setup_Test_System(d_test, delta_t_test, n_steps, V_test, .true., 0)

    ! One 100 x 100 nm emitter centered in the box
    nrEmit = 1
    emitters_pos(1:3, 1) = (/ -50.0d0, -50.0d0, 0.0d0 /) * length_scale
    emitters_dim(1:3, 1) = (/ 100.0d0, 100.0d0, 0.0d0 /) * length_scale
    emitters_type(1)     = EMIT_RECTANGLE
    emitters_delay(1)    = 0

    ! The production init: sets the planar pointers, allocates the emission
    ! bookkeeping and reads the work function from the file 'work' (2.0 eV).
    call Init_Field_Emission_v2()

    call Seed_RNG_Deterministic()

    n_emit_tot = 0
    n_abs_top  = 0
    n_abs_bot  = 0
    n_peak     = 0
    Q_ramo     = 0.0d0
    Q_ramo_ss  = 0.0d0
    bounds_ok  = .true.
    finite_ok  = .true.

    ! The same sequence as the main loop
    do i = 1, n_steps
      n_before = nrElec
      call ptr_Do_Emission(i)
      n_emit_tot = n_emit_tot + (nrElec - n_before)

      call Update_Position(i)

      ! The Ramo current of this step, and the absorption counts marked
      ! during the position update (Write_Absorbed clears them)
      Q_ramo = Q_ramo + ramo_current(species_elec)*time_step
      if (i > n_steps/2) then
        Q_ramo_ss = Q_ramo_ss + ramo_current(species_elec)*time_step
      end if
      n_abs_top = n_abs_top + nrElec_remove_top
      n_abs_bot = n_abs_bot + nrElec_remove_bot

      call Remove_Particles(i)
      call Write_Absorbed(i)

      if (nrPart > 0) then
        if (.not. (all(particles_cur_pos(3, 1:nrPart) >= 0.0d0) .and. &
                 & all(particles_cur_pos(3, 1:nrPart) <= box_dim(3)))) bounds_ok = .false.
        ! A NaN also fails this comparison
        if (.not. all(abs(particles_cur_pos(:, 1:nrPart)) < 1.0d0)) finite_ok = .false.
      end if
      n_peak = max(n_peak, nrElec)
    end do

    ! Expected Ramo charge: every electron contributes q_0 * dz/d, absorbed
    ! electrons traveled from z_emit to the anode (or back to the cathode),
    ! electrons still in flight from z_emit to their current position.
    sum_z = 0.0d0
    do i = 1, nrPart
      sum_z = sum_z + (particles_cur_pos(3, i) - z_emit)
    end do
    Q_exp = q_0*( n_abs_top*(d_test - z_emit) - n_abs_bot*z_emit + sum_z )/d_test

    I_avg_ss = Q_ramo_ss / (time_step*(n_steps - n_steps/2))

    print '(a, i0, a, i0, a, i0, a, i0)', '  emitted = ', n_emit_tot, ', absorbed top = ', n_abs_top, &
                                        & ', absorbed bottom = ', n_abs_bot, ', in flight = ', nrElec
    print '(a, i0)', '  peak number of electrons = ', n_peak
    print '(a, f8.4, a)', '  steady-state current = ', I_avg_ss*1.0d3, ' mA'
    print '(a, f8.4, a, f8.4, a)', '  Ramo charge = ', Q_ramo*1.0d15, ' fC, expected = ', Q_exp*1.0d15, ' fC'

    call Assert_True((n_emit_tot > 100), 'Planar system: emission is active')
    call Assert_True((n_abs_top > 50), 'Planar system: electrons reach the anode')
    call Assert_True((nrElec == n_emit_tot - n_abs_top - n_abs_bot), &
                   & 'Planar system: charge bookkeeping is conserved')
    call Assert_True(bounds_ok, 'Planar system: no particle outside the gap')
    call Assert_True(finite_ok, 'Planar system: positions stay finite')
    call Assert_True((abs(Q_ramo - Q_exp) < 0.10d0*abs(Q_exp)), &
                   & 'Planar system: Ramo charge accounting (within 10%)')
    call Assert_True((I_avg_ss > I_low) .and. (I_avg_ss < I_high), &
                   & 'Planar system: steady-state current in the expected band')

    ! Clean up the emission module state allocated by Init_Field_Emission_v2
    ! and leave a valid work function pointer behind.
    call Clean_Up_Field_Emission_v2()
    ptr_Work_fun => Const_Work_Fun_Test

    print *, 'Planar field emission system test finished'
    print *, ''
  end subroutine Test_Planar_System

  !-----------------------------------------------------------------------------
  ! A ring emitter in mod_field_emission_v2 must integrate the supply over, and
  ! emit from, a ring centered at emitters_pos + emitters_dim. The work function
  ! is low only on that ring, so the integral has the analytic value only when
  ! it is taken over the right place.
  subroutine Test_Ring_Emitter()
    double precision, parameter      :: d_test = 1000.0d0*length_scale
    double precision, parameter      :: V_test = 2.0d3 ! V
    double precision, parameter      :: R_out = 60.0d0*length_scale
    double precision, parameter      :: width = 20.0d0*length_scale
    integer, parameter               :: N_chains = 100
    double precision, dimension(1:3) :: pos, field, dim_save, pos_save, ring_save
    double precision                 :: N_sup, expected, df, F, r
    logical                          :: on_ring
    logical, dimension(1:4)          :: quadrant_hit
    integer                          :: i, k, type_save

    print '(a)', 'Starting ring emitter test'

    dim_save = emitters_dim(:, 1)
    pos_save = emitters_pos(:, 1)
    ring_save = emitters_ring(:, 1)
    type_save = emitters_type(1)

    call Setup_Test_System(d_test, 0.25d-15, 100, V_test, .true., 0)
    nrEmit = 1
    emitters_type(1) = EMIT_RING
    emitters_pos(:, 1) = (/ 500.0d0, 200.0d0, 0.0d0 /) * length_scale
    emitters_dim(:, 1) = (/ R_out, R_out, width /)
    emitters_ring(:, 1) = (/ R_out, R_out - width, width /)
    call Init_Field_Emission_v2()
    ptr_Work_fun => Ring_Work_Fun_Test
    call Seed_RNG_Deterministic()

    ! Uniform field and work function: the supply is a constant times the area
    pos = emitters_pos(:, 1) + (/ 2.0d0*R_out - 0.5d0*width, R_out, 0.0d0 /)
    field = Calc_Field_at(pos)
    expected = pi*(R_out**2 - (R_out - width)**2) * Elec_Supply_V2(field(3), pos, 1)
    call Do_Surface_Integration_FE(1, N_sup)
    call Assert_True(abs(N_sup - expected) < 1.0d-2*expected, 'Ring emitter: supply integral')

    on_ring = .true.
    quadrant_hit = .false.
    do i = 1, N_chains
      k = 0
      call Metropolis_Hastings_ring_J(k, 1, df, F, pos)
      pos(1:2) = pos(1:2) - (emitters_pos(1:2, 1) + emitters_dim(1:2, 1)) ! From the center
      r = norm2(pos(1:2))
      if ((r < (R_out - width)*(1.0d0 - 1.0d-9)) .or. (r > R_out*(1.0d0 + 1.0d-9))) on_ring = .false.
      k = 1
      if (pos(1) > 0.0d0) k = k + 1
      if (pos(2) > 0.0d0) k = k + 2
      quadrant_hit(k) = .true.
    end do
    call Assert_True(on_ring, 'Ring emitter: sampled positions are on the ring')
    call Assert_True(all(quadrant_hit), 'Ring emitter: sampled positions go all the way around')

    call Clean_Up_Field_Emission_v2()
    ptr_Work_fun => Const_Work_Fun_Test
    emitters_dim(:, 1) = dim_save
    emitters_pos(:, 1) = pos_save
    emitters_ring(:, 1) = ring_save
    emitters_type(1) = type_save

    print '(a)', 'Ring emitter test finished'
  end subroutine Test_Ring_Emitter

  !-----------------------------------------------------------------------------
  ! The ionization and recombination files must hold the particle IDs, not the
  ! places in the particle arrays, and describe the incoming electron. Each
  ! routine gets one electron and one atom or ion, that always collide.
  subroutine Test_Collision_Records()
    use mod_collisions, only: Do_Continuous_Ionization_ots, Do_Continuous_Ionization_tts, &
                            & Do_Discrete_Ionization_ots, Do_Discrete_Ionization_tts, &
                            & Do_Discrete_Recombination_ots, Do_Discrete_Recombination_tts, &
                            & Update_Collision_Data, cross_tot_energy, cross_tot_data, cross_ion_energy, cross_ion_data
    integer, parameter                      :: first_ID = 1000, elec_emit = 1, step = 10, ion_step = 3
    character(len=24), dimension(1:6), parameter :: names = [character(len=24) :: 'Continuous ionization', &
      & 'Continuous ionization 2t', 'Discrete ionization', 'Discrete ionization 2t', 'Recombination', 'Recombination 2t']
    double precision, dimension(1:2), target :: energies, cross_sections
    double precision, dimension(:), contiguous, pointer :: tot_energy_save, tot_data_save, ion_energy_save, ion_data_save
    double precision, dimension(1:3)        :: pos_elec, pos_other, vel, dim_save, pos_rec
    double precision                        :: n_d_save, reals(1:5)
    integer                                 :: k, ud_ion_save, ud_recom_save, mode_save, IFAIL
    integer                                 :: n_coll, n_events, rec_step, in_ID, new_ID, ion_ID, emit, life

    print '(a)', 'Starting collision record test'

    tot_energy_save => cross_tot_energy
    tot_data_save => cross_tot_data
    ion_energy_save => cross_ion_energy
    ion_data_save => cross_ion_data
    dim_save = emitters_dim(:, 1)
    n_d_save = n_d
    mode_save = collision_mode
    ud_ion_save = ud_ionization_data
    ud_recom_save = ud_recombination_data

    ! Every collision ionizes, with a cross section radius of about 6 nm
    energies = (/ 0.0d0, 5000.0d0 /)
    cross_sections = 1.0d4
    cross_tot_energy => energies
    cross_tot_data => cross_sections
    cross_ion_energy => energies
    cross_ion_data => cross_sections
    call Seed_RNG_Deterministic()

    do k = 1, size(names)
      call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 100, 2.0d3, .true., 0)
      emitters_dim(:, 1) = 100.0d0*length_scale
      n_d = 1.0d30 ! The mean free path is much shorter than one step
      nrID = first_ID
      collision_mode = merge(4, 2, (k == 3) .or. (k == 4))

      ! The atom or ion takes the first place in the arrays, the electron the second
      ! Far outside the emitter, the gas in modes 1 and 2 is everywhere
      pos_elec = (/ 1.0d3, 0.0d0, 500.0d0 /)*length_scale
      pos_other = pos_elec + (/ 1.0d0, 0.0d0, 0.0d0 /)*length_scale
      vel = 0.0d0
      if (k >= 5) then
        call Add_Particle(pos_other, vel, species_ion, ion_step, ion_emitter, 1000)
      else
        call Add_Particle(pos_other, vel, species_atom, ion_step, ion_emitter, -1)
      end if
      vel(3) = sqrt(2.0d0*q_0*50.0d0/m_0) ! 50 eV
      call Add_Particle(pos_elec, vel, species_elec, 5, elec_emit, -1)
      call Update_Collision_Data(2)
      particles_recom_cross_rad(2) = 5.0d0*length_scale

      open(newunit=ud_ionization_data, status='scratch', action='readwrite', access='stream')
      open(newunit=ud_recombination_data, status='scratch', action='readwrite', access='stream')

      n_events = 0
      select case (k)
      case (1)
        call Do_Continuous_Ionization_ots(step, n_coll, n_events)
      case (2)
        call Do_Continuous_Ionization_tts(step, n_coll, n_events)
      case (3)
        call Do_Discrete_Ionization_ots(step, n_events)
      case (4)
        call Do_Discrete_Ionization_tts(step, n_events)
      case (5)
        call Do_Discrete_Recombination_ots(step, n_events)
      case default
        call Do_Discrete_Recombination_tts(step, n_events)
      end select

      if (k <= 4) then
        read(ud_ionization_data, pos=1, iostat=IFAIL) rec_step, pos_rec, reals, in_ID, new_ID, ion_ID, emit
        call Assert_True((n_events == 1) .and. (IFAIL == 0) .and. (rec_step == step), trim(names(k))//' record: one event')
        call Assert_True(in_ID == first_ID + 1, trim(names(k))//' record: ID of the incoming electron')
        call Assert_True((new_ID == particles_id(3)) .and. (ion_ID == particles_id(4)), &
                       & trim(names(k))//' record: IDs of the new particles')
      else
        read(ud_recombination_data, pos=1, iostat=IFAIL) rec_step, pos_rec, reals(1:3), in_ID, ion_ID, emit, life
        call Assert_True((n_events == 1) .and. (IFAIL == 0) .and. (rec_step == step), trim(names(k))//' record: one event')
        call Assert_True((in_ID == first_ID + 1) .and. (ion_ID == first_ID), trim(names(k))//' record: IDs of the pair')
        call Assert_True(life == step - ion_step, trim(names(k))//' record: lifetime of the ion')
      end if
      call Assert_True(emit == elec_emit, trim(names(k))//' record: emitter of the electron')

      close(ud_ionization_data)
      close(ud_recombination_data)
    end do

    cross_tot_energy => tot_energy_save
    cross_tot_data => tot_data_save
    cross_ion_energy => ion_energy_save
    cross_ion_data => ion_data_save
    emitters_dim(:, 1) = dim_save
    collision_mode = mode_save
    ud_ionization_data = ud_ion_save
    ud_recombination_data = ud_recom_save
    call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 100, 2.0d3, .true., 0)
    n_d = n_d_save

    print '(a)', 'Collision record test finished'
  end subroutine Test_Collision_Records

  !-----------------------------------------------------------------------------
  ! An ionization adds an electron and an ion. If only one of them fits into the
  ! system nothing at all may happen: no new particle, no record, and the
  ! electron and the atom stay as they were. With room for both it goes ahead.
  subroutine Test_Particle_Limit_Collisions()
    use mod_collisions, only: Do_Continuous_Ionization_ots, Do_Continuous_Ionization_tts, &
                            & Do_Discrete_Ionization_ots, Do_Discrete_Ionization_tts, &
                            & Update_Collision_Data, cross_tot_energy, cross_tot_data, cross_ion_energy, cross_ion_data
    character(len=24), dimension(1:4), parameter :: names = [character(len=24) :: 'Continuous ionization', &
      & 'Continuous ionization 2t', 'Discrete ionization', 'Discrete ionization 2t']
    integer, parameter                       :: step = 10
    double precision, dimension(1:2), target :: energies, cross_sections
    double precision, dimension(:), contiguous, pointer :: tot_energy_save, tot_data_save, ion_energy_save, ion_data_save
    double precision, dimension(1:3)         :: pos, vel, dim_save
    double precision                         :: n_d_save
    integer                                  :: k, room, ud_ion_save, mode_save, dropped_save, id_before, file_size
    integer                                  :: n_coll, n_events
    logical                                  :: added

    print '(a)', 'Starting particle limit test for the collisions'

    tot_energy_save => cross_tot_energy
    tot_data_save => cross_tot_data
    ion_energy_save => cross_ion_energy
    ion_data_save => cross_ion_data
    dim_save = emitters_dim(:, 1)
    n_d_save = n_d
    mode_save = collision_mode
    dropped_save = nrPart_dropped
    ud_ion_save = ud_ionization_data

    ! Every collision ionizes, with a cross section radius of about 6 nm
    energies = (/ 0.0d0, 5000.0d0 /)
    cross_sections = 1.0d4
    cross_tot_energy => energies
    cross_tot_data => cross_sections
    cross_ion_energy => energies
    cross_ion_data => cross_sections
    call Seed_RNG_Deterministic()

    do k = 1, size(names)
      do room = 1, 2
        call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 100, 2.0d3, .true., 0)
        emitters_dim(:, 1) = 100.0d0*length_scale
        n_d = 1.0d30 ! The mean free path is much shorter than one step
        collision_mode = merge(4, 2, k >= 3)
        nrPart_dropped = 0

        pos = (/ 11.0d0, 0.0d0, 500.0d0 /)*length_scale
        vel = 0.0d0
        call Add_Particle(pos, vel, species_atom, 1, ion_emitter, -1)
        pos = (/ 10.0d0, 0.0d0, 500.0d0 /)*length_scale
        vel(3) = sqrt(2.0d0*q_0*50.0d0/m_0) ! 50 eV
        call Add_Particle(pos, vel, species_elec, 5, 1, -1, added=added)
        call Update_Collision_Data(2)
        nrPart_max = nrPart + room
        id_before = nrID

        open(newunit=ud_ionization_data, status='scratch', action='readwrite', access='stream')
        n_coll = 0
        n_events = 0
        select case (k)
        case (1)
          call Do_Continuous_Ionization_ots(step, n_coll, n_events)
        case (2)
          call Do_Continuous_Ionization_tts(step, n_coll, n_events)
        case (3)
          call Do_Discrete_Ionization_ots(step, n_events)
        case default
          call Do_Discrete_Ionization_tts(step, n_events)
        end select
        flush(ud_ionization_data)
        inquire(unit=ud_ionization_data, size=file_size)
        close(ud_ionization_data)

        if (room == 1) then
          call Assert_True((n_events == 0) .and. (n_coll == 0) .and. (file_size == 0), &
                         & trim(names(k))//' limit: no event without room for both particles')
          call Assert_True((nrPart == 2) .and. (nrID == id_before) .and. (nrPart_dropped == 2), &
                         & trim(names(k))//' limit: both particles are refused')
          call Assert_True(all(particles_mask(1:2)) .and. all(particles_cur_vel(:, 2) == vel), &
                         & trim(names(k))//' limit: the electron and the atom do not change')
        else
          call Assert_True(added .and. (n_events == 1) .and. (nrPart == 4) .and. (nrIon == 1) .and. (nrPart_dropped == 0), &
                         & trim(names(k))//' limit: the last two places are used')
        end if
      end do
    end do

    ! Now the system is full
    id_before = nrID
    call Add_Particle(pos, vel, species_elec, step, 1, -1, added=added)
    call Assert_True((added .eqv. .false.) .and. (nrPart == 4) .and. (nrID == id_before) .and. (nrPart_dropped == 1), &
                   & 'Particle limit: a full system refuses a particle')

    nrPart_max = MAX_PARTICLES
    nrPart_dropped = dropped_save
    cross_tot_energy => tot_energy_save
    cross_tot_data => tot_data_save
    cross_ion_energy => ion_energy_save
    cross_ion_data => ion_data_save
    emitters_dim(:, 1) = dim_save
    collision_mode = mode_save
    ud_ionization_data = ud_ion_save
    call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 100, 2.0d3, .true., 0)
    n_d = n_d_save

    print '(a)', 'Particle limit test for the collisions finished'
  end subroutine Test_Particle_Limit_Collisions

  !-----------------------------------------------------------------------------
  ! The end of a time step as in the main loop: an electron leaves the system and
  ! another one ionizes an atom in the same step. Both must be gone and counted
  ! when the step ends, and the next step must start counting from zero.
  subroutine Test_Collision_Removals()
    use mod_collisions, only: Do_Discrete_Ionization_ots, Update_Collision_Data, &
                            & cross_tot_energy, cross_tot_data, cross_ion_energy, cross_ion_data
    integer, parameter                       :: step = 10
    double precision, dimension(1:2), target :: energies, cross_sections
    double precision, dimension(:), contiguous, pointer :: tot_energy_save, tot_data_save, ion_energy_save, ion_data_save
    double precision, dimension(1:3)         :: pos, vel
    double precision                         :: time
    integer                                  :: k, ud_all_save, ud_top_save, ud_ion_save, mode_save, IFAIL
    integer                                  :: n_ionized, row_step
    integer, dimension(1:3)                  :: row_all, row_top

    print '(a)', 'Starting collision removal test'

    tot_energy_save => cross_tot_energy
    tot_data_save => cross_tot_data
    ion_energy_save => cross_ion_energy
    ion_data_save => cross_ion_data
    mode_save = collision_mode
    ud_all_save = ud_absorb
    ud_top_save = ud_absorb_top
    ud_ion_save = ud_ionization_data

    ! Every collision ionizes, with a cross section radius of about 6 nm
    energies = (/ 0.0d0, 5000.0d0 /)
    cross_sections = 1.0d4
    cross_tot_energy => energies
    cross_tot_data => cross_sections
    cross_ion_energy => energies
    cross_ion_data => cross_sections
    call Seed_RNG_Deterministic()

    call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 100, 2.0d3, .true., 0)
    collision_mode = 4
    open(newunit=ud_absorb, status='scratch', action='readwrite')
    open(newunit=ud_absorb_top, status='scratch', action='readwrite')
    open(newunit=ud_ionization_data, status='scratch', action='readwrite', access='stream')

    ! An electron that leaves, an atom and the electron that hits it
    pos = (/ 0.0d0, 0.0d0, 999.0d0 /)*length_scale
    vel = 0.0d0
    call Add_Particle(pos, vel, species_elec, 5, 1, -1)
    pos = (/ 11.0d0, 0.0d0, 500.0d0 /)*length_scale
    call Add_Particle(pos, vel, species_atom, 1, ion_emitter, -1)
    pos = (/ 10.0d0, 0.0d0, 500.0d0 /)*length_scale
    vel(3) = sqrt(2.0d0*q_0*50.0d0/m_0) ! 50 eV
    call Add_Particle(pos, vel, species_elec, 5, 1, -1)
    call Mark_Particles_Remove(1, remove_top)

    call Remove_Particles(step)
    call Update_Collision_Data(2)
    n_ionized = 0
    call Do_Discrete_Ionization_ots(step, n_ionized)
    call Remove_Particles(step)
    call Write_Absorbed(step)

    call Assert_True(n_ionized == 1, 'Collision removal: the atom is ionized')
    call Assert_True((nrElec == 2) .and. (nrIon == 1) .and. (nrAtom == 0) .and. (nrPart == 3), &
                   & 'Collision removal: the atom is gone at the end of the step')
    call Assert_True(Count_Pointer_Mismatches() == 0, 'Collision removal: species pointers are consistent')
    call Assert_True((life_time(5, species_elec) == 1) .and. (life_time(9, species_atom) == 1), &
                   & 'Collision removal: life times end in this step')

    ! A second step without removals
    call Remove_Particles(step + 1)
    call Write_Absorbed(step + 1)

    rewind(ud_absorb)
    rewind(ud_absorb_top)
    do k = 0, 1
      row_all = -1
      row_top = -1
      read(ud_absorb, *, iostat=IFAIL) time, row_step, row_all
      if (IFAIL == 0) read(ud_absorb_top, *, iostat=IFAIL) time, row_step, row_top
      call Assert_True((IFAIL == 0) .and. (row_step == step + k), 'Collision removal: one row for each step')
      call Assert_True(all(row_all == merge((/ 2, 1, 0 /), 0, k == 0)), 'Collision removal: row of absorbed.dt')
      call Assert_True(all(row_top == merge((/ 1, 1, 0 /), 0, k == 0)), 'Collision removal: row of absorbed_top.dt')
    end do

    close(ud_absorb)
    close(ud_absorb_top)
    close(ud_ionization_data)
    ud_absorb = ud_all_save
    ud_absorb_top = ud_top_save
    ud_ionization_data = ud_ion_save
    cross_tot_energy => tot_energy_save
    cross_tot_data => tot_data_save
    cross_ion_energy => ion_energy_save
    cross_ion_data => ion_data_save
    collision_mode = mode_save
    call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 100, 2.0d3, .true., 0)

    print '(a)', 'Collision removal test finished'
  end subroutine Test_Collision_Removals

  !-----------------------------------------------------------------------------
  ! The planar field emission modules 2 and 5-8 must start counting from zero
  ! when they are initialized. The memory of a new process is usually zero, which
  ! hides a missing initialization, so start each module several times.
  subroutine Test_Emission_Counters()
    use mod_field_emission, only: Init_Field_Emission, Clean_Up_Field_Emission
    use mod_field_emission_2D, only: Init_Field_Emission_2D, Clean_Up_Field_Emission_2D
    integer, parameter               :: N_starts = 8
    double precision, dimension(1:3) :: dim_save, pos_save
    integer                          :: i, k, mode_save, type_save, delay_save
    integer                          :: ud_emit_save, ud_debug_save, IFAIL
    integer                          :: step, emitted, total, supply, supply_first
    double precision                 :: time, F_avg(1:3)
    logical                          :: did_emit, total_ok, supply_ok, read_ok
    character(len=16)                :: label

    print '(a)', 'Starting emission counter test'

    dim_save = emitters_dim(:, 1)
    pos_save = emitters_pos(:, 1)
    type_save = emitters_type(1)
    delay_save = emitters_delay(1)
    mode_save = EMISSION_MODE
    ud_emit_save = ud_emit
    ud_debug_save = ud_debug

    call Seed_RNG_Deterministic()

    do k = 1, 2
      did_emit = .false.
      total_ok = .true.
      supply_ok = .true.
      read_ok = .true.
      supply_first = 0

      do i = 1, N_starts
        ! Fields where both modules emit: 2 V/nm and 20 V/nm
        call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 10, merge(2.0d3, 2.0d4, k == 1), .true., 0)
        nrEmit = 1
        emitters_pos(:, 1) = (/ -50.0d0, -50.0d0, 0.0d0 /) * length_scale
        emitters_dim(:, 1) = (/ 100.0d0, 100.0d0, 0.0d0 /) * length_scale
        emitters_type(1) = EMIT_RECTANGLE
        emitters_delay(1) = 0

        ! Catch what the module writes to emitted.dt and debug.dt
        open(newunit=ud_emit, status='scratch', action='readwrite')
        open(newunit=ud_debug, status='scratch', action='readwrite')

        if (k == 1) then
          EMISSION_MODE = EMISSION_FIELD
          call Init_Field_Emission()
          call ptr_Do_Emission(1)
          call Clean_Up_Field_Emission()
        else
          EMISSION_MODE = EMISSION_FIELD_2D_2DEG_C
          call Init_Field_Emission_2D()
          call ptr_Do_Emission(1)
          call Clean_Up_Field_Emission_2D()
        end if

        rewind(ud_emit)
        read(ud_emit, *, iostat=IFAIL) time, step, emitted, total
        if (IFAIL /= 0) read_ok = .false.
        rewind(ud_debug)
        read(ud_debug, *, iostat=IFAIL) step, F_avg, supply
        if (IFAIL /= 0) read_ok = .false.
        close(ud_emit)
        close(ud_debug)
        if (read_ok .eqv. .false.) exit

        ! After one step the total is what was emitted in that step. The supply
        ! of an empty system is the same in every start.
        if (i == 1) supply_first = supply
        if (emitted > 0) did_emit = .true.
        if (total /= emitted) total_ok = .false.
        if (supply /= supply_first) supply_ok = .false.
      end do

      label = merge('Mode 2', 'Mode 5', k == 1)
      call Assert_True(read_ok .and. did_emit, trim(label)//' counters: electrons are emitted')
      call Assert_True(read_ok .and. total_ok, trim(label)//' counters: the total starts from zero')
      if (k == 1) then ! Modes 5-8 have no residual
        call Assert_True(read_ok .and. supply_ok, trim(label)//' counters: no residual from an earlier start')
      end if
    end do

    ud_emit = ud_emit_save
    ud_debug = ud_debug_save
    EMISSION_MODE = mode_save
    emitters_dim(:, 1) = dim_save
    emitters_pos(:, 1) = pos_save
    emitters_type(1) = type_save
    emitters_delay(1) = delay_save

    print '(a)', 'Emission counter test finished'
  end subroutine Test_Emission_Counters

  !-----------------------------------------------------------------------------
  ! Particles refused by a full system must not be counted as emitted. The
  ! system has room for three electrons and each mode wants to emit more.
  subroutine Test_Particle_Limit_Emission()
    use mod_field_emission, only: Init_Field_Emission, Clean_Up_Field_Emission
    use mod_field_emission_2D, only: Init_Field_Emission_2D, Clean_Up_Field_Emission_2D
    use mod_field_emission_v2, only: Init_Field_Emission_v2, Clean_Up_Field_Emission_v2
    integer, parameter               :: n_room = 3
    double precision, dimension(1:3) :: dim_save, pos_save
    integer                          :: k, mode_save, type_save, delay_save, dropped_save
    integer                          :: ud_emit_save, ud_debug_save, ud_field_save, IFAIL
    integer                          :: step, emitted, total, from_emitter
    double precision                 :: time
    character(len=16)                :: label

    print '(a)', 'Starting particle limit test for the emission'

    dim_save = emitters_dim(:, 1)
    pos_save = emitters_pos(:, 1)
    type_save = emitters_type(1)
    delay_save = emitters_delay(1)
    mode_save = EMISSION_MODE
    dropped_save = nrPart_dropped
    ud_emit_save = ud_emit
    ud_debug_save = ud_debug
    ud_field_save = ud_field

    call Seed_RNG_Deterministic()

    do k = 1, 3
      ! 20 V/nm
      call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 10, 2.0d4, .true., 0)
      nrEmit = 1
      emitters_pos(:, 1) = (/ -50.0d0, -50.0d0, 0.0d0 /) * length_scale
      emitters_dim(:, 1) = (/ 100.0d0, 100.0d0, 0.0d0 /) * length_scale
      emitters_type(1) = EMIT_RECTANGLE
      emitters_delay(1) = 0
      nrPart_dropped = 0
      nrPart_max = n_room

      open(newunit=ud_emit, status='scratch', action='readwrite')
      open(newunit=ud_debug, status='scratch', action='readwrite')
      open(newunit=ud_field, status='scratch', action='readwrite')

      select case (k)
      case (1)
        label = 'Mode 2'
        EMISSION_MODE = EMISSION_FIELD
        call Init_Field_Emission()
        call ptr_Do_Emission(1)
        call Clean_Up_Field_Emission()
      case (2)
        label = 'Mode 5'
        EMISSION_MODE = EMISSION_FIELD_2D_2DEG_C
        call Init_Field_Emission_2D()
        call ptr_Do_Emission(1)
        call Clean_Up_Field_Emission_2D()
      case default
        label = 'Mode 10'
        EMISSION_MODE = EMISSION_FIELD_V2
        call Init_Field_Emission_v2()
        call ptr_Do_Emission(1)
        call Clean_Up_Field_Emission_v2()
      end select

      ! The columns are the same, but modes 2 and 5 have one more
      rewind(ud_emit)
      emitted = -1
      total = -1
      from_emitter = -1
      if (k <= 2) then
        read(ud_emit, *, iostat=IFAIL) time, step, emitted, total, total, from_emitter
      else
        read(ud_emit, *, iostat=IFAIL) time, step, emitted, total, from_emitter
      end if
      close(ud_emit)
      close(ud_debug)
      close(ud_field)

      call Assert_True((nrPart_dropped > 0) .and. (nrPart == n_room) .and. (nrElec == n_room), &
                     & trim(label)//' limit: the system is full')
      call Assert_True((IFAIL == 0) .and. (emitted == n_room) .and. (total == n_room) .and. (from_emitter == n_room), &
                     & trim(label)//' limit: refused electrons are not counted as emitted')
    end do

    nrPart_max = MAX_PARTICLES
    nrPart_dropped = dropped_save
    emitters_dim(:, 1) = dim_save
    emitters_pos(:, 1) = pos_save
    emitters_type(1) = type_save
    emitters_delay(1) = delay_save
    EMISSION_MODE = mode_save
    ud_emit = ud_emit_save
    ud_debug = ud_debug_save
    ud_field = ud_field_save
    call Setup_Test_System(1000.0d0*length_scale, 0.25d-15, 100, 2.0d3, .true., 0)

    print '(a)', 'Particle limit test for the emission finished'
  end subroutine Test_Particle_Limit_Emission

  ! Work function for Test_Ring_Emitter: 2 eV on the ring and 4 eV elsewhere
  double precision function Ring_Work_Fun_Test(pos, emit, sec)
    double precision, dimension(1:3), intent(in) :: pos
    integer, intent(in)                          :: emit
    integer, intent(out), optional               :: sec
    double precision                             :: r

    r = norm2(pos(1:2) - (emitters_pos(1:2, emit) + emitters_dim(1:2, emit)))
    if ((r > emitters_ring(2, emit)*(1.0d0 - 1.0d-9)) .and. (r < emitters_ring(1, emit)*(1.0d0 + 1.0d-9))) then
      Ring_Work_Fun_Test = 2.0d0
    else
      Ring_Work_Fun_Test = 4.0d0
    end if
    if (present(sec) .eqv. .true.) sec = 1
  end function Ring_Work_Fun_Test

  !-----------------------------------------------------------------------------
  ! Whole system test for the hyperboloid tip: run the production tip field
  ! emission (Init_Emission_Tip / Do_Emission_Tip, surface supply integral
  ! plus Metropolis-Hastings on the tip surface) together with the integrator
  ! and the absorption, exactly like the main loop does. The checks mirror
  ! the planar system test. For the Ramo accounting the tip weighting field
  ! (E_zunit_tip) is not uniform, so instead of an exact identity the
  ! Shockley-Ramo bounds are used: every electron absorbed at the anode
  ! contributes q_0, every electron still in flight between 0 and q_0, and
  ! electrons that returned to the tip contribute nothing.
  subroutine Test_Tip_System()
    use mod_emission_tip, only: Init_Emission_Tip

    double precision, parameter :: d_test = 1000.0d0*length_scale ! Total gap (tip + vacuum)
    ! The apex field of this tip is about 9.8 MV/m per volt (49 nm apex
    ! radius). 800 V gives about 7.9 GV/m at the apex: strong emission, but
    ! still below the field where the image charge correction saturates
    ! (l > 1) and the barrier is fully suppressed.
    double precision, parameter :: V_test = 800.0d0 ! V
    double precision, parameter :: delta_t_test = 0.25d-15 ! Time step
    integer, parameter          :: n_steps = 350

    integer          :: i, n_before, n_emit_tot, n_abs_top, n_abs_bot, n_peak
    double precision :: Q_ramo, Q_transits
    logical          :: bounds_ok, finite_ok

    print *, 'Starting tip field emission system test'

    call Setup_Test_System(d_test, delta_t_test, n_steps, V_test, .true., 0)

    ! The same tip as in Test_Tip_Acceleration: 1000 nm gap with a 100 nm
    ! high tip, 900 nm from apex to anode, 100 nm base radius.
    nrEmit = 1
    emitters_dim(1:3, 1) = (/ 900.0d0, 100.0d0, 100.0d0 /) * length_scale
    emitters_pos(1:3, 1) = 0.0d0
    ! NOTE: the tip module has its own emitter type convention, 1 means
    ! field emission (it is not EMIT_CIRCLE).
    emitters_type(1)     = 1
    emitters_delay(1)    = 0

    ! The production init: tip geometry parameters and pointers
    call Init_Emission_Tip()

    call Seed_RNG_Deterministic()

    n_emit_tot = 0
    n_abs_top  = 0
    n_abs_bot  = 0
    n_peak     = 0
    Q_ramo     = 0.0d0
    bounds_ok  = .true.
    finite_ok  = .true.

    ! The same sequence as the main loop
    do i = 1, n_steps
      n_before = nrElec
      call ptr_Do_Emission(i)
      n_emit_tot = n_emit_tot + (nrElec - n_before)

      call Update_Position(i)

      Q_ramo = Q_ramo + ramo_current(species_elec)*time_step
      n_abs_top = n_abs_top + nrElec_remove_top
      n_abs_bot = n_abs_bot + nrElec_remove_bot

      call Remove_Particles(i)
      call Write_Absorbed(i)

      if (nrPart > 0) then
        if (.not. (all(particles_cur_pos(3, 1:nrPart) >= 0.0d0) .and. &
                 & all(particles_cur_pos(3, 1:nrPart) <= box_dim(3)))) bounds_ok = .false.
        ! A NaN also fails this comparison
        if (.not. all(abs(particles_cur_pos(:, 1:nrPart)) < 1.0d0)) finite_ok = .false.
      end if
      n_peak = max(n_peak, nrElec)
    end do

    ! Ramo charge in units of full cathode-anode transits
    Q_transits = Q_ramo/q_0

    print '(a, i0, a, i0, a, i0, a, i0)', '  emitted = ', n_emit_tot, ', absorbed top = ', n_abs_top, &
                                        & ', absorbed bottom = ', n_abs_bot, ', in flight = ', nrElec
    print '(a, i0)', '  peak number of electrons = ', n_peak
    print '(a, f10.3, a, i0, a, i0)', '  Ramo charge = ', Q_transits, &
                                    & ' transits, bounds: > 0.8 x ', n_abs_top, ', < in flight + ', n_abs_top

    call Assert_True((n_emit_tot > 20), 'Tip system: emission is active')
    call Assert_True((n_abs_top > 5), 'Tip system: electrons reach the anode')
    call Assert_True((nrElec == n_emit_tot - n_abs_top - n_abs_bot), &
                   & 'Tip system: charge bookkeeping is conserved')
    call Assert_True(bounds_ok, 'Tip system: no particle outside the gap')
    call Assert_True(finite_ok, 'Tip system: positions stay finite')
    call Assert_True((Q_transits > 0.8d0*n_abs_top - 2.0d0), &
                   & 'Tip system: Ramo charge above the Shockley-Ramo lower bound')
    call Assert_True((Q_transits < 1.0d0*(n_abs_top + nrElec) + 2.0d0), &
                   & 'Tip system: Ramo charge below the Shockley-Ramo upper bound')

    print *, 'Tip field emission system test finished'
    print *, ''
  end subroutine Test_Tip_System

end module mod_tests
