!-------------------------------------------!
! Module for Verlet Integration             !
! Kristinn Torfason                         !
! 21.01.16                                  !
!                                           !
! Note: the integrator actually in use is   !
! Beeman's algorithm (see the position and  !
! velocity update routines; the plain       !
! velocity Verlet variant is kept there in  !
! comments). The module keeps its           !
! historical name.                          !
!-------------------------------------------!

module mod_verlet
  use mod_global
  use mod_pair
  use mod_collisions
  ! The hyperboloid tip geometry functions and parameters, needed for the
  ! OpenACC geometry dispatch (see ACC_Geometry and the *_dev helpers below).
  use mod_hyperboloid_tip, only: field_E_Hyperboloid, Sphere_IC_field, &
                               & a_foci, shift_z, pre_fac_E_tip, h_tip, r_tip
  implicit none

  ! RLC
  double precision :: V_rf = 0.0d0, V_rf_prev = 0.0d0, V_rf_next = 0.0d0
  double precision :: I_cur = 0.0d0, I_prev = 0.0d0

  ! ----------------------------------------------------------------------------
  ! Device-resident particle data (OpenACC builds).
  ! The particle arrays are created on the device once (their full
  ! MAX_PARTICLES size) and the 1:nrPart slices are re-uploaded with
  ! "update device" when needed. The host is always the master copy; nothing
  ! is ever copied back. acc_par_resident marks a window in which the device
  ! copy of particles_cur_pos/particles_charge is known to be current, so
  ! repeated Calc_Field_at_Batch calls (e.g. the Metropolis-Hastings jump
  ! iterations) can skip the upload. Open such a window with
  ! Particles_To_Device and close it with Release_Device_Particles BEFORE
  ! anything changes the particle arrays on the host again.
  logical, private :: acc_par_alloc = .false.    ! Whole arrays created on the device
  logical, private :: acc_par_resident = .false. ! Device copy is current
  integer, private :: acc_par_np = 0             ! Number of particles in the device copy

  ! The particles_charge_rev (mod_global) values that the device copies of
  ! particles_charge and particles_mass were uploaded at. The charge and mass
  ! only change when particles are added, removed or compacted, so comparing
  ! these against particles_charge_rev lets the uploads below skip the two
  ! arrays on the (majority of) time steps where only the positions moved.
  integer, private :: acc_charge_rev = -1
  integer, private :: acc_mass_rev = -1

  ! Persistent staging buffers for Calc_Field_at_Batch (OpenACC builds).
  ! The batch points and fields pass through these device-resident buffers
  ! with "update" transfers instead of per-call copyin/copyout data regions:
  ! the subroutine is called once per Metropolis-Hastings round (about a
  ! thousand times per emission step) and creating and deleting the device
  ! copies dominated the cost of the small batches. Allocated on first use,
  ! grown if a larger batch ever shows up, never freed (process lifetime,
  ! like the particle arrays above).
  double precision, allocatable, private :: acc_batch_pos(:, :)
  double precision, allocatable, private :: acc_batch_field(:, :)

  ! Geometries implemented by the OpenACC kernels (see ACC_Geometry)
  integer, parameter :: ACC_GEOM_OTHER  = 0 ! Not implemented, use the OpenMP code path
  integer, parameter :: ACC_GEOM_PLANAR = 1 ! field_E_planar + Force_Image_charges_v2
  integer, parameter :: ACC_GEOM_TIP    = 2 ! field_E_Hyperboloid + Sphere_IC_field

contains

  ! ----------------------------------------------------------------------------
  ! Create the particle arrays on the device (once).
  subroutine Ensure_Device_Particles()
#ifdef _OPENACC
    if (acc_par_alloc .eqv. .false.) then
      !$acc enter data create(particles_cur_pos, particles_charge, particles_mass)
      acc_par_alloc = .true.
    end if
#endif
  end subroutine Ensure_Device_Particles

  ! ----------------------------------------------------------------------------
  ! Upload the current particle positions and charges to the device and open
  ! a residency window: subsequent Calc_Field_at_Batch calls reuse the device
  ! copy without re-uploading. Only meaningful in OpenACC builds for the
  ! geometries implemented by the kernels; a no-op otherwise.
  subroutine Particles_To_Device()
#ifdef _OPENACC
    integer :: np

    if ((ACC_Geometry() /= ACC_GEOM_OTHER) .and. (nrPart > 0)) then
      call Ensure_Device_Particles()
      np = nrPart
      !$acc update device(particles_cur_pos(1:3, 1:np))
      if (acc_charge_rev /= particles_charge_rev) then
        !$acc update device(particles_charge(1:np))
        acc_charge_rev = particles_charge_rev
      end if
      acc_par_resident = .true.
      acc_par_np = np
    end if
#endif
  end subroutine Particles_To_Device

  ! ----------------------------------------------------------------------------
  ! Close the residency window. Call before the particle arrays change on the
  ! host (adding, removing or moving particles).
  subroutine Release_Device_Particles()
#ifdef _OPENACC
    acc_par_resident = .false.
    acc_par_np = 0
#endif
  end subroutine Release_Device_Particles

  ! ----------------------------------------------------------------------------
  ! Call the method used to update the positions
  subroutine Update_Position(step)
    integer, intent(in) :: step

    call Velocity_Verlet(step)
  end subroutine Update_Position


  ! ----------------------------------------------------------------------------
  subroutine Velocity_Verlet(step)
    ! Velocity Verlet
    integer, intent(in) :: step

    ! Update the current time
    cur_time = time_step * step / time_scale ! Scaled in units of time_scale

    ! Update the voltage in the system
    call Set_Voltage(step)

    ! Update the position of particles (Electrons / Ion's)
    !if (nrElecIon > 0) then
      call Update_Particle_Position(step)

#if defined(_TESTING_MODE_) && _TESTING_MODE_ == 1
      !if ((EMISSION_MODE == EMISSION_TEST) .or. (EMISSION_MODE == EMISSION_MANUAL)) then
        call Write_Position_Test(step)
      !end if
#endif

      call Update_Particle_Acceleration(step)

#if defined(_TESTING_MODE_) && _TESTING_MODE_ == 1
      !if ((EMISSION_MODE == EMISSION_TEST) .or. (EMISSION_MODE == EMISSION_MANUAL)) then
        call Write_Acceleration_Test(step)
      !end if
#endif

      ! Reset the ramo current. Note, this should be done after set_voltage,
      ! since the ramo current may be used there.
      wait(ud_ramo_sec) ! ud_ramo_sec is done asynchronously. We must make sure it is finished.
      ramo_current = 0.0d0
      ramo_current_emit = 0.0d0
      call Update_Particle_Velocity(step)
    !end if

    ! Write out the current in the system
    call Write_Ramo_Current(step)

  end subroutine Velocity_Verlet

  subroutine Do_Collisions(step)
    integer, intent(in) :: step

    if (collision_mode /= 0) then
      call Do_Electron_Atom_Collisions(step)
    end if
  end subroutine Do_Collisions

  subroutine Read_Cross_Section_Data()
    if (collision_mode /= 0) then
      print '(a)', 'RUMDEED: Doing collisions reading in data'
      call Read_Cross_Section()
    end if
   end subroutine Read_Cross_Section_Data


  ! ----------------------------------------------------------------------------

  subroutine Update_Particle_Position(step)
    integer, intent(in) :: step
    if (two_time_step .eqv. .true.) then
      ! Update electron at evry time step
      call Update_Species_Position(step, species_elec)
      ! Update ion at every atom_time_interval time step
      if (mod(step, atom_time_interval) == 0) then
        call Update_Species_Position(step, species_ion)
      end if
    else
      call Update_ElecIon_Position(step)
    end if

  end subroutine Update_Particle_Position

  subroutine Update_ElecIon_Position(step)
    ! Update the position of particles in the verlet integration
    integer, intent(in) :: step
    integer             :: i

    !$OMP PARALLEL DO PRIVATE(i) &
    !$OMP& SHARED(nrPart, particles_prev_pos, particles_cur_pos, particles_cur_vel, particles_cur_accel) &
    !$OMP& SHARED(time_step, time_step2, particles_prev2_accel, particles_species, particles_prev_accel)

    do i = 1, nrPart
      if (particles_species(i) == species_atom) cycle

      ! if (particles_species(i) == species_elec) then
        ! Verlet
        !particles_prev_pos(:, i) = particles_cur_pos(:, i) ! Store the previous position
        !particles_cur_pos(:, i)  = particles_cur_pos(:, i) + particles_cur_vel(:, i)*time_step &
        !                       & + 0.5d0*particles_cur_accel(:, i)*time_step2

        ! Beeman
        particles_prev_pos(:, i) = particles_cur_pos(:, i) ! Store the previous position
        particles_cur_pos(:, i)  = particles_cur_pos(:, i) + particles_cur_vel(:, i)*time_step &
                              & + 1.0d0/6.0d0*( 4.0d0*particles_cur_accel(:, i) - particles_prev_accel(:, i) )*time_step2

        particles_prev2_accel(:, i) = particles_prev_accel(:, i) ! Beeman
        particles_prev_accel(:, i) = particles_cur_accel(:, i)
        particles_cur_accel(:, i)  = 0.0d0

        ! Mark particles that should be removed with .false. in the mask array
        call ptr_Check_Boundary(i)

        ! Record information about particles when to pass trough certain planes
        call Check_Planes(i)
      ! end if
    end do
    !$OMP END PARALLEL DO
  end subroutine Update_ElecIon_Position

  subroutine Update_Species_Position(step,species)
    ! Update the position of particles in the verlet integration
    integer, intent(in) :: step, species
    integer             :: nrFor, i, k
    double precision    :: nrStep, nrStep_i, nrStep2_i

    select case (species)
      case (species_elec)
        nrFor = nrElec
        nrStep = 1.0d0
      case (species_ion)
        nrFor = nrIon
        nrStep = atom_time_interval
      case (species_atom)
        nrFor = nrAtom
        nrStep = atom_time_interval
    end select

    !$OMP PARALLEL DO PRIVATE(i, nrStep_i, nrStep2_i) &
    !$OMP& SHARED(step, nrFor, nrStep, particles_prev_pos, particles_cur_pos, particles_cur_vel, particles_cur_accel) &
    !$OMP& SHARED(time_step, time_step2, particles_prev2_accel, particles_species, particles_prev_accel, particles_step)

    do k = 1, nrFor
      select case (species)
        case (species_elec)
          i = particles_elec_pointer(k)
        case (species_ion)
          i = particles_ion_pointer(k)
        case (species_atom)
          i = particles_atom_pointer(k)
      end select

      ! Cap the step length at the number of steps the particle has existed
      ! for: an ion created between two ion steps (ionization) would
      ! otherwise be advanced over the full atom_time_interval window on its
      ! first ion step, overshooting its drift by the part of the window
      ! that lies before its birth. particles_step holds the birth step; the
      ! +1 is because a particle added at the start of step s already moves
      ! during step s, which also keeps nrStep_i = nrStep exact for the
      ! electrons and for atom_time_interval = 1 (see Test_TTS_Equivalence).
      nrStep_i = min(nrStep, dble(step - particles_step(i) + 1))
      nrStep2_i = nrStep_i**2

      ! if (particles_species(i) == species_elec) then
        ! Verlet
        !particles_prev_pos(:, i) = particles_cur_pos(:, i) ! Store the previous position
        !particles_cur_pos(:, i)  = particles_cur_pos(:, i) + particles_cur_vel(:, i)*time_step &
        !                       & + 0.5d0*particles_cur_accel(:, i)*time_step2

        ! Beeman
        particles_prev_pos(:, i) = particles_cur_pos(:, i) ! Store the previous position
        particles_cur_pos(:, i)  = particles_cur_pos(:, i) + particles_cur_vel(:, i)*time_step*nrStep_i &
                              & + 1.0d0/6.0d0*( 4.0d0*particles_cur_accel(:, i) - particles_prev_accel(:, i) )*time_step2*nrStep2_i

        particles_prev2_accel(:, i) = particles_prev_accel(:, i) ! Beeman
        particles_prev_accel(:, i) = particles_cur_accel(:, i)
        particles_cur_accel(:, i)  = 0.0d0

        ! Mark particles that should be removed with .false. in the mask array
        call ptr_Check_Boundary(i)

        ! Record information about particles when to pass trough certain planes
        call Check_Planes(i)
      ! end if
    end do
    !$OMP END PARALLEL DO
  end subroutine Update_Species_Position


  subroutine Write_Position_Test(step)
    integer, intent(in)              :: step
    integer                          :: ud_pos_test, IFAIL, i
    character(len=1024)              :: filename
    double precision, dimension(1:3) :: par_pos

    ! Prepare the name of the output file
    ! each file is named accel-0.dt where the number
    ! represents the current time step.
    write(filename, '(a8, i0, a4)') 'pos/pos-', step, '.bin'

    open(newunit=ud_pos_test, iostat=IFAIL, file=filename, status='replace', action='write', access='STREAM')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file for position'
      print *, filename
      print *, step
      return
    end if

    do i = 1, nrPart
      par_pos(:) = particles_cur_pos(:, i) ! Position of the particle

      ! Write out x, y, z
      write(unit=ud_pos_test) par_pos(1), par_pos(2), par_pos(3)
    end do

    close(unit=ud_pos_test, iostat=IFAIL, status='keep')
  end subroutine Write_Position_Test

  ! ----------------------------------------------------------------------------
  ! Checks the boundary conditions of the box.
  ! Check which particles to remove
  subroutine Check_Boundary_Planar(i)
    integer, intent(in) :: i
    double precision    :: z

    z = particles_cur_pos(3, i)

    ! Check if the particle should be removed from the system
    if (z < 0.0d0) then
        call Mark_Particles_Remove(i, remove_bot)
    else if (z > box_dim(3)) then
        call Mark_Particles_Remove(i, remove_top)
    end if

  end subroutine Check_Boundary_Planar

  ! ----------------------------------------------------------------------------
  ! Check planes where to record information
  !
  subroutine Check_Planes(i)
    integer, intent(in) :: i ! particle to check
    integer             :: k ! loop index
    double precision    :: z, z_cur, z_prev

    do k = 1, planes_N
      z = planes_z(k)
      if (z > 0.0d0) then ! A value of less then 0 means don't use this plane
        z_cur = particles_cur_pos(3, i) ! Particle current position
        z_prev = particles_prev_pos(3, i) ! Particle previous position

        ! If current position is above the plane and previous is below then the particles passed trough the plane in this time step
        if ((z_cur > z) .and. (z_prev < z)) then
          ! Record information about this particle. Check_Planes runs inside
          ! the position-update OpenMP loops, so the write to the shared unit
          ! needs a critical section (like the writes in Mark_Particles_Remove).
          !$OMP CRITICAL(PLANES_WRITE)
          write(unit=planes_ud(k)) particles_cur_pos(1, i)/length_scale, particles_cur_pos(2, i)/length_scale, &
                                          & particles_cur_vel(1, i), particles_cur_vel(2, i), particles_cur_vel(3, i), &
                                          & particles_emitter(i), particles_section(i), particles_id(i)
          !$OMP END CRITICAL(PLANES_WRITE)
        end if
      end if
    end do
  end subroutine Check_Planes


  ! ----------------------------------------------------------------------------
  ! Checks the boundary conditions of the box.
  ! Check which particles to remove
  ! Enforce periodic boundary conditions
  subroutine Check_Boundary_Periodic(i)
    integer, intent(in) :: i
    double precision    :: x, y, z

    x = particles_cur_pos(1, i)
    y = particles_cur_pos(2, i)
    z = particles_cur_pos(3, i)

    ! Check if the particle should be removed from the system
    if (z < 0.0d0) then
        call Mark_Particles_Remove(i, remove_bot)
    else if (z > box_dim(3)) then
        call Mark_Particles_Remove(i, remove_top)
    end if

    ! Do periodic boundary conditions
    particles_cur_pos(1, i) = modulo(x, box_dim(1))
    particles_cur_pos(2, i) = modulo(y, box_dim(2))

  end subroutine Check_Boundary_Periodic

  ! ----------------------------------------------------------------------------
  subroutine Update_Particle_Velocity(step)
    integer, intent(in) :: step

    avg_part_vel(:) = 0.0d0
    avg_elec_vel(:) = 0.0d0
    avg_ion_vel(:)  = 0.0d0

    if (two_time_step .eqv. .true.) then
      ! Electron velocity is updated at every time step
      call Update_Species_Velocity(step, species_elec)
      ! Ion velocity is updated at every atom_time_interval time step
      if (mod(step,atom_time_interval) == 0) then
        call Update_Species_Velocity(step, species_ion)
      else
        ! The ions keep their velocity (plus the electron->ion impulses from
        ! Update_Elec_Acceleration) on the steps between two ion steps, so
        ! their Shockley-Ramo current must be recorded on every step:
        ! ramo_current is reset and written out once per step, and only
        ! recording the ions on the ion steps would undercount their
        ! time-averaged current by a factor of atom_time_interval.
        call Update_Ion_Ramo_Current()
      end if
      ! Atom velocity is currently not updated
    else
      call Update_ElecIon_Velocity(step)
    end if

    ! The routines above only accumulate the velocity sums. Turn them into
    ! averages once, here, after every species has been updated.
    call Average_Velocities()

  end subroutine Update_Particle_Velocity

  ! ----------------------------------------------------------------------------
  ! Turn the velocity sums accumulated by the routines above into averages and
  ! calculate the mobility.
  !
  ! This must happen once per time step, after all species have been updated.
  ! Doing it at the end of each per-species routine would divide the electron
  ! sums a second time on the time steps where the ions are updated as well.
  subroutine Average_Velocities()

    ! Divide velocity sum by the number of particles to get the average.
    ! The sum only contains the moving species (electrons and ions), so the
    ! divisor must exclude the atoms: nrPart includes the background gas,
    ! which would dilute the average in collision runs.
    if ((nrElec + nrIon) /= 0) then ! Check that we don't divide by zero
      avg_part_vel(:) = avg_part_vel(:) / (nrElec + nrIon) ! Take the average
    end if
    if (nrElec /= 0) then ! Check that we don't divide by zero
      avg_elec_vel(:) = avg_elec_vel(:) / nrElec ! Take the average
    end if
    if (nrIon /= 0) then ! Check that we don't divide by zero
      avg_ion_vel(:) = avg_ion_vel(:) / nrIon ! Take the average
    end if

    if (E_z /= 0.0d0) then ! Check that we don't divide by zero
      avg_mob = sqrt(avg_elec_vel(1)**2 + avg_elec_vel(2)**2 + avg_elec_vel(3)**2) / (-1.0d0*E_z)
    else
      avg_mob = 0.0d0
    end if

  end subroutine Average_Velocities

  subroutine Update_ElecIon_Velocity(step)
    ! Update the velocity in the verlet integration
    integer, intent(in)              :: step
    integer                          :: i, s, emit, sec
    double precision                 :: q, EzV
    double precision, dimension(1:3) :: E_zu

    !$OMP PARALLEL DO DEFAULT(NONE) &
    !$OMP& PRIVATE(i, s, q, emit, sec, E_zu, EzV) &
    !$OMP& SHARED(particles_cur_vel, particles_prev_accel, particles_cur_accel, time_step) &
    !$OMP& SHARED(ramo_current, ramo_current_emit, ptr_E_zunit, particles_section, particles_charge, particles_cur_pos) &
    !$OMP& SHARED(nrPart, particles_elec_pointer, particles_ion_pointer, particles_species, particles_emitter, particles_prev2_accel) &
    !$OMP& REDUCTION(+:avg_part_vel, avg_elec_vel, avg_ion_vel)
    do i = 1, nrPart
      if (particles_species(i) == species_atom) cycle
      ! Verlet
      !particles_cur_vel(:, i) = particles_cur_vel(:, i) &
      !                      & + 0.5d0*( particles_prev_accel(:, i) &
      !                      & + particles_cur_accel(:, i) )*time_step

      !! Beeman
      particles_cur_vel(:, i) = particles_cur_vel(:, i) &
                            & + 1.0d0/6.0d0*( 2.0d0*particles_cur_accel(:, i) &
                            & + 5.0d0*particles_prev_accel(:, i) &
                            & - particles_prev2_accel(:, i) )*time_step

      q = particles_charge(i)
      s = particles_species(i)
      emit = particles_emitter(i)
      sec  = particles_section(i)

      ! Dot product the velocity with the electric field unit vector
      E_zu = ptr_E_zunit(particles_cur_pos(:, i))
      EzV = particles_cur_vel(1, i) * E_zu(1) &
        & + particles_cur_vel(2, i) * E_zu(2) &
        & + particles_cur_vel(3, i) * E_zu(3)

      ! We use OMP ATOMIC here because the index s is not a loop index
      !$OMP ATOMIC UPDATE
      ramo_current(s) = ramo_current(s) + q * EzV

      ! Only particles that belong to a real emitter have a slot in
      ! ramo_current_emit, which is allocated (1:MAX_SECTIONS, 1:MAX_EMITTERS).
      ! Particles created by the collision module carry the pseudo emitter
      ! indices ion_emitter and recom_emitter (2 and 3), which are outside that
      ! range and used to write past the end of the array. Their induced
      ! current is still recorded in the total ramo_current(s) above, so only
      ! the per-emitter breakdown (out/ramo_current.bin) omits them, which is
      ! what that file describes. Same guard as in Mark_Particles_Remove.
      if ((emit >= 1) .and. (emit <= MAX_EMITTERS) .and. &
          (sec >= 1) .and. (sec <= MAX_SECTIONS)) then
        ! We use OMP ATOMIC here because the indexes sec and emit are not loop indexes
        !$OMP ATOMIC UPDATE
        ramo_current_emit(sec, emit) = ramo_current_emit(sec, emit) + q * EzV
      end if

      ! avg_part_vel(:) = avg_part_vel(:) + particles_cur_vel(:, i) ! Calculate the sum for the average

      ! Update velocity	sum
      select case (s)
        case (species_elec)
          avg_elec_vel(:) = avg_elec_vel(:) + particles_cur_vel(:, i)
        case (species_ion)
          avg_ion_vel(:) = avg_ion_vel(:) + particles_cur_vel(:, i)
      end select
      avg_part_vel(:) = avg_part_vel(:) + particles_cur_vel(:, i)
    end do
    !$OMP END PARALLEL DO

    ! The velocity sums are turned into averages by Average_Velocities, which the
    ! caller runs once after every species has been updated.
  end subroutine Update_ElecIon_Velocity

  subroutine Update_Species_Velocity(step,species)
    ! Update the velocity in the verlet integration
    integer, intent(in)              :: step, species
    integer                          :: i, k, s, nrFor, emit, sec
    double precision                 :: q, EzV, nrStep, nrStep_i
    double precision, dimension(1:3) :: E_zu

    select case (species)
      case (species_elec)
        nrFor = nrElec
        nrStep = 1.0d0
      case (species_ion)
        nrFor = nrIon
        nrStep = atom_time_interval*1.0d0
    end select

    !$OMP PARALLEL DO DEFAULT(NONE) &
    !$OMP& PRIVATE(i, k, s, q, emit, sec, E_zu, EzV, nrStep_i) &
    !$OMP& SHARED(step, species, nrStep, particles_cur_vel, particles_prev_accel, particles_cur_accel, time_step) &
    !$OMP& SHARED(ramo_current, ramo_current_emit, ptr_E_zunit, particles_section, particles_charge, particles_cur_pos) &
    !$OMP& SHARED(nrFor, particles_elec_pointer, particles_ion_pointer, particles_species, particles_emitter, particles_prev2_accel) &
    !$OMP& SHARED(particles_step) &
    !$OMP& REDUCTION(+:avg_part_vel, avg_elec_vel, avg_ion_vel)
    do k = 1, nrFor

      ! Get index for the main arrays
      select case (species)
        case (species_elec)
          i = particles_elec_pointer(k)
        case (species_ion)
          i = particles_ion_pointer(k)
      end select

      ! Cap the step length at the number of steps the particle has existed
      ! for, exactly like Update_Species_Position does (see the comment
      ! there): an ion created between two ion steps only integrates the
      ! part of the window from its birth on.
      nrStep_i = min(nrStep, dble(step - particles_step(i) + 1))

      ! Verlet
      !particles_cur_vel(:, i) = particles_cur_vel(:, i) &
      !                      & + 0.5d0*( particles_prev_accel(:, i) &
      !                      & + particles_cur_accel(:, i) )*time_step

      !! Beeman
      particles_cur_vel(:, i) = particles_cur_vel(:, i) &
                            & + 1.0d0/6.0d0*( 2.0d0*particles_cur_accel(:, i) &
                            & + 5.0d0*particles_prev_accel(:, i) &
                            & - particles_prev2_accel(:, i) )*time_step*nrStep_i

      q = particles_charge(i)
      s = particles_species(i)
      emit = particles_emitter(i)
      sec  = particles_section(i)

      ! Dot product the velocity with the electric field unit vector
      E_zu = ptr_E_zunit(particles_cur_pos(:, i))
      EzV = particles_cur_vel(1, i) * E_zu(1) &
        & + particles_cur_vel(2, i) * E_zu(2) &
        & + particles_cur_vel(3, i) * E_zu(3)

      ! We use OMP ATOMIC here because the index s is not a loop index
      !$OMP ATOMIC UPDATE
      ramo_current(s) = ramo_current(s) + q * EzV

      ! Only particles that belong to a real emitter have a slot in
      ! ramo_current_emit, which is allocated (1:MAX_SECTIONS, 1:MAX_EMITTERS).
      ! Particles created by the collision module carry the pseudo emitter
      ! indices ion_emitter and recom_emitter (2 and 3), which are outside that
      ! range and used to write past the end of the array. Their induced
      ! current is still recorded in the total ramo_current(s) above, so only
      ! the per-emitter breakdown (out/ramo_current.bin) omits them, which is
      ! what that file describes. Same guard as in Mark_Particles_Remove.
      if ((emit >= 1) .and. (emit <= MAX_EMITTERS) .and. &
          (sec >= 1) .and. (sec <= MAX_SECTIONS)) then
        ! We use OMP ATOMIC here because the indexes sec and emit are not loop indexes
        !$OMP ATOMIC UPDATE
        ramo_current_emit(sec, emit) = ramo_current_emit(sec, emit) + q * EzV
      end if

      ! avg_part_vel(:) = avg_part_vel(:) + particles_cur_vel(:, i) ! Calculate the sum for the average

      ! Update velocity	sum
      select case (species)
        case (species_elec)
          avg_elec_vel(:) = avg_elec_vel(:) + particles_cur_vel(:, i)
        case (species_ion)
          avg_ion_vel(:) = avg_ion_vel(:) + particles_cur_vel(:, i)
      end select
      avg_part_vel(:) = avg_part_vel(:) + particles_cur_vel(:, i)
    end do
    !$OMP END PARALLEL DO

    ! The velocity sums are turned into averages by Average_Velocities, which the
    ! caller runs once after every species has been updated. Normalizing here
    ! would divide the electron sums again when this routine is called a second
    ! time for the ions in the same time step.
  end subroutine Update_Species_Velocity

  ! ----------------------------------------------------------------------------
  ! Shockley-Ramo current of the ions on the steps between two ion steps
  ! (two-time-step mode). The ions move with their current velocity on every
  ! step -- their positions are just advanced in one lump on the ion steps --
  ! so their instantaneous induced current q*(v . E_zunit) belongs in every
  ! written time step. Update_Species_Velocity records it as part of the ion
  ! Beeman update on the ion steps; this routine records it on the steps in
  ! between, so each step holds exactly one ion contribution.
  !
  ! The ion velocity sums for the written averages (avg_ion_vel,
  ! avg_part_vel) are accumulated here for the same reason: without them the
  ! output would show a zero average ion velocity on every step between two
  ! ion steps.
  subroutine Update_Ion_Ramo_Current()
    integer                          :: i, k, s, emit, sec
    double precision                 :: q, EzV
    double precision, dimension(1:3) :: E_zu

    !$OMP PARALLEL DO DEFAULT(NONE) &
    !$OMP& PRIVATE(i, k, s, q, emit, sec, E_zu, EzV) &
    !$OMP& SHARED(nrIon, particles_ion_pointer, particles_charge, particles_species) &
    !$OMP& SHARED(particles_emitter, particles_section, particles_cur_pos, particles_cur_vel) &
    !$OMP& SHARED(ptr_E_zunit, ramo_current, ramo_current_emit) &
    !$OMP& REDUCTION(+:avg_part_vel, avg_ion_vel)
    do k = 1, nrIon
      i = particles_ion_pointer(k)

      q = particles_charge(i)
      s = particles_species(i)
      emit = particles_emitter(i)
      sec  = particles_section(i)

      ! Dot product the velocity with the electric field unit vector
      E_zu = ptr_E_zunit(particles_cur_pos(:, i))
      EzV = particles_cur_vel(1, i) * E_zu(1) &
        & + particles_cur_vel(2, i) * E_zu(2) &
        & + particles_cur_vel(3, i) * E_zu(3)

      ! We use OMP ATOMIC here because the index s is not a loop index
      !$OMP ATOMIC UPDATE
      ramo_current(s) = ramo_current(s) + q * EzV

      ! Only particles that belong to a real emitter have a slot in
      ! ramo_current_emit, which is allocated (1:MAX_SECTIONS, 1:MAX_EMITTERS).
      ! Particles created by the collision module carry the pseudo emitter
      ! indices ion_emitter and recom_emitter (2 and 3), which are outside that
      ! range and used to write past the end of the array. Their induced
      ! current is still recorded in the total ramo_current(s) above, so only
      ! the per-emitter breakdown (out/ramo_current.bin) omits them, which is
      ! what that file describes. Same guard as in Mark_Particles_Remove.
      if ((emit >= 1) .and. (emit <= MAX_EMITTERS) .and. &
          (sec >= 1) .and. (sec <= MAX_SECTIONS)) then
        ! We use OMP ATOMIC here because the indexes sec and emit are not loop indexes
        !$OMP ATOMIC UPDATE
        ramo_current_emit(sec, emit) = ramo_current_emit(sec, emit) + q * EzV
      end if

      ! Update velocity sum
      avg_ion_vel(:)  = avg_ion_vel(:)  + particles_cur_vel(:, i)
      avg_part_vel(:) = avg_part_vel(:) + particles_cur_vel(:, i)
    end do
    !$OMP END PARALLEL DO
  end subroutine Update_Ion_Ramo_Current

  ! ----------------------------------------------------------------------------
  ! Acceleration
  ! Update the acceleration for all the particles.
  ! Dispatches to the fastest implementation of the pair loop that supports
  ! the active geometry; they all compute the same physics.
  subroutine Calculate_Acceleration_Particles()

#ifdef _OPENACC
    ! GPU path: the planar and hyperboloid tip geometries are implemented on
    ! the device, because the procedure pointers ptr_field_E /
    ! ptr_Image_Charge_effect cannot be called inside a GPU kernel. The
    ! cylindrical tip and torus geometries interpolate their fields from a
    ! mesh with kd-tree searches and fall back to the OpenMP loops below.
    if (ACC_Geometry() /= ACC_GEOM_OTHER) then
      call Calculate_Acceleration_Particles_ACC(ACC_Geometry())
      return
    end if
#endif

    ! CPU path: the planar geometry has a specialized pair loop with the
    ! field and image charge math inlined — the procedure pointer calls in
    ! the generic inner loop block inlining and vectorization. All other
    ! geometries use the generic loop through the procedure pointers.
    if (ACC_Geometry() == ACC_GEOM_PLANAR) then
      call Calculate_Acceleration_Particles_Planar()
    else
      call Calculate_Acceleration_Particles_Generic()
    end if
  end subroutine Calculate_Acceleration_Particles

  ! ----------------------------------------------------------------------------
  ! The generic CPU pair loop: works for every geometry through the
  ! ptr_field_E / ptr_Image_Charge_effect procedure pointers.
  subroutine Calculate_Acceleration_Particles_Generic()
    double precision, dimension(1:3) :: force_E, force_c, force_ic, force_ic_N, force_ic_self
    double precision, dimension(1:3) :: pos_1, pos_2, diff
    double precision                 :: r, inv_r3
    double precision                 :: q_1, q_2, qd_1
    double precision                 :: im_1, im_2
    double precision                 :: pre_fac_c
    integer                          :: i, j
    logical                          :: use_ic_idx
    logical                          :: ic_mirrored
    double precision, allocatable    :: inv_mass(:)
    double precision, allocatable    :: accel_sum(:, :)

    ! The kd-tree geometries (cylinder/torus) interpolate the image charges
    ! of a source particle from tabulated data. That interpolation depends
    ! only on the source particle, so it is done once per particle here
    ! instead of once per pair in the O(N^2) loop below.
    use_ic_idx = associated(ptr_Image_Charge_effect_idx)
    if (use_ic_idx) call ptr_Image_Charge_Prepare()
    ic_mirrored = (ACC_Geometry() /= ACC_GEOM_TIP) ! See force_ic_N below

    ! Precompute the inverse masses once (O(N)) so the inner O(N^2) loop below
    ! does array loads instead of a division per pair.
    allocate(inv_mass(1:nrPart))
    !$OMP PARALLEL DO PRIVATE(i) SHARED(inv_mass, particles_mass, nrPart)
    do i = 1, nrPart
      inv_mass(i) = 1.0d0 / particles_mass(i)
    end do
    !$OMP END PARALLEL DO

    ! The pair loop reduces into accel_sum, an allocatable sized to the current
    ! nrPart, instead of reducing over particles_cur_accel directly. Reduction
    ! private copies of a fixed-size array the size of MAX_PARTICLES land on the
    ! thread stacks (3 x MAX_PARTICLES x 8 bytes per thread), which overflows the
    ! default process/OMP stack limits with ifx. The allocatable copies are heap
    ! allocated and only 3 x nrPart.
    allocate(accel_sum(1:3, 1:nrPart))
    accel_sum = 0.0d0

    ! We do not use GUIDED scheduling in OpenMP here because the inner loop changes size.
    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(i, j, pos_1, pos_2, diff, r, inv_r3) &
    !$OMP& PRIVATE(force_E, force_c, force_ic, force_ic_N, force_ic_self, im_1, q_1, qd_1, im_2, q_2, pre_fac_c) &
    !$OMP& SHARED(nrPart, particles_cur_pos, particles_mass, inv_mass, particles_species, ptr_field_E, box_dim) &
    !$OMP& SHARED(ptr_Image_Charge_effect, ptr_Image_Charge_effect_idx, use_ic_idx, ic_mirrored, particles_charge, d) &
    !$OMP& SCHEDULE(DYNAMIC, 1) &
    !$OMP& REDUCTION(+:accel_sum)
    do i = 1, nrPart
      if (particles_species(i) == species_atom) cycle
      ! Information about the particle we are calculating the force/acceleration on
      pos_1 = particles_cur_pos(:, i)
      im_1 = inv_mass(i)
      q_1 = particles_charge(i)
      qd_1 = q_1 * div_fac_c ! Loop-invariant part of the Coulomb prefactor

      ! Acceleration due to electric field
      force_E = q_1 * ptr_field_E(pos_1)

      ! Do image charge, self interaction
      ! It is questionable if the self interaction of the image charge is valid at these
      ! short distances. The escape velocity for an electron at z = 1nm from its image charge partner
      ! is v_esc = e/sqrt(8*pi*epsilon_0*m_e*z) = 355853 m/s. This gives a de Broglie wavelength of
      ! w_l = h/(m_e*v_esc) = 2.04 nm. This equal to the distance between the electron and its
      ! image charge partner.
      !force_ic_self = q_1**2 * div_fac_c * Force_Image_charges_v2(pos_1, pos_1)
      force_ic_self = 0.0d0

      ! Loop over particles from i+1 to nrElec.
      ! There is no need to loop over all particles since
      ! The forces are equal but in opposite directions
      do j = i+1, nrPart
        if (particles_species(j) == species_atom) cycle
        ! Information about the particle that is acting on the particle at pos_1
        pos_2 = particles_cur_pos(:, j)
        im_2 = inv_mass(j)
        q_2 = particles_charge(j)

        ! Prefactor for Coloumb's law
        pre_fac_c = qd_1 * q_2 ! q_1*q_2 / (4*pi*epsilon)

        ! Calculate the distance between the two particles
        diff = pos_1 - pos_2
        ! There are fours ways to calculate the distance
        ! Number 1: Use the intrinsic function NORM2(v)
        ! Number 2: Use the equation for it sqrt( v(1)**2 + v(2)**2 + v(3)**2 )
        ! Number 3: Or do sqrt( dot_product(v, v) )
        ! Number 4: Or use sqrt( sum(v**2) )
        ! It turns you number 1 is the slowest by far. Number 2, 3 and 4 are
        ! often similar in speed. The difference is small and they fluctuate a lot,
        ! with no clear winner.
        !
        ! Plummer softening: coulomb_softening**2 (eps**2, a length squared, so the
        ! units are consistent) suppresses 1/r**3 as the separation goes to zero.
        !
        r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
        !r = sqrt( dot_product(diff, diff) + coulomb_softening**2 )
        !r = NORM2( (/ diff, coulomb_softening /) )

        ! Calculate the Coulomb force
        ! F = (r_1 - r_2) / |r_1 - r_2|^3
        ! F = (diff / r) * 1/r^2
        ! (diff / r) is a unit vector
        ! One reciprocal + multiplies instead of three element-wise divisions.
        inv_r3 = 1.0d0 / (r*r*r)
        force_c = (pre_fac_c*inv_r3) * diff

        ! Do image charge. The kd-tree geometries serve the interpolated
        ! image charges of particle j from the per-particle cache.
        if (use_ic_idx) then
          force_ic = pre_fac_c * ptr_Image_Charge_effect_idx(pos_1, j)
        else
          force_ic = pre_fac_c * ptr_Image_Charge_effect(pos_1, pos_2)
        end if

        if (ic_mirrored) then
          ! The image charge force of particle i on particle j is the same in the z-direction
          ! but we reverse the x and y directions of the force due to symmetry.
          force_ic_N(1:2) = -1.0d0*force_ic(1:2)
          force_ic_N(3)   = +1.0d0*force_ic(3)
        else
          ! No such symmetry for the sphere at the top of the hyperboloid tip
          force_ic_N = pre_fac_c * ptr_Image_Charge_effect(pos_2, pos_1)
        end if

        accel_sum(:, j) = accel_sum(:, j) + im_2*(force_ic_N - force_c)
        accel_sum(:, i) = accel_sum(:, i) + im_1*(force_c + force_ic)
      end do

      accel_sum(:, i) = accel_sum(:, i) + force_E * im_1 + force_ic_self * im_1
    end do
    !$OMP END PARALLEL DO

    ! Fold the summed pair forces into the acceleration array
    particles_cur_accel(:, 1:nrPart) = particles_cur_accel(:, 1:nrPart) + accel_sum
  end subroutine Calculate_Acceleration_Particles_Generic

  ! ----------------------------------------------------------------------------
  ! Specialized version of the generic pair loop for the planar geometry
  ! (field_E_planar + Force_Image_charges_v2, the ACC_GEOM_PLANAR dispatch
  ! condition). The generic loop calls the geometry procedure pointers once
  ! per pair, which blocks inlining and vectorization of the inner loop; here
  ! the vacuum field is the constant (0, 0, E_z) and the image charge series
  ! is inlined from acc_ic_planar_series.inc — the same include the OpenACC
  ! kernels use, so each formula is written out once. The pair bookkeeping
  ! (Coulomb reaction -F on particle j, image charge force on j mirrored in
  ! x and y) is identical to the generic loop.
  subroutine Calculate_Acceleration_Particles_Planar()
    double precision              :: x_1, y_1, z_1, q_1, qd_1, im_1, im_2
    double precision              :: x_2, y_2, z_2, q_2, pre_fac_c
    double precision              :: a_x, a_y, a_z    ! Force sum on particle i
    double precision              :: fc_x, fc_y, fc_z ! Coulomb force of the pair
    double precision              :: ic_x, ic_y, ic_z ! Image charge sum of the pair
    double precision              :: diff_x, diff_y, diff_z, dxy2, z_ic, z_a, z_b
    double precision              :: r, inv_r3
    double precision              :: Ez_loc, d_loc
    logical                       :: do_ic
    integer                       :: i, j, n, Nic
    double precision, allocatable :: inv_mass(:)
    double precision, allocatable :: accel_sum(:, :)

    ! Local copies of the module scalars used by the inlined series
    Ez_loc = E_z
    d_loc  = d
    Nic    = N_ic_max
    do_ic  = image_charge

    ! Precompute the inverse masses once (see the generic version)
    allocate(inv_mass(1:nrPart))
    !$OMP PARALLEL DO PRIVATE(i) SHARED(inv_mass, particles_mass, nrPart)
    do i = 1, nrPart
      inv_mass(i) = 1.0d0 / particles_mass(i)
    end do
    !$OMP END PARALLEL DO

    ! The pair loop reduces into a heap-allocated nrPart-sized array
    ! (see the comment in the generic version)
    allocate(accel_sum(1:3, 1:nrPart))
    accel_sum = 0.0d0

    ! We do not use GUIDED scheduling in OpenMP here because the inner loop changes size.
    !$OMP PARALLEL DO DEFAULT(NONE) &
    !$OMP& PRIVATE(i, j, n, x_1, y_1, z_1, q_1, qd_1, im_1, im_2, x_2, y_2, z_2, q_2, pre_fac_c) &
    !$OMP& PRIVATE(a_x, a_y, a_z, fc_x, fc_y, fc_z, ic_x, ic_y, ic_z) &
    !$OMP& PRIVATE(diff_x, diff_y, diff_z, dxy2, z_ic, z_a, z_b, r, inv_r3) &
    !$OMP& SHARED(nrPart, particles_cur_pos, particles_charge, particles_species, inv_mass) &
    !$OMP& SHARED(Ez_loc, d_loc, Nic, do_ic) &
    !$OMP& SCHEDULE(DYNAMIC, 1) &
    !$OMP& REDUCTION(+:accel_sum)
    do i = 1, nrPart
      if (particles_species(i) == species_atom) cycle
      ! Information about the particle we are calculating the force/acceleration on
      x_1 = particles_cur_pos(1, i)
      y_1 = particles_cur_pos(2, i)
      z_1 = particles_cur_pos(3, i)
      q_1 = particles_charge(i)
      qd_1 = q_1 * div_fac_c ! Loop-invariant part of the Coulomb prefactor
      im_1 = inv_mass(i)

      ! Force sum on particle i from the pairs (i, j > i)
      a_x = 0.0d0
      a_y = 0.0d0
      a_z = 0.0d0

      ! Loop over the pairs (i, j > i); the forces on i and j are equal but
      ! opposite, so each pair is evaluated once (see the generic version).
      do j = i+1, nrPart
        if (particles_species(j) == species_atom) cycle
        x_2 = particles_cur_pos(1, j)
        y_2 = particles_cur_pos(2, j)
        z_2 = particles_cur_pos(3, j)
        q_2 = particles_charge(j)
        im_2 = inv_mass(j)

        ! Prefactor for Coloumb's law
        pre_fac_c = qd_1 * q_2 ! q_1*q_2 / (4*pi*epsilon)

        ! Coulomb force, F = pre_fac_c * (r_1 - r_2) / |r_1 - r_2|^3.
        ! Plummer softening (eps = coulomb_softening) bounds 1/r**3 as the
        ! separation goes to zero, exactly like the generic loop.
        diff_x = x_1 - x_2
        diff_y = y_1 - y_2
        diff_z = z_1 - z_2
        dxy2 = diff_x**2 + diff_y**2 ! The x/y offsets are the same for all image charge partners

        r = sqrt( dxy2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
        inv_r3 = 1.0d0 / (r*r*r)
        fc_x = (pre_fac_c*inv_r3)*diff_x
        fc_y = (pre_fac_c*inv_r3)*diff_y
        fc_z = (pre_fac_c*inv_r3)*diff_z

        ! Image charge force of the pair, evaluated at particle i like
        ! ptr_Image_Charge_effect(pos_1, pos_2) in the generic loop
        ! (Force_Image_charges_v2 inlined; clobbers diff_z, r, inv_r3).
        if (do_ic .eqv. .true.) then
          z_a = z_1 ! Evaluate at particle i
          z_b = z_2 ! The partners are those of particle j

! allow(bad-quote-string)
#include "acc_ic_planar_series.inc"

        else
          ic_x = 0.0d0
          ic_y = 0.0d0
          ic_z = 0.0d0
        end if

        ! Force on particle i
        a_x = a_x + fc_x + pre_fac_c*ic_x
        a_y = a_y + fc_y + pre_fac_c*ic_y
        a_z = a_z + fc_z + pre_fac_c*ic_z

        ! Reaction on particle j: -F for the Coulomb part; the image charge
        ! force is the same in z with the x and y directions reversed
        accel_sum(1, j) = accel_sum(1, j) + im_2*(-pre_fac_c*ic_x - fc_x)
        accel_sum(2, j) = accel_sum(2, j) + im_2*(-pre_fac_c*ic_y - fc_y)
        accel_sum(3, j) = accel_sum(3, j) + im_2*( pre_fac_c*ic_z - fc_z)
      end do

      ! Add the vacuum electric field (field_E_planar), F = q*(0, 0, E_z),
      ! and convert the force sum on particle i to an acceleration
      accel_sum(1, i) = accel_sum(1, i) + a_x*im_1
      accel_sum(2, i) = accel_sum(2, i) + a_y*im_1
      accel_sum(3, i) = accel_sum(3, i) + (a_z + q_1*Ez_loc)*im_1
    end do
    !$OMP END PARALLEL DO

    ! Fold the summed pair forces into the acceleration array
    particles_cur_accel(:, 1:nrPart) = particles_cur_accel(:, 1:nrPart) + accel_sum
  end subroutine Calculate_Acceleration_Particles_Planar

  subroutine Update_Particle_Acceleration(step)
    integer, intent(in) :: step

    if (two_time_step .eqv. .true.) then
      call Update_Elec_Acceleration()
      if (mod(step,atom_time_interval) == 0) then
        call Update_Ion_Acceleration()
      end if
    else
      call Calculate_Acceleration_Particles()
    end if
  end subroutine Update_Particle_Acceleration

  subroutine Update_Elec_Acceleration()
    double precision, dimension(1:3)  ::  force_E, force_c, force_ic, force_ic_N, force_ic_self
    double precision, dimension(1:3)  ::  pos_1, pos_2, diff
    double precision                  ::  r, inv_r3
    double precision                  ::  q_1, q_2, qd_1
    double precision                  ::  im_1, im_2
    double precision                  ::  pre_fac_c
    integer                           ::  i, j, k, l, m, n
    logical                           ::  use_ic_idx
    logical                           ::  ic_mirrored
    double precision, allocatable     ::  inv_mass(:)
    double precision, allocatable     ::  accel_sum(:, :)

    ! Interpolate the image charges of the kd-tree geometries once per
    ! particle instead of once per pair (see
    ! Calculate_Acceleration_Particles_Generic).
    use_ic_idx = associated(ptr_Image_Charge_effect_idx)
    if (use_ic_idx) call ptr_Image_Charge_Prepare()
    ic_mirrored = (ACC_Geometry() /= ACC_GEOM_TIP) ! See force_ic_N below

    ! Precompute the inverse masses once (O(N)) so the inner O(N^2) loops below
    ! do array loads instead of a division per pair.
    allocate(inv_mass(1:nrPart))
    !$OMP PARALLEL DO PRIVATE(i) SHARED(inv_mass, particles_mass, nrPart)
    do i = 1, nrPart
      inv_mass(i) = 1.0d0 / particles_mass(i)
    end do
    !$OMP END PARALLEL DO

    ! The pair loops reduce into accel_sum, a heap-allocated nrPart-sized array,
    ! instead of updating particles_cur_accel under OMP CRITICAL (which
    ! serializes the accumulation). See Calculate_Acceleration_Particles_Generic.
    allocate(accel_sum(1:3, 1:nrPart))
    accel_sum = 0.0d0

    ! DYNAMIC scheduling because the inner electron loop shrinks with k: the
    ! default static schedule hands the first thread the longest inner loops.
    !$OMP PARALLEL DO DEFAULT(NONE) &
    !$OMP& PRIVATE(i, j, k, l, m, n, pos_1, pos_2, diff, r, inv_r3) &
    !$OMP& PRIVATE(force_E, force_c, force_ic, force_ic_N, force_ic_self, im_1, q_1, qd_1, im_2, q_2, pre_fac_c) &
    !$OMP& SHARED(nrElec, nrIon, particles_elec_pointer, particles_ion_pointer, particles_cur_pos, inv_mass, particles_species, ptr_field_E, box_dim) &
    !$OMP& SHARED(ptr_Image_Charge_effect, ptr_Image_Charge_effect_idx, use_ic_idx, ic_mirrored, particles_charge, d) &
    !$OMP& SCHEDULE(DYNAMIC, 1) &
    !$OMP& REDUCTION(+:accel_sum)

    do k = 1, nrElec
      i = particles_elec_pointer(k)
      ! Information about the particle we are calculating the force/acceleration on
      pos_1 = particles_cur_pos(:, i)
      im_1 = inv_mass(i)
      q_1 = particles_charge(i)
      qd_1 = q_1 * div_fac_c ! Loop-invariant part of the Coulomb prefactor

      ! Acceleration due to electric field
      force_E = q_1 * ptr_field_E(pos_1)

      ! Do image charge, self interaction
      ! It is questionable if the self interaction of the image charge is valid at these
      ! short distances. The escape velocity for an electron at z = 1nm from its image charge partner
      ! is v_esc = e/sqrt(8*pi*epsilon_0*m_e*z) = 355853 m/s. This gives a de Broglie wavelength of
      ! w_l = h/(m_e*v_esc) = 2.04 nm. This equal to the distance between the electron and its
      ! image charge partner.
      !force_ic_self = q_1**2 * div_fac_c * Force_Image_charges_v2(pos_1, pos_1)
      force_ic_self = 0.0d0

      ! Loop over particles from i+1 to nrElec.
      ! There is no need to loop over all particles since
      ! The forces are equal but in opposite directions
      do l = k+1, nrElec
        j = particles_elec_pointer(l)
        ! Information about the particle that is acting on the particle at pos_1
        pos_2 = particles_cur_pos(:, j)
        im_2 = inv_mass(j)
        q_2 = particles_charge(j)

        ! Prefactor for Coloumb's law
        pre_fac_c = qd_1 * q_2 ! q_1*q_2 / (4*pi*epsilon)

        ! Calculate the distance between the two particles.
        ! Plummer softening: coulomb_softening**2 (eps**2, a length squared, so the
        ! units are consistent) suppresses 1/r**3 as the separation goes to zero.
        diff = pos_1 - pos_2
        r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening

        ! Calculate the Coulomb force
        ! F = (r_1 - r_2) / |r_1 - r_2|^3
        ! F = (diff / r) * 1/r^2
        ! (diff / r) is a unit vector
        ! One reciprocal + multiplies instead of three element-wise divisions.
        inv_r3 = 1.0d0 / (r*r*r)
        force_c = (pre_fac_c*inv_r3) * diff

        ! Do image charge (per-particle cache for the kd-tree geometries)
        if (use_ic_idx) then
          force_ic = pre_fac_c * ptr_Image_Charge_effect_idx(pos_1, j)
        else
          force_ic = pre_fac_c * ptr_Image_Charge_effect(pos_1, pos_2)
        end if

        if (ic_mirrored) then
          ! The image charge force of particle i on particle j is the same in the z-direction
          ! but we reverse the x and y directions of the force due to symmetry.
          force_ic_N(1:2) = -1.0d0*force_ic(1:2)
          force_ic_N(3)   = +1.0d0*force_ic(3)
        else
          ! No such symmetry for the sphere at the top of the hyperboloid tip
          force_ic_N = pre_fac_c * ptr_Image_Charge_effect(pos_2, pos_1)
        end if

        accel_sum(:, j) = accel_sum(:, j) - force_c * im_2 + force_ic_N * im_2
        accel_sum(:, i) = accel_sum(:, i) + force_c * im_1 + force_ic   * im_1
      end do

      do m = 1, nrIon
        n = particles_ion_pointer(m)
        ! Information about the particle that is acting on the particle at pos_1
        pos_2 = particles_cur_pos(:, n)
        im_2 = inv_mass(n)
        q_2 = particles_charge(n)

        ! Prefactor for Coloumb's law
        pre_fac_c = qd_1 * q_2 ! q_1*q_2 / (4*pi*epsilon)

        ! Calculate the distance between the two particles
        diff = pos_1 - pos_2
        r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening

        ! Calculate the Coulomb force
        inv_r3 = 1.0d0 / (r*r*r)
        force_c = (pre_fac_c*inv_r3) * diff

        ! Do image charge (per-particle cache for the kd-tree geometries)
        if (use_ic_idx) then
          force_ic = pre_fac_c * ptr_Image_Charge_effect_idx(pos_1, n)
        else
          force_ic = pre_fac_c * ptr_Image_Charge_effect(pos_1, pos_2)
        end if

        if (ic_mirrored) then
          ! The image charge force of particle i on particle j is the same in the z-direction
          ! but we reverse the x and y directions of the force due to symmetry.
          force_ic_N(1:2) = -1.0d0*force_ic(1:2)
          force_ic_N(3)   = +1.0d0*force_ic(3)
        else
          ! No such symmetry for the sphere at the top of the hyperboloid tip
          force_ic_N = pre_fac_c * ptr_Image_Charge_effect(pos_2, pos_1)
        end if

        accel_sum(:, n) = accel_sum(:, n) - force_c * im_2 + force_ic_N * im_2
        accel_sum(:, i) = accel_sum(:, i) + force_c * im_1 + force_ic   * im_1
      end do

      accel_sum(:, i) = accel_sum(:, i) + force_E * im_1 + force_ic_self * im_1
    end do
    !$OMP END PARALLEL DO

    ! Fold the summed pair forces into the particle arrays.
    !
    ! The electron->ion forces change on the electron time scale, so between
    ! two ion steps they are applied to the ion velocities directly, one
    ! impulse a_fast*time_step per electron step (the impulse multiple-time-
    ! step method). Folding them into particles_cur_accel instead would pile
    ! atom_time_interval samples into an array that the ion Beeman update
    ! treats as ONE acceleration and scales by the ion time step
    ! (atom_time_interval*time_step), weighting the electron forces
    ! atom_time_interval times too strongly relative to the ion-ion and
    ! vacuum field forces, which enter that array once per ion step
    ! (Update_Ion_Acceleration). The ion Beeman arrays therefore hold only
    ! the slow forces.
    !
    ! With atom_time_interval = 1 every step is an ion step and the single
    ! sample IS the Beeman acceleration of the standard integrator, so it is
    ! folded into particles_cur_accel and the two-time-step mode stays
    ! exactly equivalent to the one-time-step mode (see Test_TTS_Equivalence;
    ! Test_TTS_Staggered covers the impulse path).
    if (atom_time_interval > 1) then
      do i = 1, nrPart
        if (particles_species(i) == species_ion) then
          particles_cur_vel(:, i) = particles_cur_vel(:, i) + accel_sum(:, i)*time_step
        else
          particles_cur_accel(:, i) = particles_cur_accel(:, i) + accel_sum(:, i)
        end if
      end do
    else
      particles_cur_accel(:, 1:nrPart) = particles_cur_accel(:, 1:nrPart) + accel_sum
    end if
  end subroutine Update_Elec_Acceleration

  subroutine Update_Ion_Acceleration()
    double precision, dimension(1:3)  ::  force_E, force_c, force_ic, force_ic_N, force_ic_self
    double precision, dimension(1:3)  ::  pos_1, pos_2, diff
    double precision                  ::  r, inv_r3
    double precision                  ::  q_1, q_2, qd_1
    double precision                  ::  im_1, im_2
    double precision                  ::  pre_fac_c
    integer                           ::  i, j, k, l
    logical                           ::  use_ic_idx
    logical                           ::  ic_mirrored
    double precision, allocatable     ::  inv_mass(:)
    double precision, allocatable     ::  accel_sum(:, :)

    ! Interpolate the image charges of the kd-tree geometries once per
    ! particle instead of once per pair (see
    ! Calculate_Acceleration_Particles_Generic).
    use_ic_idx = associated(ptr_Image_Charge_effect_idx)
    if (use_ic_idx) call ptr_Image_Charge_Prepare()
    ic_mirrored = (ACC_Geometry() /= ACC_GEOM_TIP) ! See force_ic_N below

    ! Precompute the inverse masses once (see Update_Elec_Acceleration)
    allocate(inv_mass(1:nrPart))
    !$OMP PARALLEL DO PRIVATE(i) SHARED(inv_mass, particles_mass, nrPart)
    do i = 1, nrPart
      inv_mass(i) = 1.0d0 / particles_mass(i)
    end do
    !$OMP END PARALLEL DO

    ! The pair loop reduces into accel_sum, a heap-allocated nrPart-sized array,
    ! instead of updating particles_cur_accel under OMP CRITICAL (which
    ! serializes the accumulation). See Calculate_Acceleration_Particles_Generic.
    allocate(accel_sum(1:3, 1:nrPart))
    accel_sum = 0.0d0

    ! DYNAMIC scheduling because the inner loop shrinks with k (see
    ! Update_Elec_Acceleration).
    !$OMP PARALLEL DO DEFAULT(NONE) &
    !$OMP& PRIVATE(i, j, k, l, pos_1, pos_2, diff, r, inv_r3) &
    !$OMP& PRIVATE(force_E, force_c, force_ic, force_ic_N, force_ic_self, im_1, q_1, qd_1, im_2, q_2, pre_fac_c) &
    !$OMP& SHARED(nrIon, particles_ion_pointer, particles_cur_pos, inv_mass, particles_species, ptr_field_E, box_dim) &
    !$OMP& SHARED(ptr_Image_Charge_effect, ptr_Image_Charge_effect_idx, use_ic_idx, ic_mirrored, particles_charge, d) &
    !$OMP& SCHEDULE(DYNAMIC, 1) &
    !$OMP& REDUCTION(+:accel_sum)

    do k = 1, nrIon
      i = particles_ion_pointer(k)
      ! Information about the particle we are calculating the force/acceleration on
      pos_1 = particles_cur_pos(:, i)
      im_1 = inv_mass(i)
      q_1 = particles_charge(i)
      qd_1 = q_1 * div_fac_c ! Loop-invariant part of the Coulomb prefactor

      ! Acceleration due to electric field
      force_E = q_1 * ptr_field_E(pos_1)

      ! Do image charge, self interaction
      ! It is questionable if the self interaction of the image charge is valid at these
      ! short distances. The escape velocity for an electron at z = 1nm from its image charge partner
      ! is v_esc = e/sqrt(8*pi*epsilon_0*m_e*z) = 355853 m/s. This gives a de Broglie wavelength of
      ! w_l = h/(m_e*v_esc) = 2.04 nm. This equal to the distance between the electron and its
      ! image charge partner.
      !force_ic_self = q_1**2 * div_fac_c * Force_Image_charges_v2(pos_1, pos_1)
      force_ic_self = 0.0d0

      do l = k+1, nrIon
        j = particles_ion_pointer(l)
        ! Information about the particle that is acting on the particle at pos_1
        pos_2 = particles_cur_pos(:, j)
        im_2 = inv_mass(j)
        q_2 = particles_charge(j)

        ! Prefactor for Coloumb's law
        pre_fac_c = qd_1 * q_2 ! q_1*q_2 / (4*pi*epsilon)

        ! Calculate the distance between the two particles.
        ! Plummer softening: coulomb_softening**2 (eps**2, a length squared, so the
        ! units are consistent) suppresses 1/r**3 as the separation goes to zero.
        diff = pos_1 - pos_2
        r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening

        ! Calculate the Coulomb force
        inv_r3 = 1.0d0 / (r*r*r)
        force_c = (pre_fac_c*inv_r3) * diff

        ! Do image charge (per-particle cache for the kd-tree geometries)
        if (use_ic_idx) then
          force_ic = pre_fac_c * ptr_Image_Charge_effect_idx(pos_1, j)
        else
          force_ic = pre_fac_c * ptr_Image_Charge_effect(pos_1, pos_2)
        end if

        if (ic_mirrored) then
          ! The image charge force of particle i on particle j is the same in the z-direction
          ! but we reverse the x and y directions of the force due to symmetry.
          force_ic_N(1:2) = -1.0d0*force_ic(1:2)
          force_ic_N(3)   = +1.0d0*force_ic(3)
        else
          ! No such symmetry for the sphere at the top of the hyperboloid tip
          force_ic_N = pre_fac_c * ptr_Image_Charge_effect(pos_2, pos_1)
        end if

        accel_sum(:, j) = accel_sum(:, j) - force_c * im_2 + force_ic_N * im_2
        accel_sum(:, i) = accel_sum(:, i) + force_c * im_1 + force_ic   * im_1
      end do

      accel_sum(:, i) = accel_sum(:, i) + force_E * im_1 + force_ic_self * im_1
    end do
    !$OMP END PARALLEL DO

    ! Fold the summed pair forces into the acceleration array
    particles_cur_accel(:, 1:nrPart) = particles_cur_accel(:, 1:nrPart) + accel_sum
  end subroutine Update_Ion_Acceleration

  ! ----------------------------------------------------------------------------
  ! Identifies which geometry the procedure pointers are set to, so the
  ! OpenACC kernels below (which cannot call procedure pointers) know which
  ! inlined field / image charge math computes the same physics as the
  ! generic OpenMP loops. Returns ACC_GEOM_OTHER for geometries the kernels
  ! do not implement; the callers then fall back to the OpenMP code paths.
  ! The cylindrical tip and torus geometries are ACC_GEOM_OTHER by design:
  ! their fields are interpolated from a mesh with kd-tree nearest-neighbour
  ! searches, which cannot run inside a GPU kernel.
  !
  ! Note: this would normally be written as
  !   associated(ptr_field_E, field_E_planar)
  ! but that form triggers an internal compiler error in nvfortran (seen with
  ! version 26.5, "mk_id: invalid symbol table index"), so the procedure
  ! addresses are compared through c_funloc instead.
  integer function ACC_Geometry()
    use, intrinsic :: iso_c_binding, only: c_associated, c_funloc

    if (      c_associated(c_funloc(ptr_field_E), c_funloc(field_E_planar)) &
      & .and. c_associated(c_funloc(ptr_Image_Charge_effect), c_funloc(Force_Image_charges_v2))) then
      ACC_Geometry = ACC_GEOM_PLANAR
    else if ( c_associated(c_funloc(ptr_field_E), c_funloc(field_E_Hyperboloid)) &
      & .and. c_associated(c_funloc(ptr_Image_Charge_effect), c_funloc(Sphere_IC_field))) then
      ACC_Geometry = ACC_GEOM_TIP
    else
      ACC_Geometry = ACC_GEOM_OTHER
    end if
  end function ACC_Geometry


  ! ----------------------------------------------------------------------------
  ! OpenACC (GPU) version of Calculate_Acceleration_Particles for the
  ! geometries in ACC_Geometry (planar and hyperboloid tip).
  !
  ! The OpenMP version loops over unique pairs (i, j > i) and scatters the
  ! force to both particles, which needs an array reduction over
  ! particles_cur_accel. That pattern does not map to a GPU. Here every
  ! particle instead gathers the full force sum over all other particles:
  ! twice the flops, but embarrassingly parallel and race free, which is the
  ! standard formulation for N-body kernels on GPUs.
  !
  ! The OpenMP pair loop evaluates the image charge force of a pair once, as
  ! ptr_Image_Charge_effect(pos_i, pos_j) with j > i, and applies it to
  ! particle j with the x and y components mirrored (see force_ic_N there).
  ! The planar gather below replicates that exactly: for j > i it evaluates the
  ! image charge effect at (pos_i, pos_j), and for j < i at (pos_j, pos_i)
  ! with the x and y components of the result mirrored, so both code paths
  ! compute the same accelerations up to summation order. The tip has no such
  ! mirror symmetry: there both code paths evaluate each particle of the pair
  ! on its own, i.e. always at (pos_i, pos_j) in the gather.
  !
  ! Each geometry has its own specialized parallel loop with the geometry
  ! field and image charge functions (field_E_planar / Force_Image_charges_v2
  ! and field_E_Hyperboloid / Sphere_IC_field) fully inlined. Procedure
  ! pointers cannot be used on the device; !$acc routine helpers are not
  ! inlined by nvfortran (a call per pair in this O(N^2) loop cost over 10x)
  ! and passing local scalars to them from inside a parallel region
  ! miscompiles with nvfortran 26.5 in multicore mode; and a single unified
  ! loop with per-pair geometry branches costs about 3x on an A100 through
  ! register pressure, so the loops are specialized per geometry. The inlined
  ! geometry formulas live in the acc_*.inc include files, which this kernel
  ! shares with Calc_Field_at_Batch, so each formula is written out once.
  !
  ! When compiled without OpenACC the !$acc directives are comments and this
  ! subroutine simply runs serially, it is only called from the _OPENACC
  ! branch in Calculate_Acceleration_Particles.
  subroutine Calculate_Acceleration_Particles_ACC(geom)
    integer, intent(in) :: geom ! Geometry to use, see ACC_Geometry

    integer          :: i, j, n, Np, Nic
    logical          :: do_ic
    double precision :: Ez_loc, d_loc
    double precision :: af, sz, pre_E_tip, z_0_tip, Rsp_tip ! Tip geometry parameters
    double precision :: x_1, y_1, z_1, q_1, qd_1, im_1
    double precision :: x_2, y_2, z_2, q_2, pre_fac_c
    double precision :: a_x, a_y, a_z, ic_x, ic_y, ic_z
    double precision :: x_a, y_a, z_a, x_b, y_b, z_b ! Image charge pair roles
    double precision :: fE_x, fE_y, fE_z
    double precision :: diff_x, diff_y, diff_z, dxy2, z_ic
    double precision :: r, inv_r3
    double precision :: r_p, r_m, xi, eta, phi, pre_fac_xyz, fac_xy ! Tip field
    double precision :: x_im, y_im, z_im, q_im ! Tip image charge

    Np = nrPart
    if (Np < 1) return

    ! Local copies of module scalars, so they become firstprivate in the kernel
    Ez_loc = E_z
    d_loc  = d
    Nic    = N_ic_max
    do_ic  = image_charge

    ! Hyperboloid tip parameters (from mod_hyperboloid_tip), unused for planar
    af        = a_foci
    sz        = shift_z
    pre_E_tip = pre_fac_E_tip
    z_0_tip   = h_tip - r_tip
    Rsp_tip   = r_tip

    ! The particles have just been moved by the Verlet step, so the device
    ! copy of the positions is always refreshed here, and any residency
    ! window that is still open is stale by definition. The charge and mass
    ! are only re-uploaded when they actually changed (see acc_charge_rev).
    call Ensure_Device_Particles()
    call Release_Device_Particles()
    !$acc update device(particles_cur_pos(1:3, 1:Np))
    if (acc_charge_rev /= particles_charge_rev) then
      !$acc update device(particles_charge(1:Np))
      acc_charge_rev = particles_charge_rev
    end if
    if (acc_mass_rev /= particles_charge_rev) then
      !$acc update device(particles_mass(1:Np))
      acc_mass_rev = particles_charge_rev
    end if

    if (geom == ACC_GEOM_PLANAR) then

    !$acc parallel loop gang vector &
    !$acc& present(particles_cur_pos, particles_charge, particles_mass) &
    !$acc& copyout(particles_cur_accel(1:3, 1:Np))
    do i = 1, Np
      x_1 = particles_cur_pos(1, i)
      y_1 = particles_cur_pos(2, i)
      z_1 = particles_cur_pos(3, i)
      q_1 = particles_charge(i)
      qd_1 = q_1 * div_fac_c ! q_1 / (4*pi*epsilon)

      ! Accumulated force on particle i
      a_x = 0.0d0
      a_y = 0.0d0
      a_z = 0.0d0

      !$acc loop seq
      do j = 1, Np
        if (j == i) cycle ! No self interaction (See force_ic_self in the OpenMP version)

        x_2 = particles_cur_pos(1, j)
        y_2 = particles_cur_pos(2, j)
        z_2 = particles_cur_pos(3, j)
        q_2 = particles_charge(j)

        pre_fac_c = qd_1 * q_2 ! q_1*q_2 / (4*pi*epsilon)

        ! Coulomb force, F = pre_fac_c * (r_1 - r_2) / |r_1 - r_2|^3.
        ! As in the OpenMP version, Plummer softening (eps = coulomb_softening)
        ! bounds 1/r**3 as the separation goes to zero.
        diff_x = x_1 - x_2
        diff_y = y_1 - y_2
        diff_z = z_1 - z_2
        dxy2 = diff_x**2 + diff_y**2 ! The x/y offsets are the same for all image charge partners

        r = sqrt( dxy2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
        inv_r3 = 1.0d0 / (r*r*r)
        a_x = a_x + pre_fac_c*inv_r3*diff_x
        a_y = a_y + pre_fac_c*inv_r3*diff_y
        a_z = a_z + pre_fac_c*inv_r3*diff_z

        ! Image charge force on particle i from the pair (i, j), evaluated
        ! exactly like the OpenMP pair loop (see the comment above). The
        ! planar image charge partners share the x and y coordinates of
        ! their source, so only the z coordinates need the (a, b) roles:
        ! z_a is the evaluation height and the partners are those of z_b.
        ! Mirroring diff_x/diff_y (evaluating at b instead of a) combined
        ! with mirroring the result cancels for x and y, so diff_x, diff_y
        ! and dxy2 from the Coulomb part above are reused unchanged.
        if (do_ic .eqv. .true.) then
          if (j > i) then
            z_a = z_1
            z_b = z_2
          else
            z_a = z_2
            z_b = z_1
          end if

! allow(bad-quote-string)
#include "acc_ic_planar_series.inc"

          a_x = a_x + pre_fac_c*ic_x
          a_y = a_y + pre_fac_c*ic_y
          a_z = a_z + pre_fac_c*ic_z
        end if
      end do

      ! Add the vacuum electric field (field_E_planar), F = q*(0, 0, E_z),
      ! and convert the total force to acceleration.
      im_1 = 1.0d0 / particles_mass(i)
      particles_cur_accel(1, i) = a_x * im_1
      particles_cur_accel(2, i) = a_y * im_1
      particles_cur_accel(3, i) = (a_z + q_1*Ez_loc) * im_1
    end do
    !$acc end parallel loop

    else ! ACC_GEOM_TIP

    !$acc parallel loop gang vector &
    !$acc& present(particles_cur_pos, particles_charge, particles_mass) &
    !$acc& copyout(particles_cur_accel(1:3, 1:Np))
    do i = 1, Np
      x_1 = particles_cur_pos(1, i)
      y_1 = particles_cur_pos(2, i)
      z_1 = particles_cur_pos(3, i)
      q_1 = particles_charge(i)
      qd_1 = q_1 * div_fac_c ! q_1 / (4*pi*epsilon)

      ! Accumulated force on particle i
      a_x = 0.0d0
      a_y = 0.0d0
      a_z = 0.0d0

      !$acc loop seq
      do j = 1, Np
        if (j == i) cycle ! No self interaction (See force_ic_self in the OpenMP version)

        x_2 = particles_cur_pos(1, j)
        y_2 = particles_cur_pos(2, j)
        z_2 = particles_cur_pos(3, j)
        q_2 = particles_charge(j)

        pre_fac_c = qd_1 * q_2 ! q_1*q_2 / (4*pi*epsilon)

        ! Coulomb force, F = pre_fac_c * (r_1 - r_2) / |r_1 - r_2|^3
        diff_x = x_1 - x_2
        diff_y = y_1 - y_2
        diff_z = z_1 - z_2

        r = sqrt( diff_x**2 + diff_y**2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
        inv_r3 = 1.0d0 / (r*r*r)
        a_x = a_x + pre_fac_c*inv_r3*diff_x
        a_y = a_y + pre_fac_c*inv_r3*diff_y
        a_z = a_z + pre_fac_c*inv_r3*diff_z

        ! Image charge force on particle i from the partner of particle j
        if (do_ic .eqv. .true.) then
          x_a = x_1
          y_a = y_1
          z_a = z_1
          x_b = x_2
          y_b = y_2
          z_b = z_2

          ! Image charge effects of the sphere at the top of the tip
          ! (Sphere_IC_field inlined, see the include files for details).

! allow(bad-quote-string)
#include "acc_tip_image_point.inc"
! allow(bad-quote-string)
#include "acc_tip_ic_force.inc"

          a_x = a_x + pre_fac_c*ic_x
          a_y = a_y + pre_fac_c*ic_y
          a_z = a_z + pre_fac_c*ic_z
        end if
      end do

      ! Add the vacuum electric field, F = q*field_E(pos), and convert the
      ! total force to acceleration (field_E_Hyperboloid inlined).

! allow(bad-quote-string)
#include "acc_tip_field_E.inc"

      im_1 = 1.0d0 / particles_mass(i)
      particles_cur_accel(1, i) = (a_x + q_1*fE_x) * im_1
      particles_cur_accel(2, i) = (a_y + q_1*fE_y) * im_1
      particles_cur_accel(3, i) = (a_z + q_1*fE_z) * im_1
    end do
    !$acc end parallel loop

    end if
  end subroutine Calculate_Acceleration_Particles_ACC

  subroutine Write_Acceleration_Test(step)
    integer, intent(in)              :: step
    integer                          :: ud_accel, IFAIL, i
    character(len=1024)              :: filename
    double precision, dimension(1:3) :: par_accel

    ! Prepare the name of the output file
    ! each file is named accel-0.dt where the number
    ! represents the current time step.
    write(filename, '(a12, i0, a4)') 'accel/accel-', step, '.bin'

    open(newunit=ud_accel, iostat=IFAIL, file=filename, status='replace', action='write', access='STREAM')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file for acceleration'
      print *, filename
      print *, step
      return
    end if

    do i = 1, nrPart
      if ((particles_species(i) /= species_atom) .and. (particles_species(i) /= species_ion)) then
        par_accel(:) = particles_cur_accel(:, i) ! Position of the particle

        ! Write out x, y, z and which emitter the particle came from
        write(unit=ud_accel) par_accel(1), par_accel(2), par_accel(3)
      end if
    end do

    close(unit=ud_accel, iostat=IFAIL, status='keep')
  end subroutine Write_Acceleration_Test


  !-----------------------------------------------------------------------------
  ! Find field in a point
  ! Returns the electric field in V/m
  function Calc_Field_at(pos_xyz, org_pos, is_surface)
    ! ------------------------------------------------------------------------
    ! Electric field at one point (external field + Coulomb sum over all
    ! particles + image charges), with the particle sum parallelised over an
    ! OpenMP team.
    !
    ! Do NOT call this from inside another parallel region: with nested
    ! parallelism disabled (the default) the inner team would silently run on
    ! one thread, and with OMP_NESTED=true / OMP_MAX_ACTIVE_LEVELS=2 the teams
    ! multiply. Callers inside a parallel context must use the serial twin
    ! Calc_Field_at_serial instead (audit M-5).
    ! ------------------------------------------------------------------------
    double precision, dimension(1:3)                       :: Calc_Field_at
    double precision, dimension(1:3), intent(in)           :: pos_xyz
    double precision, dimension(1:3), intent(in), optional :: org_pos
    logical, intent(in), optional                          :: is_surface

    Calc_Field_at = Calc_Field_at_impl(pos_xyz, org_pos, is_surface, .true.)

  end function Calc_Field_at

  !-----------------------------------------------------------------------------
  ! Serial twin of Calc_Field_at for use INSIDE parallel regions (audit M-5).
  ! The particle sum runs on the calling thread, so no nested OpenMP team is
  ! created: correct under any OMP_NESTED setting and without the per-call
  ! team-creation overhead that a nested region would pay anyway.

  function Calc_Field_at_serial(pos_xyz, org_pos, is_surface)
    double precision, dimension(1:3)                       :: Calc_Field_at_serial
    double precision, dimension(1:3), intent(in)           :: pos_xyz
    double precision, dimension(1:3), intent(in), optional :: org_pos
    logical, intent(in), optional                          :: is_surface

    Calc_Field_at_serial = Calc_Field_at_impl(pos_xyz, org_pos, is_surface, .false.)

  end function Calc_Field_at_serial

  function Calc_Field_at_impl(pos_xyz, org_pos, is_surface, use_omp)
    double precision, dimension(1:3)                       :: Calc_Field_at_impl
    double precision, dimension(1:3), intent(in)           :: pos_xyz
    double precision, dimension(1:3), intent(in), optional :: org_pos
    logical, intent(in), optional                          :: is_surface
    logical, intent(in)                                    :: use_omp

    double precision, dimension(1:3) :: force_c, force_tot, force_ic
    double precision, dimension(1:3) :: pos_1, pos_2, diff
    double precision                 :: r, inv_r3
    double precision                 :: q_2
    double precision                 :: pre_fac_c
    integer                          :: j

    ! In two-time-step (collision) mode the field is summed per species via
    ! the pointer lists; org_pos / is_surface only matter for the tip
    ! geometries, which do not use two_time_step.
    if (two_time_step .eqv. .true.) then
      Calc_Field_at_impl = Calc_Field_at_tts_impl(pos_xyz, use_omp)
      return
    end if

    ! Position of the particle we are calculating the force/acceleration on
    pos_1 = pos_xyz

    ! Electric field in the system
    force_tot = ptr_field_E(pos_1, org_pos, is_surface)
    !print *, force_tot

    ! if(use_omp) disables the team for the serial entry points, so the loop
    ! below runs on the calling thread instead of nesting a region.
    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(j, pos_2, diff, r, inv_r3, force_c, force_ic, q_2, pre_fac_c) &
    !$OMP& SHARED(nrPart, particles_cur_pos, particles_charge, particles_species, ptr_Image_Charge_effect, pos_1, box_dim) &
    !$OMP& REDUCTION(+:force_tot) if(use_omp)
    do j = 1, nrPart
      if (particles_species(j) == species_atom) cycle

      ! Position of the particle that is acting on the particle at pos_1
      pos_2 = particles_cur_pos(:, j)
      q_2 = particles_charge(j)

      pre_fac_c = q_2 * div_fac_c ! q_2 / (4*pi*epsilon)

      ! Calculate the distance between the two particles
      diff = pos_1 - pos_2
      r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
      !r = sqrt( dot_product(diff, diff) + coulomb_softening**2 )
      !r = NORM2( (/ diff, coulomb_softening /) )

      ! Calculate the Coulomb force
      ! F = (r_1 - r_2) / |r_1 - r_2|^3
      ! F = (diff / r) * 1/r^2
      ! (diff / r) is a unit vector
      inv_r3 = 1.0d0 / (r*r*r)
      force_c = diff * inv_r3

      ! Image charge effect
      force_ic = ptr_Image_Charge_effect(pos_1, pos_2)

      ! The total force
      force_tot = force_tot + pre_fac_c * (force_c + force_ic)
    end do
    !$OMP END PARALLEL DO

    Calc_Field_at_impl = force_tot

  end function Calc_Field_at_impl

  !-----------------------------------------------------------------------------
  ! Serial twin of Calc_Field_at_tts for use inside parallel regions
  ! (audit M-5), same arrangement as Calc_Field_at_serial.

  function Calc_Field_at_tts_serial(pos)
    double precision, dimension(1:3)             :: Calc_Field_at_tts_serial
    double precision, dimension(1:3), intent(in) :: pos

    Calc_Field_at_tts_serial = Calc_Field_at_tts_impl(pos, .false.)

  end function Calc_Field_at_tts_serial

  function Calc_Field_at_tts(pos)
    ! Parallel entry point; see the note at Calc_Field_at. Callers inside a
    ! parallel region must use Calc_Field_at_tts_serial.
    double precision, dimension(1:3)             :: Calc_Field_at_tts
    double precision, dimension(1:3), intent(in) :: pos

    Calc_Field_at_tts = Calc_Field_at_tts_impl(pos, .true.)

  end function Calc_Field_at_tts

  function Calc_Field_at_tts_impl(pos, use_omp)
    double precision, dimension(1:3)             :: Calc_Field_at_tts_impl
    double precision, dimension(1:3), intent(in) :: pos
    logical, intent(in)                          :: use_omp

    double precision, dimension(1:3) :: force_c, force_tot, force_ic
    double precision, dimension(1:3) :: pos_1, pos_2, diff
    double precision                 :: r, inv_r3
    double precision                 :: q_2
    double precision                 :: pre_fac_c
    integer                          :: k, j

    ! Position of the particle we are calculating the force/acceleration on
    pos_1 = pos

    ! Electric field in the system
    force_tot = ptr_field_E(pos_1)
    !print *, force_tot

    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(k, j, pos_2, diff, r, inv_r3, force_c, force_ic, q_2, pre_fac_c) &
    !$OMP& SHARED(nrElec, particles_elec_pointer, particles_cur_pos, ptr_Image_Charge_effect, pos_1, box_dim) &
    !$OMP& SHARED(particles_charge) &
    !$OMP& REDUCTION(+:force_tot) if(use_omp)
    do k = 1, nrElec
      j = particles_elec_pointer(k)

      ! Position of the particle that is acting on the particle at pos_1
      pos_2 = particles_cur_pos(:, j)
      q_2 = particles_charge(j)

      pre_fac_c = q_2 * div_fac_c ! q_2 / (4*pi*epsilon)

      ! Calculate the distance between the two particles.
      ! Plummer softening: coulomb_softening**2 (eps**2, a length squared, so the
      ! units are consistent) suppresses 1/r**3 as the separation goes to zero.
      diff = pos_1 - pos_2
      r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening

      ! Calculate the Coulomb force
      ! F = (r_1 - r_2) / |r_1 - r_2|^3
      ! F = (diff / r) * 1/r^2
      ! (diff / r) is a unit vector
      inv_r3 = 1.0d0 / (r*r*r)
      force_c = diff * inv_r3

      ! Image charge effect
      force_ic = ptr_Image_Charge_effect(pos_1, pos_2)

      ! The total force
      force_tot = force_tot + pre_fac_c * (force_c + force_ic)
    end do
    !$OMP END PARALLEL DO

    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(k, j, pos_2, diff, r, inv_r3, force_c, force_ic, q_2, pre_fac_c) &
    !$OMP& SHARED(nrIon, particles_ion_pointer, particles_cur_pos, ptr_Image_Charge_effect, pos_1, box_dim) &
    !$OMP& SHARED(particles_charge) &
    !$OMP& REDUCTION(+:force_tot) if(use_omp)
    do k = 1, nrIon
      j = particles_ion_pointer(k)

      ! Position of the particle that is acting on the particle at pos_1
      pos_2 = particles_cur_pos(:, j)
      q_2 = particles_charge(j)

      pre_fac_c = q_2 * div_fac_c ! q_2 / (4*pi*epsilon)

      ! Calculate the distance between the two particles.
      ! Plummer softening: coulomb_softening**2 (eps**2, a length squared, so the
      ! units are consistent) suppresses 1/r**3 as the separation goes to zero.
      diff = pos_1 - pos_2
      r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening

      ! Calculate the Coulomb force
      ! F = (r_1 - r_2) / |r_1 - r_2|^3
      ! F = (diff / r) * 1/r^2
      ! (diff / r) is a unit vector
      inv_r3 = 1.0d0 / (r*r*r)
      force_c = diff * inv_r3

      ! Image charge effect
      force_ic = ptr_Image_Charge_effect(pos_1, pos_2)

      ! The total force
      force_tot = force_tot + pre_fac_c * (force_c + force_ic)
    end do
    !$OMP END PARALLEL DO

    Calc_Field_at_tts_impl = force_tot

  end function Calc_Field_at_tts_impl

  !-----------------------------------------------------------------------------
  ! Batched version of Calc_Field_at: computes the electric field at M points
  ! in one call. The emission code (surface integration and Metropolis-
  ! Hastings sampling in mod_field_emission_v2) evaluates the field at
  ! thousands of surface points per time step, each an O(N) sum over all
  ! particles. Evaluating them in batches turns that into one M x N kernel,
  ! which is the pattern a GPU needs; on the CPU it also parallelizes better
  ! (one parallel region over the points instead of one region per point).
  !
  ! The OpenACC path implements the geometries in ACC_Geometry (planar and
  ! hyperboloid tip), like Calculate_Acceleration_Particles_ACC. All other
  ! geometries use the generic fallback, which parallelizes over the points
  ! with OpenMP and calls Calc_Field_at for each one (the parallel region
  ! inside Calc_Field_at becomes nested and therefore runs serially).
  subroutine Calc_Field_at_Batch(M, pos_in, field_out)
    integer, intent(in)                                :: M ! Number of points
    double precision, dimension(1:3, 1:M), intent(in)  :: pos_in ! Points to calculate the field at
    double precision, dimension(1:3, 1:M), intent(out) :: field_out ! The electric field in V/m at those points

    integer          :: m_i
#ifdef _OPENACC
    integer          :: j, n, Np, Nic, geom
    integer          :: t, nt, tile, j0, j1 ! Particle-sum tiling, see below
    logical          :: do_ic
    double precision :: Ez_loc, d_loc
    double precision :: af, sz, pre_E_tip, z_0_tip, Rsp_tip ! Tip geometry parameters
    double precision :: x_1, y_1, z_1
    double precision :: x_2, y_2, z_2, pre_fac_c
    double precision :: f_x, f_y, f_z, ic_x, ic_y, ic_z
    double precision :: x_a, y_a, z_a, x_b, y_b, z_b ! Image charge pair roles
    double precision :: fE_x, fE_y, fE_z
    double precision :: diff_x, diff_y, diff_z, dxy2, z_ic
    double precision :: r, inv_r3
    double precision :: r_p, r_m, xi, eta, phi, pre_fac_xyz, fac_xy ! Tip field
    double precision :: x_im, y_im, z_im, q_im ! Tip image charge
#endif

    if (M < 1) return

#ifdef _OPENACC
    geom = ACC_Geometry()
    if (geom /= ACC_GEOM_OTHER) then
      Np = nrPart
      Ez_loc = E_z
      d_loc  = d
      Nic    = N_ic_max
      do_ic  = image_charge

      ! Hyperboloid tip parameters (from mod_hyperboloid_tip), unused for planar
      af        = a_foci
      sz        = shift_z
      pre_E_tip = pre_fac_E_tip
      z_0_tip   = h_tip - r_tip
      Rsp_tip   = r_tip

      if (Np < 1) then
        ! Empty system, only the vacuum field
        do m_i = 1, M
          if (geom == ACC_GEOM_TIP) then
            field_out(:, m_i) = field_E_Hyperboloid(pos_in(:, m_i))
          else
            field_out(1:2, m_i) = 0.0d0
            field_out(3, m_i)   = Ez_loc
          end if
        end do
        return
      end if

      ! Upload the particle data unless a residency window
      ! (Particles_To_Device) has already put the current copy there. The
      ! charge is only re-uploaded when it actually changed (see
      ! acc_charge_rev).
      call Ensure_Device_Particles()
      if ((acc_par_resident .eqv. .false.) .or. (acc_par_np /= Np)) then
        !$acc update device(particles_cur_pos(1:3, 1:Np))
        if (acc_charge_rev /= particles_charge_rev) then
          !$acc update device(particles_charge(1:Np))
          acc_charge_rev = particles_charge_rev
        end if
      end if

      ! Make sure the staging buffers exist and hold at least M points.
      if (allocated(acc_batch_pos)) then
        if (size(acc_batch_pos, 2) < M) then
          !$acc exit data delete(acc_batch_pos, acc_batch_field)
          deallocate(acc_batch_pos, acc_batch_field)
        end if
      end if
      if (allocated(acc_batch_pos) .eqv. .false.) then
        allocate(acc_batch_pos(1:3, 1:max(M, 1024)))
        allocate(acc_batch_field(1:3, 1:max(M, 1024)))
        !$acc enter data create(acc_batch_pos, acc_batch_field)
      end if
      acc_batch_pos(1:3, 1:M) = pos_in(1:3, 1:M)
      !$acc update device(acc_batch_pos(1:3, 1:M)) async(1)

      ! One gang per point starves the GPU at the small M of the
      ! Metropolis-Hastings rounds (median a few tens of points, on an A100
      ! with 108 SMs), so the particle sum is additionally split over nt
      ! gang-level tiles that accumulate into the field with atomics, after
      ! a first small kernel seeds the field with the vacuum contribution.
      ! nt = 1 recovers the one-gang-per-point shape for large batches, and
      ! the tile stays at least about a vector width so the inner reduction
      ! loop stays full. Everything runs on one async queue, so the host
      ! pays a single synchronization per batch, at the final download.
      nt = max(432/M, 1) ! ~4 gangs per SM when M is small
      nt = min(nt, max(Np/128, 1))
      tile = (Np + nt - 1)/nt

      ! The image charge effect is evaluated directly at (point, particle),
      ! exactly like Calc_Field_at does. The geometry functions are inlined
      ! and the loops specialized per geometry, for the same reasons as in
      ! Calculate_Acceleration_Particles_ACC (see the comment there).
      if (geom == ACC_GEOM_PLANAR) then

      ! Seed with the vacuum electric field (field_E_planar)
      !$acc parallel loop gang vector present(acc_batch_field) async(1)
      do m_i = 1, M
        acc_batch_field(1, m_i) = 0.0d0
        acc_batch_field(2, m_i) = 0.0d0
        acc_batch_field(3, m_i) = Ez_loc
      end do
      !$acc end parallel loop

      !$acc parallel loop collapse(2) gang &
      !$acc& present(acc_batch_pos, acc_batch_field, particles_cur_pos, particles_charge) &
      !$acc& async(1)
      do m_i = 1, M
        do t = 1, nt
        x_1 = acc_batch_pos(1, m_i)
        y_1 = acc_batch_pos(2, m_i)
        z_1 = acc_batch_pos(3, m_i)

        f_x = 0.0d0
        f_y = 0.0d0
        f_z = 0.0d0

        j0 = (t - 1)*tile + 1
        j1 = min(t*tile, Np)

        !$acc loop vector reduction(+:f_x, f_y, f_z)
        do j = j0, j1
          x_2 = particles_cur_pos(1, j)
          y_2 = particles_cur_pos(2, j)
          z_2 = particles_cur_pos(3, j)

          ! Unlike Calc_Field_at this sums over every particle, atoms included:
          ! an atom has zero charge, so its terms vanish (Test_Planar_Batch_Field).
          pre_fac_c = particles_charge(j) * div_fac_c ! q_2 / (4*pi*epsilon)

          ! Field from the particle itself (Coulomb)
          diff_x = x_1 - x_2
          diff_y = y_1 - y_2
          diff_z = z_1 - z_2
          dxy2 = diff_x**2 + diff_y**2 ! Same for all image charge partners

          r = sqrt( dxy2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
          inv_r3 = 1.0d0 / (r*r*r)
          f_x = f_x + pre_fac_c*inv_r3*diff_x
          f_y = f_y + pre_fac_c*inv_r3*diff_y
          f_z = f_z + pre_fac_c*inv_r3*diff_z

          ! Field from the image charge partners of the particle
          ! (Force_Image_charges_v2 inlined, see the include file for details).
          if (do_ic .eqv. .true.) then
            z_a = z_1 ! Evaluate at the field point
            z_b = z_2 ! The partners are those of particle j

! allow(bad-quote-string)
#include "acc_ic_planar_series.inc"

            f_x = f_x + pre_fac_c*ic_x
            f_y = f_y + pre_fac_c*ic_y
            f_z = f_z + pre_fac_c*ic_z
          end if
        end do

        !$acc atomic update
        acc_batch_field(1, m_i) = acc_batch_field(1, m_i) + f_x
        !$acc atomic update
        acc_batch_field(2, m_i) = acc_batch_field(2, m_i) + f_y
        !$acc atomic update
        acc_batch_field(3, m_i) = acc_batch_field(3, m_i) + f_z
        end do
      end do
      !$acc end parallel loop

      else ! ACC_GEOM_TIP

      ! Seed with the vacuum electric field (field_E_Hyperboloid inlined)
      !$acc parallel loop gang vector present(acc_batch_pos, acc_batch_field) async(1)
      do m_i = 1, M
        x_1 = acc_batch_pos(1, m_i)
        y_1 = acc_batch_pos(2, m_i)
        z_1 = acc_batch_pos(3, m_i)

! allow(bad-quote-string)
#include "acc_tip_field_E.inc"

        acc_batch_field(1, m_i) = fE_x
        acc_batch_field(2, m_i) = fE_y
        acc_batch_field(3, m_i) = fE_z
      end do
      !$acc end parallel loop

      !$acc parallel loop collapse(2) gang &
      !$acc& present(acc_batch_pos, acc_batch_field, particles_cur_pos, particles_charge) &
      !$acc& async(1)
      do m_i = 1, M
        do t = 1, nt
        x_1 = acc_batch_pos(1, m_i)
        y_1 = acc_batch_pos(2, m_i)
        z_1 = acc_batch_pos(3, m_i)

        f_x = 0.0d0
        f_y = 0.0d0
        f_z = 0.0d0

        j0 = (t - 1)*tile + 1
        j1 = min(t*tile, Np)

        !$acc loop vector reduction(+:f_x, f_y, f_z)
        do j = j0, j1
          x_2 = particles_cur_pos(1, j)
          y_2 = particles_cur_pos(2, j)
          z_2 = particles_cur_pos(3, j)

          ! Unlike Calc_Field_at this sums over every particle, atoms included:
          ! an atom has zero charge, so its terms vanish (Test_Planar_Batch_Field).
          pre_fac_c = particles_charge(j) * div_fac_c ! q_2 / (4*pi*epsilon)

          ! Field from the particle itself (Coulomb)
          diff_x = x_1 - x_2
          diff_y = y_1 - y_2
          diff_z = z_1 - z_2

          r = sqrt( diff_x**2 + diff_y**2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
          inv_r3 = 1.0d0 / (r*r*r)
          f_x = f_x + pre_fac_c*inv_r3*diff_x
          f_y = f_y + pre_fac_c*inv_r3*diff_y
          f_z = f_z + pre_fac_c*inv_r3*diff_z

          ! Field from the image charge in the sphere at the top of the tip
          ! (Sphere_IC_field inlined, see the include files for details).
          if (do_ic .eqv. .true.) then
            x_a = x_1 ! Evaluate at the field point
            y_a = y_1
            z_a = z_1
            x_b = x_2 ! The partner is that of particle j
            y_b = y_2
            z_b = z_2

! allow(bad-quote-string)
#include "acc_tip_image_point.inc"
! allow(bad-quote-string)
#include "acc_tip_ic_force.inc"

            f_x = f_x + pre_fac_c*ic_x
            f_y = f_y + pre_fac_c*ic_y
            f_z = f_z + pre_fac_c*ic_z
          end if
        end do

        !$acc atomic update
        acc_batch_field(1, m_i) = acc_batch_field(1, m_i) + f_x
        !$acc atomic update
        acc_batch_field(2, m_i) = acc_batch_field(2, m_i) + f_y
        !$acc atomic update
        acc_batch_field(3, m_i) = acc_batch_field(3, m_i) + f_z
        end do
      end do
      !$acc end parallel loop

      end if

      ! Wait for the seed and accumulate kernels, then bring the result home
      !$acc update self(acc_batch_field(1:3, 1:M)) wait(1)
      field_out(1:3, 1:M) = acc_batch_field(1:3, 1:M)
      return
    end if
#endif

    ! Generic fallback for any geometry: parallelize over the points. The
    ! per-point particle sum uses the serial twin so no OpenMP team is nested
    ! inside this region (audit M-5) -- it used to run nested-and-serially
    ! anyway, but paid a team creation per point.
    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(m_i) SHARED(M, pos_in, field_out)
    do m_i = 1, M
      field_out(:, m_i) = Calc_Field_at_serial(pos_in(:, m_i))
    end do
    !$OMP END PARALLEL DO
  end subroutine Calc_Field_at_Batch

  !-----------------------------------------------------------------------------
  ! We have a particle at location pos_1 and we want to calculate the effects of
  ! the image charge partners of the particle at location pos_2.
  ! For particle 2, its image charge partners are located at the same x and y coordinates
  ! but the z coordinates change. If the particle is at z_0 then,
  ! for partners with the opposite charge we have z_n = 2*n*d - z_0, n = 0,±1,±2,±3,... ,
  ! for partners with the same charge we have z_n = 2*n*d + z_0, n = ±1, ±2, ±3, ... .
  !
  ! This function return
  ! F = (pos_1 - pos_ic)/r**3
  ! i.e. without q_1*q_2/(4\pi\epsilon_0)
  function Force_Image_charges_v2(pos_1, pos_2)
    double precision, intent(in), dimension(1:3) :: pos_1 ! Position of the particle we are calculating the force/acceleration on
    double precision, intent(in), dimension(1:3) :: pos_2 ! Position of the particle that is acting on the particle at pos_1
    double precision, dimension(1:3)             :: Force_Image_charges_v2
    integer                                      :: n
    double precision, dimension(1:3)             :: pos_ic, diff
    double precision                             :: r, inv_r3

    ! Check if we are doing image charge or not
    if (image_charge .eqv. .false.) then
      ! Return 0 if we are not using image charge
      Force_Image_charges_v2 = 0.0d0
    else
      ! Start with n = 0
      n = 0
      pos_ic(1:2) = pos_2(1:2) ! Same x and y
      pos_ic(3) = -1.0d0*pos_2(3) ! Change z

      diff = pos_1 - pos_ic
      r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
      inv_r3 = 1.0d0 / (r*r*r)
      Force_Image_charges_v2 = (-1.0d0)*diff*inv_r3 ! -1.0d0 because of the opposite charge

      do n = 1, N_ic_max
        ! The charges with the opposite charges first
        ! Plus n
        pos_ic(3) = 2.0d0*n*d - pos_2(3) ! Change z
        diff = pos_1 - pos_ic
        r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
        inv_r3 = 1.0d0 / (r*r*r)
        Force_Image_charges_v2 = Force_Image_charges_v2 + (-1.0d0)*diff*inv_r3 ! -1.0d0 because of the opposite charge

        ! Negative n
        pos_ic(3) = -2.0d0*n*d - pos_2(3) ! Change z
        diff = pos_1 - pos_ic
        r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
        inv_r3 = 1.0d0 / (r*r*r)
        Force_Image_charges_v2 = Force_Image_charges_v2 + (-1.0d0)*diff*inv_r3 ! -1.0d0 because of the opposite charge

        ! Now do the charges with the same charge
        ! Plus n
        pos_ic(3) = 2.0d0*n*d + pos_2(3) ! Change z
        diff = pos_1 - pos_ic
        r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
        inv_r3 = 1.0d0 / (r*r*r)
        Force_Image_charges_v2 = Force_Image_charges_v2 + (+1.0d0)*diff*inv_r3 ! +1.0d0 because of the same charge

        ! Negative n
        pos_ic(3) = -2.0d0*n*d + pos_2(3) ! Change z
        diff = pos_1 - pos_ic
        r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
        inv_r3 = 1.0d0 / (r*r*r)
        Force_Image_charges_v2 = Force_Image_charges_v2 + (+1.0d0)*diff*inv_r3 ! +1.0d0 because of the same charge
      end do
    end if
  end function Force_Image_charges_v2

  ! ----------------------------------------------------------------------------
  ! The vacuum electric field
  pure function field_E_planar(pos_xyz, org_pos, is_surface) result(field_E)
    double precision, dimension(1:3), intent(in)           :: pos_xyz
    double precision, dimension(1:3), intent(in), optional :: org_pos
    logical, intent(in), optional                          :: is_surface
    double precision, dimension(1:3)                       :: field_E

    ! Electric field
    ! x
    field_E(1) = 0.0d0

    ! y
    field_E(2) = 0.0d0

    ! z
    field_E(3) = E_z

  end function field_E_planar


  !-----------------------------------------------------------------------------
  ! The voltage
  subroutine Set_Voltage(step)
    integer, intent(in) :: step
    integer             :: IFAIL
    ! !double precision    :: V_R, V_C
    ! !double precision    :: ramo_cur

    ! ! Calculate the total ramo current
    ! !ramo_cur = sum(ramo_current)
    ! !I_prev = I_cur
    ! !I_cur = ramo_cur

    ! !I = Get_Current_Const(step)
    ! I_prev = I_cur
    ! I_cur = sum(ramo_current)

    ! !V_R = Voltage_Resistor()
    ! !V_C = Voltage_Capacitor()
    ! !V_C = 0.0d0
    ! !V_d = V_s + V_R + V_C

    ! ! if (step == 1) then
    ! !   print *, step
    ! !   print *, V_rf
    ! ! end if

    ! if (step == 0) then
    !   I_prev = 0.0d0
    !   V_rf_prev = 0.0d0
    !   V_rf = V_s
    ! end if

    ! V_rf_next = Parallel_RLC_FD(step, I_cur, I_prev, V_rf, V_rf_prev)
    ! V_rf_prev = V_rf
    ! V_rf = V_rf_next

    ! V_d = V_s + V_rf ! DC voltage + RF voltage
    ! !V_d = V_s

    ! !V_C = Voltage_Parallel_Capacitor(step)
    ! !V_d = V_C

    ! !V_d = V_s

    ! E_z = -1.0d0*V_d/d
    ! !E_zunit = -1.0d0*sign(1.0d0, V)/d

    V_d = V_s
    V_rf = 0.0d0
    E_z = -1.0d0*V_d/d

    !T_temp = 300.0d0 + (1250.0d0 - 300.0d0) * step / steps

    write (ud_volt, '(ES12.4, tr2, i8, tr2, ES18.8)', iostat=IFAIL) &
          & cur_time, step, V_d, V_rf
  end subroutine Set_Voltage

  double precision pure function Voltage_Resistor()
    double precision            :: ramo_cur

    ! Calculate the total ramo current
    ramo_cur = sum(ramo_current)

    ! Calculate the voltage drop over the resistor
    Voltage_Resistor = -1.0d0*R_s*ramo_cur
  end function Voltage_Resistor

  ! double precision function Get_Current_Const(step)
  !   integer, intent(in) :: step
  !   Get_Current_Const = 10.0E-3 ! Amper
  ! end function Get_Current_Const

  double precision function Parallel_RLC_FD(step, I_cur, I_prev, V_cur, V_prev)
    integer, intent(in) :: step
    double precision, intent(in) :: V_cur, V_prev ! Current V(t) and previous V(t-Δt) values of the voltage
    double precision, intent(in) :: I_cur, I_prev ! Current I(t) and previous I(t-Δt) values of the current

    !double precision, parameter  :: R = 2.0d0   ! Ohm
    !double precision, parameter  :: L = 1.0d-7  ! Henry
    !double precision, parameter  :: C = 1.0d-22 ! Farad

    !double precision, parameter  :: R_p = 7500.0d0 ! Ohm
    !double precision, parameter  :: L_p = 1.04d-9  ! Henry
    !double precision, parameter  :: C_p = 0.53d-17 ! Farad

    double precision :: RC
    double precision :: LC

    !double precision, parameter :: R = 13.5d0
    !double precision, parameter :: omega_0 = 2.0d0*pi*3.1d9 ! rad/s [omega_0 = 1/sqrt(LC)]
    !double precision, parameter :: Q = 150.0d0 ! Dimensionless [Q = R*sqrt(C/L)]

    double precision :: V_next ! Next value of the voltage V(t+Δt)

    RC = R_p*C_p
    LC = L_p*C_p

    V_next = time_step/C_p * I_cur + V_cur * (2.0d0 + time_step/RC - time_step2/LC) &
         & - V_prev - time_step/C_p * I_prev
    V_next = V_next / (1.0d0 + time_step/RC)

    !V_next = time_step*R*omega_0/Q * I_cur + V_cur * (2.0d0 + time_step*omega_0/Q - time_step2*omega_0**2) &
    !     & - V_prev - time_step*R*omega_0/Q * I_prev
    !V_next = V_next / (1.0d0 + time_step*omega_0/Q)

    Parallel_RLC_FD = V_next

    ! if (step < 2) then
    !   print *, 'Parallel_RLC_FD'
    !   print *, I_cur
    !   print *, I_prev
    !   print *, V_cur
    !   print *, V_prev
    !   print *, time_step

    !   print *, time_step/C
    !   print *, (2.0d0 + time_step/(R*C) - time_step2/(L*C))
    !   print *, (1.0d0 + time_step/(R*C))
    ! end if
  end function Parallel_RLC_FD

  subroutine Nearest_Neighbor(i, j, r)
    integer, intent(in) :: i, j
    double precision, intent(in) :: r

    if (r < particles_nearest_dist(i)) then
      particles_nearest_dist(i) = r
      particles_nearest_id(i) = j
    end if
    if (r < particles_nearest_dist(j)) then
      particles_nearest_dist(j) = r
      particles_nearest_id(j) = i
    end if
  end subroutine Nearest_Neighbor

end module mod_verlet
