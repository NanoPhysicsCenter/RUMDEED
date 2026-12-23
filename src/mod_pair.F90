!-------------------------------------------!
! Module for particle creation and removal  !
! Kristinn Torfason                         !
! 08.05.15                                  !
!-------------------------------------------!

module mod_pair
  use mod_global
  ! OpenMP runtime symbols are only referenced in OpenMP builds, so an
  ! OPENMP=no build neither needs omp_lib nor its library. The OpenMP-only
  ! lines are guarded with #ifdef _OPENMP (defined by the compiler exactly
  ! when OpenMP is enabled) rather than the "!$" conditional-compilation
  ! sentinel; both are standard, the preprocessor form just makes the
  ! multi-line guarded blocks below explicit. This file is .F90, so it is
  ! preprocessed even without -cpp in FFLAGS.
#ifdef _OPENMP
  use omp_lib
#endif
  implicit none

  ! ----------------------------------------------------------------------------
  ! Interface to combine the functions into one
  interface compact_array
    module procedure compact_array_2D_double, compact_array_1D_double, compact_array_1D_int
  end interface
contains
  ! ----------------------------------------------------------------------------
  ! Subroutine to add a particle to the system
  ! Thread safety: Add_Particle updates nrPart, nrID, the species counters and
  ! pointer arrays, and writes the density files, none of it atomically. Inside
  ! an OpenMP parallel region every call must be made from a critical section
  ! (all callers use one, or call from serial code). This cannot be checked
  ! here, so keep that convention when adding a new caller.
  ! Keyword arguments:
  ! par_pos: Particle postion (x, y, z)
  ! par_vel: Particle initial velocity (v_x, v_y, v_z)
  ! par_species: The type of particle, search for species_elec in mod_global to see a list
  ! step: The current time step, i.e. when the particle is emitted
  ! emit: The number of the emitter that the particle came from
  ! added: .false. if the system is full and the particle was refused. Then
  !        nrPart is not the slot of the new particle, and the caller must not
  !        count or record it.
  subroutine Add_Particle(par_pos, par_vel, par_species, step, emit, life, opt_sec, added)
    double precision, dimension(1:3), intent(in) :: par_pos,     par_vel
    integer, intent(in)                          :: par_species, step, emit, life
    integer, intent(in), optional                :: opt_sec
    logical, intent(out), optional               :: added
    integer                                      :: sec
    logical                                      :: has_room
    double precision, dimension(1:3)             :: par_accel

    ! Check if we have reach the maximum number of paticles allowed
    has_room = Room_For_Particles(1)
    if (present(added) .eqv. .true.) added = has_room

    if (has_room .eqv. .true.) then
      if (present(opt_sec) .eqv. .true.) then
        if (opt_sec < 1) then
          ! Sections are numbered from 1. A non-positive section would be
          ! written to the density files and used as an array index later.
          sec = 1
          !$OMP ATOMIC UPDATE
          nrSection_clamped = nrSection_clamped + 1
        else if (opt_sec > MAX_SECTIONS) then
          sec = MAX_SECTIONS
          ! Count the clamped sections and let main.F90 report the total once at
          ! the end of the run. This is on the emission path and called per
          ! particle, so printing here used to flood the output; the counter is
          ! the same convention as the nrPart_dropped guard above.
          !$OMP ATOMIC UPDATE
          nrSection_clamped = nrSection_clamped + 1
        else
          sec = opt_sec
        end if
      else
        ! To do: Have some default section rules, like 10x10 for square emitters?
        sec = 1
      end if

      ! Add the particle
      particles_cur_pos(:, nrPart+1)      = par_pos
      particles_prev_pos(:, nrPart+1)     = -1.0d0*length_scale
      particles_last_col_pos(:, nrPart+1) = par_pos
      particles_cur_accel(:, nrPart+1)    = 0.0d0
      particles_prev_accel(:, nrPart+1)   = 0.0d0
      particles_prev2_accel(:, nrPart+1)  = 0.0d0
      particles_cur_vel(:, nrPart+1)      = par_vel
      particles_step(nrPart+1)            = step
      particles_mask(nrPart+1)            = .true.
      particles_species(nrPart+1)         = par_species
      particles_emitter(nrPart+1)         = emit
      particles_section(nrPart+1)         = sec
      particles_life(nrPart+1)            = life
      particles_id(nrPart+1)              = nrID ! ID is updated near the end
      particles_cur_energy(nrPart+1)      = 0.0d0
      particles_ion_cross_sec(nrPart+1)   = 0.0d0
      particles_recom_cross_rad(nrPart+1) = 0.0d0
      particles_tot_cross_sec(nrPart+1)   = 0.0d0

      if (par_species == species_elec) then ! Electron
        nrElec = nrElec + 1

        particles_charge(nrPart+1) = -1.0d0*q_0
        particles_mass(nrPart+1) = m_eeff*m_0
        particles_elec_pointer(nrElec) = nrPart+1
        particles_inverse_pointer(nrPart+1) = nrElec
        particles_elec_mask(nrElec) = .true.

        ! Write out the x and y position of the emitted particle
        ! along with which emitter and section it came from.
        !if (abs(par_pos(3) - 1.0d0*length_scale) < 1.0E-3) then
          write(unit=ud_density_emit_elec) par_pos(:)/length_scale, emit, nrID
        !end if
      else if (par_species == species_ion) then ! Ion
        nrIon = nrIon + 1

        particles_charge(nrPart+1) = +1.0d0*q_0
        particles_mass(nrPart+1) = m_N2p
        particles_ion_pointer(nrIon) = nrPart+1
        particles_inverse_pointer(nrPart+1) = nrIon
        particles_ion_mask(nrIon) = .true.

        write(unit=ud_density_emit_ion) par_pos(:)/length_scale, emit, nrID
      else if (par_species == species_atom) then
        nrAtom = nrAtom + 1

        particles_charge(nrPart+1) = 0.0d0
        particles_mass(nrPart+1) = m_N2
        particles_atom_pointer(nrAtom) = nrPart+1
        particles_inverse_pointer(nrPart+1) = nrAtom
        particles_atom_mask(nrAtom) = .true.

        write(unit=ud_density_emit_atom) par_pos(:)/length_scale, emit, nrID
      else
        print *, 'ERROR UNKNOWN PARTICLE TYPE'
        error stop 1
      end if

      ! Write out the position of every emitted particle along with which
      ! emitter and section it came from, its id and species. Unlike the
      ! per-species files above this one includes the section, which the
      ! emission density plots use.
      write(unit=ud_density_emit) par_pos(:)/length_scale, emit, sec, nrID, par_species

      ! Seed the Beeman acceleration history with the acceleration from the
      ! vacuum field at the emission point. Beeman is not self-starting: with
      ! a zeroed history the particle's first position update is field-free
      ! drift and its first velocity update underweights the force. With
      ! cur/prev/prev2 all seeded to the same value the first step degenerates
      ! to velocity Verlet, which is exact for a uniform field. The
      ! space-charge and image-charge parts of the true acceleration are not
      ! in the seed; they enter with the first full force evaluation.
      if (associated(ptr_field_E)) then
        par_accel = (particles_charge(nrPart+1)/particles_mass(nrPart+1)) &
                & * ptr_field_E(par_pos)
        particles_cur_accel(:, nrPart+1)   = par_accel
        particles_prev_accel(:, nrPart+1)  = par_accel
        particles_prev2_accel(:, nrPart+1) = par_accel
      end if

      ! Update the number of particles in the system
      nrElecIon = nrElec + nrIon
      nrPart = nrElecIon + nrAtom

      ! The charge and mass arrays changed (see particles_charge_rev in
      ! mod_global). This subroutine is called inside a critical section
      ! (see the comment at the top), so a plain increment is fine.
      particles_charge_rev = particles_charge_rev + 1

      nrID = nrID + 1

      ! if (laplace .eqv. .true.) then
      !   ! Calculate the Laplace field for the new particle
      !   !$OMP CRITICAL(LAPLACE)
      !   call Calculate_Laplace_Field()
      !   !$OMP END CRITICAL(LAPLACE)
      ! end if
    end if
  end subroutine Add_Particle

  ! ----------------------------------------------------------------------------
  ! Check if n more particles fit into the system. If they do not, all n are
  ! counted as dropped (the total is reported at the end of the run). Only the
  ! first time prints a warning, to avoid flooding the output.
  ! Events that add more than one particle use this to do all of it or nothing.
  ! Thread safety: as for Add_Particle, and the particles must be added in the
  ! same critical section.
  logical function Room_For_Particles(n)
    integer, intent(in) :: n

    Room_For_Particles = (nrPart + n <= nrPart_max)
    if (Room_For_Particles .eqv. .false.) then
      if (nrPart_dropped == 0) then
        print '(a)', 'RUMDEED: WARNING MAX_PARTICLES REACHED. INCREASE MAX_PARTICLES'
      end if
      nrPart_dropped = nrPart_dropped + n
      ! Add code to reallocate arrays to larger size?
    end if
  end function Room_For_Particles

  ! ----------------------------------------------------------------------------
  ! Mark a particle for removal
  ! Keyword arguments:
  ! i -- The particle to be removed
  ! m -- Why the particle is being removed
  ! See mod_global for list of removal flags
  ! if particles_mask(i) is .true. then the particle is active
  ! if particles_mask(i) is .false. then the particle is inactive and should be removed
  ! Thread safety: the counters are updated atomically and each call writes only
  ! the slots of particle i, so different particles can be marked from parallel
  ! threads. The "already marked" test below is not atomic, though: if two
  ! threads can mark the same particle (e.g. an ion claimed by two electrons),
  ! the caller must serialize them and re-check particles_mask inside a critical
  ! section, as the recombination code in mod_collisions does.
  subroutine Mark_Particles_Remove(i, m)
    integer, intent(in) :: i, m
    integer             :: emit, k

    ! Check if the particle has already been marked for removal
    ! if so just return
    if (particles_mask(i) .eqv. .false.) return

    ! Refuse to remove a particle of unknown species. Removing it would mask it
    ! out (so it gets compacted away), but none of the species remove counters
    ! would be incremented, leaving nrPart overcounted by one.
    if ((particles_species(i) /= species_elec) .and. (particles_species(i) /= species_ion) &
      & .and. (particles_species(i) /= species_atom)) then
      print *, 'Error: Refusing to remove particle of unknown species'
      print *, 'particles_species(i) = ', particles_species(i)
      return
    end if

    ! Mark the particle for removal
    ! The particle is actually removed later when Remove_Particles is called.
    particles_mask(i) = .false.

    ! Mark the particle for removal in the species array
    k = particles_inverse_pointer(i)
    select case (particles_species(i))
      case (species_elec)
        particles_elec_mask(k) = .false.
      case (species_ion)
        particles_ion_mask(k) = .false.
      case (species_atom)
        particles_atom_mask(k) = .false.
      case default
        print *, 'Error: Unknown particle species'
        print *, 'particles_species(i) = ', particles_species(i)
    end select


    ! Set the charge to zero. That way it no longer has any effects on calculations.
    particles_charge(i) = 0.0d0

    ! The charge array changed (see particles_charge_rev in mod_global)
    !$OMP ATOMIC UPDATE
    particles_charge_rev = particles_charge_rev + 1

    ! Take care of the book keeping
    !$OMP ATOMIC UPDATE
    nrPart_remove = nrPart_remove + 1

    if (particles_species(i) == species_elec) then

      !$OMP ATOMIC UPDATE
      nrElec_remove = nrElec_remove + 1

      select case (m)
      case (remove_top)
          !$OMP ATOMIC UPDATE
          nrPart_remove_top = nrPart_remove_top + 1

          !$OMP ATOMIC UPDATE
          nrElec_remove_top = nrElec_remove_top + 1

          emit = particles_emitter(i)

          ! Guard against an out-of-range emitter index before indexing the
          ! per-emitter counter (which is allocated 1:MAX_EMITTERS).
          if ((emit >= 1) .and. (emit <= MAX_EMITTERS)) then
            !$OMP ATOMIC UPDATE
            nrElec_remove_top_emit(emit) = nrElec_remove_top_emit(emit) + 1
          else
            ! Electrons born out of an ionization or a recombination event carry
            ! the pseudo emitter indices ion_emitter/recom_emitter, which are
            ! outside the 1:MAX_EMITTERS range of the per-emitter counter. They
            ! are only missing from that breakdown, so count them (this is a hot
            ! loop) and report the total once at the end of the run.
            !$OMP ATOMIC UPDATE
            nrEmit_index_invalid = nrEmit_index_invalid + 1
          end if

          ! Write out the transverse position of the particle, its velocity and which emitter/section it came from.
          !$OMP CRITICAL(DENSITY_ABSORB_TOP)
          write(unit=ud_density_absorb_top) particles_cur_pos(1, i)/length_scale, particles_cur_pos(2, i)/length_scale, &
                                          & particles_cur_vel(1, i), particles_cur_vel(2, i), particles_cur_vel(3, i), &
                                          & particles_emitter(i), particles_section(i), particles_id(i)
          !$OMP END CRITICAL(DENSITY_ABSORB_TOP)
        case (remove_bot)
          !$OMP ATOMIC UPDATE
          nrPart_remove_bot = nrPart_remove_bot + 1

          !$OMP ATOMIC UPDATE
          nrElec_remove_bot = nrElec_remove_bot + 1

          ! Write out the x and y position of the particle along with which emitter it came from.
          !$OMP CRITICAL(DENSITY_ABSORB_BOT)
          write(unit=ud_density_absorb_bot) particles_cur_pos(1, i)/length_scale, particles_cur_pos(2, i)/length_scale, &
                                          & particles_emitter(i), particles_section(i), particles_id(i)
          !$OMP END CRITICAL(DENSITY_ABSORB_BOT)
        case (remove_recom) ! Recombination
          !$OMP ATOMIC UPDATE
          nrPart_remove_recom = nrPart_remove_recom + 1

          !$OMP ATOMIC UPDATE
          nrElec_remove_recom = nrElec_remove_recom + 1

          ! Write out the x and y position of the particle along with which emitter it came from.
          !$OMP CRITICAL(DENSITY_ABSORB_RECOM)
          write(unit=ud_density_absorb_recom) &
            & particles_cur_pos(1,i), particles_cur_pos(2,i), particles_cur_pos(3,i), &
            & particles_emitter(i), particles_section(i),  particles_id(i), species_elec, &
            & cur_time/time_step*time_scale
          !$OMP END CRITICAL(DENSITY_ABSORB_RECOM)
        case (remove_ion) ! Ionization
          !$OMP ATOMIC UPDATE
          nrPart_remove_ion = nrPart_remove_ion + 1

          !$OMP ATOMIC UPDATE
          nrElec_remove_ion = nrElec_remove_ion + 1
        case default
          print *, 'Error unknown remove case ', m
      end select

    else if (particles_species(i) == species_ion) then

      !$OMP ATOMIC UPDATE
      nrIon_remove = nrIon_remove + 1

      select case (m)
      case (remove_top)
          !$OMP ATOMIC UPDATE
          nrPart_remove_top = nrPart_remove_top + 1

          !$OMP ATOMIC UPDATE
          nrIon_remove_top = nrIon_remove_top + 1
        case (remove_bot)
          !$OMP ATOMIC UPDATE
          nrPart_remove_bot = nrPart_remove_bot + 1

          !$OMP ATOMIC UPDATE
          nrIon_remove_bot = nrIon_remove_bot + 1

        case (remove_life) ! Ion lifetime expired (decay)
          ! Counted separately from remove_top: an ion that decayed was not
          ! absorbed at the anode, and must not inflate the absorbed-particle
          ! bookkeeping.
          !$OMP ATOMIC UPDATE
          nrPart_remove_life = nrPart_remove_life + 1

          !$OMP ATOMIC UPDATE
          nrIon_remove_life = nrIon_remove_life + 1

        case (remove_recom) ! Recombination
          !$OMP ATOMIC UPDATE
          nrPart_remove_recom = nrPart_remove_recom + 1

          !$OMP ATOMIC UPDATE
          nrIon_remove_recom = nrIon_remove_recom + 1

          ! Write out the x,y,z position of the particle along with which "emitter" it came from.
          !$OMP CRITICAL(DENSITY_ABSORB_RECOM)
          write(unit=ud_density_absorb_recom) &
          & particles_cur_pos(1,i), particles_cur_pos(2,i), particles_cur_pos(3,i), &
          & particles_emitter(i), particles_section(i),  particles_id(i), species_ion, &
          & cur_time/time_step*time_scale
          !$OMP END CRITICAL(DENSITY_ABSORB_RECOM)

        case default
          print *, 'Error unknown remove case ', m
      end select

    else if (particles_species(i) == species_atom) then

      !$OMP ATOMIC UPDATE
      nrAtom_remove = nrAtom_remove + 1

      select case (m)
        case (remove_ion) ! Recombination
          !$OMP ATOMIC UPDATE
          nrPart_remove_ion = nrPart_remove_ion + 1

          !$OMP ATOMIC UPDATE
          nrAtom_remove_ion = nrAtom_remove_ion + 1

        case default
          print *, 'Error unknown remove case ', m
      end select
    end if
    ! Unknown species are rejected by the guard at the top of this routine.
  end subroutine Mark_Particles_Remove


  ! ----------------------------------------------------------------------------
  ! A subroutine to remove particles from the system.
  ! It takes the array's that hold information and about the particles and
  ! compacts them.
  !
  ! If particle 3 has been marked for removal then
  ! | 1 | 2 | - | 4 | 5 | -> | 1 | 2 | 4 | 5 | - |
  !
  ! This can be called more than once in a time step. The removals are added up
  ! until Write_Absorbed writes them out.
  !
  ! Keyword arguments:
  ! step -- The current time step
  subroutine Remove_Particles(step)
    integer, intent(in) :: step
    integer             :: m, k, k_elec, k_ion, k_atom

    if ((nrPart_remove > 0) .and. (nrPart > 0)) then ! Check if we have some thing to do

      if ((nrPart - nrPart_remove) > 0) then ! Check if we can skip this

        ! Re-base the per-species pointer and inverse-pointer values before the
        ! main arrays are compacted below. This must run unconditionally: the
        ! collision loops and Sample_Atom_Position walk the pointer arrays
        ! regardless of the integration mode, and Mark_Particles_Remove relies
        ! on particles_inverse_pointer at all times, so stale values would mark
        ! the wrong species-mask entry on the next removal.
        call Update_Pointer_Arrays_parallel()

        !$OMP PARALLEL DEFAULT(NONE) PRIVATE(m, k, k_elec, k_ion, k_atom) &
        !$OMP& SHARED(particles_mask, particles_cur_pos, particles_prev_pos, particles_last_col_pos) &
        !$OMP& SHARED(particles_cur_vel, particles_cur_accel, particles_prev_accel, particles_prev2_accel) &
        !$OMP& SHARED(particles_step, particles_species, step, particles_mass, particles_charge) &
        !$OMP& SHARED(particles_emitter, particles_section, particles_life, particles_id, nrPart, life_time) &
        !$OMP& SHARED(particles_cur_energy, particles_ion_cross_sec, particles_ion_cross_rad, particles_tot_cross_sec, particles_recom_cross_rad) &
        !$OMP& SHARED(particles_elec_pointer, particles_ion_pointer, particles_atom_pointer, particles_inverse_pointer) &
        !$OMP& SHARED(particles_elec_mask, particles_ion_mask, particles_atom_mask, nrElec, nrIon, nrAtom)
        !$OMP SINGLE

        ! Nothing below the first dead index moves, so the compaction loops
        ! can start there. Each species pointer array has its own mask and
        ! therefore its own first dead index; First_Dead_Index returns one
        ! past the end when a mask has no dead entry (e.g. only ions were
        ! removed), in which case the loop does nothing.
        k = First_Dead_Index(particles_mask, nrPart)
        k_elec = First_Dead_Index(particles_elec_mask, nrElec)
        k_ion = First_Dead_Index(particles_ion_mask, nrIon)
        k_atom = First_Dead_Index(particles_atom_mask, nrAtom)
        m = nrPart

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_cur_pos, particles_mask)
        !call compact_array_2D_double_verbal(particles_cur_pos, particles_mask, k, m)
        call compact_array(particles_cur_pos, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_prev_pos, particles_mask)
        call compact_array(particles_prev_pos, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_last_col_pos, particles_mask)
        call compact_array(particles_last_col_pos, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_cur_vel, particles_mask)
        call compact_array(particles_cur_vel, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_cur_accel, particles_mask)
        call compact_array(particles_cur_accel, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_prev_accel, particles_mask)
        call compact_array(particles_prev_accel, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_prev2_accel, particles_mask)
        call compact_array(particles_prev2_accel, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m, step) SHARED(particles_species, particles_step, particles_mask, life_time)
        call record_lifetime(particles_step, particles_mask, k, m, step) ! This also compacts the array
        call compact_array(particles_species, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_mass, particles_mask)
        call compact_array(particles_mass, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_charge, particles_mask)
        call compact_array(particles_charge, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_emitter, particles_mask)
        call compact_array(particles_emitter, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_section, particles_mask)
        call compact_array(particles_section, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_life, particles_mask)
        call compact_array(particles_life, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_id, particles_mask)
        call compact_array(particles_id, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_cur_energy, particles_mask)
        call compact_array(particles_cur_energy, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_ion_cross_sec, particles_mask)
        call compact_array(particles_ion_cross_sec, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_ion_cross_rad, particles_mask)
        call compact_array(particles_ion_cross_rad, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_tot_cross_sec, particles_mask)
        call compact_array(particles_tot_cross_sec, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_recom_cross_rad, particles_mask)
        call compact_array(particles_recom_cross_rad, particles_mask, k, m)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k_elec, nrElec) SHARED(particles_elec_pointer, particles_elec_mask)
        call compact_array(particles_elec_pointer, particles_elec_mask, k_elec, nrElec)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k_ion, nrIon) SHARED(particles_ion_pointer, particles_ion_mask)
        call compact_array(particles_ion_pointer, particles_ion_mask, k_ion, nrIon)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k_atom, nrAtom) SHARED(particles_atom_pointer, particles_atom_mask)
        call compact_array(particles_atom_pointer, particles_atom_mask, k_atom, nrAtom)
        !$OMP END TASK

        !$OMP TASK FIRSTPRIVATE(k, m) SHARED(particles_inverse_pointer, particles_mask)
        call compact_array(particles_inverse_pointer, particles_mask, k, m)
        !$OMP END TASK

        !$OMP END SINGLE NOWAIT

        ! Wait for all tasks to finish
        !$OMP TASKWAIT

        !$OMP END PARALLEL

      else
        ! Every particle goes, only the life times are left to record
        call record_lifetime(particles_step, particles_mask, 1, nrPart, step)
      end if

      ! !Sanity check
      ! l = 0
      ! do j = 1, MAX_PARTICLES
      !   if (particles_mask(j) .eqv. .false.) then
      !     l = l + 1
      !     !print *, 'hi'
      !   end if
      ! end do
      !
      ! if (l /= nrPart_remove) then
      !   print *, 'l = ', l
      !   print *, 'nrPart_remove = ', nrPart_remove
      !   pause
      ! end if

      ! Update the number of particles in the system
      !nrPart = nrPart - nrPart_remove
      nrElec = nrElec - nrElec_remove
      nrIon = nrIon - nrIon_remove
      nrAtom = nrAtom - nrAtom_remove

      ! This should not happen, but just in case.
      if (nrElec < 0) nrElec = 0
      if (nrIon < 0) nrIon = 0
      if (nrAtom < 0) nrAtom = 0

      nrElecIon = nrElec + nrIon
      nrPart = nrElecIon + nrAtom

      ! Compacting shuffled the charge and mass arrays
      ! (see particles_charge_rev in mod_global)
      particles_charge_rev = particles_charge_rev + 1

      ! Reset the masks. .true. means all particles are active. The masks are
      ! initialized to .true. at startup and marking only ever touches live
      ! indices, so only the old live range (nrPart was already decremented,
      ! nrPart_remove not yet cleared) needs the reset: the arrays are
      ! MAX_PARTICLES (5 million) long.
      particles_mask(1:nrPart+nrPart_remove) = .true.
      particles_elec_mask(1:nrPart+nrPart_remove) = .true.
      particles_ion_mask(1:nrPart+nrPart_remove) = .true.
      particles_atom_mask(1:nrPart+nrPart_remove) = .true.

      ! Add to the totals of this time step
      nrPart_removed = nrPart_removed + nrPart_remove
      nrElec_removed = nrElec_removed + nrElec_remove
      nrIon_removed = nrIon_removed + nrIon_remove

      ! Reset the number of particles to remove
      nrPart_remove = 0
      nrElec_remove = 0
      nrIon_remove = 0
      nrAtom_remove = 0

      ! call Check_Pointer_Arrays()

    end if

  end subroutine Remove_Particles

  ! ----------------------------------------------------------------------------
  ! Index of the first .false. entry in mask(1:n), or n+1 if there is none.
  ! This is findloc(mask(1:n), .false., dim=1) with the no-match value moved
  ! from 0 to n+1, written out as a loop because the FINDLOC intrinsic is
  ! unimplemented for logical arrays in the NVHPC 23.7 runtime (it aborts
  ! with "FINDLOC: unimplemented for data type" at the first removal).
  pure integer function First_Dead_Index(mask, n)
    logical, dimension(:), intent(in) :: mask
    integer,               intent(in) :: n
    integer                           :: i

    do i = 1, n
      if (.not. mask(i)) then
        First_Dead_Index = i
        return
      end if
    end do
    First_Dead_Index = n + 1
  end function First_Dead_Index

  subroutine Update_Pointer_Arrays_sequential()
    integer :: i, k
    integer :: invMove, elecMove, ionMove, atomMove

    invMove = 0
    elecMove = 0
    ionMove = 0
    atomMove = 0

    do i = 1,nrPart
      if (particles_mask(i) .eqv. .false.) then
        invMove = invMove + 1
        ! print*, 'invMove = ', invMove
        if (particles_species(i) == species_elec) then
          elecMove = elecMove + 1
          ! print*, 'elecMove = ', elecMove
        else if (particles_species(i) == species_ion) then
          ionMove = ionMove + 1
        else if (particles_species(i) == species_atom) then
          atomMove = atomMove + 1
        end if
      end if

      select case (particles_species(i))
        case (species_elec)
          k = particles_inverse_pointer(i)
          particles_elec_pointer(k) = i - invMove
          particles_inverse_pointer(i) = k - elecMove
        case (species_ion)
          k = particles_inverse_pointer(i)
          particles_ion_pointer(k) = i - invMove
          particles_inverse_pointer(i) = k - ionMove
        case (species_atom)
          k = particles_inverse_pointer(i)
          particles_atom_pointer(k) = i - invMove
          particles_inverse_pointer(i) = k - atomMove
        case default
          print *, 'Error: Unknown particle species'
          print *, 'particles_species(i) = ', particles_species(i)
      end select
    end do

  end subroutine Update_Pointer_Arrays_sequential

  subroutine Update_Pointer_Arrays_parallel()
    ! Generated by chatGPT but works remarkably well

    integer :: nt, tid, i, k
    integer, allocatable :: cntInv(:),  cntElec(:),  cntIon(:),  cntAtom(:)
    integer, allocatable :: baseInv(:), baseElec(:), baseIon(:), baseAtom(:)
    integer :: invMove, elecMove, ionMove, atomMove
    integer :: nt_used  ! Team size that actually ran pass 1
    logical :: team_ok  ! Pass 2 got the same team size as pass 1

    if (nrPart <= 0) return

    !------------------------------
    ! Pass 1 – per‑thread counts
    !------------------------------
    nt = 1
#ifdef _OPENMP
    nt = omp_get_max_threads()
#endif
    allocate(cntInv (nt), cntElec (nt), cntIon (nt), cntAtom (nt))
    allocate(baseInv(nt), baseElec(nt), baseIon(nt), baseAtom(nt))
    cntInv  = 0; cntElec  = 0; cntIon  = 0; cntAtom  = 0
    baseInv = 0; baseElec = 0; baseIon = 0; baseAtom = 0

 ! num_threads(nt) caps the team at the size of the per-thread count/base
 ! arrays, so tid never exceeds nt. It is only an upper bound, though: with
 ! OMP_DYNAMIC=true (or a thread limit) the runtime may run fewer threads.
 ! That is fine for the counts (unused slots stay 0), but the prefix sums
 ! are only valid for a pass 2 whose static schedule splits 1:nrPart into
 ! the same chunks, i.e. that runs with the same team size. So record the
 ! team size of pass 1 here and check it in pass 2.
    nt_used = 1
 !$omp parallel default(none) shared(nrPart,particles_mask,particles_species, &
 !$omp& cntInv,cntElec,cntIon,cntAtom,nt_used) private(tid,i) num_threads(nt)

       tid = 1
#ifdef _OPENMP
       tid = omp_get_thread_num() + 1   ! 1-based index for arrays
       if (tid == 1) nt_used = omp_get_num_threads()
#endif

 !$omp do schedule(static)
       do i = 1, nrPart
          if (.not. particles_mask(i)) then
             cntInv(tid) = cntInv(tid) + 1
             select case (particles_species(i))
             case (species_elec)
                cntElec(tid) = cntElec(tid) + 1
             case (species_ion)
                cntIon (tid) = cntIon (tid) + 1
             case (species_atom)
                cntAtom(tid) = cntAtom(tid) + 1
             end select
          end if
       end do
 !$omp end do
 !$omp end parallel

    !------------------------------
    ! Prefix sums (exclusive)
    !------------------------------
    do tid = 2, nt
       baseInv (tid) = baseInv (tid-1) + cntInv (tid-1)
       baseElec(tid) = baseElec(tid-1) + cntElec(tid-1)
       baseIon (tid) = baseIon (tid-1) + cntIon (tid-1)
       baseAtom(tid) = baseAtom(tid-1) + cntAtom(tid-1)
    end do

    !------------------------------
    ! Pass 2 – repack / update
    !------------------------------
 ! Request the team size pass 1 ran with. If the runtime hands out a
 ! different one, the prefix sums do not match the chunks: no thread writes
 ! anything (team_ok is decided before the barrier at the end of single)
 ! and the sequential rebuild below does the work instead.
    team_ok = .true.
 !$omp parallel default(none) shared(nrPart,particles_mask,particles_species,  &
 !$omp& particles_inverse_pointer, particles_elec_pointer, particles_ion_pointer, &
 !$omp& particles_atom_pointer, baseInv, baseElec, baseIon, baseAtom,           &
 !$omp& nt_used, team_ok)                                                       &
 !$omp private(tid,i,k,invMove,elecMove,ionMove,atomMove) num_threads(nt_used)

#ifdef _OPENMP
 !$omp single
       team_ok = (omp_get_num_threads() == nt_used)
 !$omp end single
#endif

     if (team_ok) then
       tid       = 1
#ifdef _OPENMP
       tid       = omp_get_thread_num() + 1
#endif
       invMove   = baseInv (tid)
       elecMove  = baseElec(tid)
       ionMove   = baseIon (tid)
       atomMove  = baseAtom(tid)

 !$omp do schedule(static)
       do i = 1, nrPart
          if (.not. particles_mask(i)) then
             invMove = invMove + 1
             select case (particles_species(i))
             case (species_elec)
                elecMove = elecMove + 1
             case (species_ion)
                ionMove  = ionMove  + 1
             case (species_atom)
                atomMove = atomMove + 1
             end select
          end if

          select case (particles_species(i))
          case (species_elec)
             k = particles_inverse_pointer(i)
             particles_elec_pointer(k) = i - invMove
             particles_inverse_pointer(i) = k - elecMove
          case (species_ion)
             k = particles_inverse_pointer(i)
             particles_ion_pointer(k)  = i - invMove
             particles_inverse_pointer(i) = k - ionMove
          case (species_atom)
             k = particles_inverse_pointer(i)
             particles_atom_pointer(k) = i - invMove
             particles_inverse_pointer(i) = k - atomMove
          case default
             ! Unknown species – ignore or handle as needed
          end select
       end do
 !$omp end do
     end if
 !$omp end parallel

    ! Team size changed between the passes (dynamic thread adjustment):
    ! pass 2 wrote nothing, so the arrays still hold the input state.
    if (.not. team_ok) call Update_Pointer_Arrays_sequential()

    deallocate(cntInv ,cntElec ,cntIon ,cntAtom )
    deallocate(baseInv,baseElec,baseIon,baseAtom)

 end subroutine Update_Pointer_Arrays_parallel

  subroutine Check_Pointer_Arrays()
    integer :: i, j, k
    logical :: mask

    do i = 1, nrPart
      k = particles_inverse_pointer(i)
      select case (particles_species(i))
        case (species_elec)
          j = particles_elec_pointer(k)
          mask = particles_elec_mask(k)
        case (species_ion)
          j = particles_ion_pointer(k)
          mask = particles_ion_mask(k)
        case (species_atom)
          j = particles_atom_pointer(k)
          mask = particles_atom_mask(k)
      end select

      if (i /= j) then
        print*,  'pointer mismatch'
      end if
      if (mask .neqv. particles_mask(j)) then
        print*,  'mask mismatch'
      end if
    end do
  end subroutine Check_Pointer_Arrays

  subroutine Check_Mask_Arrays()
    integer :: i

    do i = 1, nrPart
      if (particles_mask(i) .neqv. particles_elec_mask(i)) then
        print*, 'mask array mismatch'
      end if
    end do
  end subroutine Check_Mask_Arrays

  ! --------------------------------------------------------------------------
  ! Write out the life time of particles
  subroutine Write_Life_Time()
    integer          :: IFAIL, i, ud_lifetime
    double precision :: time

    open(newunit=ud_lifetime, iostat=IFAIL, file='lifetime.dt', status='REPLACE', action='write')
    do i = 1, MAX_LIFE_TIME
      time = i * time_step / time_scale
      write(ud_lifetime, '(ES12.4, tr2, i6, tr2, i6, tr2, i6)', iostat=IFAIL) time, i, life_time(i, 1), life_time(i, 2)
    end do
    close(unit=ud_lifetime, iostat=IFAIL, status='keep')
  end subroutine Write_Life_Time

  ! ----------------------------------------------------------------------------
  ! Write data about number of particles absorbed in this time step and start
  ! counting again. Call it once per time step, after all removals.
  ! Keyword arguments:
  ! step -- The current time step
  subroutine Write_Absorbed(step)
    integer, intent(in) :: step
    integer             :: IFAIL, i

    write (ud_absorb, '(ES12.4, *(tr2, i8))', iostat=IFAIL) cur_time, step, &
    & nrPart_removed, nrElec_removed, nrIon_removed

    write (ud_absorb_top, '(ES12.4, *(tr2, i8))', iostat=IFAIL) cur_time, step, &
    & nrPart_remove_top, nrElec_remove_top, nrIon_remove_top, (nrElec_remove_top_emit(i), i = 1, min(nrEmit, MAX_EMITTERS))

    write (ud_absorb_bot, '(ES12.4, *(tr2, i8))', iostat=IFAIL) cur_time, step, &
    & nrPart_remove_bot, nrElec_remove_bot, nrIon_remove_bot

    write (ud_absorb_recom, '(ES12.4, *(tr2, i8))', iostat=IFAIL) cur_time, step, &
    & nrPart_remove_recom, nrElec_remove_recom, nrIon_remove_recom

    ! Ions removed because their lifetime expired (remove_life). Same columns
    ! as the files above; only ions decay, so the electron column is always 0.
    write (ud_absorb_life, '(ES12.4, *(tr2, i8))', iostat=IFAIL) cur_time, step, &
    & nrPart_remove_life, 0, nrIon_remove_life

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

    nrElec_remove_top_emit(1:MAX_EMITTERS) = 0
  end subroutine Write_Absorbed

  ! ----------------------------------------------------------------------------
  ! Write out the current and information about the number of particles in
  ! the system
  ! Keyword arguments:
  ! step -- The current time step
  subroutine Write_Ramo_Current(step)
    integer, intent(in) :: step
    integer             :: IFAIL, i
    double precision    :: ramo_cur
    double precision    :: avg_part_speed, avg_elec_speed, avg_ion_speed

    avg_part_speed = norm2(avg_part_vel)
    avg_elec_speed = norm2(avg_elec_vel)
    avg_ion_speed = norm2(avg_ion_vel)

    ! Write out the current for each emitter and section
    if (write_ramo_sec .eqv. .true.) then
      !write(unit=ud_ramo_sec, asynchronous='YES') ramo_current_emit
      write(unit=ud_ramo_sec) ramo_current_emit
    end if

    ! Write the total current along with other data
    ramo_cur = sum(ramo_current) / cur_scale
    write(unit=ud_ramo, &
    & fmt='(ES12.4, tr2, i8, tr2, ES12.4, tr2, ES12.4, tr2, i8, tr2, i8, tr2, i8, tr2, ES12.4, tr2, &
    & ES12.4, tr2, ES12.4, tr2, ES12.4, *(tr2, ES12.4))', &
    & iostat=IFAIL) &
    & cur_time, step, ramo_cur, V_d, nrPart, nrElec, nrIon, avg_mob, avg_part_speed, &
    & avg_elec_speed, avg_ion_speed, (ramo_current(i), i = 1, nrSpecies)

  end subroutine Write_Ramo_current

  !-----------------------------------------------------------------------------
  ! Write the current position of all particles to a file
  subroutine Write_Position(step)
    integer, intent(in)              :: step
    integer                          :: i
    integer, parameter               :: N_steps = 1
    double precision, dimension(1:3) :: par_pos

    if (write_position_file .eqv. .true.) then
      if (step == 1) then
        ! Write at the start of the file the total number of time steps
        write(unit=ud_pos) steps, N_steps
      end if

      ! Write position out every N_steps
      if (mod(step, N_steps) == 0) then

        ! Write out what time step we are on and the current number of particles
        write(unit=ud_pos) step, nrPart

        do i = 1, nrPart
          par_pos(:) = particles_cur_pos(:, i) ! Position of the particle

          ! Write out x, y, z and which emitter the particle came from
          write(unit=ud_pos) par_pos(:), particles_emitter(i), particles_section(i), particles_id(i)
        end do
      end if
    end if
  end subroutine Write_Position


  !-----------------------------------------------------------------------------
  ! Write the current position of all particles to a files.
  ! The files will be in XYZ format an each timestep is written to a seperate file.
  ! The file name format is position.xyz.? where ? is the timestep.
  ! Datastructure in each file is x, y, z, species, vel_x, vel_y, vel_z, speed
  subroutine Write_Position_XYZ_Step(step)
    integer, intent(in)              :: step
    integer                          :: i, par_species
    integer                          :: IFAIL, ud_pos_data
    integer, parameter               :: N_steps = 100
    double precision, dimension(1:3) :: par_pos, par_vel
    double precision                 :: par_speed
    character(len=128)               :: filename

    ! Check if we are writing a position file
    if (write_position_file .eqv. .true.) then

      ! Write position out every N_steps
      if (mod(step, N_steps) == 0) then
        ! Generate the file name posotion.xyz.? and open the file for writing
        write(filename, '(a12, i0)') 'out/pos.xyz.', step
        open(newunit=ud_pos_data, iostat=IFAIL, file=filename, status='REPLACE', action='write')
        if (IFAIL /= 0) then
          print *, 'RUMDEED: Failed to open the file to write position data'
          return
        end if

        ! Loop over all particles
        do i = 1, nrPart
          ! Get particle position and scale to nm
          par_pos = particles_cur_pos(:, i) / length_scale
          ! Ger particle velocity and calulate speed
          par_vel = particles_cur_vel(:, i)
          par_speed = sqrt(par_vel(1)**2 + par_vel(2)**2 + par_vel(3)**2)
          ! Get particle species, i.e. electron, ion, hole, ...
          par_species = particles_species(i)

          write(unit=ud_pos_data, fmt='(ES12.4, ES12.4, ES12.4, i2, ES12.4, ES12.4, ES12.4, ES12.4)', iostat=IFAIL) &
            par_pos(1), par_pos(2), par_pos(3), par_species, par_vel(1), par_vel(2), par_vel(3), par_speed
        end do

        ! Close the file
        close(unit=ud_pos_data, iostat=IFAIL, status='keep')
      end if
    end if
  end subroutine Write_Position_XYZ_Step

  !-----------------------------------------------------------------------------
  ! Write recombination data
  ! elecSlot and ionSlot are the indices of the particles in the particle arrays.
  ! The file gets their IDs, which do not change when the arrays are compacted.
  subroutine Write_Recombination_Data(step, ionPos, elecVel, dist, elecKramers, elecSlot, ionSlot, elecEmit)
    integer, intent(in)           :: step, elecEmit, elecSlot, ionSlot
    double precision, intent(in)  ::  elecVel, dist, elecKramers
    double precision, dimension(1:3), intent(in) :: ionPos
    integer                       :: ionLife
    ionLife = step - particles_step(ionSlot)
    write(unit = ud_recombination_data) step, ionPos, elecVel, dist, elecKramers, &
                                      & particles_id(elecSlot), particles_id(ionSlot), elecEmit, ionLife
  end subroutine Write_Recombination_Data

  !-----------------------------------------------------------------------------
  ! Write ionization data
  ! inSlot is the index of the incoming electron in the particle arrays, newID and
  ! ionID are the particle IDs of the new electron and the ion.
  subroutine Write_Ionization_Data(step,ionPos,inSpeed,outSpeed,newSpeed,ion_dist,ion_rad,inSlot,newID,ionID,elecEmit)
    integer, intent(in)           :: step, elecEmit, inSlot, newID, ionID
    double precision, intent(in)  ::  inSpeed, outSpeed, newSpeed, ion_dist, ion_rad
    double precision, dimension(1:3), intent(in) :: ionPos
    write(unit = ud_ionization_data) step,ionPos,inSpeed,outSpeed,newSpeed,ion_dist,ion_rad, &
                                   & particles_id(inSlot),newID,ionID,elecEmit
  end subroutine Write_Ionization_Data

  !-----------------------------------------------------------------------------
  ! Sample ion positions
  subroutine Sample_Atom_Position(step)
    integer, intent(in) :: step
    integer             :: IFAIL, i, k, ud_atom_pos, species
    character(len=128)  :: filename

    if (sample_atom_file .eqv. .true.) then
      if (mod(step,sample_atom_rate) == 0) then
        ! Create the file
        write(filename, '(a9, i0, a4)') 'out/atom-', step, '.bin'
        ! Open the file
        open(newunit=ud_atom_pos, iostat=IFAIL, file=filename, status='REPLACE', action='WRITE', access='STREAM')
        if (IFAIL /= 0) then
          print *, 'RUMDEED: Failed to open the atom position file.'
          return
        end if
        ! Write data
        do k = 1, nrAtom
          i = particles_atom_pointer(k)
          species = particles_species(i)
          ! print*,'Start writing'
          write(unit=ud_atom_pos, iostat=IFAIL) particles_cur_pos(:,i), species
          ! print*,'Stop writing'
        end do
        do k = 1, nrIon
          i = particles_ion_pointer(k)
          species = particles_species(i)
          ! print*,'Start writing'
          write(unit=ud_atom_pos, iostat=IFAIL) particles_cur_pos(:,i), species
          ! print*,'Stop writing'
        end do
        ! Close the file
        close(unit=ud_atom_pos, iostat=IFAIL, status='keep')
      end if
    end if
  end subroutine Sample_Atom_Position

  subroutine Sample_Elec_Position(step)
    integer, intent(in) :: step
    integer             :: IFAIL, i, j, ud_elec_pos, species
    character(len=128)  :: filename
    double precision    :: dist

    ! The nearest-neighbour data is only consumed by the sampled output
    ! below, so skip the O(N^2) pair sweep entirely on steps where no file
    ! is written. Without this the sweep ran every step and dominated the
    ! wall time of large runs (~4x on a 1000-step planar FE benchmark).
    if (sample_elec_file .eqv. .false.) return
    if (mod(step, sample_elec_rate) /= 0) return

    particles_nearest_dist = 1000.0d0
    ! Each row i scans all other electrons and keeps its own minimum, so only
    ! the thread that owns i ever writes entry i and no synchronization is
    ! needed. The old symmetric i/j update needed critical sections, and the
    ! distance check sat outside them, so a larger distance could overwrite a
    ! smaller one and the dist/id pair could end up mismatched.
    !$OMP PARALLEL DO DEFAULT(NONE) &
    !$OMP& PRIVATE(i, j, dist) &
    !$OMP& SHARED(particles_nearest_dist, particles_nearest_id, particles_cur_pos, particles_species, nrPart) &
    !$OMP& SCHEDULE(DYNAMIC, 1)
    do i = 1, nrPart
      if (particles_species(i) == species_elec) then
        do j = 1, nrPart
          if (j == i) cycle
          if (particles_species(j) == species_elec) then
            dist = norm2(particles_cur_pos(:,i) - particles_cur_pos(:,j))
            if (dist < particles_nearest_dist(i)) then
              particles_nearest_dist(i) = dist
              particles_nearest_id(i) = j
            end if
          end if
        end do
      end if
    end do
    !$OMP END PARALLEL DO

    if (sample_elec_file .eqv. .true.) then
      if (mod(step,sample_elec_rate) == 0) then
        ! Create the file
        write(filename, '(a9, i0, a4)') 'out/elec-', step, '.bin'
        ! Open the file
        open(newunit=ud_elec_pos, iostat=IFAIL, file=filename, status='REPLACE', action='WRITE', access='STREAM')
        if (IFAIL /= 0) then
          print *, 'RUMDEED: Failed to open the electron position file.'
          return
        end if
        ! Write data
        do i = 1, nrPart
          species = particles_species(i)
          if (species == species_elec) then
            ! print*,'Start writing'
            write(unit=ud_elec_pos, iostat=IFAIL) particles_cur_pos(1,i), particles_cur_pos(2,i), particles_cur_pos(3,i), particles_nearest_dist(i)
            ! print*,'Stop writing'
          end if
        end do
        ! Close the file
        close(unit=ud_elec_pos, iostat=IFAIL, status='keep')
      end if
    end if
  end subroutine Sample_Elec_Position

  !-----------------------------------------------------------------------------
  ! Write out the positions
  ! Keyword arguments:
  ! step -- The current time step
  subroutine Write_Particle_Data(step)
    integer, intent(in) :: step
    integer             :: i, IFAIL, ud_part_data, ud_elec_data, ud_ion_data
    character(len=128)  :: filename
    double precision    :: cur_speed, cur_energy

    ! Write a data file containing position, velocity, acceleration, and emitter
    ! Writes one file for all particles, or one file for either electrons or ions, never two files
    if (write_particle_data_file .eqv. .true.) then
      write(filename, '(a14, i0, a3)') 'out/particles-', step, '.dt'

      ! Open the output file
      open(newunit=ud_part_data, iostat=IFAIL, file=filename, status='REPLACE', action='write')
      if (IFAIL /= 0) then
        print *, 'RUMDEED: Failed to open the particle data file.'
        return
      end if

      ! The first line in the file is the number of particles
      write(unit=ud_part_data, fmt='(i8)', iostat=IFAIL) nrPart

      ! All the other lines are data about the particles, with each particle on its
      ! own line.
      ! Position, Velocity, Acceleration
      do i = 1, nrPart
        write(unit=ud_part_data, fmt='(i8,ES12.4,ES12.4,ES12.4,i8,i8)', iostat=IFAIL) &
            & particles_id(i), particles_cur_pos(:,i)/length_scale, particles_emitter(i), particles_step(i)
      end do

      ! Close the file
      close(unit=ud_part_data, iostat=IFAIL, status='keep')
    else
      if (write_electron_data_file .eqv. .true.) then
        write(filename, '(a14, i0, a3)') 'out/electrons-', step, '.dt'

        ! Open the output file
        open(newunit=ud_elec_data, iostat=IFAIL, file=filename, status='REPLACE', action='write')
        if (IFAIL /= 0) then
          print *, 'RUMDEED: Failed to open the electron data file.'
          return
        end if

        ! The first line in the file is the number of particles
        write(unit=ud_elec_data, fmt='(i8)', iostat=IFAIL) nrElec

        ! All the other lines are data about the particles, with each particle on its
        ! own line.
        ! Position, Velocity, Acceleration
        do i = 1, nrPart
          if (particles_species(i) == species_elec) then
            write(unit=ud_elec_data, fmt='(i8,ES12.4,ES12.4,ES12.4,i8,i8)', iostat=IFAIL) &
            & particles_id(i), particles_cur_pos(:,i), particles_emitter(i), particles_step(i)
          end if
        end do

        ! Close the file
        close(unit=ud_elec_data, iostat=IFAIL, status='keep')
      end if

      if (write_ion_data_file .eqv. .true.) then
        write(filename, '(a9, i0, a3)') 'out/ions-', step, '.dt'

        ! Open the output file
        open(newunit=ud_ion_data, iostat=IFAIL, file=filename, status='REPLACE', action='write')
        if (IFAIL /= 0) then
          print *, 'RUMDEED: Failed to open the ion file.'
          return
        end if

        ! The first line in the file is the number of particles
        write(unit=ud_ion_data, fmt='(i8)', iostat=IFAIL) nrIon

        ! All the other lines are data about the particles, with each particle on its
        ! own line.
        ! Position, Velocity, Acceleration
        do i = 1, nrPart
          if (particles_species(i) == species_ion) then
            write(unit=ud_ion_data, fmt='(i8,ES12.4,ES12.4,ES12.4,i8,i8)', iostat=IFAIL) &
            & particles_id(i), particles_cur_pos(:,i), particles_emitter(i), particles_step(i)
          end if
        end do

        ! Close the file
        close(unit=ud_ion_data, iostat=IFAIL, status='keep')
      end if
    end if
  end subroutine Write_Particle_Data

  ! ----------------------------------------------------------------------------
  ! Record the life time of particles.
  ! The subroutine should be called before the particles_species array
  ! is compacted. This subroutine will also compact the particles_step array.
  subroutine record_lifetime(A, mask, k, m, step)
    integer, dimension(:), intent(inout) :: A
    logical, dimension(:), intent(in)    :: mask
    integer, intent(in)                  :: m, k, step
    integer                              :: i, j, lt, s

    j = k - 1
    do i = k, m
      if (mask(i) .eqv. .true.) then
        j = j + 1
        A(j) = A(i)
      else
        lt = step - A(i)
        if (lt <= 0) lt = 1
        if (lt > MAX_LIFE_TIME) lt = MAX_LIFE_TIME

        s = particles_species(i)

        ! Only record species that have a column in life_time (1:nrSpecies).
        if ((s >= 1) .and. (s <= nrSpecies)) then
          life_time(lt, s) = life_time(lt, s) + 1
        end if

      end if
    end do
  end subroutine record_lifetime


  ! ----------------------------------------------------------------------------
  ! Subroutines to compactify the arrays used to store data.
  ! The mask says which particles we should keep and which should be removed.
  ! It is .true. for particles that should be kept and .false. for particles
  ! that should be removed.
  !
  ! j is a write cursor that trails i (it only advances for kept particles),
  ! so each kept particle is copied backwards into the next free slot and
  ! removed particles are eliminated by never being copied. Everything below
  ! index k must be kept (k is the first dead index, or 1), so the loop can
  ! start there with j = k-1 survivors already in place.
  !
  ! All three variants used pack() before (except on Intel), but the manual
  ! in-place loop is 16-31x faster with nvfortran: pack allocates a full-size
  ! temporary for its result and copies everything back, while this loop
  ! writes nothing until the first hole. Benchmarked 2026-07-18 on 1e6
  ! particles, identical results.
  subroutine compact_array_2D_double(A, mask, k, m)
    double precision, dimension(:, :), intent(inout) :: A
    logical, dimension(:), intent(in)                :: mask
    integer, intent(in)                              :: m, k ! m = nrPart
    integer                                          :: i, j

    j = k - 1
    do i = k, m
      if (mask(i) .eqv. .true.) then
        j = j + 1
        A(:, j) = A(:, i)
      end if
    end do
  end subroutine compact_array_2D_double

  subroutine compact_array_1D_double(A, mask, k, m)
    double precision, dimension(:), intent(inout) :: A
    logical, dimension(:), intent(in)             :: mask
    integer, intent(in)                           :: m, k ! m = nrPart
    integer                                       :: i, j

    j = k - 1
    do i = k, m
      if (mask(i) .eqv. .true.) then
        j = j + 1
        A(j) = A(i)
      end if
    end do
  end subroutine compact_array_1D_double

  subroutine compact_array_1D_int(A, mask, k, m)
    integer, dimension(:), intent(inout) :: A
    logical, dimension(:), intent(in)    :: mask
    integer, intent(in)                  :: m, k ! m = nrPart
    integer                              :: i, j

    j = k - 1
    do i = k, m
      if (mask(i) .eqv. .true.) then
        j = j + 1
        A(j) = A(i)
      end if
    end do
  end subroutine compact_array_1D_int
end module mod_pair
