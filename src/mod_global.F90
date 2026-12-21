!-------------------------------------------!
! Module for global variables and constants !
! Kristinn Torfason                         !
! 07.05.15                                  !
!-------------------------------------------!

module mod_global
  implicit none

  !integer, parameter :: CHUNK_SIZE = 1000

  ! ----------------------------------------------------------------------------
  ! Define material parameters
  !
  character(len=*), parameter :: material = 'Vacuum' ! Material used
  double precision, parameter :: epsilon_r = 1.0d0 ! Relative permittivity
  double precision, parameter :: m_eeff = 1.0d0 ! Effective mass for electrons
  !double precision, parameter :: m_heff = 1.0d0 ! Effective mass for holes
  double precision, parameter :: m_ieff = 1.0d0 ! Effective mass for ions


  ! ----------------------------------------------------------------------------
  ! Define physical constants
  ! See http://physics.nist.gov/cuu/Constants/index.html
  ! Last updated 14.10.2023
  double precision, parameter :: pi = 3.141592653589793238462643383279502884197169399375105820974944592307816406286d0 ! Pi with 75 digits
  double precision, parameter :: h = 6.62607015d-34 ! Planck's constant, h (Js)
  double precision, parameter :: k_b = 1.380649d-23 ! Boltzmann constant (J/K)
  double precision, parameter :: c = 299792458.0d0 ! Speed of light (m/s)
  !double precision, parameter :: mu_0 = 4*pi * 1.0d-7 ! Vacuum permeability (H/m)
  double precision, parameter :: mu_0 = 1.25663706212d-6 ! Vacuum permeability (H/m) (N/A^2)
  double precision, parameter :: epsilon_0 = 1.0d0/(mu_0 * c**2) ! Vacuum permittivity (F/m)
  !double precision, parameter :: epsilon_0 = 8.854187817d-12 ! Farads / meters
  double precision, parameter :: epsilon = epsilon_r * epsilon_0 ! Permittivity
  double precision, parameter :: m_u = 1.66053906660d-27 ! Atomic mass unit (kg)
  double precision, parameter :: h_bar = h/(2.0d0*pi) ! Reduced Planck's constant, h/(2*pi) (Js)

  double precision, parameter :: m_0 = 9.1093837015d-31 ! Free electron mass (kg)
  !double precision, parameter :: m_e = m_eeff * m_0 ! m_e* Effective electron mass (kg)
  !double precision, parameter :: m_h = m_heff * m_0! m_h* Effective hole mass (kg)


  double precision, parameter :: q_0 = 1.602176634d-19 ! Elementary charge (C)
  double precision, parameter :: q_02 = q_0**2 ! Elementary charge squared (C)
  double precision, parameter :: r_0 = 1.0d0/(4.0d0*pi*epsilon_0)*(q_0**2/m_0*c**2) ! Classical electron radius (m)

  double precision, parameter :: T_ntp = 293.15d0 ! Normal temperature in Kelvin (NIST)
  double precision, parameter :: P_ntp = 101325.0d0 ! Normal pressure in Pa (NIST)

  ! Rydberg constants
  double precision, parameter :: R_inf = m_0*q_0**4/(8.0d0*epsilon_0**2*h**3*c) ! Rydberg constant (m^-1)
  double precision, parameter :: Ryd = h*c*R_inf/q_0 ! Rydberg energy (eV)

  ! N2
  double precision, parameter :: m_N2 = 28.0134d0*m_u ! Mass of N_2 molecule (kg)
  double precision, parameter :: m_N2p = m_N2 - m_0 ! Mass of N_2^+ ion (kg)
  double precision, parameter :: N_r = 0.185d-9 ! N2- radius
  double precision, parameter :: Z_i = 1.0d0 ! Charge of N2- ion
  double precision, parameter :: Z_i2 = Z_i**2 ! Charge of N2- ion squared
  double precision, parameter :: Z_c = 7.0d0 ! Nuclear core charge of nitrogen
!   double precision, parameter :: Z_eff = sqrt(Z_i*Z_c) ! Effective charge of N2- ion
!   double precision, parameter :: Z_eff2 = Z_eff**2 ! Effective charge of N2- ion squared
  double precision, parameter :: N_n = 2.0d0 ! Principal quantum number of nitrogen
!   double precision, parameter :: CS_RR_NUM = 2.105d-26*Ryd**2*(Z_eff**4) ! Numerator of Kramers cross section
!   double precision, parameter :: N_bind = Z_eff2 / N_n**2 * Ryd ! Nitrogen binding energy
  double precision, parameter :: N_bind = 15.581d0 ! Nitrogen binding energy (NIST)
  double precision, parameter :: Z_eff = sqrt(N_bind*N_n**2/Ryd) ! Effective charge of N2- ion
  double precision, parameter :: Z_eff2 = Z_eff**2 ! Effective charge of N2- ion squared

  ! ----------------------------------------------------------------------------
  ! Define scales used when reading and writing data
  double precision, parameter :: length_scale = 1.0d-9 ! Length scale (1 nanometer)
  double precision, parameter :: time_scale = 1.0d-12 ! Time scale (1 ps)
  double precision, parameter :: vel_scale = length_scale / time_scale ! Velocity scale (1 nm / 1 ps)
  double precision, parameter :: cur_scale = 1.0d0 ! Current scale (1 A)

  ! ----------------------------------------------------------------------------
  ! Plummer softening length for the Coulomb / image-charge 1/r**3 kernels.
  ! The pair and image-charge forces use r = sqrt(|diff|**2 + eps**2) so that
  ! 1/r**3 stays finite for (near-)coincident particles. This eps is a physical
  ! regularization length and is deliberately kept SEPARATE from the I/O
  ! length_scale above: they are unrelated quantities that happened to share a
  ! symbol. At the default 0.01 nm the softened force differs from pure
  ! Coulomb by <0.02% even at a 1 nm separation and is negligible beyond, so
  ! it is inert at the nanometre separations that matter in 10-100 nm devices
  ! while still guarding the division by zero. It replaces the old guard
  ! r = |diff| + length_scale**2, which added an area (1e-18 m**2) to a
  ! distance: dimensionally inconsistent and, numerically, no softening at
  ! all. Do not set eps to length_scale (1 nm): that suppresses the force by
  ! ~65% at a 1 nm separation. A compile-
  ! time parameter, not a namelist variable: it is read inside pure functions
  ! (e.g. Cyl_IC_Force, field_E_planar) and OpenMP default(none) / OpenACC
  ! kernels, where a runtime module variable would be illegal or need explicit
  ! data-scope clauses. To retune, edit this line and rebuild.
  double precision, parameter :: coulomb_softening = 0.01d-9 ! Coulomb/image-charge Plummer softening length (0.01 nm)


  ! ----------------------------------------------------------------------------
  ! Parameters for the surface integration using CUBA (see mod_cuba_integration).
  ! All of these can be overridden in the input file.
  integer, parameter :: cuba_method_suave = 1
  integer, parameter :: cuba_method_divonne = 2
  integer, parameter :: cuba_method_cuhre = 3
  integer            :: cuba_method = cuba_method_divonne ! Method to use

  ! The supply integrals are in units of electrons per time step, so the
  ! integration stops at an error of half an electron or 0.1% of the supply,
  ! whichever is larger.
  double precision   :: cuba_epsabs = 0.5d0  ! Requested absolute error
  double precision   :: cuba_epsrel = 1.0d-3 ! Requested relative error
  integer            :: cuba_maxeval = 5000000 ! Maximum number of integrand evaluations
  integer            :: cuba_mineval = 1000    ! Minimum number of integrand evaluations


  ! ----------------------------------------------------------------------------
  ! Define maximum size constants.
  ! These can be increased if needed.
  integer, parameter :: MAX_PARTICLES = 5000000 ! Maximum number of particles allowed in the system
  integer, parameter :: MAX_EMITTERS  = 1      ! Maximum number of emitters in the system
  integer, parameter :: MAX_SECTIONS  = 96*96    ! Maximum number of sections an emitter can have

  ! ----------------------------------------------------------------------------
  ! Define the particle species
  integer, parameter :: species_unkown    = 0 ! Unknown particle
  integer, parameter :: species_elec      = 1 ! Electron
  integer, parameter :: species_ion       = 2 ! Ion
  integer, parameter :: species_atom      = 3 ! Atom
  integer, parameter :: nrSpecies         = 3 ! 2 = Elec, Ion, or Atom


  ! ----------------------------------------------------------------------------
  ! Particle removal flags
  integer, parameter :: remove_unknown = 0
  integer, parameter :: remove_top     = 1
  integer, parameter :: remove_bot     = 2
  integer, parameter :: remove_recom   = 3
  integer, parameter :: remove_ion     = 4
  integer, parameter :: remove_life    = 5

  ! ----------------------------------------------------------------------------
  ! Ion emission
  integer, parameter :: ion_emitter = 2
  integer, parameter :: recom_emitter = 3
  integer, parameter :: atom_emitter = 4

  ! ----------------------------------------------------------------------------
  ! Electron data
  ! Position and velocity of particles. Fyrst dimension is x,y,z, second one is the number of the particle
  double precision, dimension(:, :), allocatable :: particles_cur_pos    ! Current position (1:3, 1:MAX_PARTICLES)
  double precision, dimension(:, :), allocatable :: particles_prev_pos   ! Previous position
  double precision, dimension(:, :), allocatable :: particles_last_col_pos ! Position of last collision
  double precision, dimension(:, :), allocatable :: particles_cur_vel    ! Current velocity
  double precision, dimension(:, :), allocatable :: particles_cur_accel  ! Current acceleration
  double precision, dimension(:, :), allocatable :: particles_prev_accel ! Previous acceleration
  double precision, dimension(:, :), allocatable :: particles_prev2_accel ! Previous acceleration
  double precision, dimension(:)   , allocatable :: particles_nearest_dist ! Distance from nearest particle
  integer         , dimension(:)   , allocatable :: particles_nearest_id ! ID of nearest particle

  ! Other information about particles, the dimension is the number of particles
  double precision, dimension(:)   , allocatable :: particles_charge     ! Charge
  integer         , dimension(:)   , allocatable :: particles_species    ! Type of particle
  double precision, dimension(:)   , allocatable :: particles_mass       ! Mass
  integer         , dimension(:)   , allocatable :: particles_step       ! Time step when the particle was created
  integer         , dimension(:)   , allocatable :: particles_emitter    ! The emitter the particle came from
  integer         , dimension(:)   , allocatable :: particles_section    ! The section of the emitter the particles came from
  integer         , dimension(:)   , allocatable :: particles_life       ! The time step when the particle should be removed from the system
  logical         , dimension(:)   , allocatable :: particles_mask       ! Mask array used to indicate which particles should be removed
                                                                         ! .true. means that the particle is active,
                                                                         ! .false. means it is inactive and should be removed
  logical         , dimension(:)   , allocatable :: particles_elec_mask  ! Remove flag for the particles
  logical         , dimension(:)   , allocatable :: particles_ion_mask   ! Remove flag for the particles
  logical         , dimension(:)   , allocatable :: particles_atom_mask  ! Remove flag for the particles
  integer         , dimension(:)   , allocatable :: particles_id         ! ID to track the particle

  ! Pointer arrays
  integer, dimension(:), pointer :: particles_elec_pointer ! From nrElec to nrPart
  integer, dimension(:), pointer :: particles_ion_pointer   ! From nrIon to nrPart
  integer, dimension(:), pointer :: particles_atom_pointer  ! From nrAtom to nrPart
  integer, dimension(:), pointer :: particles_inverse_pointer ! From nrPart to nrElec, nrIon, or nrAtom (inverse of the above)

  ! Collision data
  double precision, dimension(:), allocatable :: particles_cur_energy         ! Current kinetic energy of each particle
  double precision, dimension(:), allocatable :: particles_recom_cross_rad    ! Recombination cross section for electrons
  double precision, dimension(:), allocatable :: particles_ion_cross_sec      ! Ionization cross section for electrons
  double precision, dimension(:), allocatable :: particles_ion_cross_rad      ! Ionization cross section radius for electrons
  double precision, dimension(:), allocatable :: particles_tot_cross_sec      ! Total collision cross section for electrons

  ! Incremented by mod_pair whenever particles_charge / particles_mass change
  ! (adding, removing or compacting particles). The OpenACC code in mod_verlet
  ! compares it against the revision of its device copies, so the charge and
  ! mass uploads can be skipped on the (majority of) time steps where only the
  ! positions changed.
  integer :: particles_charge_rev = 0

  ! Cross Sections
  double precision, allocatable, target, dimension(:, :) :: N2_tot_cross ! Total cross section of N2
  double precision, allocatable, target, dimension(:, :) :: N2_ion_cross ! Ioniaztion cross section of N2


  ! ----------------------------------------------------------------------------
  ! Define storage arrays for emitters
  ! Fyrst dimension is x,y,z, second one is the number of the emitter
  double precision, dimension(:, :), allocatable :: emitters_pos         ! Position of the emitters (1:3, 1:MAX_EMITTERS)
  double precision, dimension(:, :), allocatable :: emitters_dim         ! Dimensions of the emitters
  double precision, dimension(:, :), allocatable :: emitters_ring        ! Outer radius, inner radius, thickness
  ! Dimension is the number of emitters
  integer,          dimension(:),    allocatable :: emitters_Type        ! The type of emitter
  integer,          dimension(:),    allocatable :: emitters_delay       ! The time step the emitters become active

  ! ----------------------------------------------------------------------------
  ! Define input parameters
  double precision :: V_d     ! Voltage over the gap
  double precision :: V_s     ! Voltage from the source
  double precision :: d       ! Gap spacing
  double precision :: E_z     ! Electric field in the y-direction (E_z = -V/d)
  !double precision :: E_zunit ! Unit electric field (E_zunit = -1/d) (See Ramo Current)

  double precision, dimension(1:3) :: box_dim ! Dimensions of the cell

  double precision :: time_step  ! Size of the time_step
  double precision :: time_step2 ! time_step squared
  integer :: atom_time_interval = 0 ! Time interval for atom movement; 0 (the default) disables two_time_step mode
  double precision :: atom_time_step ! Size of the time_step for atom movement
  double precision :: atom_interval2 ! atom_time_step squared

  integer          :: steps      ! Number of time steps in the simulation

  integer          :: collision_mode = 0 ! Type of collision
  integer          :: collision_delay = 0 ! Type of ion collision
  double precision :: ion_atom_ratio = 0.0d0 ! Ratio of ions to atoms
  integer          :: ion_life_time = 100000000 ! Lifetime of ions

  double precision :: T_temp = T_ntp ! Temperature in Kelvin
  double precision :: P_abs = 1.0d0  ! Pressure as fraction of P_ntp
  double precision :: n_d = P_ntp/(k_b*T_ntp) ! Density of N2

  double precision :: R_s = 0.0d0 ! Series resistor

  ! Parallel
  double precision :: R_p = 7500.0d0 ! Ohm, parallel resistor
  double precision :: L_p = 1.04d-9  ! Henry, parallel inductor
  double precision :: C_p = 0.53d-17 ! Farad, parallel capacitor


  ! ----------------------------------------------------------------------------
  ! Define run time variables
  integer :: nrPart ! Number of particles in the system (nrPart = nrElec + nrIon + nrFixedPart)
  integer :: nrElec ! Number of electrons in the system
  integer :: nrIon ! Number of ion's in the system
  integer :: nrAtom ! Number of atoms in the system
  integer :: nrElecIon
  integer :: nrEmit ! Number of emitters in the system
  integer :: nrID   ! Number for the current id

  integer :: nrPart_remove_top
  integer :: nrPart_remove_bot
  integer :: nrPart_remove_recom
  integer :: nrPart_remove_ion
  integer :: nrPart_remove_life

  integer :: nrElec_remove_top
  integer :: nrElec_remove_bot
  integer :: nrElec_remove_recom
  integer :: nrElec_remove_ion

  integer :: nrIon_remove_top
  integer :: nrIon_remove_bot
  integer :: nrIon_remove_recom
  integer :: nrIon_remove_life

  integer :: nrAtom_remove_ion

  integer :: nrPart_remove ! Number of particles to be removed
  integer :: nrElec_remove ! Number of electrons to be removed
  integer :: nrIon_remove ! Number of ion's to be removed
  integer :: nrAtom_remove ! Number of atoms to be removed

  ! Number of particles Add_Particle refused because the system was full
  ! (nrPart at MAX_PARTICLES). Reported at the end of the run.
  integer :: nrPart_dropped

  ! Counters for the diagnostics that fire on the hot paths (per particle or
  ! per integrand evaluation). Printing them where they happen floods stdout --
  ! the Fowler-Nordheim one produced 2.6 million messages (7.8 million lines) in
  ! a 10 step run -- so they are
  ! only counted here and reported once, at the end of the run, in main.F90.
  integer(kind=8) :: nrSection_clamped    ! Section index clamped to 1:MAX_SECTIONS by Add_Particle
  integer(kind=8) :: nrEmit_index_invalid ! Emitter index outside 1:MAX_EMITTERS in Mark_Particles_Remove
  integer(kind=8) :: nrFN_l_clamped       ! Fowler-Nordheim l > 1 clamped to 1 in t_y/v_y
  ! 1 once the first l > 1 clamp error was printed live (the t_y/v_y clamp sites in the emission
  ! modules), else 0. An integer, not a logical: ifx 2026.1 miscompiles ATOMIC CAPTURE on a
  ! LOGICAL (the captured value is wrong even on one thread).
  integer          :: fn_l_clamp_printed = 0
  integer(kind=8) :: nrWork_emit_type_unknown ! Work function asked for an unknown emitter type

  integer, dimension(:), allocatable :: nrElec_remove_top_emit


  ! ----------------------------------------------------------------------------
  ! Emitter types
  integer, parameter :: EMIT_UNKNOWN         = 0
  integer, parameter :: EMIT_CIRCLE          = 1
  integer, parameter :: EMIT_RECTANGLE       = 2
  integer, parameter :: EMIT_RECTANGLE_SPOTS = 3
  integer, parameter :: EMIT_RING            = 4


  double precision, dimension(:), allocatable :: ramo_current
  double precision, dimension(:, :), allocatable :: ramo_current_emit

  double precision                 :: avg_mob ! Average mobility
  double precision, dimension(1:3) :: avg_part_vel ! Average particle speed
  double precision, dimension(1:3) :: avg_elec_vel ! Average electron speed
  double precision, dimension(1:3) :: avg_ion_vel  ! Average ion speed

  double precision :: cur_time ! This is updated in the main loop, given in ps
  integer, parameter :: MAX_LIFE_TIME = 1000
  integer, dimension(:, :), allocatable :: life_time

  ! ----------------------------------------------------------------------------
  ! Emission models
  integer, parameter :: EMISSION_TEST              = 0 ! Unit and integration tests
  integer, parameter :: EMISSION_PHOTO             = 1 ! Planar photo emission
  integer, parameter :: EMISSION_FIELD             = 2 ! Planar field emission
  integer, parameter :: EMISSION_TIP               = 3 ! Field emission from a hyperboloid tip
  integer, parameter :: EMISSION_THERMIONIC        = 4 ! Thermionic emission
  integer, parameter :: EMISSION_FIELD_2D_2DEG_C   = 5 ! Field emission from 2D material
  integer, parameter :: EMISSION_FIELD_2D_2DEG_NC  = 6 ! Field emission from 2D material
  integer, parameter :: EMISSION_FIELD_2D_DIRAC_C  = 7 ! Field emission from 2D material
  integer, parameter :: EMISSION_FIELD_2D_DIRAC_NC = 8 ! Field emission from 2D material
  integer, parameter :: EMISSION_FIELD_THERMO      = 9 ! Planar Field + Thermionic emission
  integer, parameter :: EMISSION_FIELD_V2          = 10 ! Development emission
  integer, parameter :: EMISSION_FIELD_CYL_TIP     = 11 ! Field emission from a cylindrical tip
  integer, parameter :: EMISSION_FIELD_TORUS       = 12 ! Field emission from a torus
  integer, parameter :: EMISSION_MANUAL            = 999 ! Manual placement of electrons for testing/debuging

  integer            :: EMISSION_MODE           ! Parameter that defines the emission mode

  ! ----------------------------------------------------------------------------
  ! Parameters for image charge
  ! image_charge: Use image Charge or not.
  !               It is checked in mod_verlet in Force_Image_Charge_v2 to decide if
  !               to include image charge partners or not.
  !               It is also checked in mod_field_emission to check if to use the
  !               image charge approximations for the Fowler-Nordheim equation
  ! N_ic_max: How many image charge partners to use in the calulations.
  !           N_ic_max = 0 means use 1 image charge partners.
  !           N_ic_max = 1 means use 5 image charge partners.
  !           See the function Force_Image_Charge_v2 in mod_verlet for details.
  logical           :: image_charge = .true.
  integer           :: N_ic_max = 0

  ! ----------------------------------------------------------------------------
  ! mh_batch: Run the Metropolis-Hastings chains of the field emission
  ! (mod_field_emission_v2) in lockstep, evaluating the surface field for all
  ! chains in one batch per jump (see Calc_Field_at_Batch in mod_verlet).
  ! This is much faster, especially with OpenACC GPU offload (set it to
  ! .true. in the input file for GPU runs), but all chains see the particle
  ! configuration from the start of the time step: electrons emitted within
  ! the current step do not affect the remaining chains, unlike the serial
  ! algorithm where each chain sees the electrons added before it. The two
  ! settings agree statistically, but not run for run, so the default is
  ! .false.: existing input files keep the serial sampling behaviour (and
  ! bit-identical results) they had before the batch algorithm was added.
  logical           :: mh_batch = .false.

  ! ----------------------------------------------------------------------------
  ! Define constants
  ! The constant in front of Coulomb's law, often called k
  double precision, parameter :: div_fac_c = 1.0d0/(4.0d0*pi*epsilon_0*epsilon_r) ! 1/(4*pi*epsilon_0*epsilon_r)

  ! ----------------------------------------------------------------------------
  ! Planes where to record information about particles when they pass through
  integer                                     :: planes_N = 10
  integer, parameter                          :: planes_N_max = 10
  ! Given in length_scale (nm); scaled to meters once in Read_Input_Variables.
  double precision, dimension(1:planes_N_max) :: planes_z = &
                    & (/ 5.0d0, 10.0d0, 25.0d0, 50.0d0, 75.0d0, 100.0d0, 125.0d0, 250.0d0, 500.0d0, 750.0d0 /)
  integer, dimension(1:planes_N_max)          :: planes_ud


  ! ----------------------------------------------------------------------------
  ! Parameters for random number generators
  !integer                                            :: SEED = 2815
  integer, allocatable :: my_seed(:)

  ! ----------------------------------------------------------------------------
  ! Other stuff
  logical            :: write_ramo_sec = .false. ! Write out the ramo current for each section.
  logical            :: write_position_file = .false. ! Write data to the particle position information.
  logical            :: write_recombination_file = .false.
  logical            :: write_particle_data_file = .false.
  logical            :: write_electron_data_file = .false.
  logical            :: write_ion_data_file = .false.
  logical            :: sample_atom_file = .false.
  integer            :: sample_atom_rate = 500
  logical            :: sample_elec_file = .false.
  integer            :: sample_elec_rate = 500

  logical :: two_time_step = .false.

  ! Laplace solver
  logical            :: use_polarso = .false., write_field_files = .false.
  double precision, dimension(3) :: polarso_dim, polarso_pos
  real(kind=8) :: polarso_padding, polarso_step


  ! ----------------------------------------------------------------------------
  ! unit descriptors for data files (text files)
  integer :: ud_pos ! Position file
  integer :: ud_emit ! File for emitted electrons and ion's
  integer :: ud_absorb ! File for absorbed electrons and ion's
  integer :: ud_absorb_top ! File for absorbed electrons and ion's
  integer :: ud_absorb_bot ! File for absorbed electrons and ion's
  integer :: ud_absorb_recom ! File for absorbed electrons and ions during recombination
  integer :: ud_absorb_life ! File for ions removed when their lifetime expired
  integer :: ud_ramo ! File for the Ramo current
  integer :: ud_volt ! Voltage in the system
  integer :: ud_debug ! File for debuging and testing
  integer :: ud_field ! File for surface field
  integer :: ud_laplace_average_field
  integer :: ud_grid
  integer :: ud_coll ! Collisions
  integer :: ud_integrand ! Information about the surface integration
  integer :: ud_mh ! Information about MH
  integer :: ud_gauss

  ! unit descriptors for data files (binary files)
  integer :: ud_ramo_sec ! File for the ramo current broken down into emitters and sections
  integer :: ud_ionization_data
  integer :: ud_recombination_data

  ! Emission density (binary files)
  integer :: ud_density_emit
  integer :: ud_density_emit_elec
  integer :: ud_density_emit_ion
  integer :: ud_density_emit_atom

  ! Absorption density (binary files)
  integer :: ud_density_absorb_top
  integer :: ud_density_absorb_bot
  integer :: ud_density_absorb_recom

  !-----------------------------------------------------------------------------
  ! Nodal Analysis
  !!double precision, dimension(1:5) :: V_cur, V_prev ! Voltage and branch currents for the nodal analysis

  !-----------------------------------------------------------------------------
  ! Other
  ! VOLATILE because it is written inside a signal handler and polled in the
  ! main loop; without it an optimizing compiler may hoist the poll out of the
  ! loop and the run would never stop on the signal.
  logical, volatile  :: cought_stop_signal = .false. ! If true we stop the main loop

  ! Signal numbers are an ABI property, not a compiler one. SIGINT is 2 on
  ! every Linux ABI, but SIGUSR1 is 10 only on the asm-generic ABIs; the
  ! alpha/arm64/mips/parisc/powerpc/sparc headers define it as 30, so a
  ! hardcoded 10 means slurm's preemption signal is simply never caught on
  ! those machines (aarch64 included). Unknown architectures keep the old
  ! asm-generic value rather than failing the build.
  integer, parameter :: SIGINT = 2 ! Interrupt signal (Ctrl+C)
#if defined(__alpha__) || defined(__aarch64__) || defined(__mips__) || defined(__hppa__) || defined(__powerpc__) || defined(__sparc__)
  integer, parameter :: SIGUSR1 = 30 ! User signal 1 (alpha/arm64/mips/pa-risc/ppc/sparc), used by slurm to stop the simulation
#else
  integer, parameter :: SIGUSR1 = 10 ! User signal 1 (asm-generic ABIs: x86/x86_64/arm/riscv/m68k/loongarch), used by slurm to stop the simulation
#endif
  integer            :: nthreads ! Number of OpenMP threads

  ! Units tests
  double precision, parameter :: tolerance_rel = 0.02d0 ! 2% relative error tolerance
  double precision, parameter :: tolerance_abs = 1.0d-6 ! absolute error tolerance


  ! ----------------------------------------------------------------------------
  ! Define namelist for the input file
  ! These variables are read for the input file.
  namelist /input/ V_s, box_dim, time_step, atom_time_interval, steps, &
                   nrEmit, emitters_pos, emitters_dim, &
                   emitters_type, emitters_delay, emission_mode, &
                   image_charge, N_ic_max, &
                   collision_mode, collision_delay, ion_atom_ratio, T_temp, P_abs, &
                   write_ramo_sec, write_position_file, &
                   write_recombination_file, write_particle_data_file, &
                   write_electron_data_file, write_ion_data_file, &
                   sample_atom_file, sample_atom_rate, &
                   sample_elec_file, sample_elec_rate, &
                   R_s, R_p, L_p, C_p, ion_life_time, &
                   planes_N, planes_z, mh_batch, &
                   cuba_method, cuba_epsabs, cuba_epsrel, &
                   cuba_mineval, cuba_maxeval

  ! ----------------------------------------------------------------------------
  ! Procedure interfaces and pointers
  ! These are subroutines/functions that change depending on the type of
  ! emission / geometry used.
  interface
    subroutine Check_Boundary(i)
      integer, intent(in) :: i
    end subroutine Check_Boundary

    function Electric_Field(pos_xyz, org_pos, is_surface) result(field_E)
      double precision, dimension(1:3), intent(in)           :: pos_xyz
      double precision, dimension(1:3), intent(in), optional :: org_pos
      logical, intent(in), optional                          :: is_surface
      double precision, dimension(1:3)                       :: field_E
    end function Electric_Field

    subroutine Do_Emission(step)
      integer, intent(in) :: step
    end subroutine Do_Emission

    function Image_Charge_effect(pos_1, pos_2)
      double precision, dimension(1:3)             :: Image_Charge_effect
      double precision, dimension(1:3), intent(in) :: pos_1, pos_2 ! Image charge effects of pos_2 on pos_1
    end function Image_Charge_effect

    ! Image charge effect of particle idx_2 on pos_1, served from a
    ! per-particle cache built by Image_Charge_Prepare. The kd-tree
    ! geometries interpolate the image charges of a source particle from
    ! tabulated data; that interpolation depends only on the source
    ! particle, so the N^2 pair loops call Image_Charge_Prepare once and
    ! then look the source up by index instead of interpolating per pair.
    ! The cache is only valid as long as the particles do not move: the
    ! pair loops build it and consume it within one call.
    function Image_Charge_effect_idx(pos_1, idx_2)
      double precision, dimension(1:3)             :: Image_Charge_effect_idx
      double precision, dimension(1:3), intent(in) :: pos_1
      integer, intent(in)                          :: idx_2 ! Index of the source particle
    end function Image_Charge_effect_idx

    subroutine Image_Charge_Prepare()
    end subroutine Image_Charge_Prepare

   function E_zunit(pos)
      double precision, dimension(1:3), intent(in) :: pos
      double precision, dimension(1:3)             :: E_zunit
   end function E_zunit

   function Get_Emission_Velocity()
      double precision, dimension(1:3) :: Get_Emission_Velocity
    end function Get_Emission_Velocity

    function Get_Photo_Emission_Energy()
      double precision                 :: Get_Photo_Emission_Energy
    end function Get_Photo_Emission_Energy
  end interface

  ! Pointers
  procedure(Check_Boundary), pointer            :: ptr_Check_Boundary => null()
  procedure(Electric_Field), pointer            :: ptr_field_E => null()
  procedure(Do_Emission), pointer               :: ptr_Do_Emission => null()
  procedure(Image_Charge_effect), pointer       :: ptr_Image_Charge_effect => null()
  procedure(Image_Charge_effect_idx), pointer   :: ptr_Image_Charge_effect_idx => null()
  procedure(Image_Charge_Prepare), pointer      :: ptr_Image_Charge_Prepare => null()
  procedure(E_zunit), pointer                   :: ptr_E_zunit => null()
  procedure(Get_Emission_Velocity), pointer     :: ptr_Get_Emission_Velocity => null()
  procedure(Get_Photo_Emission_Energy), pointer :: ptr_Get_Photo_Emission_Energy => null()

contains

  ! ----------------------------------------------------------------------------
  ! Count one Fowler-Nordheim l > 1 clamp (the t_y clamp sites in the emission
  ! modules) and return .true. only for the first clamp of the run, so the
  ! caller prints that one live; main.F90 reports the total at the end.
  ! The atomic capture lets exactly one thread see the flag as .false.
  logical function FN_l_Clamp_First()
    integer :: was_printed

    !$OMP ATOMIC UPDATE
    nrFN_l_clamped = nrFN_l_clamped + 1

    !$OMP ATOMIC CAPTURE
    was_printed = fn_l_clamp_printed
    fn_l_clamp_printed = 1
    !$OMP END ATOMIC

    FN_l_Clamp_First = (was_printed == 0)
  end function FN_l_Clamp_First

  ! Flush all files to disk
  subroutine Flush_Data()
   flush(ud_pos)
   flush(ud_emit)
   flush(ud_absorb)
   flush(ud_absorb_top)
   flush(ud_absorb_bot)
   flush(ud_ramo)
   flush(ud_volt)
   flush(ud_debug)
   flush(ud_field)
   flush(ud_laplace_average_field)
   flush(ud_grid)
   flush(ud_coll)
   flush(ud_integrand)
   flush(ud_mh)
   flush(ud_ramo_sec)

   flush(ud_density_emit)

   flush(ud_density_absorb_top)
   flush(ud_density_absorb_bot)
  end subroutine Flush_Data

  ! Check if a number is infinite.
  logical function isinf(a)
    use, intrinsic :: ieee_arithmetic
    double precision, intent(in) :: a

    ! A value is infinite if it is neither finite nor NaN.
    isinf = (.not. ieee_is_finite(a)) .and. (.not. ieee_is_nan(a))
  end function isinf

! PGI compiler does not have is isnan function
#if defined(__PGI)
  logical function isnan(x)
    use ieee_arithmetic
    double precision, intent(in) :: x

    isnan = ieee_is_nan(x)
  end function isnan
#endif

! So far the PGI compiler (v. 18.4) has not implemented the NORM2 function
! from the Fortran 2008 Standard
#if defined(__PGI)
  pure double precision function norm2(a)
    double precision, dimension(:), intent(in) :: a
    ! integer                                    :: i

    norm2 = sqrt(sum(a**2))

    ! norm2 = 0.0d0
    ! do i = lbound(a, dim=1), ubound(a, dim=1)
    !   norm2 = norm2 + a(i)**2
    ! end do
    ! norm2 = sqrt(norm2)
  end function norm2
#endif

! "The Box–Muller transform, by George Edward Pelham Box and Mervin Edgar Muller,
! is a pseudo-random number sampling method for generating pairs of independent,
! standard, normally distributed (zero expectation, unit variance) random numbers,
! given a source of uniformly distributed random numbers."
! See https://en.wikipedia.org/wiki/Box%E2%80%93Muller_transform
! We use the polar form version here see:
! https://en.wikipedia.org/wiki/Marsaglia_polar_method
function box_muller(mean, std)
  double precision, dimension(1:2)             :: box_muller
  double precision, dimension(1:2), intent(in) :: mean, std
  double precision                             :: w
  double precision, dimension(1:2)             :: x, y

  do
   call random_number(x)

   x = 2.0d0*x - 1.0d0
   w = x(1)**2 + x(2)**2

   if ((w < 1.0d0) .and. (w > 0.0d0)) exit
  end do

  y = x*sqrt( (-2.0d0 * log( w ) ) / w )
  box_muller = y*std + mean
end function box_muller

! Random poission variable with mean lambda.
! See
! https://en.wikipedia.org/wiki/Poisson_distribution#Generating_Poisson-distributed_random_variables
integer function Rand_Poisson(lambda)
double precision, intent(in) :: lambda
double precision             :: lambda_left, p, u
integer                      :: k
double precision, parameter  :: Poisson_Step = 500.0d0

lambda_left = lambda
k = 0
p = 1.0d0

do while (p >= 1.0d0)
  k = k + 1
  call random_number(u)
  p = p*u
  do while ((p < 1.0d0) .and. (lambda_left > 0.0d0))
   if (lambda_left > Poisson_Step) then
     p = p * exp(Poisson_Step)
     lambda_left = lambda_left - Poisson_Step
   else
      p = p * exp(lambda_left)
      lambda_left = 0.0d0
    end if
  end do
end do

Rand_Poisson = k - 1

! From Wikipedia
! algorithm poisson random number (Junhao, based on Knuth):
!   init:
!        Let λLeft ← λ, k ← 0 and p ← 1.
!   do:
!        k ← k + 1.
!        Generate uniform random number u in (0,1) and let p ← p × u.
!        while p < 1 and λLeft > 0:
!             if λLeft > STEP:
!                  p ← p × exp(STEP)
!                  λLeft ← λLeft - STEP
!             else:
!                  p ← p × exp(λLeft)
!                  λLeft ← 0
!   while p > 1.
!   return k − 1.
end function Rand_Poisson

    ! ----------------------------------------------------------------------------
    ! A function that does a binary search of the list for the value.
    ! It will return the index to the nearest value. The optional arguments
    ! i1 and i2 will be the two elements that the value falls between in the list.
integer function BinarySearch(list, value, i1, i2)
   double precision, dimension(:), target, intent(in) :: list
   double precision, intent(in)               :: value
   integer, intent(out), optional             :: i1, i2
   integer                                    :: first, last, mid

   ! Get the upper and lower bounds of the list
   first = lbound(list, 1)
   last = ubound(list, 1)

   ! Degenerate list (0 or 1 elements): nothing to narrow down
   if ((last - first) < 1) then
      if (present(i1)) i1 = first
      if (present(i2)) i2 = last
      BinarySearch = first
      return
   end if

   do
   ! Check if we have narrowed down our list to two elements
   if ((last - first) == 1) then
      ! We found the two elements that our value is between
      exit
   end if

   ! Search the list by cutting it in half
   mid = (first + last) / 2
   if (list(mid) > value) then
      last = mid
   else
      first = mid
   end if
   end do

   if (present(i1)) i1 = first
   if (present(i2)) i2 = last

   ! Return the index that is nearest to the value
   if (abs(list(first) - value) < abs(list(last) - value)) then
   BinarySearch = first
   else
   BinarySearch = last
   end if

end function BinarySearch


!***********************************************************************************************************************************
!  M55INV  -  Compute the inverse of a 5x5 matrix.
!
!  A       = input 5x5 matrix to be inverted
!  AINV    = output 5x5 inverse of matrix A
!  OK_FLAG = (output) .TRUE. if the input matrix could be inverted, and .FALSE. if the input matrix is singular.
! http://www.davidgsimpson.com/software.html
!***********************************************************************************************************************************

      subroutine M55INV (A, AINV, OK_FLAG)

      implicit none

      double precision, dimension(5,5), intent(in)  :: A
      double precision, dimension(5,5), intent(out) :: AINV
      logical, intent(out) :: OK_FLAG

      double precision, parameter :: EPS = 1.0D-10
      double precision :: DET, A11, A12, A13, A14, A15, A21, A22, A23, A24, &
         A25, A31, A32, A33, A34, A35, A41, A42, A43, A44, A45,   &
         A51, A52, A53, A54, A55
      double precision, dimension(5,5) :: COFACTOR


      A11=A(1,1); A12=A(1,2); A13=A(1,3); A14=A(1,4); A15=A(1,5)
      A21=A(2,1); A22=A(2,2); A23=A(2,3); A24=A(2,4); A25=A(2,5)
      A31=A(3,1); A32=A(3,2); A33=A(3,3); A34=A(3,4); A35=A(3,5)
      A41=A(4,1); A42=A(4,2); A43=A(4,3); A44=A(4,4); A45=A(4,5)
      A51=A(5,1); A52=A(5,2); A53=A(5,3); A54=A(5,4); A55=A(5,5)

      DET = A15*A24*A33*A42*A51-A14*A25*A33*A42*A51-A15*A23*A34*A42*A51+    &
         A13*A25*A34*A42*A51+A14*A23*A35*A42*A51-A13*A24*A35*A42*A51-       &
         A15*A24*A32*A43*A51+A14*A25*A32*A43*A51+A15*A22*A34*A43*A51-       &
         A12*A25*A34*A43*A51-A14*A22*A35*A43*A51+A12*A24*A35*A43*A51+       &
         A15*A23*A32*A44*A51-A13*A25*A32*A44*A51-A15*A22*A33*A44*A51+       &
         A12*A25*A33*A44*A51+A13*A22*A35*A44*A51-A12*A23*A35*A44*A51-       &
         A14*A23*A32*A45*A51+A13*A24*A32*A45*A51+A14*A22*A33*A45*A51-       &
         A12*A24*A33*A45*A51-A13*A22*A34*A45*A51+A12*A23*A34*A45*A51-       &
         A15*A24*A33*A41*A52+A14*A25*A33*A41*A52+A15*A23*A34*A41*A52-       &
         A13*A25*A34*A41*A52-A14*A23*A35*A41*A52+A13*A24*A35*A41*A52+       &
         A15*A24*A31*A43*A52-A14*A25*A31*A43*A52-A15*A21*A34*A43*A52+       &
         A11*A25*A34*A43*A52+A14*A21*A35*A43*A52-A11*A24*A35*A43*A52-       &
         A15*A23*A31*A44*A52+A13*A25*A31*A44*A52+A15*A21*A33*A44*A52-       &
         A11*A25*A33*A44*A52-A13*A21*A35*A44*A52+A11*A23*A35*A44*A52+       &
         A14*A23*A31*A45*A52-A13*A24*A31*A45*A52-A14*A21*A33*A45*A52+       &
         A11*A24*A33*A45*A52+A13*A21*A34*A45*A52-A11*A23*A34*A45*A52+       &
         A15*A24*A32*A41*A53-A14*A25*A32*A41*A53-A15*A22*A34*A41*A53+       &
         A12*A25*A34*A41*A53+A14*A22*A35*A41*A53-A12*A24*A35*A41*A53-       &
         A15*A24*A31*A42*A53+A14*A25*A31*A42*A53+A15*A21*A34*A42*A53-       &
         A11*A25*A34*A42*A53-A14*A21*A35*A42*A53+A11*A24*A35*A42*A53+       &
         A15*A22*A31*A44*A53-A12*A25*A31*A44*A53-A15*A21*A32*A44*A53+       &
         A11*A25*A32*A44*A53+A12*A21*A35*A44*A53-A11*A22*A35*A44*A53-       &
         A14*A22*A31*A45*A53+A12*A24*A31*A45*A53+A14*A21*A32*A45*A53-       &
         A11*A24*A32*A45*A53-A12*A21*A34*A45*A53+A11*A22*A34*A45*A53-       &
         A15*A23*A32*A41*A54+A13*A25*A32*A41*A54+A15*A22*A33*A41*A54-       &
         A12*A25*A33*A41*A54-A13*A22*A35*A41*A54+A12*A23*A35*A41*A54+       &
         A15*A23*A31*A42*A54-A13*A25*A31*A42*A54-A15*A21*A33*A42*A54+       &
         A11*A25*A33*A42*A54+A13*A21*A35*A42*A54-A11*A23*A35*A42*A54-       &
         A15*A22*A31*A43*A54+A12*A25*A31*A43*A54+A15*A21*A32*A43*A54-       &
         A11*A25*A32*A43*A54-A12*A21*A35*A43*A54+A11*A22*A35*A43*A54+       &
         A13*A22*A31*A45*A54-A12*A23*A31*A45*A54-A13*A21*A32*A45*A54+       &
         A11*A23*A32*A45*A54+A12*A21*A33*A45*A54-A11*A22*A33*A45*A54+       &
         A14*A23*A32*A41*A55-A13*A24*A32*A41*A55-A14*A22*A33*A41*A55+       &
         A12*A24*A33*A41*A55+A13*A22*A34*A41*A55-A12*A23*A34*A41*A55-       &
         A14*A23*A31*A42*A55+A13*A24*A31*A42*A55+A14*A21*A33*A42*A55-       &
         A11*A24*A33*A42*A55-A13*A21*A34*A42*A55+A11*A23*A34*A42*A55+       &
         A14*A22*A31*A43*A55-A12*A24*A31*A43*A55-A14*A21*A32*A43*A55+       &
         A11*A24*A32*A43*A55+A12*A21*A34*A43*A55-A11*A22*A34*A43*A55-       &
         A13*A22*A31*A44*A55+A12*A23*A31*A44*A55+A13*A21*A32*A44*A55-       &
         A11*A23*A32*A44*A55-A12*A21*A33*A44*A55+A11*A22*A33*A44*A55

      if (ABS(DET) <= EPS) then
         AINV = 0.0D0
         OK_FLAG = .false.
         return
      end if

      COFACTOR(1,1) = A25*A34*A43*A52-A24*A35*A43*A52-A25*A33*A44*A52+      &
         A23*A35*A44*A52+A24*A33*A45*A52-A23*A34*A45*A52-A25*A34*A42*A53+   &
         A24*A35*A42*A53+A25*A32*A44*A53-A22*A35*A44*A53-A24*A32*A45*A53+   &
         A22*A34*A45*A53+A25*A33*A42*A54-A23*A35*A42*A54-A25*A32*A43*A54+   &
         A22*A35*A43*A54+A23*A32*A45*A54-A22*A33*A45*A54-A24*A33*A42*A55+   &
         A23*A34*A42*A55+A24*A32*A43*A55-A22*A34*A43*A55-A23*A32*A44*A55+   &
         A22*A33*A44*A55

      COFACTOR(2,1) = -A15*A34*A43*A52+A14*A35*A43*A52+A15*A33*A44*A52-     &
         A13*A35*A44*A52-A14*A33*A45*A52+A13*A34*A45*A52+A15*A34*A42*A53-   &
         A14*A35*A42*A53-A15*A32*A44*A53+A12*A35*A44*A53+A14*A32*A45*A53-   &
         A12*A34*A45*A53-A15*A33*A42*A54+A13*A35*A42*A54+A15*A32*A43*A54-   &
         A12*A35*A43*A54-A13*A32*A45*A54+A12*A33*A45*A54+A14*A33*A42*A55-   &
         A13*A34*A42*A55-A14*A32*A43*A55+A12*A34*A43*A55+A13*A32*A44*A55-   &
         A12*A33*A44*A55

      COFACTOR(3,1) = A15*A24*A43*A52-A14*A25*A43*A52-A15*A23*A44*A52+      &
         A13*A25*A44*A52+A14*A23*A45*A52-A13*A24*A45*A52-A15*A24*A42*A53+   &
         A14*A25*A42*A53+A15*A22*A44*A53-A12*A25*A44*A53-A14*A22*A45*A53+   &
         A12*A24*A45*A53+A15*A23*A42*A54-A13*A25*A42*A54-A15*A22*A43*A54+   &
         A12*A25*A43*A54+A13*A22*A45*A54-A12*A23*A45*A54-A14*A23*A42*A55+   &
         A13*A24*A42*A55+A14*A22*A43*A55-A12*A24*A43*A55-A13*A22*A44*A55+   &
         A12*A23*A44*A55

      COFACTOR(4,1) = -A15*A24*A33*A52+A14*A25*A33*A52+A15*A23*A34*A52-     &
         A13*A25*A34*A52-A14*A23*A35*A52+A13*A24*A35*A52+A15*A24*A32*A53-   &
         A14*A25*A32*A53-A15*A22*A34*A53+A12*A25*A34*A53+A14*A22*A35*A53-   &
         A12*A24*A35*A53-A15*A23*A32*A54+A13*A25*A32*A54+A15*A22*A33*A54-   &
         A12*A25*A33*A54-A13*A22*A35*A54+A12*A23*A35*A54+A14*A23*A32*A55-   &
         A13*A24*A32*A55-A14*A22*A33*A55+A12*A24*A33*A55+A13*A22*A34*A55-   &
         A12*A23*A34*A55

      COFACTOR(5,1) = A15*A24*A33*A42-A14*A25*A33*A42-A15*A23*A34*A42+      &
         A13*A25*A34*A42+A14*A23*A35*A42-A13*A24*A35*A42-A15*A24*A32*A43+   &
         A14*A25*A32*A43+A15*A22*A34*A43-A12*A25*A34*A43-A14*A22*A35*A43+   &
         A12*A24*A35*A43+A15*A23*A32*A44-A13*A25*A32*A44-A15*A22*A33*A44+   &
         A12*A25*A33*A44+A13*A22*A35*A44-A12*A23*A35*A44-A14*A23*A32*A45+   &
         A13*A24*A32*A45+A14*A22*A33*A45-A12*A24*A33*A45-A13*A22*A34*A45+   &
         A12*A23*A34*A45

      COFACTOR(1,2) = -A25*A34*A43*A51+A24*A35*A43*A51+A25*A33*A44*A51-     &
         A23*A35*A44*A51-A24*A33*A45*A51+A23*A34*A45*A51+A25*A34*A41*A53-   &
         A24*A35*A41*A53-A25*A31*A44*A53+A21*A35*A44*A53+A24*A31*A45*A53-   &
         A21*A34*A45*A53-A25*A33*A41*A54+A23*A35*A41*A54+A25*A31*A43*A54-   &
         A21*A35*A43*A54-A23*A31*A45*A54+A21*A33*A45*A54+A24*A33*A41*A55-   &
         A23*A34*A41*A55-A24*A31*A43*A55+A21*A34*A43*A55+A23*A31*A44*A55-   &
         A21*A33*A44*A55

      COFACTOR(2,2) = A15*A34*A43*A51-A14*A35*A43*A51-A15*A33*A44*A51+      &
         A13*A35*A44*A51+A14*A33*A45*A51-A13*A34*A45*A51-A15*A34*A41*A53+   &
         A14*A35*A41*A53+A15*A31*A44*A53-A11*A35*A44*A53-A14*A31*A45*A53+   &
         A11*A34*A45*A53+A15*A33*A41*A54-A13*A35*A41*A54-A15*A31*A43*A54+   &
         A11*A35*A43*A54+A13*A31*A45*A54-A11*A33*A45*A54-A14*A33*A41*A55+   &
         A13*A34*A41*A55+A14*A31*A43*A55-A11*A34*A43*A55-A13*A31*A44*A55+   &
         A11*A33*A44*A55

      COFACTOR(3,2) = -A15*A24*A43*A51+A14*A25*A43*A51+A15*A23*A44*A51-     &
         A13*A25*A44*A51-A14*A23*A45*A51+A13*A24*A45*A51+A15*A24*A41*A53-   &
         A14*A25*A41*A53-A15*A21*A44*A53+A11*A25*A44*A53+A14*A21*A45*A53-   &
         A11*A24*A45*A53-A15*A23*A41*A54+A13*A25*A41*A54+A15*A21*A43*A54-   &
         A11*A25*A43*A54-A13*A21*A45*A54+A11*A23*A45*A54+A14*A23*A41*A55-   &
         A13*A24*A41*A55-A14*A21*A43*A55+A11*A24*A43*A55+A13*A21*A44*A55-   &
         A11*A23*A44*A55

      COFACTOR(4,2) = A15*A24*A33*A51-A14*A25*A33*A51-A15*A23*A34*A51+      &
         A13*A25*A34*A51+A14*A23*A35*A51-A13*A24*A35*A51-A15*A24*A31*A53+   &
         A14*A25*A31*A53+A15*A21*A34*A53-A11*A25*A34*A53-A14*A21*A35*A53+   &
         A11*A24*A35*A53+A15*A23*A31*A54-A13*A25*A31*A54-A15*A21*A33*A54+   &
         A11*A25*A33*A54+A13*A21*A35*A54-A11*A23*A35*A54-A14*A23*A31*A55+   &
         A13*A24*A31*A55+A14*A21*A33*A55-A11*A24*A33*A55-A13*A21*A34*A55+   &
         A11*A23*A34*A55

      COFACTOR(5,2) = -A15*A24*A33*A41+A14*A25*A33*A41+A15*A23*A34*A41-     &
         A13*A25*A34*A41-A14*A23*A35*A41+A13*A24*A35*A41+A15*A24*A31*A43-   &
         A14*A25*A31*A43-A15*A21*A34*A43+A11*A25*A34*A43+A14*A21*A35*A43-   &
         A11*A24*A35*A43-A15*A23*A31*A44+A13*A25*A31*A44+A15*A21*A33*A44-   &
         A11*A25*A33*A44-A13*A21*A35*A44+A11*A23*A35*A44+A14*A23*A31*A45-   &
         A13*A24*A31*A45-A14*A21*A33*A45+A11*A24*A33*A45+A13*A21*A34*A45-   &
         A11*A23*A34*A45

      COFACTOR(1,3) = A25*A34*A42*A51-A24*A35*A42*A51-A25*A32*A44*A51+      &
         A22*A35*A44*A51+A24*A32*A45*A51-A22*A34*A45*A51-A25*A34*A41*A52+   &
         A24*A35*A41*A52+A25*A31*A44*A52-A21*A35*A44*A52-A24*A31*A45*A52+   &
         A21*A34*A45*A52+A25*A32*A41*A54-A22*A35*A41*A54-A25*A31*A42*A54+   &
         A21*A35*A42*A54+A22*A31*A45*A54-A21*A32*A45*A54-A24*A32*A41*A55+   &
         A22*A34*A41*A55+A24*A31*A42*A55-A21*A34*A42*A55-A22*A31*A44*A55+   &
         A21*A32*A44*A55

      COFACTOR(2,3) = -A15*A34*A42*A51+A14*A35*A42*A51+A15*A32*A44*A51-     &
         A12*A35*A44*A51-A14*A32*A45*A51+A12*A34*A45*A51+A15*A34*A41*A52-   &
         A14*A35*A41*A52-A15*A31*A44*A52+A11*A35*A44*A52+A14*A31*A45*A52-   &
         A11*A34*A45*A52-A15*A32*A41*A54+A12*A35*A41*A54+A15*A31*A42*A54-   &
         A11*A35*A42*A54-A12*A31*A45*A54+A11*A32*A45*A54+A14*A32*A41*A55-   &
         A12*A34*A41*A55-A14*A31*A42*A55+A11*A34*A42*A55+A12*A31*A44*A55-   &
         A11*A32*A44*A55

      COFACTOR(3,3) = A15*A24*A42*A51-A14*A25*A42*A51-A15*A22*A44*A51+      &
         A12*A25*A44*A51+A14*A22*A45*A51-A12*A24*A45*A51-A15*A24*A41*A52+   &
         A14*A25*A41*A52+A15*A21*A44*A52-A11*A25*A44*A52-A14*A21*A45*A52+   &
         A11*A24*A45*A52+A15*A22*A41*A54-A12*A25*A41*A54-A15*A21*A42*A54+   &
         A11*A25*A42*A54+A12*A21*A45*A54-A11*A22*A45*A54-A14*A22*A41*A55+   &
         A12*A24*A41*A55+A14*A21*A42*A55-A11*A24*A42*A55-A12*A21*A44*A55+   &
         A11*A22*A44*A55

      COFACTOR(4,3) = -A15*A24*A32*A51+A14*A25*A32*A51+A15*A22*A34*A51-     &
         A12*A25*A34*A51-A14*A22*A35*A51+A12*A24*A35*A51+A15*A24*A31*A52-   &
         A14*A25*A31*A52-A15*A21*A34*A52+A11*A25*A34*A52+A14*A21*A35*A52-   &
         A11*A24*A35*A52-A15*A22*A31*A54+A12*A25*A31*A54+A15*A21*A32*A54-   &
         A11*A25*A32*A54-A12*A21*A35*A54+A11*A22*A35*A54+A14*A22*A31*A55-   &
         A12*A24*A31*A55-A14*A21*A32*A55+A11*A24*A32*A55+A12*A21*A34*A55-   &
         A11*A22*A34*A55

      COFACTOR(5,3) = A15*A24*A32*A41-A14*A25*A32*A41-A15*A22*A34*A41+      &
         A12*A25*A34*A41+A14*A22*A35*A41-A12*A24*A35*A41-A15*A24*A31*A42+   &
         A14*A25*A31*A42+A15*A21*A34*A42-A11*A25*A34*A42-A14*A21*A35*A42+   &
         A11*A24*A35*A42+A15*A22*A31*A44-A12*A25*A31*A44-A15*A21*A32*A44+   &
         A11*A25*A32*A44+A12*A21*A35*A44-A11*A22*A35*A44-A14*A22*A31*A45+   &
         A12*A24*A31*A45+A14*A21*A32*A45-A11*A24*A32*A45-A12*A21*A34*A45+   &
         A11*A22*A34*A45

      COFACTOR(1,4) = -A25*A33*A42*A51+A23*A35*A42*A51+A25*A32*A43*A51-     &
         A22*A35*A43*A51-A23*A32*A45*A51+A22*A33*A45*A51+A25*A33*A41*A52-   &
         A23*A35*A41*A52-A25*A31*A43*A52+A21*A35*A43*A52+A23*A31*A45*A52-   &
         A21*A33*A45*A52-A25*A32*A41*A53+A22*A35*A41*A53+A25*A31*A42*A53-   &
         A21*A35*A42*A53-A22*A31*A45*A53+A21*A32*A45*A53+A23*A32*A41*A55-   &
         A22*A33*A41*A55-A23*A31*A42*A55+A21*A33*A42*A55+A22*A31*A43*A55-   &
         A21*A32*A43*A55

      COFACTOR(2,4) = A15*A33*A42*A51-A13*A35*A42*A51-A15*A32*A43*A51+      &
         A12*A35*A43*A51+A13*A32*A45*A51-A12*A33*A45*A51-A15*A33*A41*A52+   &
         A13*A35*A41*A52+A15*A31*A43*A52-A11*A35*A43*A52-A13*A31*A45*A52+   &
         A11*A33*A45*A52+A15*A32*A41*A53-A12*A35*A41*A53-A15*A31*A42*A53+   &
         A11*A35*A42*A53+A12*A31*A45*A53-A11*A32*A45*A53-A13*A32*A41*A55+   &
         A12*A33*A41*A55+A13*A31*A42*A55-A11*A33*A42*A55-A12*A31*A43*A55+   &
         A11*A32*A43*A55

      COFACTOR(3,4) = -A15*A23*A42*A51+A13*A25*A42*A51+A15*A22*A43*A51-     &
         A12*A25*A43*A51-A13*A22*A45*A51+A12*A23*A45*A51+A15*A23*A41*A52-   &
         A13*A25*A41*A52-A15*A21*A43*A52+A11*A25*A43*A52+A13*A21*A45*A52-   &
         A11*A23*A45*A52-A15*A22*A41*A53+A12*A25*A41*A53+A15*A21*A42*A53-   &
         A11*A25*A42*A53-A12*A21*A45*A53+A11*A22*A45*A53+A13*A22*A41*A55-   &
         A12*A23*A41*A55-A13*A21*A42*A55+A11*A23*A42*A55+A12*A21*A43*A55-   &
         A11*A22*A43*A55

      COFACTOR(4,4) = A15*A23*A32*A51-A13*A25*A32*A51-A15*A22*A33*A51+      &
         A12*A25*A33*A51+A13*A22*A35*A51-A12*A23*A35*A51-A15*A23*A31*A52+   &
         A13*A25*A31*A52+A15*A21*A33*A52-A11*A25*A33*A52-A13*A21*A35*A52+   &
         A11*A23*A35*A52+A15*A22*A31*A53-A12*A25*A31*A53-A15*A21*A32*A53+   &
         A11*A25*A32*A53+A12*A21*A35*A53-A11*A22*A35*A53-A13*A22*A31*A55+   &
         A12*A23*A31*A55+A13*A21*A32*A55-A11*A23*A32*A55-A12*A21*A33*A55+   &
         A11*A22*A33*A55

      COFACTOR(5,4) = -A15*A23*A32*A41+A13*A25*A32*A41+A15*A22*A33*A41-     &
         A12*A25*A33*A41-A13*A22*A35*A41+A12*A23*A35*A41+A15*A23*A31*A42-   &
         A13*A25*A31*A42-A15*A21*A33*A42+A11*A25*A33*A42+A13*A21*A35*A42-   &
         A11*A23*A35*A42-A15*A22*A31*A43+A12*A25*A31*A43+A15*A21*A32*A43-   &
         A11*A25*A32*A43-A12*A21*A35*A43+A11*A22*A35*A43+A13*A22*A31*A45-   &
         A12*A23*A31*A45-A13*A21*A32*A45+A11*A23*A32*A45+A12*A21*A33*A45-   &
         A11*A22*A33*A45

      COFACTOR(1,5) = A24*A33*A42*A51-A23*A34*A42*A51-A24*A32*A43*A51+      &
         A22*A34*A43*A51+A23*A32*A44*A51-A22*A33*A44*A51-A24*A33*A41*A52+   &
         A23*A34*A41*A52+A24*A31*A43*A52-A21*A34*A43*A52-A23*A31*A44*A52+   &
         A21*A33*A44*A52+A24*A32*A41*A53-A22*A34*A41*A53-A24*A31*A42*A53+   &
         A21*A34*A42*A53+A22*A31*A44*A53-A21*A32*A44*A53-A23*A32*A41*A54+   &
         A22*A33*A41*A54+A23*A31*A42*A54-A21*A33*A42*A54-A22*A31*A43*A54+   &
         A21*A32*A43*A54

      COFACTOR(2,5) = -A14*A33*A42*A51+A13*A34*A42*A51+A14*A32*A43*A51-     &
         A12*A34*A43*A51-A13*A32*A44*A51+A12*A33*A44*A51+A14*A33*A41*A52-   &
         A13*A34*A41*A52-A14*A31*A43*A52+A11*A34*A43*A52+A13*A31*A44*A52-   &
         A11*A33*A44*A52-A14*A32*A41*A53+A12*A34*A41*A53+A14*A31*A42*A53-   &
         A11*A34*A42*A53-A12*A31*A44*A53+A11*A32*A44*A53+A13*A32*A41*A54-   &
         A12*A33*A41*A54-A13*A31*A42*A54+A11*A33*A42*A54+A12*A31*A43*A54-   &
         A11*A32*A43*A54

      COFACTOR(3,5) = A14*A23*A42*A51-A13*A24*A42*A51-A14*A22*A43*A51+      &
         A12*A24*A43*A51+A13*A22*A44*A51-A12*A23*A44*A51-A14*A23*A41*A52+   &
         A13*A24*A41*A52+A14*A21*A43*A52-A11*A24*A43*A52-A13*A21*A44*A52+   &
         A11*A23*A44*A52+A14*A22*A41*A53-A12*A24*A41*A53-A14*A21*A42*A53+   &
         A11*A24*A42*A53+A12*A21*A44*A53-A11*A22*A44*A53-A13*A22*A41*A54+   &
         A12*A23*A41*A54+A13*A21*A42*A54-A11*A23*A42*A54-A12*A21*A43*A54+   &
         A11*A22*A43*A54

      COFACTOR(4,5) = -A14*A23*A32*A51+A13*A24*A32*A51+A14*A22*A33*A51-     &
         A12*A24*A33*A51-A13*A22*A34*A51+A12*A23*A34*A51+A14*A23*A31*A52-   &
         A13*A24*A31*A52-A14*A21*A33*A52+A11*A24*A33*A52+A13*A21*A34*A52-   &
         A11*A23*A34*A52-A14*A22*A31*A53+A12*A24*A31*A53+A14*A21*A32*A53-   &
         A11*A24*A32*A53-A12*A21*A34*A53+A11*A22*A34*A53+A13*A22*A31*A54-   &
         A12*A23*A31*A54-A13*A21*A32*A54+A11*A23*A32*A54+A12*A21*A33*A54-   &
         A11*A22*A33*A54

      COFACTOR(5,5) = A14*A23*A32*A41-A13*A24*A32*A41-A14*A22*A33*A41+      &
         A12*A24*A33*A41+A13*A22*A34*A41-A12*A23*A34*A41-A14*A23*A31*A42+   &
         A13*A24*A31*A42+A14*A21*A33*A42-A11*A24*A33*A42-A13*A21*A34*A42+   &
         A11*A23*A34*A42+A14*A22*A31*A43-A12*A24*A31*A43-A14*A21*A32*A43+   &
         A11*A24*A32*A43+A12*A21*A34*A43-A11*A22*A34*A43-A13*A22*A31*A44+   &
         A12*A23*A31*A44+A13*A21*A32*A44-A11*A23*A32*A44-A12*A21*A33*A44+   &
         A11*A22*A33*A44

      AINV = TRANSPOSE(COFACTOR) / DET

      OK_FLAG = .true.

      return

      end subroutine M55INV
end module mod_global
