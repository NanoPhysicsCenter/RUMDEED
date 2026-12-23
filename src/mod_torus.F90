!--------------------------------------------!
! Module for emission from a torus           !
! Kristinn Torfason                          !
! 11.03.25                                   !
!--------------------------------------------!

module mod_torus
    use mod_global
#if defined(_OPENMP)
    use omp_lib
#endif
    use mod_verlet
    use mod_pair
    use mod_cuba_integration
    !use mod_work_function
    use kdtree2_precision_module
    use kdtree2_module
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_signaling_nan

    implicit none
    private
    public :: Init_Torus, Clean_Up_Torus, Add_Range_Margin

    ! ----------------------------------------------------------------------------
    ! KD-tree variables
    type(kdtree2), pointer :: kd_tree => null() ! KD-tree for the mesh
    type(kdtree2), pointer :: kd_tree_1V => null() ! KD-tree for the mesh for 1V
    type(kdtree2), pointer :: kd_tree_image => null() ! KD-tree for the image charges

    double precision, dimension(:, :), allocatable :: kd_mesh ! Mesh for the KD-tree
    double precision, dimension(:, :), allocatable :: kd_data ! Data for the KD-tree
    double precision, dimension(:, :), allocatable :: kd_mesh_1V ! Mesh for the KD-tree for 1V
    double precision, dimension(:, :), allocatable :: kd_data_1V ! Data for the KD-tree for 1V

    double precision, dimension(:,:), allocatable  :: kd_elec_pos ! Electron positions for image charges
    double precision, dimension(:,:), allocatable  :: kd_image_pos ! Electron velocities for image charges
    double precision, dimension(:)  , allocatable  :: kd_image_q   ! Electron charges for image charges

    ! Per-particle image charge cache, built by Prepare_Image_Charge_Torus
    ! and read by Image_Charge_Torus_four_idx. Entry j holds the
    ! interpolated image charge of particle j.
    double precision, dimension(:, :), allocatable :: ic_cache_pos ! (1:3, :) Image charge position
    double precision, dimension(:), allocatable    :: ic_cache_q ! Image charge
    logical, dimension(:), allocatable             :: ic_cache_ok ! In range of the image charge data
    integer                                        :: ic_cache_n = 0 ! Number of valid entries

    double precision :: image_max_z ! Maximum z-coordinate for the image charges
    double precision :: image_min_z ! Minimum z-coordinate for the image charges
    double precision :: image_max_x ! Maximum x-coordinate for the image charges
    double precision :: image_min_x ! Minimum x-coordinate for the image charges
    double precision :: image_max_y ! Maximum y-coordinate for the image charges
    double precision :: image_min_y ! Minimum y-coordinate for the image charges

    double precision :: time_step_div_q0

    double precision :: length_scale_torus = 1.0d-6 ! Length scale for the torus in meters

    ! ----------------------------------------------------------------------------
    ! Variables
    integer, dimension(:), allocatable :: nrEmitted_emitters

    double precision, dimension(1:3)   :: F_avg = 0.0d0

    ! Parameters for the torus
    double precision :: rho = 0.012d0 * 1.0d-3 ! mm -> m
    double precision :: R_y = 0.05d0 * 1.0d-3 ! mm -> m
    double precision :: R_z = 0.1d0 * 1.0d-3 ! mm -> m
    public :: Inside_Torus, Check_Boundary_Torus ! For the tests

    ! ----------------------------------------------------------------------------
    ! Variables for the Metropolis-Hastings algorithm
    integer, parameter                 :: N_MH_step = 500 ! Number of steps to do in the MH algorithm

    ! Tuning of the v2 sampler (Metropolis_Hastings_Torus_v2). The step
    ! MH_std_torus is a fraction of the emission patch size, fixed within a
    ! chain and updated once per chain towards the acceptance rate
    ! MH_target_torus. Same scheme as the samplers in mod_field_emission_v2
    ! and mod_emission_tip.
    double precision, parameter :: MH_warmup_torus  = 0.25d0   ! Fraction of the jumps done with the fixed initial step
    double precision, parameter :: MH_init_torus    = 0.10d0   ! Initial step as a fraction of the patch size
    double precision, parameter :: MH_target_torus  = 0.35d0   ! Acceptance rate the update aims for (2D random walk optimum)
    double precision, parameter :: MH_gain_torus    = 0.025d0  ! Gain of the per-chain step update
    double precision, parameter :: MH_std_max_torus = 0.125d0  ! Upper limit on MH_std_torus
    double precision, parameter :: MH_std_min_torus = 0.0005d0 ! Lower limit on MH_std_torus
    double precision            :: MH_std_torus     = 0.0125d0 ! Adapted step size, fraction of the patch size
    double precision            :: a_rate_torus     = 0.5d0    ! Acceptance rate of the last chain

    ! Half-width of the emission patch at the top of the torus. The sampler
    ! and its random starting positions are restricted to
    ! phi in [pi/2 - rad_patch, pi/2 + rad_patch] and theta in +-rad_patch,
    ! the same patch as the original sampler below uses.
    double precision, parameter :: rad_patch = 10.0d0*pi/180.0d0


    ! ----------------------------------------------------------------------------
    ! Constants for field emission
    ! First Fowler-Nordheim constant in units [ A eV V^{-2} ]
    double precision, parameter :: a_FN = q_02/(16.0d0*pi**2*h_bar)

    ! Second Fowler-Nodheim constant in units [ eV^{-3/2} V m^{-1} ]
    double precision, parameter :: b_FN = -4.0d0/(3.0d0*h_bar) * sqrt(2.0d0*m_0*q_0)

    ! Constant used for calculation of the l in v_y and t_y.
    ! The units are [ eV^{2} V^{-1} m ]
    ! See Forbes, R. G., & Deane, J. H. (2007, November).
    ! "Reformulation of the standard theory of Fowler–Nordheim tunnelling and cold field electron emission."
    ! In Proceedings of the Royal Society of London A: Mathematical,
    ! Physical and Engineering Sciences (Vol. 463, No. 2087, pp. 2907-2927). The Royal Society.
    double precision, parameter :: l_const = q_0 / (4.0d0*pi*epsilon_0)

contains
!-------------------------------------------!
! Initialize the cylinder emission
! TODO: Change this for the new system
subroutine Init_Torus()
    ! Local variables
    !double precision :: int_res
    double precision, dimension(1:3) :: pos_test, vel_test
    !integer :: IFAIL

    ! Allocate the number of emitters
    allocate(nrEmitted_emitters(1:nrEmit))

    ! Function that checks the boundary conditions for the System
    ptr_Check_Boundary => Check_Boundary_Torus

    ! Function for the electric field in the system
    ptr_field_E => field_E_Torus

    ! The function that does the emission
    ptr_Do_Emission => Do_Field_Emission_Torus_simple

    ! The function to get field at 1 V
    ptr_E_zunit => E_zunit_torus

    ! The function to do image charge effects
    ptr_Image_Charge_effect => Image_Charge_Torus_four ! Force_Image_charges for the cylinder
    !ptr_Image_Charge_effect => Force_Image_charges_v2

    ! Per-particle image charge cache used by the N^2 pair loops
    ptr_Image_Charge_effect_idx => Image_Charge_Torus_four_idx
    ptr_Image_Charge_Prepare => Prepare_Image_Charge_Torus

    !call Read_work_function()

    ! Parameters used in the module
    time_step_div_q0 = time_step / q_0

    ! Create the KD-tree
    call Create_KD_Tree()

    ! Debugging
    ! Add a test particle
    ! -2.810000e-06	0.000000	0.000114 ! Line 30
    !pos_test = [-2.81d-6, 0.0d0, 0.114d-3]
    !vel_test = [0.0d0, 0.0d0, 0.0d0]
    !call Add_Particle(pos_test, vel_test, species_elec, 0, 1, -1)

    ! Output field along a curve on top of the looped CNT
    call Calc_E_Along_Top()
    call Calc_E_Around_Top()

    !stop
end subroutine Init_Torus

!-------------------------------------------!
! Clean up the cylinder emission
subroutine Clean_Up_Torus()
    deallocate(nrEmitted_emitters)

    !close(unit=ud_cyl_debug)
end subroutine Clean_Up_Torus

!-------------------------------------------!
! Create the K-dimensional tree using the kdtree2 module
subroutine Create_KD_Tree()
    character (len=*), parameter :: filename_meshdata = 'Torus_mesh_data.txt'
    character (len=*), parameter :: filename_meshdata_1V = 'Torus_mesh_data_1V.txt'
    character (len=*), parameter :: filename_imagedata = 'image_charge_data_torus.txt'
    integer                      :: IFAIL
    character(len=256)           :: iomsg
    integer                      :: ud_meshdata, ud_meshdata_1V, ud_imagedata
    integer                      :: n_points, k
    double precision             :: max_z

    ! Read the mesh and data from file
    ! Open the file for reading
    open(newunit=ud_meshdata, iostat=IFAIL, file=filename_meshdata, status='OLD', action='READ')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file ', filename_meshdata
      error stop 1
    end if

    ! Count the number of lines in the file
    n_points = 0
    do
      read(ud_meshdata, *, iostat=IFAIL)
      if (IFAIL < 0) exit ! End of file (a negative IOSTAT means EOF)
      if (IFAIL > 0) then ! A read error mid-file, not the end
        print '(a, a)', 'RUMDEED: ERROR reading file ', filename_meshdata
        print *, IFAIL
        error stop 1
      end if
      n_points = n_points + 1
    end do

    ! Rewind to the start of the file
    rewind(ud_meshdata)

    ! An empty or truncated file would otherwise fail later with an obscure
    ! run-time error (the field interpolation uses 4 nearest neighbours).
    if (n_points < 4) then
      print '(a, a, a, i0, a)', 'RUMDEED: ERROR file ', trim(filename_meshdata), ' has ', n_points, &
            & ' data lines, at least 4 are needed'
      error stop 1
    end if

    ! Allocate the arrays to hold the file
    allocate(kd_mesh(1:3, 1:n_points))
    allocate(kd_data(1:3, 1:n_points))

    ! Read the file into the array and scale the coordinates from mm to m
    do k = 1, n_points
      read(ud_meshdata, *, iostat=IFAIL, iomsg=iomsg) kd_mesh(1, k), kd_mesh(2, k), kd_mesh(3, k), kd_data(1, k), kd_data(2, k), kd_data(3, k)
      if (IFAIL /= 0) then
        print '(a, a)', 'RUMDEED: ERROR reading file ', filename_meshdata
        print *, IFAIL
        print *, iomsg
        error stop 1
      end if

      ! Convert from mm to m
      kd_mesh(:, k) = kd_mesh(:, k) * 1.0d-3
    end do

    ! Find the maximum z-coordinate
    max_z = maxval(kd_mesh(3, :))

    ! Compare with the height of the simulation box
    if (abs(max_z - box_dim(3))/length_scale > 1.0d-6) then
      print *, 'RUMDEED: ERROR The maximum z-coordinate in the mesh data is not equal to the height of the simulation box'
      print *, 'max_z = ', max_z, ' m'
      print *, 'box_dim(3) = ', box_dim(3), ' m'
      error stop 1
    end if

    ! Close the file
    close(unit=ud_meshdata, iostat=IFAIL, status='keep')

    ! Create the kd-tree
    kd_tree => kdtree2_create(kd_mesh, sort=.false., rearrange=.true.)

    ! Check if the kd-tree was created successfully
    if (.not. associated(kd_tree)) then
      print *, 'RUMDEED: ERROR The kd-tree was not created successfully'
      error stop 1
    end if

    ! Repeat for 1V data
    ! Open the file for reading
    open(newunit=ud_meshdata_1V, iostat=IFAIL, file=filename_meshdata_1V, status='OLD', action='READ')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file ', filename_meshdata_1V
      error stop 1
    end if

    ! Count the number of lines in the file
    n_points = 0
    do
      read(ud_meshdata_1V, *, iostat=IFAIL)
      if (IFAIL < 0) exit ! End of file (a negative IOSTAT means EOF)
      if (IFAIL > 0) then ! A read error mid-file, not the end
        print '(a, a)', 'RUMDEED: ERROR reading file ', filename_meshdata_1V
        print *, IFAIL
        error stop 1
      end if
      n_points = n_points + 1
    end do

    ! Rewind to the start of the file
    rewind(ud_meshdata_1V)

    ! An empty or truncated file would otherwise fail later with an obscure
    ! run-time error (the field interpolation uses 4 nearest neighbours).
    if (n_points < 4) then
      print '(a, a, a, i0, a)', 'RUMDEED: ERROR file ', trim(filename_meshdata_1V), ' has ', n_points, &
            & ' data lines, at least 4 are needed'
      error stop 1
    end if

    ! Allocate the arrays to hold the file
    allocate(kd_mesh_1V(1:3, 1:n_points))
    allocate(kd_data_1V(1:3, 1:n_points))

    ! Read the file into the array and scale the coordinates from mm to m
    do k = 1, n_points
      read(ud_meshdata_1V, *, iostat=IFAIL, iomsg=iomsg) kd_mesh_1V(1, k), kd_mesh_1V(2, k), kd_mesh_1V(3, k), &
                              kd_data_1V(1, k), kd_data_1V(2, k), kd_data_1V(3, k)
      if (IFAIL /= 0) then
        print '(a, a)', 'RUMDEED: ERROR reading file ', filename_meshdata_1V
        print *, IFAIL
        print *, iomsg
        error stop 1
      end if

      ! Convert from mm to m
      kd_mesh_1V(:, k) = kd_mesh_1V(:, k) * 1.0d-3
    end do

    ! Find the maximum z-coordinate
    max_z = maxval(kd_mesh_1V(3, :))

    ! Compare with the height of the simulation box
    if (abs(max_z - box_dim(3))/length_scale > 1.0d-6) then
      print *, 'RUMDEED: ERROR The maximum z-coordinate in the 1V mesh data is not equal to the height of the simulation box'
      print *, 'max_z = ', max_z, ' m'
      print *, 'box_dim(3) = ', box_dim(3), ' m'
      error stop 1
    end if

    ! Close the file
    close(unit=ud_meshdata_1V, iostat=IFAIL, status='keep')

    ! Create the kd-tree
    kd_tree_1V => kdtree2_create(kd_mesh_1V, sort=.false., rearrange=.true.)

    ! Check if the kd-tree was created successfully
    if (.not. associated(kd_tree_1V)) then
      print *, 'RUMDEED: ERROR The kd-tree was not created successfully'
      error stop 1
    end if

    ! Image charge data
    ! Read the mesh and data from file
    ! Open the file for reading
    open(newunit=ud_imagedata, iostat=IFAIL, file=filename_imagedata, status='OLD', action='READ')
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file ', filename_imagedata
      error stop 1
    end if

    ! Count the number of lines in the file
    n_points = 0
    do
      read(ud_imagedata, *, iostat=IFAIL)
      if (IFAIL < 0) exit ! End of file (a negative IOSTAT means EOF)
      if (IFAIL > 0) then ! A read error mid-file, not the end
        print '(a, a)', 'RUMDEED: ERROR reading file ', filename_imagedata
        print *, IFAIL
        error stop 1
      end if
      n_points = n_points + 1
    end do

    ! Rewind to the start of the file
    rewind(ud_imagedata)

    ! An empty or truncated file would otherwise fail later with an obscure
    ! run-time error (the image-charge lookup needs a nearest neighbour).
    if (n_points < 1) then
      print '(a, a, a, i0, a)', 'RUMDEED: ERROR file ', trim(filename_imagedata), ' has ', n_points, &
            & ' data lines, at least 1 are needed'
      error stop 1
    end if

    ! Allocate the arrays to hold the file
    allocate(kd_elec_pos(1:3, 1:n_points))
    allocate(kd_image_pos(1:3, 1:n_points))
    allocate(kd_image_q(1:n_points))

    ! Read the file into the array and scale the coordinates from mm to m
    ! Columns are: ix, iy, iz, iq, ex, ey, ez
    do k = 1, n_points
      read(ud_imagedata, *, iostat=IFAIL, iomsg=iomsg) kd_image_pos(1, k), kd_image_pos(2, k), kd_image_pos(3, k), &
                              kd_image_q(k), kd_elec_pos(1, k), kd_elec_pos(2, k), kd_elec_pos(3, k)
      if (IFAIL /= 0) then
        print '(a, a)', 'RUMDEED: ERROR reading file ', filename_imagedata
        print *, IFAIL
        print *, iomsg
        error stop 1
      end if

      ! Data file uses meters (no unit conversion needed)

      ! Find the min and max coordinates for the electron positions
      if (k == 1) then
        image_max_x = kd_elec_pos(1, k)
        image_min_x = kd_elec_pos(1, k)
        image_max_y = kd_elec_pos(2, k)
        image_min_y = kd_elec_pos(2, k)
        image_max_z = kd_elec_pos(3, k)
        image_min_z = kd_elec_pos(3, k)
      else
        if (kd_elec_pos(1, k) > image_max_x) image_max_x = kd_elec_pos(1, k)
        if (kd_elec_pos(1, k) < image_min_x) image_min_x = kd_elec_pos(1, k)
        if (kd_elec_pos(2, k) > image_max_y) image_max_y = kd_elec_pos(2, k)
        if (kd_elec_pos(2, k) < image_min_y) image_min_y = kd_elec_pos(2, k)
        if (kd_elec_pos(3, k) > image_max_z) image_max_z = kd_elec_pos(3, k)
        if (kd_elec_pos(3, k) < image_min_z) image_min_z = kd_elec_pos(3, k)
      end if
    end do

    ! Add some margin around the tabulated positions
    call Add_Range_Margin(image_min_x, image_max_x)
    call Add_Range_Margin(image_min_y, image_max_y)
    call Add_Range_Margin(image_min_z, image_max_z)

    ! Close the file
    close(unit=ud_imagedata, iostat=IFAIL, status='keep')

    ! Create the kd-tree
    kd_tree_image => kdtree2_create(kd_elec_pos, sort=.false., rearrange=.true.)

    ! Check if the kd-tree was created successfully
    if (.not. associated(kd_tree_image)) then
      print *, 'RUMDEED: ERROR The kd-tree was not created successfully'
      error stop 1
    end if
end subroutine Create_KD_Tree

!-------------------------------------------!
! Widen the range [min_val, max_val] by 10% of the magnitude of each limit.
! Simply multiplying the limits by 1.10 would move a positive minimum (the
! z-coordinates) up into the range instead of down.
pure subroutine Add_Range_Margin(min_val, max_val)
    double precision, intent(inout) :: min_val, max_val

    min_val = min_val - 0.10d0*abs(min_val)
    max_val = max_val + 0.10d0*abs(max_val)
end subroutine Add_Range_Margin

!-------------------------------------------!
! Output field along a curve on top of the looped cnt
subroutine Calc_E_Along_Top(per)
  implicit none
  integer :: k
  integer, parameter :: N_p = 100000
  integer, intent(in), optional :: per

  real(kdkind), dimension(1:3) :: p, p_torus, E_vec, E_vec_image
  double precision :: phi, theta
  integer :: ud_cyl_around, IFAIL
  !character (len=*), parameter :: filename_cyl_circle="cyl_E_circle.dt"
  character (len=100) :: filename_cyl_circle

  ! Data arrays
  double precision, dimension(:, :, :), allocatable :: data_cyl_around
  double precision, dimension(:, :), allocatable :: p_cyl_around
  double precision, dimension(:), allocatable    :: len_cyl_around

  !print *, 'Calc_E_circle_cyl started'

  allocate(data_cyl_around(1:3, 1:3, 1:N_p))
  allocate(len_cyl_around(1:N_p))
  allocate(p_cyl_around(1:3, 1:N_p))

  ! Calculate the electric field around the cylinder
  !print *, 'Calculating the electric field around the cylinder'
  do k = 1, N_p
    ! Right corner
    phi = (k-1)*1.0d0*pi/(N_p-1)
    theta = 0.0d0

    p_torus(1) = rho
    p_torus(2) = phi
    p_torus(3) = theta

    ! Convert to Cartesian coordinates
    p(1) = 0.0d0
    p(2) = (R_y + rho*cos(theta))*cos(phi)
    p(3) = (R_z + rho*cos(theta))*sin(phi)

    p_cyl_around(:, k) = p(:)
    len_cyl_around(k) = phi

    E_vec = field_E_Torus(p, p_torus, .true.) ! Vacuum field
    E_vec_image = Calc_Field_at(p, p_torus, .true.) ! Total field
    ! Store data in array
    data_cyl_around(1, :, k) = E_vec_image ! Total field
    data_cyl_around(2, :, k) = E_vec(:) ! Vacuum field
    data_cyl_around(3, :, k) = E_vec_image(:) - E_vec ! Electric field due to the image charges and electrons
  end do

  ! Open data file
  !print *, 'Opening data file'

  !filename_cyl_circle = "out/loop_E_top.dt"
  if (present(per)) then
      write(filename_cyl_circle, '(a10, i0, a3)') 'out/loop_E_top_', per, '.dt'
    else
      filename_cyl_circle = 'out/loop_E_top.dt'
    end if

  open(newunit=ud_cyl_around, iostat=IFAIL, file=filename_cyl_circle, status='REPLACE', action='WRITE')
  if (IFAIL /= 0) then
    print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file ', filename_cyl_circle
    error stop 1
  end if

  ! Write data to file
  !print *, 'Writing data to file'
  do k = 1, N_p
    write(ud_cyl_around, *) data_cyl_around(1, :, k), data_cyl_around(2, :, k), data_cyl_around(3, :, k), &
                            len_cyl_around(k), p_cyl_around(:, k)
  end do

  ! Close data file
  close(unit=ud_cyl_around, iostat=IFAIL, status='keep')

  deallocate(data_cyl_around)
  deallocate(p_cyl_around)
  deallocate(len_cyl_around)

  !print *, 'Calc_E_circle_cyl finished'
end subroutine Calc_E_Along_Top

subroutine Calc_E_Around_Top(per)
  implicit none
  integer :: k
  integer, parameter :: N_p = 100000
  integer, intent(in), optional :: per

  real(kdkind), dimension(1:3) :: p, p_torus, E_vec, E_vec_image
  double precision :: phi, theta
  integer :: ud_cyl_around, IFAIL
  !character (len=*), parameter :: filename_cyl_circle="cyl_E_circle.dt"
  character (len=100) :: filename_cyl_circle

  ! Data arrays
  double precision, dimension(:, :, :), allocatable :: data_cyl_around
  double precision, dimension(:, :), allocatable :: p_cyl_around
  double precision, dimension(:), allocatable    :: len_cyl_around

  !print *, 'Calc_E_circle_cyl started'

  allocate(data_cyl_around(1:3, 1:3, 1:N_p))
  allocate(len_cyl_around(1:N_p))
  allocate(p_cyl_around(1:3, 1:N_p))

  ! Calculate the electric field around the cylinder
  !print *, 'Calculating the electric field around the cylinder'
  do k = 1, N_p
    ! Right corner
    phi = pi/2.0d0
    theta = (k-1)*1.0d0*pi/(N_p-1)
    p_torus(1) = rho
    p_torus(2) = phi
    p_torus(3) = theta
    ! Convert to Cartesian coordinates
    p(1) = rho*sin(theta)
    p(2) = (R_y + rho*cos(theta))*cos(phi)
    p(3) = (R_z + rho*cos(theta))*sin(phi)

    p_cyl_around(:, k) = p(:)
    len_cyl_around(k) = phi

    E_vec = field_E_Torus(p, p_torus, .true.) ! Vacuum field
    E_vec_image = Calc_Field_at(p, p_torus, .true.) ! Total field
    ! Store data in array
    data_cyl_around(1, :, k) = E_vec_image ! Total field
    data_cyl_around(2, :, k) = E_vec(:) ! Vacuum field
    data_cyl_around(3, :, k) = E_vec_image(:) - E_vec ! Electric field due to the image charges and electrons
  end do

  ! Open data file
  !print *, 'Opening data file'

  !filename_cyl_circle = "out/around_E_top.dt"
  if (present(per)) then
      write(filename_cyl_circle, '(a10, i0, a3)') 'out/around_E_top_', per, '.dt'
    else
      filename_cyl_circle = 'out/around_E_top.dt'
    end if

  open(newunit=ud_cyl_around, iostat=IFAIL, file=filename_cyl_circle, status='REPLACE', action='WRITE')
  if (IFAIL /= 0) then
    print '(a)', 'RUMDEED: ERROR UNABLE TO OPEN file ', filename_cyl_circle
    error stop 1
  end if

  ! Write data to file
  !print *, 'Writing data to file'
  do k = 1, N_p
    write(ud_cyl_around, *) data_cyl_around(1, :, k), data_cyl_around(2, :, k), data_cyl_around(3, :, k), &
                            len_cyl_around(k), p_cyl_around(:, k)
  end do

  ! Close data file
  close(unit=ud_cyl_around, iostat=IFAIL, status='keep')

  deallocate(data_cyl_around)
  deallocate(p_cyl_around)
  deallocate(len_cyl_around)

  !print *, 'Calc_E_circle_cyl finished'
end subroutine Calc_E_Around_Top

!-------------------------------------------!
! Check the boundary conditions for the torus
subroutine Check_Boundary_Torus(i)
    integer, intent(in) :: i

    if (particles_cur_pos(3, i) <= 0.0d0) then
        ! Below the plane at z = 0
        call Mark_Particles_Remove(i, remove_bot)
    else if (particles_cur_pos(3, i) > box_dim(3)) then
        ! Above the plane at z = d
        call Mark_Particles_Remove(i, remove_top)
    else if (Inside_Torus(particles_cur_pos(:, i))) then
        call Mark_Particles_Remove(i, remove_bot)
    end if
end subroutine Check_Boundary_Torus

!-------------------------------------------!
! Is the point inside the tube of the torus, i.e. within rho of the center curve
! x = 0, y = R_y*cos(phi), z = R_z*sin(phi)?
!
! This is the shape the mesh data was calculated for. Convert_to_xyz describes a
! slightly thinner tube on the sides, because it moves out from the center curve
! along (cos(phi), sin(phi)) rather than along the normal of the ellipse. They
! agree at the top of the loop, where the electrons are emitted.
!
! The closest point on the ellipse is (R_y**2*y/(t + R_y**2), R_z**2*z/(t + R_z**2)),
! where t is the largest root of
! G(t) = (R_y*y/(t + R_y**2))**2 + (R_z*z/(t + R_z**2))**2 - 1.
! G is convex and decreasing for t > -min(R_y, R_z)**2, so Newton's method
! converges from any t in that range with G(t) >= 0.
pure logical function Inside_Torus(pos)
    double precision, dimension(1:3), intent(in) :: pos

    integer, parameter :: max_iter = 50
    double precision   :: y, z, g_ell, t, dt, u, v, du, dv
    integer            :: iter

    Inside_Torus = .false.

    if (abs(pos(1)) > rho) return

    ! The ellipse is symmetric, use the first quadrant
    y = abs(pos(2))
    z = abs(pos(3))

    ! g_ell is 1 on the ellipse and changes by at most 1/min(R_y, R_z) per unit
    ! length, which rules out most points. It also keeps t away from the poles of
    ! G below: the tube is thinner than the smallest radius of curvature.
    g_ell = sqrt((y/R_y)**2 + (z/R_z)**2)
    if (abs(g_ell - 1.0d0)*min(R_y, R_z) > rho) return

    ! One of the two terms in G is 1 here, so G >= 0
    t = max(R_y*y - R_y**2, R_z*z - R_z**2)
    do iter = 1, max_iter
      du = 1.0d0/(t + R_y**2)
      dv = 1.0d0/(t + R_z**2)
      u = R_y*y*du
      v = R_z*z*dv
      dt = (u**2 + v**2 - 1.0d0)/(2.0d0*(u**2*du + v**2*dv))
      t = t + dt
      if (abs(dt) < 1.0d-12*R_y**2) exit
    end do

    Inside_Torus = (pos(1)**2 + (y - R_y**2*y/(t + R_y**2))**2 + (z - R_z**2*z/(t + R_z**2))**2 <= rho**2)
end function Inside_Torus

!-------------------------------------------!
! Calculate the electric field at a point in the system
function field_E_Torus(pos_xyz, org_pos, is_surface) result(field_E)
    ! Input variables
    double precision, dimension(1:3), intent(in)           :: pos_xyz ! Position to calculate the electric field at
    double precision, dimension(1:3), intent(in), optional :: org_pos ! Original position
    logical, intent(in), optional                          :: is_surface

    ! Output variables
    double precision, dimension(1:3)          :: field_E ! Electric field at the point

    ! Local variables
    integer, parameter                        :: nn = 4 ! number of nearest neighbors to find
    integer                                   :: k ! loop variable
    type(kdtree2_result)                      :: kd_results(1:nn) ! results from the kd-tree
    double precision, dimension(1:nn)         :: w ! weights for the interpolation
    double precision, parameter               :: eps = length_scale**2 ! Small length to avoid division by zero at a mesh node
    integer, parameter                        :: p = 1 ! Power for the inverse distance weighting

    !! For debugging start with planar field
    !field_E = field_E_planar(pos)

    ! Find the nearest neighbors
    ! The kd-tree searches are thread safe (threadprivate search record in kdtree2)
    call kdtree2_n_nearest(tp=kd_tree, qv=pos_xyz, nn=nn, results=kd_results)

    ! Interpolate the electric field at the point using the nearest neighbors
    ! with inverse distance weights w = 1/d^p.
    ! Note: kdtree2 returns SQUARED distances, hence the sqrt.
    w(1:nn) = 1.0d0/(sqrt(kd_results(1:nn)%dis) + eps)**p

    ! Normalize the weights
    w = w / sum(w)

    ! Calculate the interpolated electric field
    field_E = 0.0d0
    do k = 1, nn
        field_E = field_E + w(k) * kd_data(:, kd_results(k)%idx)
    end do
    !field_E = field_E * 4.0d0 ! Debug to make field larger

    ! Add field enhancement factor if at surface
    if (present(is_surface)) then
        if (is_surface) then
            field_E = field_E * enhancement_factor_torus(pos_xyz, org_pos)
        end if
    end if
end function field_E_Torus

function enhancement_factor_torus(pos, org_pos) result(beta)
    ! Input variables
    double precision, dimension(1:3), intent(in) :: pos ! Position to calculate the electric field at
    double precision, dimension(1:3), intent(in) :: org_pos ! Original position

    ! Output variables
    double precision                          :: beta ! Enhancement factor at the point

    ! Local variables
    double precision, dimension(1:3) :: org_pos_shifted
    double precision, dimension(1:3) :: mean, diff
    double precision :: std
    double precision :: Amp

    ! Calculate the mean and standard deviation of the angles
    mean(1) = rho ! Ignore rho since we are at the surface
    mean(2) = pi/2.0d0 ! Peak at phi = pi/2
    mean(3) = 0.0d0 ! Peak at theta = 0, note periodicity

    std = pi/42.0d0 ! Standard deviation
    Amp = 0.25d0 ! Amplitude of the enhancement

    ! Change theta from [0, 2pi] to [-pi, pi] for mean calculation
    ! Needs to be done because of periodicity
    org_pos_shifted = org_pos
    if (org_pos_shifted(2) > pi) then
        org_pos_shifted(2) = org_pos_shifted(2) - 2.0d0*pi
    end if
    diff = org_pos_shifted - mean

    ! Calculate the enhancement factor
    ! Gaussian 1 + Amp * exp(-1/std^2 * diff^2)
    beta = 1.0d0 + Amp * exp(-1.0d0/std**2 * (diff(2)**2 + diff(3)**2))

    !beta = 1.0d0 ! Disable for now
end function enhancement_factor_torus

!-------------------------------------------!
! Calculate the electric field at a point in the system for 1 V
function E_zunit_torus(pos) result(field_E)
    ! Input variables
    double precision, dimension(1:3), intent(in) :: pos ! Position to calculate the electric field at

    ! Output variables
    double precision, dimension(1:3)             :: field_E ! Electric field at the point

    ! Local variables
    integer, parameter                        :: nn = 4 ! number of nearest neighbors to find
    integer                                   :: k ! loop variable
    type(kdtree2_result)                      :: kd_results(1:nn) ! results from the kd-tree
    double precision, dimension(1:nn)         :: w ! weights for the interpolation
    double precision, parameter               :: eps = length_scale**2 ! Small length to avoid division by zero at a mesh node
    integer, parameter                        :: p = 1 ! Power for the inverse distance weighting

    !! For debugging start with planar field
    !field_E = field_E_planar(pos)

    ! Find the nearest neighbors
    ! The kd-tree searches are thread safe (threadprivate search record in kdtree2)
    call kdtree2_n_nearest(tp=kd_tree_1V, qv=pos, nn=nn, results=kd_results)

    ! Interpolate the electric field at the point using the nearest neighbors
    ! with inverse distance weights w = 1/d^p.
    ! Note: kdtree2 returns SQUARED distances, hence the sqrt.
    w(1:nn) = 1.0d0/(sqrt(kd_results(1:nn)%dis) + eps)**p

    ! Normalize the weights
    w = w / sum(w)

    ! Calculate the interpolated electric field
    field_E = 0.0d0
    do k = 1, nn
        field_E = field_E + w(k) * kd_data_1V(:, kd_results(k)%idx)
    end do
end function E_zunit_torus

subroutine Do_Field_Emission_Torus_simple(step)
    integer, intent(in) :: step
    integer             :: i, IFAIL, per
    integer, parameter  :: emit = 1

    ! Integration
    double precision                 :: N_sup
    integer                          :: N_round

    ! Emission variables
    double precision                 :: D_f, Df_avg, F_norm, rnd
    double precision, dimension(1:3) :: F, n_vec
    !integer                          :: sec, sec_b
    integer                          :: s
    integer                          :: nrElecEmit
    logical                          :: added ! False if the system is full
    logical                          :: report_progress
    double precision, dimension(1:3) :: par_pos, par_vel, old_pos
    !logical                          :: to_pause = .false.

    nrEmitted_emitters = 0

    ! Check if the step is 10%, 20%, 30%, 40%, 50%, 60%, 70%, 80%, 90% or 100% of the total steps
    ! Guard the divisor: for steps < 10 the integer division steps/10 is 0 and
    ! mod() by it raises SIGFPE. Progress reporting is simply skipped in that case.
    ! Two separate tests: Fortran does not guarantee short-circuit evaluation
    ! of .and., so 'steps >= 10 .and. mod(step, steps/10) == 0' may still
    ! evaluate the mod() by zero.
    report_progress = .false.
    if (steps >= 10) report_progress = (mod(step, steps/10) == 0)
    if (report_progress) then
      per = nint(dble(step)/dble(steps)*100.0d0) ! Calculate the percentage of the simulation
      !print *, 'Step = ', step
      !print *, 'Percentage = ', per, '%'

      ! Calculate the field at the surface
      !print *, 'Calling Calc_E_edge_cyl'
      !call Calc_E_edge_cyl(per)
      !print *, 'Calling Calc_E_side_cyl'
      !call Calc_E_top_cyl(per)
      !print *, 'Calling Calc_E_top_cyl'
      !call Calc_E_corner_cyl(per)

      call Calc_E_Along_Top(per)
      call Calc_E_Around_Top(per)
    end if

    call Do_Surface_Integration_simple(N_sup)
    N_round = Rand_Poisson(N_sup)
    !print *, 'N_round = ', N_round
    !pause

    nrElecEmit = 0
    nrEmitted_emitters(emit) = 0

    Df_avg = 0.0d0
    i = 0
    ! Loop over the electrons to be emitted.
    do s = 1, N_round
        ! Get the position of the particle
        call Metropolis_Hastings_Torus_v2(N_MH_step, F, F_norm, par_pos, n_vec)

        ! Check if the field is favorable for emission or not.
        ! A failed chain comes back with F_norm = 1.0, skip it.
        if (F_norm >= 0.0d0) then
          D_f = -huge(1.0d0)
          print *, 'Warning: F > 0.0d0, skipping the candidate (Do_Field_Emission_Torus)'
        else

          par_pos = par_pos + n_vec*length_scale_torus ! Move the particle a bit away from the surface
          par_vel = 0.0d0
          call Add_Particle(par_pos, par_vel, species_elec, step, emit, -1, added=added)
          if (added .eqv. .false.) cycle
          !print *, 'Emitted electron at position: ', par_pos

          nrElecEmit = nrElecEmit + 1
          nrEmitted_emitters(emit) = nrEmitted_emitters(emit) + 1
        end if
      end do

      ! Df_avg = Df_avg / dble(i)
      ! !print *, 'df_avg = ', Df_avg
      ! if (Df_avg > 1.0d-4) then
      !   print *, 'RUMDEED: Df_avg > 1.0d-4 (Do_Field_Emission_Cylinder)'
      !   print *, step
      !   write_position_file = .true.
      !   call Write_Position(0)
      !   cought_stop_signal = .true.
      ! end if

    write (ud_emit, '(E14.6, *(tr8, i6))', iostat=IFAIL) cur_time, step, nrElecEmit, nrElec, &
                                                       & (nrEmitted_emitters(i), i = 1, nrEmit)
end subroutine Do_Field_Emission_Torus_simple

!-------------------------------------------!
! Image charge effect
! Single electron
function Image_Charge_Torus_single(pos_1, pos_2)
    double precision, dimension(1:3)             :: Image_Charge_Torus_single ! Image charge effect
    double precision, intent(in), dimension(1:3) :: pos_1 ! Position of the particle we are calculating the force/acceleration on
    double precision, intent(in), dimension(1:3) :: pos_2 ! Position of the particle that is acting on the particle at pos_1

    double precision, dimension(1:3) :: pos_ic ! Position of the image charge
    double precision                 :: q_ic ! Charge of the image charge
    double precision, dimension(1:3) :: diff ! Vector from pos_1 to pos_ic
    double precision                 :: r ! Distance from pos_1 to pos_ic
    integer, parameter               :: nn = 1 ! number of nearest neighbors to find
    type(kdtree2_result)             :: kd_results(1:nn) ! results from the kd-tree

    ! Check if the position is within the bounds of the image charge data
    if (pos_2(1) < image_min_x .or. pos_2(1) > image_max_x .or. &
        pos_2(2) < image_min_y .or. pos_2(2) > image_max_y .or. &
        pos_2(3) < image_min_z .or. pos_2(3) > image_max_z) then
        Image_Charge_Torus_single = 0.0d0
    else

      ! Look up the nearest electron position
      ! (thread safe, threadprivate search record in kdtree2)
      call kdtree2_n_nearest(tp=kd_tree_image, qv=pos_2, nn=nn, results=kd_results)

      ! Look up the image charge position and charge
      pos_ic = kd_image_pos(:, kd_results(1)%idx)
      q_ic = kd_image_q(kd_results(1)%idx)

      ! Calculate the force/acceleration on the particle at pos_1 due to the image charge
      diff = pos_1 - pos_ic
      r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
      Image_Charge_Torus_single = (-1.0d0)*(diff*q_ic/r**3)
    end if
end function Image_Charge_Torus_single

!-------------------------------------------!
! Interpolate the image charge of an electron at pos_2 from the tabulated
! image charge data (inverse distance weighting over the four nearest
! tabulated electron positions).
! Returns in_range = .false. when pos_2 is outside the range of the table.
!
! The interpolation depends only on the source electron position (pos_2).
! The N^2 pair loops therefore call Prepare_Image_Charge_Torus once per
! call to interpolate every particle's image charge up front (through
! ptr_Image_Charge_Prepare), and then look the source up by particle index
! with Image_Charge_Torus_four_idx (through ptr_Image_Charge_effect_idx)
! instead of redoing the kd-tree search and interpolation for every pair.
subroutine Torus_Image_Set(pos_2, pos_ic, q_ic, in_range)
    double precision, dimension(1:3), intent(in)  :: pos_2
    double precision, dimension(1:3), intent(out) :: pos_ic ! Position of the image charge
    double precision, intent(out)                 :: q_ic ! Charge of the image charge
    logical, intent(out)                          :: in_range

    ! Local variables
    integer, parameter               :: nn = 4 ! number of nearest neighbors to find
    integer, parameter               :: p = 1 ! Power for the inverse distance weighting
    double precision, parameter      :: eps = length_scale**2 ! Small length to avoid division by zero at a tabulated point
    type(kdtree2_result)             :: kd_results(1:nn) ! results from the kd-tree
    double precision, dimension(1:4) :: w ! Weights for the interpolation
    integer                          :: k, idx

    ! Check if the position is within the bounds of the image charge data
    if (pos_2(1) < image_min_x .or. pos_2(1) > image_max_x .or. &
        pos_2(2) < image_min_y .or. pos_2(2) > image_max_y .or. &
        pos_2(3) < image_min_z .or. pos_2(3) > image_max_z) then
        in_range = .false.
        pos_ic = 0.0d0
        q_ic = 0.0d0
        return
    end if
    in_range = .true.

    ! Look up the nearest tabulated electron positions
    ! (thread safe, threadprivate search record in kdtree2)
    call kdtree2_n_nearest(tp=kd_tree_image, qv=pos_2, nn=nn, results=kd_results)

    ! Inverse distance weights w = 1/d^p.
    ! Note: kdtree2 returns SQUARED distances, hence the sqrt.
    w(1:nn) = 1.0d0/(sqrt(kd_results(1:nn)%dis) + eps)**p

    ! Normalize the weights
    w = w / sum(w)

    ! Interpolate the image charge position and charge
    pos_ic = 0.0d0
    q_ic = 0.0d0
    do k = 1, nn
      idx = kd_results(k)%idx
      pos_ic = pos_ic + w(k)*kd_image_pos(:, idx)
      q_ic = q_ic + w(k)*kd_image_q(idx)
    end do
end subroutine Torus_Image_Set

!-------------------------------------------!
! Force-like field at pos_1 from an interpolated image charge,
! to be multiplied with q_1/(4 pi epsilon_0) by the caller.
pure function Torus_IC_Force(pos_1, pos_ic, q_ic) result(force)
    double precision, dimension(1:3)             :: force
    double precision, dimension(1:3), intent(in) :: pos_1, pos_ic
    double precision, intent(in)                 :: q_ic

    double precision, dimension(1:3) :: diff
    double precision                 :: r

    ! Distance from pos_1 to the image charge, with a small guard
    ! against r = 0 (division by zero)
    diff = pos_1 - pos_ic
    r = sqrt( sum(diff**2) + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening

    ! (-1.0) since the charges are opposite
    force = (-1.0d0)*(diff*q_ic/r**3)
end function Torus_IC_Force

!-------------------------------------------!
! Image charge effect of a particle at pos_2 on the particle at pos_1,
! interpolated from the four nearest tabulated positions
function Image_Charge_Torus_four(pos_1, pos_2)
    double precision, dimension(1:3)             :: Image_Charge_Torus_four ! Image charge effect
    double precision, intent(in), dimension(1:3) :: pos_1 ! Position of the particle we are calculating the force/acceleration on
    double precision, intent(in), dimension(1:3) :: pos_2 ! Position of the particle that is acting on the particle at pos_1

    ! Local variables
    double precision, dimension(1:3) :: pos_ic ! Position of the image charge
    double precision                 :: q_ic ! Charge of the image charge
    logical                          :: in_range

    call Torus_Image_Set(pos_2, pos_ic, q_ic, in_range)

    if (in_range .eqv. .true.) then
      Image_Charge_Torus_four = Torus_IC_Force(pos_1, pos_ic, q_ic)
    else
      ! The charge is outside the range of the image charge model
      Image_Charge_Torus_four = 0.0d0
    end if
end function Image_Charge_Torus_four

!-------------------------------------------!
! Image charge effect of particle idx_2 on the particle at pos_1, served
! from the cache built by Prepare_Image_Charge_Torus. Particles added
! after the cache was built (idx_2 > ic_cache_n) fall back to the direct
! computation.
function Image_Charge_Torus_four_idx(pos_1, idx_2)
    double precision, dimension(1:3)             :: Image_Charge_Torus_four_idx ! Image charge effect
    double precision, intent(in), dimension(1:3) :: pos_1 ! Position of the particle we are calculating the force/acceleration on
    integer, intent(in)                          :: idx_2 ! Index of the particle that is acting on the particle at pos_1

    if (idx_2 <= ic_cache_n) then
      if (ic_cache_ok(idx_2) .eqv. .true.) then
        Image_Charge_Torus_four_idx = Torus_IC_Force(pos_1, ic_cache_pos(:, idx_2), ic_cache_q(idx_2))
      else
        ! The charge is outside the range of the image charge model
        Image_Charge_Torus_four_idx = 0.0d0
      end if
    else
      Image_Charge_Torus_four_idx = Image_Charge_Torus_four(pos_1, particles_cur_pos(:, idx_2))
    end if
end function Image_Charge_Torus_four_idx

!-------------------------------------------!
! Interpolate the image charge of every particle in the system into the
! module cache (one kd-tree search per particle instead of one per pair).
! Called by the pair loops through ptr_Image_Charge_Prepare; the cache is
! valid until the particles move.
subroutine Prepare_Image_Charge_Torus()
    integer :: j

    ! Grow the cache arrays if needed (amortized)
    if (allocated(ic_cache_q)) then
      if (size(ic_cache_q) < nrPart) then
        deallocate(ic_cache_pos, ic_cache_q, ic_cache_ok)
      end if
    end if
    if (.not. allocated(ic_cache_q)) then
      allocate(ic_cache_pos(1:3, 1:max(2*nrPart, 1024)))
      allocate(ic_cache_q(1:max(2*nrPart, 1024)))
      allocate(ic_cache_ok(1:max(2*nrPart, 1024)))
    end if

    !$OMP PARALLEL DO PRIVATE(j) SHARED(nrPart, particles_cur_pos, ic_cache_pos, ic_cache_q, ic_cache_ok)
    do j = 1, nrPart
      call Torus_Image_Set(particles_cur_pos(:, j), ic_cache_pos(:, j), ic_cache_q(j), ic_cache_ok(j))
    end do
    !$OMP END PARALLEL DO

    ic_cache_n = nrPart

end subroutine Prepare_Image_Charge_Torus

!-------------------------------------------!
! Generate a random position on the surface of the torus
subroutine Get_Random_Surface_Pos(pos, pos_torus)
    double precision, dimension(1:3), intent(out) :: pos
    double precision, dimension(1:3), intent(out)  :: pos_torus ! Toroidal coordinates
    double precision, dimension(1:2) :: phi_theta

    double precision, dimension(1:2) :: rnd
    double precision :: rad

    ! Get random numbers
    call random_number(rnd)

    ! Generate random angles
    !phi = 1.0d0 * pi * rnd(1)
    ! Bias phi toward pi/2
    ! p(x) = 1/2 * sin(x) for x in [0, pi]
    ! CDF is F(x) = 1/2 * (1 - cos(x))
    ! Inverse CDF is x = acos(1 - 2y)
    !phi = acos(1.0d0 - 2.0d0 * rnd(1)) ! biased toward pi/2

    ! Bias twoards phi = pi/2 using normal distribution
    ! Bias theta toward pi using normal distribution
    phi_theta = box_muller([pi/2.0d0, 0.0d0], [pi/16.0d0, pi/4.0d0])

    !! Warp phi to be in [0, pi] using modulo
    !phi_theta(1) = modulo(phi_theta(1), pi)

    ! Warp phi to be in +-rad around pi/2
    rad = 10.0d0*pi/180.0d0 ! 10 degrees in radians
    phi_theta(1) = (pi/2.0d0 - rad) + modulo(phi_theta(1) - (pi/2.0d0 - rad), 2.0d0*rad)

    !! Warp theta to be in [0, 2pi] using modulo
    !phi_theta(2) = modulo(phi_theta(2), 2.0d0*pi)

    ! Constrain theta to be [-pi/4, pi/4] using modulo
    !phi_theta(2) = modulo(phi_theta(2) + pi/4.0d0, pi/2.0d0) - pi/4.0d0
    ! Constrain theta to be [-rad, rad]
    if (phi_theta(2) < -rad) then
        phi_theta(2) = -rad + modulo( -rad - phi_theta(2), 2.0d0*rad )
    else if (phi_theta(2) > rad) then
        phi_theta(2) = rad - modulo( phi_theta(2) - rad, 2.0d0*rad )
    end if

    ! theta uniformly distributed in [0, 2pi]
    !theta = 2.0d0 * pi * rnd(2)

    pos_torus(1) = rho
    pos_torus(2) = phi_theta(1)
    pos_torus(3) = phi_theta(2)

    ! Calculate the xyz position on the surface of the torus
    pos = Convert_to_xyz(pos_torus)

    if (pos(3) < R_z/2.0d0) then
        print *, 'Warning: pos(3) < R_z/2.0d0 (Get_Random_Surface_Pos)'
        print *, 'pos = ', pos
        print *, 'pos_torus = ', pos_torus
        error stop 1
    end if
end subroutine Get_Random_Surface_Pos

function Field_Normal(pos, pos_torus, F)
    double precision                             :: Field_Normal
    double precision, dimension(1:3), intent(in) :: pos ! Position to calculate the field normal at
    double precision, dimension(1:3), intent(in) :: pos_torus ! Position of in toroidal coordinates
    double precision, dimension(1:3), intent(in) :: F ! Electric field at the point
    double precision, dimension(1:3)             :: unit_vector ! Unit vector from the surface at pos

    double precision :: phi, theta

    ! Calculate the angles from the position
    !phi = pos_torus(2)
    !theta = pos_torus(3)

    ! Get a unit vector from the surface at pos
    unit_vector = Get_Unit_Vector(pos_torus)

    ! Calculate the normal vector to the surface
    Field_Normal = dot_product(unit_vector, F)
end function Field_Normal

!-------------------------------------------!
! Calculate the unit vector from the surface at pos
! Check this!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
function Get_Unit_Vector(pos_torus)
    double precision, dimension(1:3)             :: Get_Unit_Vector
    double precision, dimension(1:3), intent(in) :: pos_torus ! Position of in toroidal coordinates

    double precision :: phi, theta

    ! Calculate the angles from the position
    ! rho is fixed, should be rho = pos_torus(1)
    !phi = pos_torus(2)
    !theta = pos_torus(3)

    ! Get a unit vector from the surface at pos
    ! Unit vector is [ sin(theta), cos(theta)*cos(phi), cos(theta)*sin(phi) ]
    Get_Unit_Vector(1) = sin(pos_torus(3))
    Get_Unit_Vector(2) = cos(pos_torus(3))*cos(pos_torus(2))
    Get_Unit_Vector(3) = cos(pos_torus(3))*sin(pos_torus(2))
end function Get_Unit_Vector

!-------------------------------------------!
! Convert from toroidal coordinates to Cartesian coordinates
function Convert_to_xyz(pos_torus)
    double precision, dimension(1:3)             :: Convert_to_xyz
    double precision, dimension(1:3), intent(in) :: pos_torus ! Position of in toroidal coordinates

    ! Calculate the position on the surface of the torus
    Convert_to_xyz(1) = rho * sin(pos_torus(3))
    Convert_to_xyz(2) = (R_y + rho * cos(pos_torus(3))) * cos(pos_torus(2))
    Convert_to_xyz(3) = (R_z + rho * cos(pos_torus(3))) * sin(pos_torus(2))
end function Convert_to_xyz

!-------------------------------------------!
! Convert from Cartesian coordinates to toroidal coordinates
! Check this!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
function Convert_to_torus(pos)
    double precision, dimension(1:3)             :: Convert_to_torus
    double precision, dimension(1:3), intent(in) :: pos ! Position to calculate the toroidal coordinates at

    ! Calculate the toroidal coordinates
    Convert_to_torus(1) = rho
    Convert_to_torus(2) = atan2(pos(1), pos(2))
    Convert_to_torus(3) = atan2(pos(3), pos(2))
end function Convert_to_torus

!-------------------------------------------!
! Metropolis-Hastings algorithm for the torus
subroutine Metropolis_Hastings_Torus(ndim_in, F_out, F_norm_out, pos_xyz_out, n_vec)
    integer, intent(in)                           :: ndim_in
    double precision, dimension(1:3), intent(out) :: F_out
    double precision, intent(out)                 :: F_norm_out
    double precision, dimension(1:3), intent(out) :: pos_xyz_out
    double precision, dimension(1:3), intent(out) :: n_vec

    ! Parameters for tuning the standard deviation
    integer :: total_iter ! Total number of iterations
    double precision, dimension(1:2) :: std_xy

    ! Local variables
    double precision, dimension(1:3) :: F_cur, F_new
    double precision, dimension(1:3) :: pos_cur, pos_new
    double precision, dimension(1:3) :: pos_cur_torus, pos_new_torus
    !double precision, dimension(1:3) :: n_vec_cur, n_vec_new
    double precision :: F_norm, F_norm_new, F_norm_cur
    double precision :: alpha, rnd

    integer :: IFAIL, k
    integer :: accepted, rejected

    ! Initialize the counters here and NOT in their declarations: an
    ! initializer on a local variable implies the SAVE attribute, so the
    ! values would persist between calls. That made every chain after the
    ! first one exit the jump loop below after a single jump, because
    ! total_iter already held the value from the previous call.
    total_iter = 0
    accepted = 0
    rejected = 0

    ! Initialize the output variables
    F_out = 0.0d0
    F_norm_out = 0.0d0
    pos_xyz_out = 0.0d0

    ! Standard deviations for the jumps in the Metropolis-Hastings algorithm
    std_xy(1) = 0.005d0 * pi ! Standard deviation for phi
    std_xy(2) = 0.005d0 * 2.0d0*pi  ! Standard deviation for theta

    ! Get an initial position for the particle
    k = 0
    do
        call Get_Random_Surface_Pos(pos_cur, pos_cur_torus)

        F_cur = Calc_Field_at(pos_cur, pos_cur_torus, .true.)
        F_norm_cur = Field_Normal(pos_cur, pos_cur_torus, F_cur)

        if (F_norm_cur < 0.0d0) then
            ! The field is favorable for emission
            exit
        end if

        if (k > 100000) then
            print *, 'RUMDEED: ERROR: Unable to find a position for the particle (Metropolis_Hastings_Torus)'
            error stop 1
        else
            k = k + 1
        end if
    end do

    ! Do the Metropolis-Hastings algorithm
    do
        call Jump_MH(pos_cur, pos_cur_torus, pos_new, pos_new_torus, std_xy)

        F_new = Calc_Field_at(pos_new, pos_new_torus, .true.)
        F_norm_new = Field_Normal(pos_new, pos_new_torus, F_new)
        alpha = Get_Jump_Probability(F_norm_cur, F_norm_new)

        ! Accept or reject the jump
        call random_number(rnd)
        if (rnd <= alpha) then
            ! Accept the jump
            accepted = accepted + 1

            ! Update the position
            pos_cur = pos_new
            pos_cur_torus = pos_new_torus

            ! Update the electric field
            F_cur = F_new
            F_norm_cur = F_norm_new

            !write (unit=ud_mh, iostat=IFAIL) cur_time, pos_xyz_cur/length_scale, sec_cur, pos_cur
        else
            ! Reject the jump
            rejected = rejected + 1
        end if

        total_iter = total_iter + 1
        if (total_iter >= ndim_in) exit
    end do

    ! Set the output variables
    pos_xyz_out = pos_cur
    n_vec = Get_Unit_Vector(pos_cur_torus)
    F_out = F_cur
    F_norm_out = F_norm_cur
end subroutine Metropolis_Hastings_Torus

!-------------------------------------------!
! Log of the target distribution of the v2 torus sampler: the current
! density J = Elec_Supply_V2 * Escape_Prob times the h_phi part of the
! surface area element of the (phi, theta) parametrization -- the same
! expression that integrand_cuba_torus_simple integrates for the number of
! electrons to emit. Do_Field_Emission_Torus_simple emits every candidate,
! so with this target the emitted positions follow the current density
! over the emission patch. h_theta = rho is constant and cancels in the
! Metropolis ratio, as does the time step factor inside Elec_Supply_V2.
! The tiny() guard catches a J that underflows to zero (Escape_Prob also
! returns exactly zero in its guarded cases). F_norm must be < 0.
double precision function Torus_target_log(F_norm, pos, phi, theta)
    double precision, intent(in)                 :: F_norm
    double precision, dimension(1:3), intent(in) :: pos
    double precision, intent(in)                 :: phi, theta

    double precision :: h_phi

    h_phi = sqrt((R_y + rho*cos(theta))**2*sin(phi)**2 &
        &      + (R_z + rho*cos(theta))**2*cos(phi)**2)

    Torus_target_log = log(max(Elec_Supply_V2(F_norm, pos)*Escape_Prob(F_norm, pos), tiny(1.0d0))) &
                   & + log(h_phi)
end function Torus_target_log

!-------------------------------------------!
! Metropolis-Hastings algorithm for the torus (second version, used by
! Do_Field_Emission_Torus_simple).
!
! The chain moves in the (phi, theta) angles over the emission patch at
! the top of the torus and samples positions proportional to the current
! density times the surface area element (Torus_target_log above), i.e.
! the integrand of the electron supply integral. The caller emits every
! candidate, so the emitted positions follow the current density.
! (The original Metropolis_Hastings_Torus above targets |F_normal| in the
! (phi, theta) coordinate measure. That is much flatter than the current
! density, which is exponential in the field, and it misses the area
! element. It is kept for reference.)
!
! The proposal is a Gaussian step in (phi, theta), reflected at the patch
! edges. The first MH_warmup_torus of the jumps use the large fixed step
! MH_init_torus, after that the adapted step MH_std_torus, fixed within a
! chain and updated once per chain from its acceptance rate.
subroutine Metropolis_Hastings_Torus_v2(ndim_in, F_out, F_norm_out, pos_xyz_out, n_vec)
    integer, intent(in)                           :: ndim_in
    double precision, dimension(1:3), intent(out) :: F_out
    double precision, intent(out)                 :: F_norm_out
    double precision, dimension(1:3), intent(out) :: pos_xyz_out
    double precision, dimension(1:3), intent(out) :: n_vec

    double precision, dimension(1:3) :: F_cur, F_new
    double precision, dimension(1:3) :: pos_cur, pos_new
    double precision, dimension(1:3) :: pos_cur_torus, pos_new_torus
    double precision                 :: F_norm_cur, F_norm_new
    double precision                 :: sup_cur, sup_new ! Log of the chain target
    double precision                 :: alpha, rnd
    double precision, dimension(1:2) :: std, rnd2
    integer                          :: i, k, ndim_first
    integer                          :: acc, rej ! Accepted/rejected jumps after the warmup

    acc = 0
    rej = 0
    ndim_first = nint(ndim_in*MH_warmup_torus)

    ! Warmup step size, MH_init_torus of the patch size
    std(1:2) = 2.0d0*rad_patch*MH_init_torus

    ! Get a random initial position, uniform in (phi, theta) over the patch
    k = 0
    do ! Infinite loop, we try to find a favourable position to start from
        call random_number(rnd2)
        pos_cur_torus(1) = rho
        pos_cur_torus(2) = (pi/2.0d0 - rad_patch) + 2.0d0*rad_patch*rnd2(1)
        pos_cur_torus(3) = -rad_patch + 2.0d0*rad_patch*rnd2(2)
        pos_cur = Convert_to_xyz(pos_cur_torus)

        F_cur = Calc_Field_at(pos_cur, pos_cur_torus, .true.)
        F_norm_cur = Field_Normal(pos_cur, pos_cur_torus, F_cur)

        if (F_norm_cur < 0.0d0) then
            exit ! The field is favorable for emission
        end if

        k = k + 1
        if (k > 10000) then
            ! Mark the chain as failed with defined outputs. The caller
            ! checks the sign of F_norm_out and skips the emission.
            pos_cur_torus(1) = rho
            pos_cur_torus(2) = pi/2.0d0
            pos_cur_torus(3) = 0.0d0
            pos_xyz_out = Convert_to_xyz(pos_cur_torus)
            n_vec = Get_Unit_Vector(pos_cur_torus)
            F_out = 0.0d0
            F_norm_out = 1.0d0
            print *, 'RUMDEED: WARNING: Unable to find a position for the particle (Metropolis_Hastings_Torus_v2)'
            return
        end if
    end do

    sup_cur = Torus_target_log(F_norm_cur, pos_cur, pos_cur_torus(2), pos_cur_torus(3))

    ! Do the Metropolis-Hastings jumps
    do i = 1, ndim_in

        ! After the warmup the jumps use the adapted step size. It is only
        ! updated between chains, so the kernel is fixed within a chain.
        if (i > ndim_first) then
            std(1:2) = 2.0d0*rad_patch*MH_std_torus
        end if

        ! Gaussian step in (phi, theta)
        pos_new_torus(2:3) = box_muller(pos_cur_torus(2:3), std)
        pos_new_torus(1) = rho ! rho is fixed

        ! Reflect phi and theta at the edges of the emission patch. With
        ! the step limits above a jump needs at most one reflection; a
        ! longer one (only possible far out in the tail of the warmup
        ! step) is rejected below.
        if (pos_new_torus(2) < (pi/2.0d0 - rad_patch)) then
            pos_new_torus(2) = (pi - 2.0d0*rad_patch) - pos_new_torus(2)
        else if (pos_new_torus(2) > (pi/2.0d0 + rad_patch)) then
            pos_new_torus(2) = (pi + 2.0d0*rad_patch) - pos_new_torus(2)
        end if
        if (pos_new_torus(3) < -rad_patch) then
            pos_new_torus(3) = -2.0d0*rad_patch - pos_new_torus(3)
        else if (pos_new_torus(3) > rad_patch) then
            pos_new_torus(3) = 2.0d0*rad_patch - pos_new_torus(3)
        end if

        if ((abs(pos_new_torus(2) - pi/2.0d0) > rad_patch) .or. &
          & (abs(pos_new_torus(3)) > rad_patch)) then
            if (i > ndim_first) rej = rej + 1
            cycle ! Still outside the patch after one reflection, reject the jump
        end if

        pos_new = Convert_to_xyz(pos_new_torus)

        F_new = Calc_Field_at(pos_new, pos_new_torus, .true.)
        F_norm_new = Field_Normal(pos_new, pos_new_torus, F_new)

        ! An unfavorable field means zero current, i.e. the jump is rejected
        if (F_norm_new >= 0.0d0) then
            if (i > ndim_first) rej = rej + 1
            cycle
        end if

        sup_new = Torus_target_log(F_norm_new, pos_new, pos_new_torus(2), pos_new_torus(3))

        alpha = sup_new - sup_cur ! Log of the Metropolis ratio

        if (sup_new >= sup_cur) then
            pos_cur = pos_new
            pos_cur_torus = pos_new_torus
            F_cur = F_new
            F_norm_cur = F_norm_new
            sup_cur = sup_new
            if (i > ndim_first) acc = acc + 1
        else
            call random_number(rnd)
            if (log(rnd) <= alpha) then
                pos_cur = pos_new
                pos_cur_torus = pos_new_torus
                F_cur = F_new
                F_norm_cur = F_norm_new
                sup_cur = sup_new
                if (i > ndim_first) acc = acc + 1
            else
                if (i > ndim_first) rej = rej + 1
            end if
        end if
    end do

    ! The acceptance rate of this chain drives one update of the shared
    ! step size. A high acceptance rate means the steps are too small, so
    ! the step grows.
    if (acc + rej > 0) then
        a_rate_torus = DBLE(acc) / DBLE(acc + rej)
        MH_std_torus = MH_std_torus * exp(MH_gain_torus*(a_rate_torus - MH_target_torus))
        ! Limits on how big or low the step can be
        if (MH_std_torus > MH_std_max_torus) then
            MH_std_torus = MH_std_max_torus
        else if (MH_std_torus < MH_std_min_torus) then
            MH_std_torus = MH_std_min_torus
        end if
    end if

    ! Set the output variables
    pos_xyz_out = pos_cur
    n_vec = Get_Unit_Vector(pos_cur_torus)
    F_out = F_cur
    F_norm_out = F_norm_cur
end subroutine Metropolis_Hastings_Torus_v2

function Get_Jump_Probability(F_norm_cur, F_norm_new) result(alpha)
    double precision, intent(in) :: F_norm_cur ! Normal field at current position
    double precision, intent(in) :: F_norm_new ! Normal field at proposed position
    double precision :: alpha

    if (F_norm_new >= 0.0d0) then
      alpha = 0.0d0
    else
      alpha = F_norm_new / F_norm_cur
    end if

end function Get_Jump_Probability

!-------------------------------------------!
! Jump in the Metropolis-Hastings algorithm
subroutine Jump_MH(pos_cur, pos_torus, pos_new, pos_new_torus, std_xy)
    double precision, dimension(1:3), intent(in)  :: pos_cur
    double precision, dimension(1:3), intent(in)  :: pos_torus
    double precision, dimension(1:3), intent(out) :: pos_new
    double precision, dimension(1:3), intent(out) :: pos_new_torus
    double precision, dimension(1:2), intent(in)  :: std_xy

    double precision :: rad

    ! Generate a new position on the surface from the current position
    pos_new_torus(2:3) = box_muller(pos_torus(2:3), std_xy) ! Jump in phi and theta

    ! Sanity check to make sure jump is not too large
    if (abs(pos_new_torus(2) - pos_torus(2)) > 0.25d0*pi) then
      print *, 'RUMDEED: ERROR: Jump in phi too large (Jump_MH)'
      print *, 'pos_cur = ', pos_cur
      print *, 'pos_torus = ', pos_torus
      print *, 'pos_new_torus = ', pos_new_torus
      print *, 'Jump in phi = ', abs(pos_new_torus(2) - pos_torus(2))
      print *, 'std_xy(1) = ', std_xy(1)
      error stop 1
    end if
    if (abs(pos_new_torus(3) - pos_torus(3)) > 0.25d0*2.0d0*pi) then
      print *, 'RUMDEED: ERROR: Jump in theta too large (Jump_MH)'
      print *, 'pos_cur = ', pos_cur
      print *, 'pos_torus = ', pos_torus
      print *, 'pos_new_torus = ', pos_new_torus
      print *, 'Jump in theta = ', abs(pos_new_torus(3) - pos_torus(3))
      print *, 'std_xy(2) = ', std_xy(2)
      error stop 1
    end if

    pos_new_torus(1) = rho ! rho is fixed

    ! Check the angles are within the limits and rebound if necessary
    !! phi is between 0 and pi
    !if (pos_new_torus(2) < 0.0d0) then
    !  pos_new_torus(2) = -1.0d0*pos_new_torus(2)
    !else if (pos_new_torus(2) >= pi) then
    !  pos_new_torus(2) = 2.0d0*pi - pos_new_torus(2) ! Reflect back, d = P - L, P' = L - d = 2L - P
    !end if

    ! keep phi around pi/2 +- rad, reflect back if out of bounds
    rad = 10.0d0*pi/180.0d0 ! 10 degrees in radians
    if (pos_new_torus(2) < (pi/2.0d0 - rad)) then
      pos_new_torus(2) = (pi - 2.0d0*rad) - pos_new_torus(2) ! reflect at pi/2 - rad
    else if (pos_new_torus(2) > (pi/2.0d0 + rad)) then
      pos_new_torus(2) = (pi + 2.0d0*rad) - pos_new_torus(2) ! reflect at pi/2 + rad
    end if

    !! theta is between 0 and 2*pi, use modulo
    !pos_new_torus(3) = modulo(pos_new_torus(3), 2.0d0*pi)

    ! theta is between +-rad, reflect back if out of bounds
    if (pos_new_torus(3) < -rad) then
      pos_new_torus(3) = -rad + ( -rad - pos_new_torus(3) )
    else if (pos_new_torus(3) > rad) then
      pos_new_torus(3) = rad - ( pos_new_torus(3) - rad )
    end if

    ! Calculate the x and y coordinates
    pos_new = Convert_to_xyz(pos_new_torus)

    if (pos_new(3) < R_z/2.0d0) then
      print *, 'RUMDEED: ERROR: New position out of bounds (Jump_MH)'
      print *, 'pos_cur = ', pos_cur
      print *, 'pos_torus = ', pos_torus
      print *, 'pos_new = ', pos_new
      print *, 'pos_new_torus = ', pos_new_torus
      error stop 1
    end if
end subroutine Jump_MH


!----------------------------------------------------------------------------------------
! The functions v_y and t_y are because of the image charge effect in the FN equation.
! The approximation for v_y and t_y are taken from
! Forbes, R. G., & Deane, J. H. (2007, November).
! "Reformulation of the standard theory of Fowler–Nordheim tunnelling and cold field electron emission."
! In Proceedings of the Royal Society of London A: Mathematical,
! Physical and Engineering Sciences (Vol. 463, No. 2087, pp. 2907-2927). The Royal Society.
!
double precision function v_y(F, pos)
  double precision, intent(in)                 :: F
  double precision, dimension(1:3), intent(in) :: pos
  !integer                                      :: emit = 1
  double precision                             :: l

  if (image_charge .eqv. .true.) then
    l = l_const * (-1.0d0*F) / w_theta_pos_tip(pos)**2 ! l = y^2, y = 3.79E-4 * sqrt(F_old) / w_theta
    if (l > 1.0d0) then
      l = 1.0d0
    end if
    if (l > 0.0d0) then
      v_y = 1.0d0 - l + 1.0d0/6.0d0 * l * log(l)
    else
      v_y = 1.0d0 ! F >= 0 gives l <= 0: use the l -> 0 limit, log(l) would be NaN
    end if
  else
    v_y = 1.0d0
  end if
end function v_y

double precision function t_y(F, pos)
  double precision, intent(in)                 :: F
  double precision, dimension(1:3), intent(in) :: pos
  !integer                                      :: emit = 1
  double precision                             :: l

  if (image_charge .eqv. .true.) then
    l = l_const * (-1.0d0*F) / w_theta_pos_tip(pos)**2 ! l = y^2, y = 3.79E-4 * sqrt(F_old) / w_theta
    if (l > 1.0d0) then
      ! Clamp exactly like v_y above and count the clamp (audit B2). l exceeds 1
      ! routinely at high fields, where the approximation is out of range, so
      ! only the first clamp of the run is printed; main.F90 reports the total.
      if (FN_l_Clamp_First()) then
        print *, 'Error: l > 1.0'
        print *, 'l = ', l, ', F = ', F
        print *, 'x = ', pos(1)/length_scale, 'y = ', pos(2)/length_scale, ' z = ', pos(3)/length_scale
      end if
      l = 1.0d0
    end if

    if (l > 0.0d0) then
      t_y = 1.0d0 + l*(1.0d0/9.0d0 - 1.0d0/18.0d0*log(l))
    else
      t_y = 1.0d0 ! F >= 0 gives l <= 0: use the l -> 0 limit, log(l) would be NaN
    end if
  else
    t_y = 1.0d0
  end if
end function t_y

!-----------------------------------------------------------------------------
! This function returns the escape probability of the Electrons.
! Escape_prob = exp(-b_FN*w_theta^(3/2)*v_y/F) .
double precision function Escape_Prob(F, pos)
  double precision, intent(in)                 :: F
  double precision, dimension(1:3), intent(in) :: pos
  double precision :: exponent_val
  double precision, parameter :: tinyF = 1.0d-300
  double precision, parameter :: exp_clamp = 700.0d0

  ! Guard against zero or extremely small field to avoid division by zero
  if (abs(F) < tinyF) then
    Escape_Prob = 0.0d0
    return
  end if

  exponent_val = b_FN * (sqrt(w_theta_pos_tip(pos)))**3 * v_y(F, pos) / abs(F)

  ! If exponent is NaN or infinite, return zero probability
  if (.not. (exponent_val == exponent_val)) then
    Escape_Prob = 0.0d0
    return
  end if

  ! If exponent is non-negative the expression would give >1 (unphysical here) => clamp to 1
  if (exponent_val >= 0.0d0) then
    Escape_Prob = 1.0d0
    return
  end if

  ! Avoid overflow/underflow issues for extreme negative exponents:
  if (exponent_val < -exp_clamp) then
    Escape_Prob = 0.0d0
  else
    Escape_Prob = exp(exponent_val)
  end if

  ! Ensure numerical bounds [0,1]
  if (Escape_Prob < 0.0d0) Escape_Prob = 0.0d0
  if (Escape_Prob > 1.0d0) Escape_Prob = 1.0d0

end function Escape_Prob


!-----------------------------------------------------------------------------
! A simple function that calculates
! A_FN/(t**2(l)*w_theta(x,y)) F**2(x,y)
! pos: Position to calculate the function
! F: The z-component of the field at par_pos, it should be F < 0.0d0.
double precision function Elec_Supply_V2(F, pos)
  double precision, dimension(1:3), intent(in) :: pos
  double precision,                 intent(in) :: F
  !integer                                      :: emit = 1

  Elec_Supply_V2 = time_step_div_q0 * a_FN/(t_y(F, pos)**2*w_theta_pos_tip(pos)) * F**2
end function Elec_Supply_V2

double precision function w_theta_pos_tip(pos)
  double precision, dimension(1:3), intent(in) :: pos

  w_theta_pos_tip = 4.65d0
end function w_theta_pos_tip


!-------------------------------------------!
! Do the surface integration for the torus
subroutine Do_Surface_Integration_simple(N_sup)
    double precision, intent(out) :: N_sup ! Number of electrons

    integer                          :: nregions, neval, fail, IFAIL
    double precision, dimension(1:1) :: integral, error, prob

    ! Initialize the average field to zero
    F_avg = 0.0d0

    call Cuba_Integrate(integrand_cuba_torus_simple, 1, 0, integral, error, prob, nregions, neval, fail)

    N_sup = integral(1)

    ! Write the output variables of the integration to a file
    write(ud_integrand, '(i8, tr2, i8, tr2, i4, tr2, ES12.4, tr2, ES12.4, tr2, ES12.4)', iostat=IFAIL) &
                            & nregions, neval, fail, integral(1), error(1), prob(1)

    ! Finish calculating the average field
    F_avg = F_avg / neval
end subroutine Do_Surface_Integration_simple


  ! ----------------------------------------------------------------------------
  ! The integration function for the Cuba library
  !
  integer(c_int) function integrand_cuba_torus_simple(ndim, xx, ncomp, ff, userdata)
    ! Called from the C Cuba library: the integer arguments and the result
    ! must be integer(c_int) (see mod_cuba_integration)
    use, intrinsic :: iso_c_binding, only: c_int
    ! Input / output variables
    integer(c_int), intent(in) :: ndim ! Number of dimensions (Should be 2)
    integer(c_int), intent(in) :: ncomp ! Number of vector-components in the integrand (Always 1 here)
    integer(c_int), intent(in) :: userdata ! Additional data passed to the integral function (In our case the number of the emitter)
    double precision, intent(in), dimension(1:ndim)   :: xx ! Integration points, between 0 and 1
    double precision, intent(out), dimension(1:ncomp) :: ff ! Results of the integrand function

    ! Variables used for calculations
    double precision, dimension(1:3) :: par_pos, par_pos_org, field
    double precision                 :: field_norm
    double precision                 :: h_theta, h_phi

    ! Variables used for the transformation from the hypercube to the surface
    double precision, dimension(1:2) :: upper, lower, range
    double precision                 :: jacobian ! Jacobian of the transformation from the hypercube to the surface

    ! Other variables
    integer :: IFAIL

    ! Use toroidal coordinates for the corner surface (r, phi, theta)
    ! phi [0, pi]
    ! theta [0, 2*pi]
    upper(1:2) = (/pi, 2.0d0*pi/)
    lower(1:2) = (/0.0d0, 0.0d0/)

    ! Range
    range(1:2) = upper(1:2) - lower(1:2)

    ! rho, phi and theta coordinates of the point on the surface
    par_pos_org(1) = rho ! Fixed distance from the center of the torus
    par_pos_org(2:3) = lower(1:2) + xx(1:2)*range(1:2)

    ! Convert to cartesian coordinates
    par_pos = Convert_to_xyz(par_pos_org)
    !par_pos(1) = rho*sin(par_pos_org(3))
    !par_pos(2) = (R + rho*cos(par_pos_org(3)))*cos(par_pos_org(2))
    !par_pos(3) = (R + rho*cos(par_pos_org(3)))*sin(par_pos_org(2))

    ! Jacobian of the transformation from the hypercube (Check this!)
    h_theta = rho
    h_phi = sqrt((R_y + rho*cos(par_pos_org(3)))**2*sin(par_pos_org(2))**2 &
          & + (R_z + rho*cos(par_pos_org(3)))**2*cos(par_pos_org(2))**2)
    jacobian = h_theta * h_phi * (range(1)*range(2)) ! Jacobian of the transformation from the hypercube to the surface

    !ff(1) = 1.0d0 ! Integrand results debug

    integrand_cuba_torus_simple = 0 ! Return value to Cuba, 0 = success

    ! Calculate the electric field on the surface
    field = Calc_Field_at(par_pos, par_pos_org, .true.)
    field_norm = Field_normal(par_pos, par_pos_org, field)

    ! Add to the average field
    F_avg = F_avg + field

    ! Check if the field is favorable for emission
    if (field_norm < 0.0d0) then
      ! The field is favorable for emission
      ! Calculate the electron supply at this point
      ff(1) = Elec_Supply_V2(field_norm, par_pos)*Escape_Prob(field_norm, par_pos)
      !print *, 'Electron supply = ', Elec_Supply_V2(field_norm, par_pos)
      !print *, 'Escape probability = ', Escape_Prob(field_norm, par_pos)
      !print *, 'ff(1) = ', ff(1)
    else
    !   ! The field is NOT favorable for emission
    !   ! This point does not contribute
      !print *, 'Field not favorable for emission'
      !print *, 'field_norm = ', field_norm
      !print *, 'par_pos = ', par_pos/length_scale_cyl

      ff(1) = 0.0d0
      !pause
    end if

    ! We multiply with the jacobian because Cuba does the
    ! integration over the hybercube, i.e. from 0 to 1.
    ff(1) = jacobian*ff(1)
    !ff(1) = 1.0d0*jacobian ! Area test
    !if (userdata == sec_corner) then
    !  print *, 'ff(1) = ', ff(1)
    !end if

    !write (ud_field, "(*(E16.8, tr2))", iostat=IFAIL) &
    !                                  par_pos(1), par_pos(2), par_pos(3), &
    !                                  field(1), field(2), field(3), &
    !                                  field_norm
  end function integrand_cuba_torus_simple

end module mod_torus
