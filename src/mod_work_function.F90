!-------------------------------------------!
! Module for position dependent             !
! work function                             !
! Kristinn Torfason                         !
! 21.10.18                                  !
!-------------------------------------------!
module mod_work_function
  use mod_global

  implicit none

  public
  integer                                                 :: y_num, x_num, WORK_TYPE

  ! Checkerboard
  double precision, allocatable, dimension(:, :)          :: w_theta_arr ! 1:y_num, 1:x_num
  double precision                                        :: x_len, y_len

  ! Gaussians
  integer                                     :: num_gauss         ! Number of Gaussian points
  double precision                            :: w_theta_base      ! Base workfunction
  double precision, allocatable, dimension(:) :: w_gaussians_A     ! Amplitude
  double precision, allocatable, dimension(:) :: w_gaussians_x     ! x - center
  double precision, allocatable, dimension(:) :: w_gaussians_y     ! y - center
  double precision, allocatable, dimension(:) :: w_gaussians_std_x ! standard deviation / spread in x
  double precision, allocatable, dimension(:) :: w_gaussians_std_y ! standard deviation / spread in y

  ! Voronoi
  integer                                     :: num_vor_sites     ! Number of sites/cells in the Voronoi pattern
  double precision, allocatable, dimension(:) :: vor_sites_x       ! x-position of a site
  double precision, allocatable, dimension(:) :: vor_sites_y       ! y-position of a site
  double precision, allocatable, dimension(:) :: vor_w_theta       ! Work function in cell
  integer,          allocatable, dimension(:) :: vor_sec           ! The number for the section of the cell

  ! Circles
  integer                                     :: num_circles ! Number of circles


  ! Type of work function models
  integer, parameter :: WORK_CHECKBOARD = 1
  integer, parameter :: WORK_GAUSS      = 2
  integer, parameter :: WORK_CIRCLE     = 3
  integer, parameter :: WORK_VORONOI    = 4

  interface
    double precision function Work_fun(pos, emit, sec)
      implicit none
      double precision, dimension(1:3), intent(in) :: pos
      integer, intent(in)                          :: emit
      integer, intent(out), optional               :: sec
    end function Work_fun
  end interface
  procedure(Work_fun), pointer :: ptr_Work_fun => null()
contains

  subroutine Read_work_function()
    integer :: ud_work, IFAIL, i, j
    character(256) :: iomsg

    ! Open the file that contains information about the work function
    open(newunit=ud_work, iostat=IFAIL, iomsg=iomsg, file='work', &
       & status='OLD', form='FORMATTED', access='SEQUENTIAL', action='READ')
    if (IFAIL /= 0) then
      print *, 'RUMDEED: Failed to open file work. ABORTING'
      print *, IFAIL
      print *, iomsg
      error stop 1
    end if

    ! Read the type of work function to use
    read(unit=ud_work, FMT=*, iostat=IFAIL, iomsg=iomsg) WORK_TYPE
    if (IFAIL /= 0) then
      print '(a)', 'RUMDEED: Failed to read file work. ABORTING'
      print *, IFAIL
      print *, iomsg
      error stop 1
    end if

    select case (WORK_TYPE)
    case (WORK_CHECKBOARD)
      ! Checkerboard work function
      print '(a)', 'RUMDEED: Using checkerboard work function model'
      ptr_Work_fun => w_theta_checkerboard

      ! Read the size of matrix from the file
      read(unit=ud_work, FMT=*, iostat=IFAIL, iomsg=iomsg) y_num, x_num
      if (IFAIL /= 0) then
        print '(a)', 'RUMDEED: Failed to read matrix size from file work. ABORTING'
        print *, IFAIL
        print *, iomsg
        error stop 1
      end if

      if ((x_num < 1) .or. (y_num < 1)) then
        print '(a, i0, a, i0)', 'RUMDEED: ERROR the checkerboard size in file work must be positive, y_num = ', &
              & y_num, ', x_num = ', x_num
        error stop 1
      end if

      ! Length of each section
      x_len = 1.0d0/x_num
      y_len = 1.0d0/y_num

      ! Allocate the matrix
      allocate(w_theta_arr(1:y_num, 1:x_num))

      ! Read the matrix from the file
      do i = 1, y_num
        read(unit=ud_work, FMT=*, iostat=IFAIL, iomsg=iomsg) (w_theta_arr(i, j), j = 1, x_num)
        if (IFAIL /= 0) then
          print '(a)', 'RUMDEED: Failed to read matrix row from file work. ABORTING'
          print *, IFAIL
          print *, iomsg
          error stop 1
        end if
      end do

      ! The emission formulas take sqrt and log of the work function
      if (any(w_theta_arr <= 0.0d0)) then
        print '(a, es12.4)', 'RUMDEED: ERROR the checkerboard work function in file work must be positive, min = ', &
              & minval(w_theta_arr)
        error stop 1
      end if
    case (WORK_GAUSS)
      ! Gaussian work function
      print '(a)', 'RUMDEED: Using Gaussian work function model'
      ptr_Work_fun => w_theta_gaussian
      ! Read base work function
      ! Read number of gaussian points
      ! Read them one by one, x, y, height, width

      ! Read the base work function
      ! See Gauss function for details
      read(unit=ud_work, FMT=*, iostat=IFAIL, iomsg=iomsg) w_theta_base
      if (IFAIL /= 0) then
        print '(a)', 'RUMDEED: Failed to read base work function from file work. ABORTING'
        print *, IFAIL
        print *, iomsg
        error stop 1
      end if
      if (w_theta_base <= 0.0d0) then
        print '(a, es12.4)', 'RUMDEED: ERROR the base work function in file work must be positive, got ', w_theta_base
        error stop 1
      end if

      ! Read the number of gaussian points
      read(unit=ud_work, FMT=*, iostat=IFAIL, iomsg=iomsg) num_gauss
      if (IFAIL /= 0) then
        print '(a)', 'RUMDEED: Failed to read number of gaussian points from file work. ABORTING'
        print *, IFAIL
        print *, iomsg
        error stop 1
      end if

      ! Zero Gaussians is allowed: the work function is then w_theta_base
      if (num_gauss < 0) then
        print '(a, i0)', 'RUMDEED: ERROR the number of Gaussians in file work is negative, num_gauss = ', num_gauss
        error stop 1
      end if

      ! Allocate the storage array's
      allocate(w_gaussians_A(1:num_gauss))
      allocate(w_gaussians_x(1:num_gauss))
      allocate(w_gaussians_y(1:num_gauss))
      allocate(w_gaussians_std_x(1:num_gauss))
      allocate(w_gaussians_std_y(1:num_gauss))

      ! Read the points in one by one
      ! Each line should have
      ! A, x_c, y_c, std_x, std_y
      do i = 1, num_gauss
        read(unit=ud_work, FMT=*, iostat=IFAIL, iomsg=iomsg) w_gaussians_A(i), &
                                & w_gaussians_x(i), w_gaussians_y(i), &
                                & w_gaussians_std_x(i), w_gaussians_std_y(i)
        if (IFAIL /= 0) then
          print '(a)', 'RUMDEED: Failed to read gaussian point from file work. ABORTING'
          print *, IFAIL
          print *, iomsg
          error stop 1
        end if

        ! w_theta_gaussian divides by the spreads
        if ((w_gaussians_std_x(i) <= 0.0d0) .or. (w_gaussians_std_y(i) <= 0.0d0)) then
          print '(a, i0, a, 2es12.4)', 'RUMDEED: ERROR Gaussian ', i, &
                & ' in file work needs positive std_x and std_y, got ', w_gaussians_std_x(i), w_gaussians_std_y(i)
          error stop 1
        end if
      end do
    case (WORK_CIRCLE)
      print '(a)', 'RUMDEED: Using circle work function model'
      ptr_Work_fun => w_theta_circle
      !read(unit=ud_work, FMT=*) num_circles
    case (WORK_VORONOI)
      print '(a)', 'RUMDEED: Using Voronoi work function model'
      ptr_Work_fun => w_theta_voronoi

      ! Read the number of sites
      read(unit=ud_work, FMT=*, iostat=IFAIL, iomsg=iomsg) num_vor_sites
      if (IFAIL /= 0) then
        print '(a)', 'RUMDEED: Failed to read number of sites from file work. ABORTING'
        print *, IFAIL
        print *, iomsg
        error stop 1
      end if

      if (num_vor_sites < 1) then
        print '(a, i0)', 'RUMDEED: ERROR the number of Voronoi sites in file work must be positive, num_vor_sites = ', &
              & num_vor_sites
        error stop 1
      end if

      ! The site coordinates are scaled to emitter 1 (below). Other emitters
      ! take the value of the nearest site, which lies on emitter 1.
      if (nrEmit > 1) then
        print '(a)', 'RUMDEED: WARNING the Voronoi work function is laid out over emitter 1 only'
      end if

      ! Allocate variables
      allocate(vor_sites_x(1:num_vor_sites))
      allocate(vor_sites_y(1:num_vor_sites))
      allocate(vor_w_theta(1:num_vor_sites))
      allocate(vor_sec(1:num_vor_sites))

      ! Loop over number of sites and read in each one
      do i = 1, num_vor_sites
        read(unit=ud_work, FMT=*, iostat=IFAIL, iomsg=iomsg) vor_sites_x(i), vor_sites_y(i), vor_w_theta(i), vor_sec(i)
        if (IFAIL /= 0) then
          print '(a)', 'RUMDEED: Failed to read voronoi site from file work. ABORTING'
          print *, IFAIL
          print *, iomsg
          error stop 1
        end if
        if (vor_w_theta(i) <= 0.0d0) then
          print '(a, i0, a, es12.4)', 'RUMDEED: ERROR Voronoi site ', i, ' in file work has a non-positive work function ', &
                & vor_w_theta(i)
          error stop 1
        end if
      end do

      call Scale_Voronoi_Sites()
    case default
      print '(a)', 'RUMDEED: ERROR UNKNOWN WORK FUNCTION TYPE'
      print *, WORK_TYPE
      error stop 1
    end select

    close(unit=ud_work)
  end subroutine Read_work_function

  ! ----------------------------------------------------------------------------
  ! The size in x and y of the area that the work function patterns cover. The
  ! dimensions of a circle and a ring are the radius, and the pattern covers the
  ! enclosing square. Thermal-field emission (mode 9) emits from a rectangle
  ! whatever the emitter type is.
  pure function Emitter_Size(emit)
    integer, intent(in)              :: emit
    double precision, dimension(1:2) :: Emitter_Size

    Emitter_Size = emitters_dim(1:2, emit)
    if (EMISSION_MODE == 9) return
    if ((emitters_type(emit) == EMIT_CIRCLE) .or. (emitters_type(emit) == EMIT_RING)) then
      Emitter_Size = 2.0d0*Emitter_Size
    end if
  end function Emitter_Size

  ! ----------------------------------------------------------------------------
  ! The Voronoi sites are given on a scale from 0 to 1. Lay them out over emitter 1.
  subroutine Scale_Voronoi_Sites()
    double precision, dimension(1:2) :: vor_size

    vor_size = Emitter_Size(1)
    vor_sites_x = emitters_pos(1, 1) + vor_sites_x*vor_size(1)
    vor_sites_y = emitters_pos(2, 1) + vor_sites_y*vor_size(2)
  end subroutine Scale_Voronoi_Sites

  ! Clean up stuff
  subroutine Work_fun_cleanup()
    if (WORK_TYPE == WORK_CHECKBOARD) then
      deallocate(w_theta_arr)
    end if

    if (WORK_TYPE == WORK_GAUSS) then
      deallocate(w_gaussians_A)
      deallocate(w_gaussians_x)
      deallocate(w_gaussians_y)
      deallocate(w_gaussians_std_x)
      deallocate(w_gaussians_std_y)
    end if


    if (WORK_TYPE == WORK_VORONOI) then
      deallocate(vor_sites_x)
      deallocate(vor_sites_y)
      deallocate(vor_w_theta)
      deallocate(vor_sec)
    end if
  end subroutine Work_fun_cleanup

  ! ----------------------------------------------------------------------------
  ! Function that returns the position dependant work function.
  ! This function simply calls the function that was set in Read_work_function.
  double precision function w_theta_xy(pos, emit, sec)
    double precision, dimension(1:3), intent(in) :: pos
    integer, intent(in)                          :: emit ! Number of the emitter
    integer, intent(out), optional               :: sec

    ! Call the function set in Read_work_function. An emission module that
    ! forgot to call Read_work_function would otherwise crash on a null pointer.
    if (.not. associated(ptr_Work_fun)) then
      print '(a)', 'RUMDEED: ERROR w_theta_xy called before Read_work_function set the work function'
      error stop 1
    end if
    w_theta_xy = ptr_Work_fun(pos, emit, sec)

    !w_theta_xy = w_theta_triangle(pos, sec)
    !w_theta_xy = w_theta_checkerboard(pos, sec)
    !w_theta_xy = w_theta_checkerboard_2x2(pos, sec)
    !w_theta_xy = w_theta_constant(pos, sec)
    !w_theta_xy = w_theta_gaussian(pos, sec)

  end function w_theta_xy

  ! ----------------------------------------------------------------------------
  ! Constant work function
  !
  double precision function w_theta_constant(pos, emit, sec)
    double precision, dimension(1:3), intent(in) :: pos
    integer, intent(in)                          :: emit
    integer, intent(out), optional               :: sec

    w_theta_constant = 2.0d0

    if (present(sec) .eqv. .true.) then
      sec = 1
    end if
  end function w_theta_constant

  ! ----------------------------------------------------------------------------
  ! A Gaussian work function that dips
  !
  double precision function w_theta_gaussian(pos, emit, sec)
    double precision, intent(in), dimension(1:3) :: pos
    integer, intent(in)                          :: emit
    integer, intent(out), optional               :: sec
    double precision                             :: A
    double precision                             :: std_x, std_y
    double precision                             :: x_c, y_c
    double precision                             :: x, y
    integer                                      :: i

    x = pos(1)
    y = pos(2)

    ! Set the base value
    ! The formula is
    ! w = base + \sum A*exp( -((x-x_c)**2/(2*std_x**2) + (y-y_c)**2/(2*std_y**2)) )
    w_theta_gaussian = w_theta_base

    ! Loop over all the Gaussians
    do i = 1, num_gauss
      ! A should be in eV
      A = w_gaussians_A(i)

      ! We read in x_c and y_c in nm, convert to m
      x_c = w_gaussians_x(i) * length_scale
      y_c = w_gaussians_y(i) * length_scale

      ! We read std_x and std_y in nm, convert to m
      std_x = w_gaussians_std_x(i) * length_scale
      std_y = w_gaussians_std_y(i) * length_scale

      ! Sum upp all the Gaussians
      w_theta_gaussian = w_theta_gaussian &
                     & + A*exp(-1.0d0*( (x-x_c)**2/(2.0d0*std_x**2) + (y-y_c)**2/(2.0d0*std_y**2) ) )
    end do

    ! Section?
    if (present(sec) .eqv. .true.) then
      sec = 1
    end if
  end function w_theta_gaussian

  double precision function Check_in_circles(pos, x_s, y_s, sec)
  double precision, dimension(1:3), intent(in) :: pos
  double precision, intent(in)                 :: x_s, y_s
  integer, intent(out)                         :: sec
  double precision                             :: r, x, y
  double precision, parameter                  :: r_c = 150.0d0, r_o = 250.0d0

  x = pos(1)/length_scale - x_s
  y = pos(2)/length_scale - y_s

  r = sqrt(x**2 + y**2)

  if (r <= r_c) then
    Check_in_circles = 2.0d0
    sec = 1
  else if (r <= r_o) then
    Check_in_circles = 1.60d0
    sec = 2
  else
    Check_in_circles = 2.50d0
    sec = 3
  end if

  end function Check_in_circles

  double precision function w_theta_circle(pos, emit, sec)
  double precision, intent(in), dimension(1:3) :: pos
  integer, intent(in)                          :: emit
  integer, intent(out), optional               :: sec

  integer                                      :: sec_
  double precision                             :: r, x, y
  !double precision, parameter                  :: r_1 = 150.0d0, r_2 = 333.0d0, r_3 = 600.0d0
  !double precision, parameter                  :: r_c = 150.0d0, r_o = 250.0d0
  double precision                             :: x_s, y_s

  ! Middle
  x_s = 0.0d0
  y_s = 0.0d0
  w_theta_circle = Check_in_circles(pos, x_s, y_s, sec_)

  ! Left
  if (sec_ == 3) then
    x_s = -600.0d0
    y_s = 0.0d0
    w_theta_circle = Check_in_circles(pos, x_s, y_s, sec_)
  end if

  ! Right
  if (sec_ == 3) then
    x_s = 600.0d0
    y_s = 0.0d0
    w_theta_circle = Check_in_circles(pos, x_s, y_s, sec_)
  end if

  ! Top
  if (sec_ == 3) then
    x_s = 0.0d0
    y_s = 600.0d0
    w_theta_circle = Check_in_circles(pos, x_s, y_s, sec_)
  end if

  ! Bottom
  if (sec_ == 3) then
    x_s = 0.0d0
    y_s = -600.0d0
    w_theta_circle = Check_in_circles(pos, x_s, y_s, sec_)
  end if


  ! r = sqrt(pos(1)**2 + pos(2)**2) / length_scale

  ! if (r <= r_1) then
  !   w_theta_circle = 2.20d0
  !   sec_ = 1
  ! else if (r <= r_2) then
  !   w_theta_circle = 1.60d0
  !   sec_ = 2
  ! else if (r <= r_3) then
  !   w_theta_circle = 2.20d0
  !   sec_ = 3
  ! else
  !   w_theta_circle = 2.50d0
  !   sec_ = 4
  ! end if

  if (present(sec) .eqv. .true.) then
    sec = sec_
  end if
  end function w_theta_circle

  ! ----------------------------------------------------------------------------
  ! Triangle work function that splits the emitter in two
  ! |----|
  ! |4.7/|
  ! |0 / |
  ! | / 1|
  ! |/4.5|
  ! |----|
  !
  double precision function w_theta_triangle(pos, emit, sec)
    double precision, intent(in), dimension(1:3) :: pos
    integer, intent(in)                          :: emit
    integer, intent(out), optional               :: sec
    double precision                             :: x, y

    x = pos(1)
    y = pos(2)

    if (x > y) then
      w_theta_triangle = 4.7d0 !+ A*exp( -1.0d0*( (x-x_c)**2 + (y-y_c)**2 )/(2.0d0*B**2) )
      if (present(sec) .eqv. .true.) then
        sec = 1
      end if
    else
      w_theta_triangle = 4.5d0
      if (present(sec) .eqv. .true.) then
        sec = 2
      end if
    end if
  end function w_theta_triangle

  ! ----------------------------------------------------------------------------
  ! Checkerboard work function
  ! Takes an array and maps it to the emitter area
  ! An array like this
  ! |----|----|----|
  ! | 1  | 2  | 3  |
  ! |----|----|----|
  ! | 4  | 5  | 6  |
  ! |----|----|----|
  ! would map exactly like this to the emitter area
  !
  double precision function w_theta_checkerboard(pos, emit, sec)
    double precision, intent(in), dimension(1:3)  :: pos
    integer, intent(in)                           :: emit
    integer, intent(out), optional                :: sec
    double precision, dimension(1:3)              :: pos_scaled
    double precision                              :: x, y
    integer                                       :: x_i, y_i
    !integer, parameter                            :: emit = 1 ! Assume emitter nr. 1 for now

    if (nrEmit > 1) then
      if (mod(emit, 2) == 0) then
        w_theta_checkerboard = 2.5
      else
        w_theta_checkerboard = 2.0
      end if

      if (present(sec) .eqv. .true.) then
        sec = 1
      end if
    else

      ! To do: Read this from a file
      !w_theta_arr(1, 1:4) = (/ 4.70d0, 4.70d0, 4.70d0, 4.70d0 /)
      !w_theta_arr(2, 1:4) = (/ 4.70d0, 4.60d0, 4.60d0, 4.70d0 /)
      !w_theta_arr(3, 1:4) = (/ 4.70d0, 4.60d0, 4.60d0, 4.70d0 /)
      !w_theta_arr(4, 1:4) = (/ 4.70d0, 4.70d0, 4.70d0, 4.70d0 /)

      !w_theta_arr(1, 1:4) = (/ 4.65d0, 4.65d0, 4.65d0, 4.65d0 /)
      !w_theta_arr(2, 1:4) = (/ 4.65d0, 4.70d0, 4.70d0, 4.65d0 /)
      !w_theta_arr(3, 1:4) = (/ 4.65d0, 4.70d0, 4.70d0, 4.65d0 /)
      !w_theta_arr(4, 1:4) = (/ 4.65d0, 4.65d0, 4.65d0, 4.65d0 /)

      !w_theta_arr(1, 1:4) = (/ 4.65d0, 4.65d0, 4.65d0, 4.65d0 /)
      !w_theta_arr(2, 1:4) = (/ 4.65d0, 4.65d0, 4.65d0, 4.65d0 /)
      !w_theta_arr(3, 1:4) = (/ 4.65d0, 4.65d0, 4.65d0, 4.65d0 /)
      !w_theta_arr(4, 1:4) = (/ 4.65d0, 4.65d0, 4.65d0, 4.65d0 /)

      !w_theta_arr(1, 1:4) = (/ 4.70d0, 4.70d0, 4.70d0, 4.70d0 /)
      !w_theta_arr(2, 1:4) = (/ 4.70d0, 4.70d0, 4.70d0, 4.70d0 /)
      !w_theta_arr(3, 1:4) = (/ 4.70d0, 4.70d0, 4.70d0, 4.70d0 /)
      !w_theta_arr(4, 1:4) = (/ 4.70d0, 4.70d0, 4.70d0, 4.70d0 /)

      ! Scale x, y to unit square
      select case (emitters_Type(emit))
        case (EMIT_RECTANGLE, EMIT_RECTANGLE_SPOTS, EMIT_CIRCLE, EMIT_RING)
          ! The spot emitter is a rectangle as far as the emitter area goes, the
          ! spots only change where the particles are sampled (mod_photo_emission)
          pos_scaled(1:2) = (pos(1:2) - emitters_pos(1:2, emit)) / Emitter_Size(emit)
        case default
          ! This select used to have no default, so for any other emitter type
          ! (including the 0 the emitter array holds when EMITTERS_TYPE is
          ! missing from the input file) pos_scaled was left undefined, and both
          ! the work function and the section index were computed from
          ! indeterminate values -- floor() of a NaN also raises an invalid
          ! number exception, which stops a run compiled with
          ! -ffpe-trap=invalid. Fall back to the first section of the emitter
          ! and count it; main.F90 reports the total at the end of the run. No
          ! printing here: this function is evaluated inside print statements by
          ! some callers, and gfortran rejects I/O on a unit that is busy.
          !$OMP ATOMIC UPDATE
          nrWork_emit_type_unknown = nrWork_emit_type_unknown + 1
          w_theta_checkerboard = w_theta_arr(1, 1)
          if (present(sec) .eqv. .true.) then
            sec = 1
          end if
          return
      end select

      x = pos_scaled(1)
      y = pos_scaled(2)

      ! Calculate the position in the matrix
      x_i = floor(x/x_len) + 1
      y_i = floor(y/y_len) + 1

      ! Check the numbers
      if (x_i > x_num) then
        x_i = x_num
      else if (x_i < 1) then
        x_i = 1
      end if
      if (y_i > y_num) then
        y_i = y_num
      else if (y_i < 1) then
        y_i = 1
      end if

      ! Return the section on the emitter
      ! The numbering scheme is,
      ! |----|----|----|
      ! | 1  | 2  | 3  |
      ! |----|----|----|
      ! | 4  | 5  | 6  |
      ! |----|----|----|
      ! and so forth.
      if (present(sec) .eqv. .true.) then
        sec = x_num*(y_i - 1) + x_i
      end if

      ! Reverse the y-direction in the array
      y_i = y_num - y_i + 1

      ! if (present(sec) .eqv. .true.) then
      !   if (abs(w_theta_arr(y_i, x_i) - 2.00d0) < 1.0E-6) then
      !     sec = 1
      !   else
      !     sec = 2
      !   end if
      ! end if

      ! Return the results
      w_theta_checkerboard = w_theta_arr(y_i, x_i)
    end if

  end function w_theta_checkerboard

  double precision function w_theta_checkerboard_2x2(pos, emit, sec)
    double precision, intent(in), dimension(1:3) :: pos
    integer, intent(in)                          :: emit
    integer, intent(out), optional               :: sec
    double precision,             dimension(1:3) :: pos_scaled
    double precision                             :: x, y

    ! Scale x, y to unit square
    pos_scaled(1:2) = (pos(1:2) - emitters_pos(1:2, emit)) / emitters_dim(1:2, emit)

    x = pos_scaled(1)
    y = pos_scaled(2)

    !
    ! |---|---|
    ! | 1 | 2 |
    ! |---|---|
    ! | 3 | 4 |
    ! |---|---|
    !
    ! Use unit square coordinates
    if (x > 0.5d0) then
      if (y > 0.5d0) then
        ! 2
        w_theta_checkerboard_2x2 = 4.75d0
      else
        ! 4
        w_theta_checkerboard_2x2 = 4.68d0
      end if
    else
      if (y > 0.5d0) then
        ! 1
        w_theta_checkerboard_2x2 = 4.65d0
      else
        ! 3
        w_theta_checkerboard_2x2 = 4.72d0
      end if
    end if

    if (present(sec) .eqv. .true.) then
      sec = 1
    end if
  end function w_theta_checkerboard_2x2

  ! The function that handles the Voronoi patterns
  double precision function w_theta_voronoi(pos, emit, sec)
    double precision, intent(in), dimension(1:3) :: pos
    integer, intent(in)                          :: emit
    integer, intent(out), optional               :: sec

    integer                                      :: k, i
    double precision                             :: d, d_p

    k = -1 ! The closest point, set to invalid value at start
    d = 9.9E10 ! Distance squared to the closest point we have found so far, set it to a large number to begin with

    ! Find the site that is closest to the point and pos
    ! When the loop has finished the integer k will hold the index to the closest site.
    do i = 1, num_vor_sites

      ! Calculate the distance between pos and vor_site
      ! Note we skip taking the square root, if x**2 < y**2 then sqrt(x**2) < sqrt(y**2) also or the other way around
      d_p = (pos(1) - vor_sites_x(i))**2 + (pos(2) - vor_sites_y(i))**2

      ! Check if we have found a site that is closer to our point at pos
      if (d_p < d) then
        k = i
        d = d_p
      end if
    end do

    ! Guard against an invalid index (e.g. no sites defined). Without this a
    ! non-positive num_vor_sites would leave k = -1 and index out of bounds below.
    if (k < 1) then
      print '(a)', 'RUMDEED: ERROR no Voronoi site found (num_vor_sites < 1?). ABORTING'
      error stop 1
    end if

    ! Set the work function to the value of the closest site to pos
    w_theta_voronoi = vor_w_theta(k)

    ! Set the section
    if (present(sec) .eqv. .true.) then
      sec = vor_sec(k)
    end if
  end function w_theta_voronoi

  logical function unit_test_voronoi()
    double precision, dimension(1:3) :: pos ! Test point
    integer                          :: sec
    double precision                 :: res

    ! Set to true and then fail it later if necessary
    unit_test_voronoi = .true.

    ! Initialize to an invalid value so an unset section is caught
    sec = -1

    ! Set number of sites
    num_vor_sites = 9

    ! Allocate variables
    allocate(vor_sites_x(1:num_vor_sites))
    allocate(vor_sites_y(1:num_vor_sites))
    allocate(vor_w_theta(1:num_vor_sites))
    allocate(vor_sec(1:num_vor_sites))

    ! Set values for unit test
    vor_sites_x = (/ 0.5d0, 0.0d0, 0.0d0, 1.1d0, 0.8d0, 1.4d0, 2.33d0, 2.0d0, 2.1d0/)
    vor_sites_y = (/ 0.0d0, 1.0d0, 2.3d0, 0.0d0, 1.0d0, 2.0d0, 0.0d0, 1.25d0, 2.7d0 /)

    vor_w_theta = (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0, 5.0d0, 6.0d0, 7.0d00, 8.0d0, 9.0d0 /)
    vor_sec = (/ 1, 2, 3, 4, 5, 6, 7, 8, 9 /)

    ! Set the test point
    pos = (/ 1.5d0, 1.0d0, 0.0d0/)

    res = w_theta_voronoi(pos, 1, sec) ! Should return 8.0d0 for the work function and also 8 for the section.

    ! Check the values
    if (abs(res - 8.0d0) > 1.0d-3) unit_test_voronoi = .false.
    if (sec /= 8) unit_test_voronoi = .false.

    ! Try another point
    pos = (/ 1.0d0/3.0d0, 5.0d0/3.0d0, 0.0d0 /)

    res = w_theta_voronoi(pos, 1, sec) ! Should return 3.0d0 for the work function and also 3 for the section.

    ! Check the values
    if (abs(res - 3.0d0) > 1.0d-3) unit_test_voronoi = .false.
    if (sec /= 3) unit_test_voronoi = .false.

    ! Clean up
    deallocate(vor_sites_x)
    deallocate(vor_sites_y)
    deallocate(vor_w_theta)
    deallocate(vor_sec)
  end function unit_test_voronoi
end module mod_work_function
