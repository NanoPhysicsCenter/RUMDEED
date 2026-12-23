! ----------------------------------------------------------------------------
! Planar image charge partner series (the body of Force_Image_charges_v2 in
! mod_verlet, see that function for the physics). Inlined into the OpenACC
! kernels because procedure calls do not perform inside them; shared between
! Calculate_Acceleration_Particles_ACC and Calc_Field_at_Batch via #include
! so the formula only exists in one place.
!
! Inputs:  z_a            evaluation height
!          z_b            height of the source particle (its partners are at
!                         -z_b and 2*n*d_loc -+ z_b)
!          diff_x, diff_y lateral offsets (evaluation - source), the partners
!                         share the x and y coordinates of their source
!          dxy2           diff_x**2 + diff_y**2
!          Nic, d_loc     N_ic_max and the gap spacing d
! Outputs: ic_x, ic_y, ic_z  the summed contribution, without the charge
!                            prefactor (the caller applies pre_fac_c)
!          ic_z_rev          the z component with the two roles swapped: the
!                            effect at z_b of the partners of a particle at z_a
! Clobbers: z_ic, diff_z, r, inv_r3, ic_z_same, n
!
! With the roles swapped the partners sit at the same distances, so the x and y
! components only change sign with the lateral offset: the swapped effect is
! (-ic_x, -ic_y, ic_z_rev). In z the opposite charge partners depend on
! z_a + z_b and give the same component on both particles, but the same charge
! partners depend on z_a - z_b and change sign. ic_z = ic_z_rev only for Nic = 0.

! n = 0: Opposite charge partner below the bottom plane
z_ic = -1.0d0*z_b
diff_z = z_a - z_ic
r = sqrt( dxy2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
inv_r3 = 1.0d0 / (r*r*r)
ic_x = -diff_x*inv_r3
ic_y = -diff_y*inv_r3
ic_z = -diff_z*inv_r3 ! Opposite charge partners only, until the end of the loop
ic_z_same = 0.0d0

!$acc loop seq
do n = 1, Nic
  ! Opposite charge partners, plus and minus n
  z_ic = 2.0d0*n*d_loc - z_b
  diff_z = z_a - z_ic
  r = sqrt( dxy2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
  inv_r3 = 1.0d0 / (r*r*r)
  ic_x = ic_x - diff_x*inv_r3
  ic_y = ic_y - diff_y*inv_r3
  ic_z = ic_z - diff_z*inv_r3

  z_ic = -2.0d0*n*d_loc - z_b
  diff_z = z_a - z_ic
  r = sqrt( dxy2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
  inv_r3 = 1.0d0 / (r*r*r)
  ic_x = ic_x - diff_x*inv_r3
  ic_y = ic_y - diff_y*inv_r3
  ic_z = ic_z - diff_z*inv_r3

  ! Same charge partners, plus and minus n
  z_ic = 2.0d0*n*d_loc + z_b
  diff_z = z_a - z_ic
  r = sqrt( dxy2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
  inv_r3 = 1.0d0 / (r*r*r)
  ic_x = ic_x + diff_x*inv_r3
  ic_y = ic_y + diff_y*inv_r3
  ic_z_same = ic_z_same + diff_z*inv_r3

  z_ic = -2.0d0*n*d_loc + z_b
  diff_z = z_a - z_ic
  r = sqrt( dxy2 + diff_z**2 + coulomb_softening**2 ) ! Plummer softening, eps = coulomb_softening
  inv_r3 = 1.0d0 / (r*r*r)
  ic_x = ic_x + diff_x*inv_r3
  ic_y = ic_y + diff_y*inv_r3
  ic_z_same = ic_z_same + diff_z*inv_r3
end do

ic_z_rev = ic_z - ic_z_same
ic_z     = ic_z + ic_z_same
