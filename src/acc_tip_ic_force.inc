! ----------------------------------------------------------------------------
! Effect at (x_a, y_a, z_a) of the image charge partner found by
! acc_tip_image_point.inc: the second half of Sphere_IC_field
! (mod_hyperboloid_tip, see there for the physics). Like the planar series
! (acc_ic_planar_series.inc) this is only the image charge, without the direct
! Coulomb term and without the charge prefactor.
!
! Inputs:  x_a, y_a, z_a          evaluation position
!          q_im, x_im, y_im, z_im from acc_tip_image_point.inc
! Outputs: ic_x, ic_y, ic_z       the contribution, without the charge
!                                 prefactor (the caller applies pre_fac_c)
! Clobbers: r, inv_r3

r = sqrt( (x_a - x_im)**2 + (y_a - y_im)**2 + (z_a - z_im)**2 + coulomb_softening**2 )
inv_r3 = 1.0d0 / (r*r*r)

ic_x = -1.0d0*q_im*inv_r3*(x_a - x_im)
ic_y = -1.0d0*q_im*inv_r3*(y_a - y_im)
ic_z = -1.0d0*q_im*inv_r3*(z_a - z_im)
