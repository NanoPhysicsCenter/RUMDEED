! ----------------------------------------------------------------------------
! Image charge partner of the particle at (x_b, y_b, z_b) in the sphere at the
! top of the hyperboloid tip: the first half of Sphere_IC_field
! (mod_hyperboloid_tip, see there for the physics). The sphere has center
! (0, 0, z_0_tip) and radius Rsp_tip. Inlined into the OpenACC kernels and
! shared between Calculate_Acceleration_Particles_ACC and Calc_Field_at_Batch
! via #include; acc_tip_ic_force.inc consumes the outputs.
!
! Inputs:  x_b, y_b, z_b      position of the particle being imaged
!          z_0_tip, Rsp_tip   sphere center height and radius
! Outputs: q_im               relative charge of the partner (without the sign)
!          x_im, y_im, z_im   position of the partner

q_im = Rsp_tip / max(sqrt(x_b**2 + y_b**2 + (z_b - z_0_tip)**2), Rsp_tip)

x_im = q_im**2 * x_b
y_im = q_im**2 * y_b
z_im = z_0_tip + q_im**2 * (z_b - z_0_tip)
