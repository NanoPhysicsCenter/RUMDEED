# Cylindrical tip data

Data files for the cylindrical tip (`EMISSION_MODE = 11`). Copy or link the
three `.txt` files into the run directory and set
`BOX_DIM = 0.0d0, 0.0d0, 4.0d5` (a gap of 400 um), which must match the largest
z in the mesh data.

- `Cyl_mesh_data.txt`: x, y, z in mm and Ex, Ey, Ez in V/m. The field
  corresponds to about 71 kV over the gap (found by comparing it with the 1 V
  file), so use `V_S = 71000.0d0`.
- `Cyl_mesh_data_1V.txt`: the same for 1 V over the gap, used for the Ramo
  current.
- `image_charge_data.txt`: tabulated electron positions and their five image
  charges.

The program reads plain columns. Delete the `%` header lines that COMSOL writes
at the top of an export.
