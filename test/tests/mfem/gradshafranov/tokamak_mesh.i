# Mesh of the upper half of the poloidal plane of a spherical tokamak, read by free_boundary.i from
# the file tokamak_mesh_in.e written by
#
#   moose_test-opt -i tokamak_mesh.i --mesh-only
#
# x is the major radius R and y the height z above the midplane, in meters. Lines of the mesh
# follow the edges of the five poloidal field coils, so each coil is a block of whole elements.
#
#   block    | R centre | z centre | half width | half height
#   coil_1   | 2.578    | 9.722    | 0.135      | 0.336
#   coil_2   | 3.953    | 10.866   | 0.185      | 0.235
#   coil_3   | 8.000    | 10.866   | 0.185      | 0.286
#   coil_4   | 8.000    | 7.000    | 0.135      | 0.361
#   coil_5   | 8.981    | 2.333    | 0.185      | 0.336
#
# The plasma block covers 1.2 < R < 7.2 and 0 < z < 7.361. The far-field boundary is 120 m away,
# where imposing psi = 0 instead of the decaying field of the coils and the plasma changes psi at
# the X-point by about 0.1%.

[Mesh]
  [grid]
    type = CartesianMeshGenerator
    dim = 2
    # Edges at R = 0 1.2 2.443 2.713 3.768 4.138 7.2 7.815 7.865 8.135 8.185 8.796 9.166 12 20 40
    # 120
    dx = '1.2 1.243 0.270 1.055 0.370 3.062 0.615 0.050 0.270 0.050 0.611 0.370 2.834 8 20 80'
    ix = '5 5 1 4 2 12 3 1 1 1 3 2 6 6 6 8'
    # Edges at z = 0 1.997 2.669 6.639 7.361 9.386 10.058 10.580 10.631 11.101 11.152 14 22 40 120
    dy = '1.997 0.672 3.970 0.722 2.025 0.672 0.522 0.051 0.470 0.051 2.848 8 18 80'
    iy = '8 3 16 3 6 2 2 1 2 1 5 6 6 8'
    # One row of IDs for each interval in z, starting from the midplane
    subdomain_id = '1 2 2 2 2 2 1 1 1 1 1 1 1 1 1 1
                    1 2 2 2 2 2 1 1 1 1 1 7 1 1 1 1
                    1 2 2 2 2 2 1 1 1 1 1 1 1 1 1 1
                    1 2 2 2 2 2 1 1 6 1 1 1 1 1 1 1
                    1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1
                    1 1 3 1 1 1 1 1 1 1 1 1 1 1 1 1
                    1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1
                    1 1 1 1 1 1 1 5 5 5 1 1 1 1 1 1
                    1 1 1 1 4 1 1 5 5 5 1 1 1 1 1 1
                    1 1 1 1 1 1 1 5 5 5 1 1 1 1 1 1
                    1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1
                    1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1
                    1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1
                    1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1'
  []
  [blocks]
    type = RenameBlockGenerator
    input = grid
    old_block = '1 2 3 4 5 6 7'
    new_block = 'vacuum plasma coil_1 coil_2 coil_3 coil_4 coil_5'
  []
  # MFEM requires boundary IDs to be positive, whereas 'bottom' is 0
  [boundary_ids]
    type = RenameBoundaryGenerator
    input = blocks
    old_boundary = 'bottom right top left'
    new_boundary = '10 11 11 12'
  []
  [boundary_names]
    type = RenameBoundaryGenerator
    input = boundary_ids
    old_boundary = '10 11 12'
    new_boundary = 'midplane far_field axis'
  []
[]
