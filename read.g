#
# freefermionicSPT: For algebras and representations related to free fermionic SPT.
#
# Reading the implementation part of the package.
#

# algebra

ReadPackage( "freefermionicSPT", "lib/algebras/algebras/graded_vector_space.gi");

ReadPackage( "freefermionicSPT", "lib/algebras/algebras/graded_algebra.gi");

ReadPackage( "freefermionicSPT", "lib/algebras/algebra_modules/algebra_module_hom.gi");

ReadPackage( "freefermionicSPT", "lib/algebras/examples/graded_algebra_example.gi");

ReadPackage( "freefermionicSPT", "lib/algebras/examples/graded_algebra_module_example.gi");

ReadPackage( "freefermionicSPT", "lib/algebras/algebras/division_algebra.gi");

# group cohomology

ReadPackage( "freefermionicSPT", "lib/groups/group_cohomology/QmodZ.gi");

ReadPackage( "freefermionicSPT", "lib/groups/group_cohomology/group_cochain.gi");

ReadPackage( "freefermionicSPT", "lib/groups/group_cohomology/Pin_and_2cocycle.gi");

# group representation

ReadPackage( "freefermionicSPT", "lib/groups/group_representation/deterministic_dixon.gi");

ReadPackage( "freefermionicSPT", "lib/groups/group_representation/group_representation.gi");

ReadPackage( "freefermionicSPT", "lib/groups/group_representation/classification.gi");

ReadPackage( "freefermionicSPT", "lib/misc/matrices.gi");

ReadPackage( "freefermionicSPT", "lib/groups/group_representation/clifford_alg_representation.gi");

ReadPackage( "freefermionicSPT", "lib/groups/group_representation/super_tensor_product.gi");

# group examples

ReadPackage( "freefermionicSPT", "lib/groups/examples/grading_group_Z2N.gi");

ReadPackage( "freefermionicSPT", "lib/groups/examples/crystalline_point_group.gi");

ReadPackage( "freefermionicSPT", "lib/groups/examples/tenfold.gi");

# Shared ordinary point-group names (before the symmetry template parser)
ReadPackage( "freefermionicSPT", "lib/groups/examples/point_group_names.gi" );

# Finite symmetry templates and superconducting pairing
ReadPackage( "freefermionicSPT", "lib/groups/examples/symmetry_templates.gi" );

# Offline point-group catalogs
ReadPackage( "freefermionicSPT", "data/symmetry/magnetic_catalog_data.g" );
ReadPackage( "freefermionicSPT", "data/symmetry/spin_catalog_data.gi" );
ReadPackage( "freefermionicSPT", "data/symmetry/lowdim_catalog_data.g" );
ReadPackage( "freefermionicSPT", "lib/groups/examples/symmetry_catalogs.gi" );
ReadPackage( "freefermionicSPT", "lib/groups/examples/lowdim_catalogs.gi" );
ReadPackage( "freefermionicSPT", "lib/groups/examples/spin_catalog_restrictions.gi" );

# anomaly patterns

ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/anomaly_patterns.gi");

ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/point_group.gi");

# third party packages

ReadPackage( "freefermionicSPT", "lib/third_party/repsn/data.g");

ReadPackage( "freefermionicSPT", "lib/third_party/repsn/repsn.g");

ReadPackage( "freefermionicSPT", "lib/third_party/posets/poset.gi");

ReadPackage( "freefermionicSPT", "lib/third_party/posets/plot.gi");

# Pari/GP

ReadPackage( "freefermionicSPT", "lib/misc/sqrt_norm_pari.gi");

# json
ReadPackage( "freefermionicSPT", "lib/misc/json.gi");


# Real-space Hamiltonians and finite mass classification
ReadPackage( "freefermionicSPT", "lib/real_space/real_space.gi" );
ReadPackage( "freefermionicSPT", "lib/real_space/finite_interface.gi" );
ReadPackage( "freefermionicSPT", "lib/real_space/lattice_interface.gi" );
ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/automatic.gi" );
ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/low_dimensional.gi" );
ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/graph_geometry.gi" );
ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/graph_mass.gi" );
ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/data.gi" );
