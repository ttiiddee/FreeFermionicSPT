#
# freefermionicSPT: For algebras and representations related to free fermionic SPT.
#
# Reading the declaration part of the package.
#

# algebra

ReadPackage( "freefermionicSPT", "lib/algebras/algebras/graded_vector_space.gd");

ReadPackage( "freefermionicSPT", "lib/algebras/algebras/graded_algebra.gd");

ReadPackage( "freefermionicSPT", "lib/algebras/algebra_modules/algebra_module_hom.gd");

ReadPackage( "freefermionicSPT", "lib/algebras/examples/graded_algebra_example.gd");

ReadPackage( "freefermionicSPT", "lib/algebras/examples/graded_algebra_module_example.gd");

ReadPackage( "freefermionicSPT", "lib/algebras/algebras/division_algebra.gd");

# group cohomology

ReadPackage( "freefermionicSPT", "lib/groups/group_cohomology/QmodZ.gd");

ReadPackage( "freefermionicSPT", "lib/groups/group_cohomology/group_cochain.gd");

ReadPackage( "freefermionicSPT", "lib/groups/group_cohomology/Pin_and_2cocycle.gd");

# group representation

ReadPackage( "freefermionicSPT", "lib/groups/group_representation/group_representation.gd");

ReadPackage( "freefermionicSPT", "lib/groups/group_representation/classification.gd");

ReadPackage( "freefermionicSPT", "lib/misc/matrices.gd");

ReadPackage( "freefermionicSPT", "lib/groups/group_representation/clifford_alg_representation.gd");

ReadPackage( "freefermionicSPT", "lib/groups/group_representation/super_tensor_product.gd");

# group examples

ReadPackage( "freefermionicSPT", "lib/groups/examples/grading_group_Z2N.gd");

ReadPackage( "freefermionicSPT", "lib/groups/examples/crystalline_point_group.gd");

ReadPackage( "freefermionicSPT", "lib/groups/examples/tenfold.gd");

ReadPackage( "freefermionicSPT", "lib/groups/examples/point_group_names.gd" );

# Finite symmetry templates and superconducting pairing
ReadPackage( "freefermionicSPT", "lib/groups/examples/symmetry_templates.gd" );
ReadPackage( "freefermionicSPT", "lib/groups/examples/symmetry_catalogs.gd" );
ReadPackage( "freefermionicSPT", "lib/groups/examples/lowdim_catalogs.gd" );
ReadPackage( "freefermionicSPT", "lib/groups/examples/spin_catalog_restrictions.gd" );

# anomaly patterns

ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/anomaly_patterns.gd");

ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/point_group.gd");

ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/automatic.gd" );
ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/low_dimensional.gd" );
ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/graph_geometry.gd" );
ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/graph_mass.gd" );
ReadPackage( "freefermionicSPT", "lib/anomaly_patterns/data.gd" );

# Third party packages

ReadPackage( "freefermionicSPT", "lib/third_party/repsn/func.g");

ReadPackage( "freefermionicSPT", "lib/third_party/posets/poset.gd");

ReadPackage( "freefermionicSPT", "lib/third_party/posets/plot.gd");

# Pari/GP

ReadPackage( "freefermionicSPT", "lib/misc/sqrt_norm_pari.gd");

# json
ReadPackage( "freefermionicSPT", "lib/misc/json.gd");


# Real-space Hamiltonians and finite mass classification
ReadPackage( "freefermionicSPT", "lib/real_space/real_space.gd" );
ReadPackage( "freefermionicSPT", "lib/real_space/finite_interface.gd" );
ReadPackage( "freefermionicSPT", "lib/real_space/lattice_interface.gd" );
