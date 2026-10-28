#
# freefermionicSPT: For algebras and representations related to free fermionic SPT.
#
# Reading the implementation part of the package.
#

# algebra

ReadPackage( pkgname, "lib/algebras/algebras/graded_vector_space.gi");

ReadPackage( pkgname, "lib/algebras/algebras/graded_algebra.gi");

ReadPackage( pkgname, "lib/algebras/algebra_modules/algebra_module_hom.gi");

ReadPackage( pkgname, "lib/algebras/examples/graded_algebra_example.gi");

ReadPackage( pkgname, "lib/algebras/examples/graded_algebra_module_example.gi");

ReadPackage( pkgname, "lib/algebras/algebras/division_algebra.gi");

# group cohomology

ReadPackage( pkgname, "lib/groups/group_cohomology/QmodZ.gi");

ReadPackage( pkgname, "lib/groups/group_cohomology/group_cochain.gi");

ReadPackage( pkgname, "lib/groups/group_cohomology/Pin_and_2cocycle.gi");

# group representation

ReadPackage( pkgname, "lib/groups/group_representation/group_representation.gi");

ReadPackage( pkgname, "lib/groups/group_representation/classification.gi");

ReadPackage( pkgname, "lib/misc/matrices.gi");

ReadPackage( pkgname, "lib/groups/group_representation/clifford_alg_representation.gi");

ReadPackage( pkgname, "lib/groups/group_representation/super_tensor_product.gi");

# group examples

ReadPackage( pkgname, "lib/groups/examples/grading_group_Z2N.gi");

ReadPackage( pkgname, "lib/groups/examples/crystalline_point_group.gi");

ReadPackage( pkgname, "lib/groups/examples/tenfold.gi");

# Finite symmetry templates and superconducting pairing
ReadPackage( pkgname, "lib/groups/examples/symmetry_templates.gi" );

# Offline point-group catalogs
ReadPackage( pkgname, "data/symmetry/magnetic_catalog_data.g" );
ReadPackage( pkgname, "data/symmetry/spin_catalog_data.gi" );
ReadPackage( pkgname, "lib/groups/examples/symmetry_catalogs.gi" );

# anomaly patterns

ReadPackage( pkgname, "lib/anomaly_patterns/anomaly_patterns.gi");

ReadPackage( pkgname, "lib/anomaly_patterns/point_group.gi");

# third party packages

ReadPackage( pkgname, "lib/third_party/repsn/data.g");

ReadPackage( pkgname, "lib/third_party/repsn/repsn.g");

ReadPackage( pkgname, "lib/third_party/posets/poset.gi");

ReadPackage( pkgname, "lib/third_party/posets/plot.gi");

# Pari/GP

ReadPackage( pkgname, "lib/misc/sqrt_norm_pari.gi");

# json
ReadPackage( pkgname, "lib/misc/json.gi");

#ReadPackage( pkgname, "lib/groups/group_cohomology/calculation_of_standard_cocycle.gi");

# Real-space Hamiltonians and finite mass classification
ReadPackage( pkgname, "lib/real_space/real_space.gi" );
