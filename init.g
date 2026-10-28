#
# freefermionicSPT: For algebras and representations related to free fermionic SPT.
#
# Reading the declaration part of the package.
#

pkgname := "freefermionicSPT";

# algebra

ReadPackage( pkgname, "lib/algebras/algebras/graded_vector_space.gd");

ReadPackage( pkgname, "lib/algebras/algebras/graded_algebra.gd");

ReadPackage( pkgname, "lib/algebras/algebra_modules/algebra_module_hom.gd");

ReadPackage( pkgname, "lib/algebras/examples/graded_algebra_example.gd");

ReadPackage( pkgname, "lib/algebras/examples/graded_algebra_module_example.gd");

ReadPackage( pkgname, "lib/algebras/algebras/division_algebra.gd");

# group cohomology

ReadPackage( pkgname, "lib/groups/group_cohomology/QmodZ.gd");

ReadPackage( pkgname, "lib/groups/group_cohomology/group_cochain.gd");

ReadPackage( pkgname, "lib/groups/group_cohomology/Pin_and_2cocycle.gd");

# group representation

ReadPackage( pkgname, "lib/groups/group_representation/group_representation.gd");

ReadPackage( pkgname, "lib/groups/group_representation/classification.gd");

ReadPackage( pkgname, "lib/misc/matrices.gd");

ReadPackage( pkgname, "lib/groups/group_representation/clifford_alg_representation.gd");

ReadPackage( pkgname, "lib/groups/group_representation/super_tensor_product.gd");

# group examples

ReadPackage( pkgname, "lib/groups/examples/grading_group_Z2N.gd");

ReadPackage( pkgname, "lib/groups/examples/crystalline_point_group.gd");

ReadPackage( pkgname, "lib/groups/examples/tenfold.gd");

# Finite symmetry templates and superconducting pairing
ReadPackage( pkgname, "lib/groups/examples/symmetry_templates.gd" );

# anomaly patterns

ReadPackage( pkgname, "lib/anomaly_patterns/anomaly_patterns.gd");

ReadPackage( pkgname, "lib/anomaly_patterns/point_group.gd");

# Third party packages

ReadPackage( pkgname, "lib/third_party/repsn/func.g");

ReadPackage( pkgname, "lib/third_party/posets/poset.gd");

ReadPackage( pkgname, "lib/third_party/posets/plot.gd");

# Pari/GP

ReadPackage( pkgname, "lib/misc/sqrt_norm_pari.gd");

# json
ReadPackage( pkgname, "lib/misc/json.gd");

#ReadPackage( pkgname, "lib/groups/group_cohomology/calculation_of_standard_cocycle.gd");

# Real-space Hamiltonians and finite mass classification
ReadPackage( pkgname, "lib/real_space/real_space.gd" );
