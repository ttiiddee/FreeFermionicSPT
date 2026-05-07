DeclareCategory( "IsLeftTwistedGroupAlgebraModule", IsAlgebraModule and IsLeftAlgebraModuleElementCollection );

# LeftTwistedGroupAlgebraModule( A, op, V )
# op is a function with input a group element g and a vector v in V. It returns the action of g on v.
DeclareOperation( "LeftTwistedGroupAlgebraModule", [ IsTwistedGroupAlgebra, IsFunction, IsVectorSpace ]);

# LeftTwistedGroupAlgebraModule( A, gens, imags )
# A is a twisted group algebra, gens is a list of group elements, imags is a list of matrix of images of gens.
DeclareOperation( "LeftTwistedGroupAlgebraModule", [ IsTwistedGroupAlgebra, IsList, IsList ]);

DeclareOperation( "LeftTwistedGroupAlgebraModuleNC", [ IsTwistedGroupAlgebra, IsList, IsList ]);

# LeftGroupAlgebraModule( F, G, gens, imags )
# F is a field, G is a group, gens is a list of group elements, imags is a list of matrix of images of gens.
DeclareOperation( "LeftGroupAlgebraModule", [ IsField, IsGroup, IsList, IsList ]);

DeclareOperation( "LeftGroupAlgebraModuleNC", [ IsField, IsGroup, IsList, IsList ]);

# TrivialGroupAlgebraModule( A, d )
# A must be a group algebra with trivial grading.
DeclareOperation( "LeftTrivialGroupAlgebraModule", [ IsTwistedGroupAlgebra, IsInt ] );

# TrivialGroupAlgebraModule( F, G, d )
DeclareOperation( "LeftTrivialGroupAlgebraModule", [ IsField, IsGroup, IsInt ] );

# SubalgebraBySubgroup( V, H )
# H is a subgroup of the underlying group of ActingAlgebra(V).
# It returns the LeftTwistedGroupAlgebraModule with the action of subalgebra defined by H.
DeclareOperation( "SubalgebraBySubgroup", [ IsLeftTwistedGroupAlgebraModule, IsGroup ] );

# The module V used to define a TwistedGroupCliffordAlgebra must be orthogonal.
DeclareAttribute( "OrthogonalBasis", IsLeftTwistedGroupAlgebraModule );

# The metric that used to define a TwistedGroupCliffordAlgebra.
DeclareAttribute( "SignatureOfMetric", IsLeftTwistedGroupAlgebraModule );

# StabilizerOfVector( V, v )
# It returns the stabilizer group of v.
DeclareOperation( "StabilizerOfVector", [ IsLeftTwistedGroupAlgebraModule, IsVector ] );

# RealSpaceModule( A )
# It return a new module with g \cdot v = (-1)^s(g)gv.
DeclareAttribute( "RealSpaceModule", IsTwistedGroupCliffordAlgebra );

# Determinant( M )
# A group homomorphism G -> Z2 given by the determinant of a representation.
# DeclareOperation( "Determinant", [ IsLeftTwistedGroupAlgebraModule and HasOrthogonalBasis ] );