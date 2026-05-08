#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments M
DeclareCategory( "IsLeftTwistedGroupAlgebraModule", IsAlgebraModule and IsLeftAlgebraModuleElementCollection );

# LeftTwistedGroupAlgebraModule( A, op, V )
# op is a function with input a group element g and a vector v in V. It returns the action of g on v.
#! @BeginGroup `LeftTwistedGroupAlgebraModule`
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments A, op, V
#! @Returns a `LeftAlgebraModule`
#! @Description `LeftTwistedGroupAlgebraModule( A, op, V )`, where `op` is a function with input a group element `g` and a vector `v` in `V`. It returns the action of `g` on `v`.
DeclareOperation( "LeftTwistedGroupAlgebraModule", [ IsTwistedGroupAlgebra, IsFunction, IsVectorSpace ]);

# LeftTwistedGroupAlgebraModule( A, gens, imags )
# A is a twisted group algebra, gens is a list of group elements, imags is a list of matrix of images of gens.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments A, gens, imags
#! @Description `LeftTwistedGroupAlgebraModule( A, gens, imags )`, where `A` is a twisted group algebra, `gens` is a list of group elements, `imags` is a list of matrices as images of `gens`.
DeclareOperation( "LeftTwistedGroupAlgebraModule", [ IsTwistedGroupAlgebra, IsList, IsList ]);

#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments A, gens, imags
DeclareOperation( "LeftTwistedGroupAlgebraModuleNC", [ IsTwistedGroupAlgebra, IsList, IsList ]);

# LeftGroupAlgebraModule( F, G, gens, imags )
# F is a field, G is a group, gens is a list of group elements, imags is a list of matrix of images of gens.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments F, G, gens, imags
#! @Description `LeftGroupAlgebraModule( F, G, gens, imags )`, where `F` is a field.
DeclareOperation( "LeftGroupAlgebraModule", [ IsField, IsGroup, IsList, IsList ]);

#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments F, G, gens, imags
DeclareOperation( "LeftGroupAlgebraModuleNC", [ IsField, IsGroup, IsList, IsList ]);

# TrivialGroupAlgebraModule( A, d )
# A must be a group algebra with trivial grading.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments A, d
#! @Description `TrivialGroupAlgebraModule( A, d )`, where `d` is the dimension, it returns a trivial module.
DeclareOperation( "LeftTrivialGroupAlgebraModule", [ IsTwistedGroupAlgebra, IsInt ] );

# TrivialGroupAlgebraModule( F, G, d )
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments F, G, d
#! @Description `TrivialGroupAlgebraModule( F, G, d )`, where `d` is the dimension, it returns a trivial module.
DeclareOperation( "LeftTrivialGroupAlgebraModule", [ IsField, IsGroup, IsInt ] );
#! @EndGroup

# SubalgebraBySubgroup( V, H )
# H is a subgroup of the underlying group of ActingAlgebra(V).
# It returns the LeftTwistedGroupAlgebraModule with the action of subalgebra defined by H.
DeclareOperation( "SubalgebraBySubgroup", [ IsLeftTwistedGroupAlgebraModule, IsGroup ] );

# The module V used to define a TwistedGroupCliffordAlgebra must be orthogonal.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments M
#! @Returns a basis of `M` that the $G$-action is orthogonal.
DeclareAttribute( "OrthogonalBasis", IsLeftTwistedGroupAlgebraModule );

# The metric that used to define a TwistedGroupCliffordAlgebra.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments M
#! @Returns the signature of the metric `[p, q]`. `p` indicates the number of $-1$ entries on the diagonal, and `q` indicates the number of $+1$ entries on the diagonal.
DeclareAttribute( "SignatureOfMetric", IsLeftTwistedGroupAlgebraModule );

# StabilizerOfVector( V, v )
# It returns the stabilizer group of v.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments V, v
#! @Returns the stabilizer group of `v`
DeclareOperation( "StabilizerOfVector", [ IsLeftTwistedGroupAlgebraModule, IsVector ] );

# RealSpaceModule( A )
# It return a new module with g \cdot v = (-1)^s(g)gv.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments A
#! @Returns a new module defined by $g \cdot v = (-1)^{s(g)}gv$ for $v\in V$
#! @Description The input is a `TwistedGroupCliffordAlgebra` `A`, and the symmetry data of `A` contains $V$. It returns a new module defined by $g \cdot v = (-1)^{s(g)}gv$ for $v\in V$.
DeclareAttribute( "RealSpaceModule", IsTwistedGroupCliffordAlgebra );

# Determinant( M )
# A group homomorphism G -> Z2 given by the determinant of a representation.
# DeclareOperation( "Determinant", [ IsLeftTwistedGroupAlgebraModule and HasOrthogonalBasis ] );