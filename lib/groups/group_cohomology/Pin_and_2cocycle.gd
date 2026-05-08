# VectorToCliffordAlgebraElement( A, v )
# It inputs a vector v, and returns an corresponding vector in twisted group Clifford algebra A. 
DeclareOperation( "VectorToCliffordAlgebraElement", [ IsTwistedGroupCliffordAlgebra, IsVector ] );

# ReflectionMatMink( v, p, q )
# It returns a reflection matrix across the hyperplane orthogonal to the vector `v` in the Minkovski space with signature (p,q). It is a generalization of inner build function in GAP, see ref manual 24.5-10.
# The formula is I - 2/(v,v) * (vv^T) * metric.
DeclareOperation( "ReflectionMatMink", [ IsVector and IsCyclotomicCollection, IsInt, IsInt ] );

# ReflectionsFromMatrix( m )
# Given a matrix `m` in O(q,p) (p still represents negative generators.), return the list of vectors [v1,v2,...] corresponding to the hyperplanes it reflects across. Let's denote the reflection matrix corresponding to vi by mi. It satisfies that ...*m2*m1*m = id, since mi^2 = id, we have that m = m1*m2*...
DeclareOperation( "ReflectionsFromMatrix", [ IsMatrix and IsCyclotomicCollColl, IsInt, IsInt ] );

# LiftMatrixToCliffordAlgebra( A, m )
# It inputs an orthogonal matrix `m`, and returns a list that consists of lift of m in A and its inverse.
# We use Sqrt here, cyclotomic numbers don't always have Sqrt, but if the matrix is in O(q,p) with entries in cyclotomics, then the lifting should exist, so Sqrt of the Pin norm should exist.
DeclareOperation( "LiftMatrixToCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsMatrix ] );

# Fermionic2Cocycle( V )
# V is a group algebra module such that it has OrthogonalBasis and SignatureOfMetric.
#! @BeginGroup Fermionic2Cocycle
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments M
#! @Returns a 2-cocyle
#! @Description The input should be `IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis`. The output is the 2-cocyle corresponding to the group extension determined by the pullback of $G\to O_Q$ along $\mathrm{Pin}_Q\to O_Q$.
DeclareAttribute( "Fermionic2Cocycle", IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis );

# Fermionic2CocycleCached( V )
# V is a group algebra module such that it has OrthogonalBasis and SignatureOfMetric.
# We make a cache for lifting and cocycle.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `LeftTwistedGroupAlgebraModule`
#! @Arguments M
DeclareAttribute( "Fermionic2CocycleCached", IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis );
#! @EndGroup

##################################################################

# CliffordAlgebraFromGroupAlgebraModule( V )
# Construct a Clifford algebra from SignatureOfMetrix.
DeclareAttribute( "CliffordAlgebraFromGroupAlgebraModule", IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis );

# LiftGroupElementToCliffordAlgebraInfo( V )
# This is used to restore a list of liftings and its inverse.
DeclareAttribute( "LiftGroupElementToCliffordAlgebraCache", IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis, "mutable" );

# LiftGroupElementToCliffordAlgebra( V, g )
# It returns the lift of a group elment in the Clifford algebra and its inverse.
DeclareOperation( "LiftGroupElementToCliffordAlgebra", [ IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis, IsMultiplicativeElementWithOne ] );