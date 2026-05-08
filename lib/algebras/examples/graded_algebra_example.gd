#####################################################################
# ungraded algebra

#####################################################################
# TwistedGroupCliffordAlgebra

#####################################################################
# Element

DeclareCategory( "IsTwistedGroupCliffordAlgebraElement", IsAlgebraMonomialElement and IsAssociativeElement and IsMultiplicativeElementWithOne );

DeclareCategoryCollections( "IsTwistedGroupCliffordAlgebraElement" );

DeclareCategoryCollections( "IsTwistedGroupCliffordAlgebraElementCollection" );

#####################################################################
# Algebra

#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A
DeclareCategory( "IsTwistedGroupCliffordAlgebra", IsAlgebraWithOne );

# TwistedGroupAlgebraElement( A, g )
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A, g
#! @Returns g as an element of A
DeclareOperation( "TwistedGroupAlgebraElement", [ IsTwistedGroupCliffordAlgebra, IsMultiplicativeElementWithInverse and IsMultiplicativeElementWithOne ]);

# MakeTwistedGroupCliffordAlgebra(A, fieldinfo, symmetryinfo);
# This is used to construct TwistedGroupCliffordAlgebra.
# I add this because we need to used to construct subalgebra.
DeclareOperation( "MakeTwistedGroupCliffordAlgebra", [ IsAlgebraWithOne, IsRecord, IsRecord ] );

# TwistedGroupCliffordAlgebraOp( fieldinfo, symmetryinfo )
# It returns a twisted group Clifford algebra.
# symmetryinfo has G, omega, s, h, V to be group, 2-cocyle, group homomorphism G -> Z2 for antilinear elements, G -> Z2 for Z2-grading, orthogonal representation (under the attribute OrthogonalBasis(V) is orthogonal) and it should has the attribute SignatureOfMetric that is p and q for Cl^{p,q}.
# fieldinfo has D, F, starAction, if it has antilinear elements, D is RealDivisionAlgebra(2), F is RealCyclotomics, starAction is ComplexConjugate. If there is no antilinear elements, we let D = F and starAction to be IdFunc which is the inner-built identity function.
DeclareOperation( "TwistedGroupCliffordAlgebraOp", [ IsRecord, IsRecord ] );

# TwistedGroupCliffordAlgebra( symmetryinfo )
# It uses the default base field, which is the RealDivisionAlgebra C (complex number) with complex conjugation.

#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments symmetryinfo
#! @Returns an algebra
#! @Description `symmetryinfo` is a record with `G`, `omega`, `s`, `h`, `V` to be a group $G$, a 2-cocyle $\omega$, a group homomorphism $s:G \to \mathbb{Z}_2$ for antilinear symmetry, $h:G \to \mathbb{Z}_2$ for Z2-grading or antisymmetry, orthogonal representation $V$  (orthogonal under the attribute `OrthogonalBasis(V)` and it should has the attribute `SignatureOfMetric(V)` that is $p$ and $q$ for $Cl^{p,q}$).
DeclareOperation( "TwistedGroupCliffordAlgebra",  [ IsRecord ] );

# Not yet implemented.
DeclareOperation( "TwistedGroupCliffordAlgebra", [ IsField, IsRecord ] );

# TwistedGroupCliffordAlgebra( symmetryinfo, listV )
# It uses the default base field, which is the RealDivisionAlgebra C (complex number) with complex conjugation.
# listV is the direct sum components of V.
DeclareOperation( "TwistedGroupCliffordAlgebra",  [ IsRecord, IsList ] );

# TwistedGroupCliffordGradedAlgebra( symmetryinfo )
# It uses the default base field, which is the RealDivisionAlgebra C (complex number) with complex conjugation.
DeclareOperation( "TwistedGroupCliffordGradedAlgebra",  [ IsRecord ] );

# SymmetryInfo( A )
# A is a TwistedGroupCliffordAlgebra.
# SymmetryInfo has G, omega, s, h, V, basisV to be group, 2-cocyle and 1-cocycle, Z2-grading, orthogonal representation (under the attribute OrthogonalBasis(V) is orthogonal).
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A
#! @Returns a record
#! @Description It returns the symmetry info of A.
DeclareAttribute( "SymmetryInfo", IsTwistedGroupCliffordAlgebra );

# FieldInfo( A )
# A is a TwistedGroupCliffordAlgebra.
# FieldInfo has D, F, starAction, if it has antilinear elements, D is RealDivisionAlgebra(2), F is RealCyclotomics, starAction is ComplexConjugate. If there is no antilinear elements, we let D = F and starAction to be IdFunc which is the system identity function.
DeclareAttribute( "FieldInfo", IsTwistedGroupCliffordAlgebra );

# SeperationOfVariableInfo( A )
# It returns the SymmetryInfo used to construct SeperationOfVariable.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A
#! @Returns a record
#! @Description It returns the `SymmetryInfo` used to construct `SeperationOfVariable`.
DeclareAttribute( "SeperationOfVariableInfo", IsTwistedGroupCliffordAlgebra );

# SeperationOfVariable( A )
# It returns the isomorphism from A to the seperation of Variable algebra B.
# You can use InverseGeneralMapping to get the inverse.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A
#! @Returns an algebra isomorphism
#! @Description It returns the isomorphism from `A` to the seperation of variable algebra `B`. You can use `InverseGeneralMapping` to get the inverse.
DeclareAttribute( "SeperationOfVariable", IsTwistedGroupCliffordAlgebra );

# When the base field is RealDivisionAlgebra(2), it returns the imaginary unit of the base field.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A
#! @Returns the imaginary unit $i$.
DeclareAttribute( "ImaginaryUnit", IsTwistedGroupCliffordAlgebra );

# GeneratorsOfGroup( A )
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A
#! @Returns an list of algebra elements of `A` that corresponds to the underlying group $G$.
DeclareAttribute( "GeneratorsOfGroup", IsTwistedGroupCliffordAlgebra );

# This is just RealDivisoinAlgebra[2].
DeclareAttribute( "NumberFieldOfTwistedGroupAlgebra", IsTwistedGroupCliffordAlgebra );

#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A
#! @Returns the underlying group $G$.
DeclareAttribute( "UnderlyingGroup", IsTwistedGroupCliffordAlgebra );

# Attributes
# It returns e1..ep and f1..fq. When p = 0 and q = 0, it returns [].
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A
#! @Returns The generators of Clifford algebra, i.e. $e_1\dots e_p\tilde{e}_1\dots \tilde{e}_q$.
DeclareAttribute( "GeneratorsOfCliffordAlgebra", IsTwistedGroupCliffordAlgebra );

# It returns [p, q].
DeclareAttribute( "WhichCliffordAlgebra", IsTwistedGroupCliffordAlgebra );

# This is for V to be a direct sum of modules.
DeclareAttribute( "DirectSumComponents", IsTwistedGroupCliffordAlgebra );

# SubalgebraBySubgroup( A, H )
# H is a subgroup of the underlying group of A.
# It returns the algebra that only contains group elements in H.
# Caution: We only restrict s, h and V to H. omega is the same as A.
# Imaginary unit is in it.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments A, H
#! @Returns The restriction of `A` to the subalgebra determined by the subgroup $H$.
DeclareOperation( "SubalgebraBySubgroup", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );

# UnderlyingTwistedGroupAlgebra( A )
# It returns the underlying twisted group algebra as a subalgebra.
# Imaginary unit is in it.
DeclareAttribute( "UnderlyingTwistedGroupAlgebra", IsTwistedGroupCliffordAlgebra );

# UnderlyingCliffordAlgebra( A )
# It returns the underlying Clifford algebra as a subalgebra.
# Imaginary unit is not in it.
DeclareAttribute( "UnderlyingCliffordAlgebra", IsTwistedGroupCliffordAlgebra );

#####################################################################
# TwistedGroupAlgebra

#####################################################################
# Element

# IsTwistedGroupAlgebraElement is a monomial element with monomial [g], for g in some group. g can never be an integer, check Group([1,-1]), GAP will tell you "no groups of cyclotomics allowed because of incompatible ^". So we can distinguish group element and Clifford algebra element by IsInt.
DeclareCategory( "IsTwistedGroupAlgebraElement", IsAlgebraMonomialElement and IsAssociativeElement and IsMultiplicativeElementWithOne );

DeclareCategoryCollections( "IsTwistedGroupAlgebraElement" );

DeclareCategoryCollections( "IsTwistedGroupAlgebraElementCollection" );

#####################################################################
# Algebra

DeclareCategory( "IsTwistedGroupAlgebra", IsTwistedGroupCliffordAlgebra );

# MakeTwistedGroupAlgebra(A, fieldinfo, symmetryinfo);
# This is used to construct TwistedGroupAlgebra.
# I add this because we need to used to construct subalgebra.
DeclareOperation( "MakeTwistedGroupAlgebra", [ IsAlgebraWithOne, IsRecord, IsRecord ] );

# TwistedGroupAlgebraOp( fieldinfo, symmetryinfo )
# It returns a group algebra with twisting and antilinear elements.
# symmetryinfo has G, omega, s to be group, 2-cocyle and 1-cocycle.
# fieldinfo has D, F, starAction, if it has antilinear elements, D is RealDivisionAlgebra(2), F is RealCyclotomics, starAction is ComplexConjugate. If there is no antilinear elements, we let D = F and starAction to be IdFunc which is the system identity function.
DeclareOperation( "TwistedGroupAlgebraOp", [ IsRecord, IsRecord ] );

# TwistedGroupAlgebra( symmetryinfo )
# It returns a group algebra with twisting and antilinear elements.
# symmetryinfo has G, omega, s to be group, 2-cocyle and 1-cocycle.
DeclareOperation( "TwistedGroupAlgebra", [ IsRecord ] );

# TwistedGroupAlgebra( F, symmetryinfo )
# It returns a group algebra with twisting and antilinear elements.
# symmetryinfo has G, omega, s to be group, 2-cocyle and 1-cocycle. s is not used.
DeclareOperation( "TwistedGroupAlgebra", [ IsField, IsRecord ] );

# GroupAlgebraOp( F, G )
# It returns a group algebra.
DeclareOperation( "GroupAlgebra", [ IsField, IsGroup ] );

# NormalFormOfTwistedGroupAlgebraEachTerm( z, oneG, omega, oneF )
# z is the external representation of a twisted group algebra element. It returns an external representation that each monomial term are converted to [[g], coeffs], when for g = 1, [g] should be [].
DeclareOperation( "NormalFormOfTwistedGroupAlgebraEachTerm", [ IsList, IsObject, IsObject, IsObject ] );

# GroupGradingInfo( A )
# A mutable list of records with GroupGrading and Grading0Subalgebra.
# There are multiple gradings on an algebra, so we use a list to restore them.
DeclareAttribute( "GroupGradingInfo", IsTwistedGroupAlgebra, "mutable" );

# GroupGrading( A )
# It returns the last grading of restored in GroupGradingInfo.
DeclareOperation( "GroupGrading", [ IsTwistedGroupAlgebra and HasGroupGradingInfo ] );

# AddGroupGrading( A )
# This is used to set the GroupGrading.
DeclareOperation( "AddGroupGrading", [ IsTwistedGroupAlgebra, IsGroupHomomorphism ] );

# Grading0Subalgebra( A )
# It returns the Grading0Subalgebra defined by the last grading of restored in GroupGradingInfo.
DeclareOperation( "Grading0Subalgebra", [ IsTwistedGroupAlgebra and HasGroupGradingInfo ] );

#####################################################################
# Clifford algebra

####################################################################
# Element

# IsCliffordAlgebraElement is a monomial element with monomial [n1, n2, ...] where ni are integers >= 1. For example, ni = 2 means the second Clifford algebra generators. 
DeclareCategory( "IsCliffordAlgebraElement", IsAlgebraMonomialElement and IsAssociativeElement and IsMultiplicativeElementWithOne );

DeclareCategoryCollections( "IsCliffordAlgebraElement" );

DeclareCategoryCollections( "IsCliffordAlgebraElementCollection" );

DeclareCategoryCollections( "IsCliffordAlgebraElementCollColl" );

# NormalFormOfCliffordAlgebraEachTerm( z, p, q )
# z is the external representation of a Clifford algebra element. It returns an external representation that each monomial term are converted to the normal form, i.e [n1, n2,...] with n1 < n2 <...
DeclareOperation( "NormalFormOfCliffordAlgebraEachTerm", [ IsList, IsInt, IsInt ] );

###################################################################
# Algebra

# Categories
DeclareCategory( "IsCliffordAlgebra", IsTwistedGroupCliffordAlgebra );

# The reason that there are four different functions of CliffordAlgebra is that I first write CliffordAlgebraMatrix, but it can not show names of generators, since the GAP function of algebra generated by generators doesn't wrap the generators to a new object. Then I write CliffordAlgebraSCMatrix, but it still have the problem that when p+q is large, the calculation of table of structure constant is very slow since the dimension of matrix is very large. And then, I use graded tensor product to construct the clifford algebras, but it is even slower.
# The optimal method to do this is to write a new function of algebra generated by basis, then we can give names to the basis. It will take a lot of time to write the object of element. This is the final version. Most function this version is still bounded by Combination([1..p+q]) which is an extremely large list, but it is the basis of Clifford algebras.

# MakeCliffordAlgebra(A, IsInt, IsInt);
# This is used to construct CliffordAlgebra.
# I add this because we need to used to construct subalgebra.
DeclareOperation( "MakeCliffordAlgebra", [ IsAlgebraWithOne, IsRecord, IsInt, IsInt ] );

# CliffordAlgebraOp( fieldinfo, p, q, negname, posname )
DeclareOperation( "CliffordAlgebraOp", [ IsRecord, IsInt, IsInt, IsString, IsString ] );

# For field over RealDivisionAlgebra(2)
DeclareOperation( "CliffordAlgebra", [ IsInt ] );

# For field over RealDivisionAlgebra(2)
DeclareOperation( "CliffordAlgebra", [ IsInt, IsInt ] );

# CliffordAlgebra( F[, p], q[, negname, posname] )
# This is a GAP function to create Clifford algebras Cl^{p,q} by defining a new kind of elements.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
DeclareOperation( "CliffordAlgebra", [ IsField, IsInt, IsInt, IsString, IsString ] );

DeclareOperation( "CliffordAlgebra", [ IsField, IsInt, IsInt ] );

DeclareOperation( "CliffordAlgebra", [ IsField, IsInt ] );

# GradingElement( A )
# It returns a grading 0 element that commutes with all grading 0 elements and anticommutes with all grading 1 elements, or returns a grading 1 central element.
# For a Clifford algebra, it returns the product of all Clifford generators.
DeclareAttribute( "GradingElement", IsCliffordAlgebra );

# TraceOfCliffordAlgebra( A, a )
# The trace of the linear map a\cdot - on A.
DeclareOperation( "TraceOfCliffordAlgebra", [ IsCliffordAlgebra, IsCliffordAlgebraElement ] );

# SuperTraceOfCliffordAlgebra( A, a )
# Adding an extra -1 on grading 1 subspace. For trivial Clifford algebra, it is just a, for nontrivial Clifford algebra, it is 0.
DeclareOperation( "SuperTraceOfCliffordAlgebra", [ IsCliffordAlgebra, IsCliffordAlgebraElement ] );

###################################################################
# graded algebra

# CliffordGradedAlgebra( F[, p], q[, negname, posname] )
# This is a GAP function to create Clifford graded algebras Cl^{p,q} by structure constant.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
DeclareOperation( "CliffordGradedAlgebra", [ IsField, IsInt, IsInt, IsString, IsString ] );

DeclareOperation( "CliffordGradedAlgebra", [ IsField, IsInt, IsInt ] );

DeclareOperation( "CliffordGradedAlgebra", [ IsField, IsInt ] );

# Properties
# This is set to be true when we call CliffordGradedAlgebra.
DeclareProperty( "IsCliffordGradedAlgebra", IsGradedAlgebra and IsCliffordAlgebra );

# Attributes
DeclareAttribute( "GeneratorsOfCliffordGradedAlgebra", IsCliffordGradedAlgebra );

#################################################################
# not used

# CliffordAlgebraMatrix( F[, p], q )
# This is a GAP function to create Clifford algebras Cl^{p,q} by generators in matrix algebra.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
DeclareGlobalFunction( "CliffordAlgebraMatrix" );

# CliffordAlgebraSCMatrix( F[, p], q[, negname, posname] )
# This is a GAP function to create Clifford algebras Cl^{p,q} by structure constant and matrix.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
DeclareOperation( "CliffordAlgebraSCMatrix", [ IsField, IsInt, IsInt, IsString, IsString ] );

DeclareOperation( "CliffordAlgebraSCMatrix", [ IsField, IsInt, IsInt ] );

DeclareOperation( "CliffordAlgebraSCMatrix", [ IsField, IsInt ] );

# CliffordAlgebraSCTensor( F[, p], q[, negname, posname] )
# This is a GAP function to create Clifford algebras Cl^{p,q} by structure constant and graded tensor product.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
DeclareOperation( "CliffordAlgebraSCTensor", [ IsField, IsInt, IsInt, IsString, IsString ] );

DeclareOperation( "CliffordAlgebraSCTensor", [ IsField, IsInt, IsInt ] );

DeclareOperation( "CliffordAlgebraSCTensor", [ IsField, IsInt ] );