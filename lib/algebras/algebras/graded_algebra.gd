##
#R  IsMonomialElementRep( <obj> )
##
##  A monomial element is a list of two components: the first component
##  is a list of the form [ t1, c1, t2, c2...] where the ci are coefficients,
##  and the ti are monomials (where the meaning of the word `monomial'
##  may differ according to the context).
##  The second component is `true' or `false',
##  `true' if the monomial element is in normal form, `false' otherwise.
##
################################################################
# Algebra with Monomial elements

# An AlgebraMonomialElement is a monomial element that can be multiplied.
# The most important method we need to implement is ConvertToNormalFormMonomialElement.
# The family of such elements must contain monomialElementDefaultType, zeroCoefficient, oneCoefficient.
DeclareCategory( "IsAlgebraMonomialElement", IsMonomialElement and IsRingElement );

DeclareCategoryCollections( "IsAlgebraMonomialElement" );

DeclareCategoryCollections( "IsAlgebraMonomialElementCollection" );

DeclareOperation( "ObjByExtRepNC", [ IsFamily, IsObject ] );

DeclareOperation( "OneOp", [ IsAlgebraMonomialElement and IsMonomialElementRep ] );

# This operation make the monomial terms [[a1,a2,...,an], coeff,...] to [[an,an-1,...,a1], coeff].
DeclareOperation( "Opposite", [ IsAlgebraMonomialElement and IsMonomialElementRep ] );

DeclareOperation( "Opposite", [ IsAlgebraMonomialElementCollection ] );

DeclareOperation( "Opposite", [ IsAlgebraMonomialElementCollColl ] );

# CombineLikeTerms( z, czero, funcs )
# This is an abstraction of part of the codes in ZippedProduct. 
# z is the external rep of a monomial element. czero is the zero coefficient, funcs is a list with [ monomial_less, coefficient_sum ]. For most cases funcs = [ \<, \+ ].
DeclareOperation( "CombineLikeTerms", [ IsList, IsObject, IsList ] );

# CoefficientOfOne( A, x )
# It returns the coefficient of one of x.
DeclareOperation( "CoefficientOfOne", [ IsAlgebraWithOne, IsObject ] );

# CoefficientOfOne( x )
# It returns the coefficient of one of x.
DeclareOperation( "CoefficientOfOne", [ IsAlgebraMonomialElement ] );

###################################################################
# TensorProductAlgebra
DeclareCategory( "IsAlgebraTensorElement", IsAlgebraMonomialElement and IsTensorElement );

DeclareCategoryCollections( "IsAlgebraTensorElement" );

DeclareCategory( "IsAlgebraGradedTensorElement", IsAlgebraTensorElement );

DeclareCategoryCollections( "IsAlgebraGradedTensorElement" );

# TensorProductOfAlgebraWithOne( A1, A2,... )
# TensorProductOfAlgebraWithOne( list )
DeclareOperation( "TensorProductOfAlgebraWithOneOp", [ IsList, IsAlgebraWithOne ] );

DeclareGlobalFunction( "TensorProductOfAlgebraWithOne" );

# AlgebraTensorElement( A, list )
DeclareOperation( "AlgebraTensorElement", [ IsAlgebraTensorElementCollection, IsList ] );

###################################################################
# GradedAlgebra

# Category
# IsAlgebraWithOne is not a category.
DeclareCategory( "IsGradedAlgebra", IsAlgebraWithOne and IsGradedVectorSpace );

# Representation
DeclareRepresentation( "IsGradedAlgebraRep", IsGradedVectorSpaceRep);

# Type
# BindGlobal( "GradedAlgebraType" , NewType( GradedAlgebraFamily, IsGradedAlgebra and IsGradedAlgebraRep ) );

# Attributes

# The UnderlyingAlgebra is the algebra A used to construct the GradedAlgebra. It is set when we construct a GradedAlgebra.
DeclareSynonymAttr( "UnderlyingAlgebra", UnderlyingVectorSpace);

# GradedAlgebra( A, Gr[, func] )
# It returns a new object with grading.
# A is a algebra. 
# Gr is the grading group. 
# func is a function from Gr to subspaces of A. If omitted, A is equipped with trivial grading.
DeclareGlobalFunction("GradedAlgebra");

# Operations

DeclareSynonym("GeneratorsOfGradedAlgebra", GeneratorsOfAlgebraWithOne);

# GradedTensorProductOfGradedAlgebra( A1, A2,...[, b][, "Internal"] )
# GradedTensorProductOfGradedAlgebra( list[, b][, "Internal"] )
# b is a nested list, and b[j, i] is the twisting of the tensor product on the j and i components which is a function from Gr\times Gr to the units of the base field, and we only use entries for i < j. b is bilinear and symmetric.
# Here we require the grading group to be abelian, otherwise the monoidal category of graded vector space is not braided. We also assume the monoidal category to be symmetric, otherwise we have to consider the associator.
DeclareOperation("GradedTensorProductOfGradedAlgebraOp", [ IsList, IsGradedAlgebra, IsList ] );
DeclareGlobalFunction( "GradedTensorProductOfGradedAlgebra" );

####################################################################
# Convert a free A-algebra to a free F-algebra, where F = LeftActingDomain(A).

# AsAlgebraOverGroundField( M )
# The input should be an algebra over another algebra A(In most cases, a division algebra). It returns the algebra over the field F.
# We use IsFLMLORWithOne (IsFreeLeftModule and IsLeftOperatorRingWithOne) since if A is not a division algebra, then it is not a vector space, so it's not an algebra with one.
DeclareOperation( "AsAlgebraOverGroundField", [ IsFLMLORWithOne ] );