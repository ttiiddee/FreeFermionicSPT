#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments c
DeclareCategory( "IsStandardGCochain", IsAdditiveElementWithInverse and IsAdditiveElementWithZero );

# For cup product
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments c
#! @Description If this is true, then `CupProduct` is available.
DeclareCategory( "IsMultiplicativeStandardGCochain", IsStandardGCochain );

# IsStandardGCochainRep is in IsComponentObjectRep.
# The data is stored as a record rec( Group := G, Grading := s, Cochain := func, Degree := m, Coefficient := A );.
DeclareRepresentation( "IsStandardGCochainRep", IsStandardGCochain and IsComponentObjectRep );

# StandardGCochain( G, s, func, m, A )
# G is a group, s is a group homomorphism from G to Z2, func is a function of cochain, m is the degree, A is the coefficient additive group.
DeclareOperation( "StandardGCochain", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsAdditiveGroup ] );

# StandardGCochain( G, s, func, m, n )
# n represents the coefficient additive group A := ZmodnZ(n). ZmodnZ(n) is cached when we first call it, so func can valued in ZmodnZ(n) without worrying about the values func returns are not ZmodnZ(n).
#! @BeginGroup `StandardGCochain`
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments G, s, func, m, n
#! @Returns a standard `G`-`m`-cocyle in coefficient `ZmodnZ(n)`
#! @Description `G` is a group, `s` is a group homomorphism from $G$ to $\mathbb{Z}_2$, `func` is the function of cochain, `m` is the degree, `n` represents the coefficient $\mathbb{Z}_n$.
DeclareOperation( "StandardGCochain", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsInt ] );

# StandardGCochain( G, func, m, n )
# Trivial s.
#! @BeginGroup `StandardGCochain`
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments G, func, m, n
#! @Description `s` is trivial if omitted.
DeclareOperation( "StandardGCochain", [ IsGroup, IsFunction, IsInt, IsInt ] );

# StandardGCochain( func, nu, m )
# Construct a StandardGCochain from another IsStandardGCochain and a function.
#! @BeginGroup `StandardGCochain`
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments func, nu, m
#! @Description `StandardGCochain( func, nu, m )` means constructing a `StandardGCochain` that is the same as another `StandardGCochain` `nu` but with different `func`.
DeclareOperation( "StandardGCochain", [ IsFunction, IsStandardGCochain, IsInt ] );
#! @EndGroup
############################### Cached ###################################

DeclareProperty( "IsStandardGCochainCached", IsStandardGCochain );

# StandardGCochainCached( G, s, func, m, A )
# G is a group, s is a group homomorphism from G to Z2, func is a function of cochain, m is the degree, A is the coefficient additive group.
DeclareOperation( "StandardGCochainCached", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsAdditiveGroup ] );

# StandardGCochainCached( G, s, func, m, n )
# n represents the coefficient additive group A := ZmodnZ(n). ZmodnZ(n) is cached when we first call it, so func can valued in ZmodnZ(n) without worrying about the values func returns are not ZmodnZ(n).
#! @BeginGroup `StandardGCochainCached`
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments G, s, func, m, n
#! @Returns a standard `G`-`m`-cocyle in coefficient `ZmodnZ(n)`
#! @Description The same as `StandardGCochain` but the result is cached.
DeclareOperation( "StandardGCochainCached", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsInt ] );

# StandardGCochainCached( G, func, m, n )
# Trivial s.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments G, func, m, n
DeclareOperation( "StandardGCochainCached", [ IsGroup, IsFunction, IsInt, IsInt ] );

# StandardGCochainCached( func, nu, m )
# Construct a StandardGCochain from another IsStandardGCochain and a function.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments func, nu, m
DeclareOperation( "StandardGCochainCached", [ IsFunction, IsStandardGCochain, IsInt ] );

# StandardGCochainCached( c )
# func is itself a StandardGCochain.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments c
#! @Description `StandardGCochainCached(c)` gives the cached version of a `StandardGCochain` `c`.
DeclareOperation( "StandardGCochainCached", [ IsStandardGCochain and IsStandardGCochainRep ] );
#! @EndGroup

#########################################################################

# Coefficient( func );
# The coefficient group A.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments c
#! @Returns the coefficient additive group of `c`
DeclareAttribute( "Coefficient", IsStandardGCochain and IsStandardGCochainRep );

# QmodZObj( func )
# If the coefficient is ZmodnZ, then we embed it into QmodZ.
DeclareOperation( "QmodZObj", [ IsStandardGCochain ] );

# ZmodnZObj( func, n )
# If the coefficient is ZmodmZ and m is a divisor of n, then we embed it into QmodnZ.
DeclareOperation( "ZmodnZObj", [ IsStandardGCochain, IsInt ] );

# CupProduct( func1, func2 )
# func1 and func2 are two StandardGCochain with a ring coefficient. So they are in IsMultiplicativeStandardGCochain.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `StandardGCochain`
#! @Arguments c1, c2
#! @Returns The cup product of `c1` and `c2`.
DeclareOperation( "CupProduct", [ IsStandardGCochain and IsStandardGCochainRep, IsStandardGCochain and IsStandardGCochainRep ] );

# Not yet implemented.
DeclareProperty( "IsCocycle", IsStandardGCochain and IsStandardGCochainRep );

# Not yet implemented.
DeclareProperty( "IsCoboundary", IsStandardGCochain and IsStandardGCochainRep );