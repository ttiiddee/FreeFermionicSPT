DeclareCategory( "IsStandardGCochain", IsAdditiveElementWithInverse and IsAdditiveElementWithZero );

# For cup product
DeclareCategory( "IsMultiplicativeStandardGCochain", IsStandardGCochain );

# IsStandardGCochainRep is in IsComponentObjectRep.
# The data is stored as a record rec( Group := G, Grading := s, Cochain := func, Degree := m, Coefficient := A );.
DeclareRepresentation( "IsStandardGCochainRep", IsStandardGCochain and IsComponentObjectRep );

# StandardGCochain( G, s, func, m, A )
# G is a group, s is a group homomorphism from G to Z2, func is a function of cochain, m is the degree, A is the coefficient additive group.
DeclareOperation( "StandardGCochain", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsAdditiveGroup ] );

# StandardGCochain( G, s, func, m, n )
# n represents the coefficient additive group A := ZmodnZ(n). ZmodnZ(n) is cached when we first call it, so func can valued in ZmodnZ(n) without worrying about the values func returns are not ZmodnZ(n).
DeclareOperation( "StandardGCochain", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsInt ] );

# StandardGCochain( G, func, m, n )
# Trivial s.
DeclareOperation( "StandardGCochain", [ IsGroup, IsFunction, IsInt, IsInt ] );

# StandardGCochain( func, nu, m )
# Construct a StandardGCochain from another IsStandardGCochain and a function.
DeclareOperation( "StandardGCochain", [ IsFunction, IsStandardGCochain, IsInt ] );

############################### Cached ###################################

DeclareProperty( "IsStandardGCochainCached", IsStandardGCochain );

# StandardGCochainCached( G, s, func, m, A )
# G is a group, s is a group homomorphism from G to Z2, func is a function of cochain, m is the degree, A is the coefficient additive group.
DeclareOperation( "StandardGCochainCached", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsAdditiveGroup ] );

# StandardGCochainCached( G, s, func, m, n )
# n represents the coefficient additive group A := ZmodnZ(n). ZmodnZ(n) is cached when we first call it, so func can valued in ZmodnZ(n) without worrying about the values func returns are not ZmodnZ(n).
DeclareOperation( "StandardGCochainCached", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsInt ] );

# StandardGCochainCached( G, func, m, n )
# Trivial s.
DeclareOperation( "StandardGCochainCached", [ IsGroup, IsFunction, IsInt, IsInt ] );

# StandardGCochainCached( func, nu, m )
# Construct a StandardGCochain from another IsStandardGCochain and a function.
DeclareOperation( "StandardGCochainCached", [ IsFunction, IsStandardGCochain, IsInt ] );

# StandardGCochainCached( c )
# func is itself a StandardGCochain.
DeclareOperation( "StandardGCochainCached", [ IsStandardGCochain and IsStandardGCochainRep ] );

#########################################################################

# Coefficient( func );
# The coefficient group A.
DeclareAttribute( "Coefficient", IsStandardGCochain and IsStandardGCochainRep );

# QmodZObj( func )
# If the coefficient is ZmodnZ, then we embed it into QmodZ.
DeclareOperation( "QmodZObj", [ IsStandardGCochain ] );

# ZmodnZObj( func, n )
# If the coefficient is ZmodmZ and m is a divisor of n, then we embed it into QmodnZ.
DeclareOperation( "ZmodnZObj", [ IsStandardGCochain, IsInt ] );

# CupProduct( func1, func2 )
# func1 and func2 are two StandardGCochain with a ring coefficient. So they are in IsMultiplicativeStandardGCochain.
DeclareOperation( "CupProduct", [ IsStandardGCochain and IsStandardGCochainRep, IsStandardGCochain and IsStandardGCochainRep ] );

# Not yet implemented.
DeclareProperty( "IsCocycle", IsStandardGCochain and IsStandardGCochainRep );

# Not yet implemented.
DeclareProperty( "IsCoboundary", IsStandardGCochain and IsStandardGCochainRep );