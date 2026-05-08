# This is the poset of all anomaly patterns
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments aps
DeclareCategory( "IsAnomalyPatterns", IsPoset );

# AnomalyPatterns( set, rel )
# set is a list of anomaly patterns.
# Each element of rel must be a pair [x,y] representing a covering relation x > y, where x and y are elements in set.
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments set, rel
#! @Returns an `AnomalyPatterns`
#! @Description `set` is a list of anomaly patterns. Each element of `rel` must be a pair `[x,y]` representing a covering relation `x` > `y`, where `x` and `y` are elements in `set`.
DeclareOperation( "AnomalyPatterns", [IsList, IsList] );

# This is one term in the IsAnomalyPatterns.
#! @ChapterInfo Anomaly Patterns, `AnomalyPattern`
#! @Arguments ap
DeclareCategory( "IsAnomalyPattern", IsObject );
#! @ChapterInfo Anomaly Patterns, `AnomalyPattern`
#! @Arguments ap
DeclareCategoryCollections( "IsAnomalyPattern" );

DeclareCategory( "IsAnomalyPatternRep", IsAttributeStoringRep );

# AnomalyPattern( fam, name )
#! @ChapterInfo Anomaly Patterns, `AnomalyPattern`
#! @Arguments fam, name
#! @Returns an `AnomalyPattern`
DeclareOperation( "AnomalyPattern", [ IsFamily, IsString ] );

# GetAnomalyPatternByName( aps, name )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments aps, name
#! @Returns an `AnomalyPattern` in the `AnomalyPatterns` `aps` with name to be `name`
DeclareOperation( "GetAnomalyPatternByName", [ IsAnomalyPatterns, IsString ] );

# DeclareAttribute( "UnderlyingAlgebra", IsAnomalyPattern );

# KGroup( ap )
# It returns GetKGroup(ap)().
#! @ChapterInfo Anomaly Patterns, Computation
#! @Arguments ap
#! @Returns the `SubFGAb` $K_{ap}$ of `Classification(A)`
DeclareAttribute( "KGroup", IsAnomalyPattern );

# This returns the function that calculates the KGroup.
DeclareAttribute( "GetKGroup", IsAnomalyPattern );

#! @ChapterInfo Anomaly Patterns, Computation
#! @Arguments ap
#! @Returns the upper bound `SubFGAb` $K_{ap}$ of `Classification(A)`
DeclareAttribute( "UpperBoundKGroup", IsAnomalyPattern, "mutable" );

#! @ChapterInfo Anomaly Patterns, Computation
#! @Arguments ap
#! @Returns the lower bound `SubFGAb` $K_{ap}$ of `Classification(A)`
DeclareAttribute( "LowerBoundKGroup", IsAnomalyPattern, "mutable" );

# CalculationOfAnomalyPatterns( aps )
# It calculates the anomaly patterns.
#! @ChapterInfo Anomaly Patterns, Computation
#! @Arguments ap
#! @Returns true if the `KGroup` of all anomaly patterns are calculated
DeclareOperation( "CalculationOfAnomalyPatterns", [ IsAnomalyPatterns ] );

# It returns a function that calculates the `KGroup` of anomaly patterns.
DeclareAttribute( "CalculationProcessOfAnomalyPatterns", IsAnomalyPatterns );

# ClosureOfAnomalyPatterns( aps )
# It calculates the classification from the poset structure.
#! @ChapterInfo Anomaly Patterns, Computation
#! @Arguments ap
#! @Description Calculating `KGroup` of anomaly patterns from known `KGroup` using the poset structure.
DeclareOperation( "ClosureOfAnomalyPatterns", [ IsAnomalyPatterns ] );