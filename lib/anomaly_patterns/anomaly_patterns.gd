# This is the poset of all anomaly patterns
DeclareCategory( "IsAnomalyPatterns", IsPoset );

# AnomalyPatterns( set, rel )
# set is a list of anomaly patterns.
# Each element of rel must be a pair [x,y] representing a covering relation x > y, where x and y are elements in set.
DeclareOperation( "AnomalyPatterns", [IsList, IsList] );

# This is one term in the IsAnomalyPatterns.
DeclareCategory( "IsAnomalyPattern", IsObject );

DeclareCategoryCollections( "IsAnomalyPattern" );

DeclareCategory( "IsAnomalyPatternRep", IsAttributeStoringRep );

# AnomalyPattern( fam, name )
DeclareOperation( "AnomalyPattern", [ IsFamily, IsString ] );

# GetAnomalyPatternByName( aps, name )
DeclareOperation( "GetAnomalyPatternByName", [ IsAnomalyPatterns, IsString ] );

# DeclareAttribute( "UnderlyingAlgebra", IsAnomalyPattern );

# KGroup( ap )
# It returns GetKGroup(ap)().
DeclareAttribute( "KGroup", IsAnomalyPattern );

# This returns the function that calculates the KGroup.
DeclareAttribute( "GetKGroup", IsAnomalyPattern );

DeclareAttribute( "UpperBoundKGroup", IsAnomalyPattern, "mutable" );

DeclareAttribute( "LowerBoundKGroup", IsAnomalyPattern, "mutable" );

# CalculationOfAnomalyPatterns( aps )
# It calculates the anomaly patterns.
DeclareOperation( "CalculationOfAnomalyPatterns", [ IsAnomalyPatterns ] );

# It returns a function that calculates the anomaly patterns.
DeclareAttribute( "CalculationProcessOfAnomalyPatterns", IsAnomalyPatterns );

# ClosureOfAnomalyPatterns( aps )
# It calculates the classification from the poset structure.
DeclareOperation( "ClosureOfAnomalyPatterns", [ IsAnomalyPatterns ] );