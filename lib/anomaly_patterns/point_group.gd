# AnomalyPatternsCn( A, n )
DeclareOperation( "AnomalyPatternsCn", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsSn( A, n )
DeclareOperation( "AnomalyPatternsSn", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsCnh( A, n )
DeclareOperation( "AnomalyPatternsCnh", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsCnv( A, n )
DeclareOperation( "AnomalyPatternsCnv", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsDn( A, n )
DeclareOperation( "AnomalyPatternsDn", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsDnh( A, n )
DeclareOperation( "AnomalyPatternsDnh", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsDnd( A, n )
DeclareOperation( "AnomalyPatternsDnd", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsT( A )
DeclareOperation( "AnomalyPatternsT", [ IsTwistedGroupCliffordAlgebra ] );

# AnomalyPatternsTh( A )
DeclareOperation( "AnomalyPatternsTh", [ IsTwistedGroupCliffordAlgebra ] );

# AnomalyPatternsTd( A )
DeclareOperation( "AnomalyPatternsTd", [ IsTwistedGroupCliffordAlgebra ] );

# AnomalyPatternsO( A )
DeclareOperation( "AnomalyPatternsO", [ IsTwistedGroupCliffordAlgebra ] );

# AnomalyPatternsOh( A )
DeclareOperation( "AnomalyPatternsOh", [ IsTwistedGroupCliffordAlgebra ] );

# IsNiceSymmetry( A, point )
# It returns true, if the stabilizer group over point is a normal subgroup of G, and the classification of boundary states on that point only contains 0 and Z2.
DeclareOperation( "IsNiceSymmetry", [ IsTwistedGroupCliffordAlgebra, IsLeftAlgebraModuleElement ] );

# IsVeryNiceSymmetry( A, point )
# It returns true, if the stabilizer group over point is a normal subgroup of G, and the classification of boundary states on that point only contains 0.
DeclareOperation( "IsVeryNiceSymmetry", [ IsTwistedGroupCliffordAlgebra, IsLeftAlgebraModuleElement ] );

# It returns true, if the internal symmetry Gint is a normal subgroup of G, and the classification of boundary states under Gint only contains 0 and Z2.
DeclareProperty( "IsNiceInternalSymmetry", IsTwistedGroupCliffordAlgebra );

# It returns true, if the internal symmetry Gint is a normal subgroup of G, and the classification of boundary states under Gint only contains 0.
DeclareProperty( "IsVeryNiceInternalSymmetry", IsTwistedGroupCliffordAlgebra );