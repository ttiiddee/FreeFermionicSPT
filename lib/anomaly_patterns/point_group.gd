# AnomalyPatternsCn( A, n )
#! @BeginGroup AnomalyPatternsG
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A, n
#! @Returns an `AnomalyPatterns`
#! @Description `A` is a `TwistedGroupCliffordAlgebra`.
DeclareOperation( "AnomalyPatternsCn", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsSn( A, n )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A, n
DeclareOperation( "AnomalyPatternsSn", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsCnh( A, n )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A, n
DeclareOperation( "AnomalyPatternsCnh", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsCnv( A, n )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A, n
DeclareOperation( "AnomalyPatternsCnv", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsDn( A, n )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A, n
DeclareOperation( "AnomalyPatternsDn", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsDnh( A, n )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A, n
DeclareOperation( "AnomalyPatternsDnh", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsDnd( A, n )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A, n
DeclareOperation( "AnomalyPatternsDnd", [ IsTwistedGroupCliffordAlgebra, IsInt ] );

# AnomalyPatternsT( A )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A
DeclareOperation( "AnomalyPatternsT", [ IsTwistedGroupCliffordAlgebra ] );

# AnomalyPatternsTh( A )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A
DeclareOperation( "AnomalyPatternsTh", [ IsTwistedGroupCliffordAlgebra ] );

# AnomalyPatternsTd( A )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A
DeclareOperation( "AnomalyPatternsTd", [ IsTwistedGroupCliffordAlgebra ] );

# AnomalyPatternsO( A )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A
DeclareOperation( "AnomalyPatternsO", [ IsTwistedGroupCliffordAlgebra ] );

# AnomalyPatternsOh( A )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A
DeclareOperation( "AnomalyPatternsOh", [ IsTwistedGroupCliffordAlgebra ] );
#! @EndGroup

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