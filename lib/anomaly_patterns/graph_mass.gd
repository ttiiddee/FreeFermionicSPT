# Stable boundary-mass/path interfaces and their internal caches.

# RefineAnomalyPatternsByMasses( aps )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments aps
#! @Returns an audit record and stores computed refinements in `aps`
#! @Description Attempt stable affine mass compatibility for the supported
#! graphs in all twelve supported 3D point-group families. Automatic and direct
#! constructors retain the original algebra and geometry. Compute an obstruction
#! on subgroup generators, including free Z factors, then take its integer kernel.
#! `massDimensionLimit` defaults to 64. Missing exact references leave patterns
#! unresolved. Given references, all edge constraints share one variable per
#! vertex and include target torsion. The audit is `"not_applicable"`,
#! `"partial"`, or `"complete"`; it records equations and integer solutions.
#! No continuous mass field or two-cell filling is constructed.
DeclareGlobalFunction("RefineAnomalyPatternsByMasses");

# AnomalyPatternMassTest( input, name, coordinates )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments input, name, coordinates
#! @Returns exact path-compatibility data or an explicit unresolved status
#! @Description Test a canonical bulk class on the named finite graph without
#! using previously computed K_X bounds. Return vertex references, transported
#! endpoint masses, relative classes, and a simultaneous integer certificate.
#! Existence allows stable changes of the shared vertex branches. It does not
#! construct two-cell fillings. The matrix dimension limit defaults to 64.
#! Optional `referenceMasses` supplies one mass per vertex in the returned bulk
#! representation's basis. `referencesConnect` tests these actual pairs;
#! `exists` allows changing vertex branches. Normalization to a unitary basis
#! preserves the canonical K coordinates. Resource/field failures are unresolved.
DeclareGlobalFunction("AnomalyPatternMassTest");

# Internal per-poset caches and metadata shared by direct/automatic constructors.
DeclareAttribute("AnomalyPathContext",IsAnomalyPatterns,"mutable");
DeclareAttribute("AnomalyPathAlgebraContext",IsTwistedGroupCliffordAlgebra,"mutable");
DeclareAttribute("AnomalyPathHamiltonians",IsTwistedGroupCliffordAlgebra,"mutable");
DeclareGlobalFunction("FFSPTAPNiceFactorAction");

# AnomalyMassAudit( aps )
# Mutable audit of the most recent bounded mass attempt, including unresolved
# classes. It is not a second definition of the K groups stored on the poset.
DeclareAttribute("AnomalyMassAudit",IsAnomalyPatterns,"mutable");


# Internal implementation functions.
DeclareGlobalFunction("FFSPTAPContains");
DeclareGlobalFunction("FFSPTAPBlockDiagonal");
DeclareGlobalFunction("FFSPTAPUnitaryHamiltonians");
DeclareGlobalFunction("FFSPTAPBulk");
DeclareGlobalFunction("FFSPTAPAlgebraPathContext");
DeclareGlobalFunction("FFSPTAPPathContext");
DeclareGlobalFunction("FFSPTAPNode");
DeclareGlobalFunction("FFSPTAPTransport");
DeclareGlobalFunction("FFSPTAPPartialMass");
DeclareGlobalFunction("FFSPTAPFindMass");
DeclareGlobalFunction("FFSPTAPBulkData");
DeclareGlobalFunction("FFSPTAPGraphLinearData");
DeclareGlobalFunction("FFSPTAPGraphObstruction");
DeclareGlobalFunction("FFSPTAPGraphKGroup");
