# Automatic geometry selection keeps the original symmetry algebra and K basis.
# FFSPTAPFrame( W : anomalyFrame := F )
# Internal option reader. W is RealSpaceModule(A), and F has the new axes as
# rows in OrthogonalBasis(W). Return the checked F, or the identity by default.
# This function does not search for a frame or change the stored module basis.
DeclareGlobalFunction("FFSPTAPFrame");

# FFSPTAPBasis( W, F )
# Internal helper. Return the ordered vector list sum_j F[i][j]*b[j], where
# b=OrthogonalBasis(W). F must already be checked; W itself is unchanged.
DeclareGlobalFunction("FFSPTAPBasis");

# FFSPTAPGenericPoint( W )
# Internal helper for a finite real-space action. Return a vector fixed
# exactly by the spatial kernel, using the integer moment curve.
DeclareGlobalFunction("FFSPTAPGenericPoint");

# IdentifyAnomalyGeometry( input )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments input
#! @Returns a geometry record with `status` equal to `"identified"` or `"unsupported"`
#! @Description Identify which catalog of boundary regions applies to a finite physical symmetry.
#! Pass a template record for <Ref Func="BuildSymmetryInfo"/>, a complete symmetry record
#! <C>rec(G,s,h,omega,V)</C>, or its twisted group Clifford algebra. The algebra must encode the
#! physical spatial representation. The function matches the image of its exact orthogonal
#! real-space matrices to a standard action. The catalogs cover the line, planar rotation
#! and reflection groups, and axial and cubic groups in three dimensions, including the
#! 32 crystallographic point groups. There is no icosahedral catalog.
#! <P/>
#! On success, <C>family</C>, <C>n</C> and <C>dimension</C> identify the catalog.
#! The rows of <C>frame</C> give its axes in the supplied orthogonal basis. <C>groupOrder</C>
#! counts all physical group elements, <C>spatialOrder</C> counts distinct spatial actions,
#! and <C>kernelOrder</C> counts elements that fix every spatial point. On an unsupported
#! geometry, read <C>reason</C>. A match also requires a frame constructible over the real
#! cyclotomics. Use this status query before requesting a pattern calculation on a new geometry.
#! @BeginExample
#! gap> spec := rec(template := "point", group := "4mm", catalogDimension := 2,
#! >                lift := "spin-half", azClass := "AII");;
#! gap> geom := IdentifyAnomalyGeometry(spec);;
#! gap> [geom.status, geom.family, geom.n, geom.dimension];
#! [ "identified", "Dn", 4, 2 ]
#! gap> [geom.groupOrder, geom.spatialOrder, geom.kernelOrder];
#! [ 16, 8, 2 ]
#! @EndExample
#! Here <C>Dn</C> with <C>n=4</C> is the planar symmetry of a square. The eight
#! spatial operations determine the catalog. All sixteen physical group elements
#! enter the subsequent classification.
DeclareGlobalFunction("IdentifyAnomalyGeometry");

# AnomalyPatternData( input : massRefinement := true )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments input
#! @Returns a record containing geometry, classification and pattern data
#! @Description For each boundary region $X$ in the symmetry's catalog, compute the subgroup $K_X$
#! of bulk classes that admit a symmetry-preserving gapped boundary on $X$. Supply a physical
#! symmetry template, a complete <C>rec(G,s,h,omega,V)</C>, its twisted group Clifford algebra,
#! or a pattern poset constructed from such an algebra. The input determines the bulk group
#! $K$ and the entire list of subgroups. The calculation requires a geometry supported by
#! <Ref Func="IdentifyAnomalyGeometry"/> and raises an error for an unsupported input geometry.
#! <P/>
#! Read the fields of the returned record as follows.
#! <List>
#! <Mark><C>geometry</C></Mark><Item>The spatial dimension and family identify the catalog
#! in which the region labels <C>X0</C>, <C>X1</C> and so on are defined. <C>X0</C> denotes
#! the empty region. In one and two dimensions, regions are finite invariant unions of points
#! or closed arcs on the boundary, including the empty and full boundary. Regions with
#! equivariant maps in both directions share a label. The geometry record specifies the
#! catalog version, enumeration scope and equivalence convention.</Item>
#! <Mark><C>classification</C></Mark><Item>The list of moduli of $K$, in the original algebra's
#! coordinate order. A 0 denotes an integer coordinate, a 2 a coordinate modulo two and a
#! 1 a trivial coordinate. Every subgroup generator below uses this same basis.</Item>
#! <Mark><C>patterns</C></Mark><Item>Each row gives the region's <C>name</C>. In dimensions
#! one and two, <C>description</C> and <C>representative</C> identify the subset of the boundary.
#! If <C>computed=true</C>, <C>generators</C> generates $K_X$. An empty list then means the
#! zero subgroup. If <C>computed=false</C>, the subgroup is unresolved; <C>lowerGenerators</C>
#! and <C>upperGenerators</C>, when present, generate its known lower and upper bounds.</Item>
#! <Mark><C>covers</C>, <C>complete</C></Mark><Item>A pair <C>[X,Y]</C> gives a covering
#! relation from the smaller geometric pattern to the larger one, so $K_Y\subseteq K_X$.
#! <C>complete</C> is true exactly when every listed subgroup was computed.</Item>
#! </List>
#! @BeginExample
#! gap> spec := rec(template := "point", group := "C1", catalogDimension := 1,
#! >                lift := "spinless", azClass := "D");;
#! gap> data := AnomalyPatternData(spec);;
#! gap> [data.classification, data.complete];
#! [ [ 2 ], true ]
#! gap> List(data.patterns, p -> [p.name, p.computed, p.generators]);
#! [ [ "X0", true, [ [ 1 ] ] ], [ "X1", true, [  ] ] ]
#! gap> data.covers;
#! [ [ "X0", "X1" ] ]
#! @EndExample
#! Here the bulk group is $\mathbb Z/2$. The empty region imposes no boundary condition,
#! so $K_{X_0}$ contains the generator 1. For <C>X1</C>, a fixed endpoint, the computed
#! subgroup is zero. Only the trivial bulk class admits a gapped boundary there.
#! <P/>
#! To skip the optional mass refinement of unresolved graph patterns, call
#! <C>AnomalyPatternData(spec : massRefinement := false)</C>. The GAP option
#! <C>massDimensionLimit</C> bounds the matrix size for this refinement (default 64).
#! When present, <C>massAudit</C> records the equations and outcomes of the attempt.
DeclareGlobalFunction("AnomalyPatternData");

# Internal metadata registration for direct constructors.
DeclareGlobalFunction("FFSPTAPRegister");

# AnomalyPatternGeometry( aps )
# Exact spatial image type and coordinate frame chosen by the automatic entry.
DeclareAttribute("AnomalyPatternGeometry",IsAnomalyPatterns);

# AnomalyPatternAlgebra( aps )
# The original input algebra, so every returned subgroup uses its K coordinates.
DeclareAttribute("AnomalyPatternAlgebra",IsAnomalyPatterns);

# AnomalyPatterns( A )
#! @BeginGroup AutomaticAnomalyPatterns
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments A
#! @Description To construct the poset for a physical symmetry, pass a twisted
#! group Clifford algebra <A>A</A>, a physical symmetry template <A>spec</A> or
#! a complete symmetry record. The constructor selects the catalog from the spatial
#! matrix action and retains the original algebra and its classification coordinates.
#! Unsupported geometry raises an error with the reason from <Ref Func="IdentifyAnomalyGeometry"/>.
#! On the resulting poset <C>aps</C>, <C>AnomalyPatternGeometry(aps)</C> gives the selected
#! catalog and <C>AnomalyPatternAlgebra(aps)</C> gives the original algebra. Use
#! <C>GetAnomalyPatternByName(aps,name)</C> to select a region. To compute all its region
#! subgroups and read their coordinates, pass <C>aps</C> to <Ref Func="AnomalyPatternData"/>.
#! @BeginExample
#! gap> spec := rec(template := "point", group := "C1", catalogDimension := 1,
#! >                lift := "spinless", azClass := "D");;
#! gap> aps := AnomalyPatterns(spec);;
#! gap> ap := GetAnomalyPatternByName(aps,"X1");;
#! gap> [Size(Set(aps)), Name(ap)];
#! [ 2, "X1" ]
#! @EndExample
#! The poset contains two geometric regions. The selected object represents the endpoint orbit.
DeclareOperation("AnomalyPatterns",[IsTwistedGroupCliffordAlgebra]);

# AnomalyPatterns( spec )
#! @ChapterInfo Anomaly Patterns, `AnomalyPatterns`
#! @Arguments spec
DeclareOperation("AnomalyPatterns",[IsRecord]);
#! @EndGroup

# Internal implementation functions.
DeclareGlobalFunction("FFSPTAPMatrices");
DeclareGlobalFunction("FFSPTAPInput");
DeclareGlobalFunction("FFSPTAPFingerprint");
DeclareGlobalFunction("FFSPTAPUnit");
DeclareGlobalFunction("FFSPTAPCross");
DeclareGlobalFunction("FFSPTAPAxes");
DeclareGlobalFunction("FFSPTAPMatchFrame");
DeclareGlobalFunction("FFSPTAPTemplates3");
DeclareGlobalFunction("FFSPTAPIdentify");
DeclareGlobalFunction("FFSPTAPGeneratorCoordinates");
