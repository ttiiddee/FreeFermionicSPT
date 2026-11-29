# Exact algebra backend for the real-space h / discretization pipeline.
# RSClassificationData( A )
#! @ChapterInfo Finite and real-space classification, Exact data for the classification coordinates
#! @Arguments A
#! @Returns a cached record of exact data indexed by graded-simple algebra factors
#! @Description
#! Call this attribute to inspect the algebra data used by the classification functions. Its argument is a twisted group Clifford algebra whose retained Clifford generators have square $+1$. Each list has one entry for every factor of <C>Z2WedderburnDecomposition(A)</C>, including the factors with trivial classification.
#! <P/>
#! <C>moduli</C> equals <C>ClassificationInfo(A)</C>. <C>realDimensions</C> gives the real dimension of each standard column module and <C>moduleDivisionDimensions</C> the real dimension of its graded division algebra. <C>moduleProjections</C> are orthogonal algebra idempotents summing to the identity. For an integer factor <C>probes</C> contains the lift of its standard grading. For a two-torsion factor it contains the component identity. <C>moduleParityPairs</C> flags the integer factors, whose standard grading and its reverse give opposite classes.
#! @InsertChunk RS data example
DeclareAttribute("RSClassificationData", IsTwistedGroupCliffordAlgebra);

# RSClassifyMass( A, rep, m[, options] )
# The reference is rep.M, and both reference and mass must be flat. Numerical
# options are an explicit fourth record; the default backend remains exact GAP.
#! @ChapterInfo Finite and real-space classification, Finite Hamiltonians and flat masses
#! @Arguments A, rep, m[, options]
#! @Returns a record containing the relative class of a finite flat mass
#! @Description
#! Classify a finite self-adjoint involution <A>m</A> relative to a reference $e$ of the same size. Supply the twisted group Clifford algebra <A>A</A> and a representation record <A>rep</A>, for example an entry of <C>Hamiltonians(A)</C>. Its field <C>M</C> is $e$, itself a self-adjoint involution. Its field <C>gensCl</C> lists the positive-square Clifford matrices in generator order. Its field <C>gensG</C> lists pairs <C>[U,0]</C> (unitary) or <C>[U,1]</C> (antiunitary) in the order of <C>GeneratorsOfGroup(UnderlyingGroup(A))</C>. Both $e$ and <A>m</A> must obey the symmetry relations and anticommute with the Clifford matrices.
#! <P/>
#! The default GAP backend checks the relations using exact cyclotomic matrices and raises a GAP error on invalid input. A successful answer has <C>status="classified"</C>, the GAP group <C>classification</C>, its <C>element</C> and the list <C>coordinates</C> in <C>ClassificationInfo(A)</C> order. A modulus of 0 denotes an integer, 1 a trivial factor and 2 a residue modulo two. <C>flipDimension</C> is the dimension of the exact kernel of <C>m + rep.M</C>.
#! @InsertChunk RS mass example
#! <P/>
#! The optional record <C>rec(backend:="python")</C> selects numerical checks for floating-point input. <C>rtol</C> and <C>atol</C> set the relative and absolute tolerances (defaults $10^{-8}$ and $10^{-10}$). <C>maxInputDimension</C> caps the input matrix order (default 1024), <C>maxDimension</C> caps the order of each reduced matrix (4096), and <C>python</C> selects an interpreter. This backend checks the involution numerically and uses the full comparison window with the reference for a two-torsion coordinate. Numerical results have <C>certified=false</C>. On failure check <C>status</C> and the available <C>reason</C> or <C>diagnostics</C>.
DeclareGlobalFunction("RSClassifyMass");

# FFSPTRSJSON( x )
# Internal serializer for the limited string/integer/boolean/list/record schema.
# Cyclotomic scalars must first be encoded as conductor and rational pairs.
DeclareGlobalFunction("FFSPTRSJSON");

# Internal matrix, projective action and exact scalar encodings.
DeclareGlobalFunction("FFSPTRSAdjoint");
DeclareGlobalFunction("FFSPTRSConjugate");
DeclareGlobalFunction("FFSPTRSSign");
DeclareGlobalFunction("FFSPTRSGroupMatrices");
DeclareGlobalFunction("FFSPTRSEvaluate");
DeclareGlobalFunction("FFSPTRSCyclotomic");
DeclareGlobalFunction("FFSPTRSCommutantData");

# FFSPTRSExportData( A )
# Cache the symmetry tables, complete-WA probes, canonical models and commutants
# used by the numerical bridge.
DeclareAttribute("FFSPTRSExportData", IsTwistedGroupCliffordAlgebra);

