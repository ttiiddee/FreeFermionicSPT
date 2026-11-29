DeclareGlobalFunction("FFSPTRSRunWorker");
DeclareGlobalFunction("FFSPTRSReadClassResult");
DeclareGlobalFunction("FFSPTRSEncodeNumber");

# FFSPTRSClassifyFinite( A, rep, H, options, isMass )
# Internal numerical bridge. rep.M is the reference; isMass forces flat input.
# Return a status record, adding a GAP group element only on validated success.
DeclareGlobalFunction("FFSPTRSClassifyFinite");

# RSClassifyHamiltonian( A, rep, H[, options] )
# rep uses Hamiltonians(A) fields. options is a record, not a GAP call option.
#! @ChapterInfo Finite and real-space classification, Finite Hamiltonians and flat masses
#! @Arguments A, rep, H[, options]
#! @Returns a numerical status record, with coordinates and a group element on success
#! @Description
#! Classify a finite self-adjoint gapped matrix <A>H</A> relative to <C>rep.M</C> in <C>Classification(A)</C>. Supply the twisted group Clifford algebra <A>A</A> and its representation on the same finite space as <A>H</A>. The input is one complete matrix and requires no spatial radius.
#! <P/>
#! <A>rep</A> has the format of a record from <C>Hamiltonians(A)</C>. Set <C>M</C> to the reference self-adjoint involution $e$. Set <C>gensCl</C> to the positive-square Clifford matrices in generator order. Set <C>gensG</C> to the list of <C>[U, anti]</C> in the order of <C>GeneratorsOfGroup(UnderlyingGroup(A))</C>, using <C>anti=0</C> for a unitary action and <C>anti=1</C> for $U\mathsf K$. All matrices have the same size and accept cyclotomic or real floating-point entries. Both $e$ and <A>H</A> must obey the group and Clifford constraints. For a nonorthonormal input basis the numerical reader seeks a common positive metric for the supplied matrices and reports the basis change in its diagnostics.
#! <P/>
#! A successful answer has <C>status="classified"</C>, <C>classification=Classification(A)</C>, a GAP <C>element</C> in that group and <C>coordinates</C> in the order of <C>ClassificationInfo(A)</C>. The reference itself has zero class. Its negative gives the class of the reference graded module. Numerical failures return a status without an element or coordinates.
#! @InsertChunk RS Hamiltonian example
#! <P/>
#! The optional record accepts <C>flat:=true</C> to check $H^2=1$ and use the flat-mass reader. <C>maxInputDimension</C> bounds the input matrix order (default 1024). <C>maxDimension</C> bounds each reduced factor (4096). The near-zero threshold is <C>max(atol,rtol*max(1,row_norm))</C> with defaults <C>atol:=1.e-10</C> and <C>rtol:=1.e-8</C>. <C>python</C> selects the numerical interpreter. <C>gapEstimate</C>, when returned, is a finite numerical gap estimate. Numerical results have <C>certified=false</C>.
DeclareGlobalFunction("RSClassifyHamiltonian");
