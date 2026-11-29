#! @ChapterInfo Finite and real-space classification, Lattice Hamiltonians
#! @Arguments A, model, R[, options]
#! @Returns a record with the numerical status and, on success, the relative class
#! @Description
#! <C>RSClassifyRealSpace</C> computes the class of the finite real-space Hamiltonian $m_R$ relative to the reference induced by <C>model.reference</C>. Supply a twisted group Clifford algebra <A>A</A> or a complete symmetry record returned by <Ref Func="BuildSymmetryInfo"/>. For successive radii you can construct <A>A</A> once with <Ref Oper="TwistedGroupCliffordAlgebra" Label="for IsRecord"/> and reuse it. The spatial point group fixes the origin and acts orthogonally. All retained Clifford generators have square $+1$.
#! <P/>
#! <A>model</A> is a GAP record with the following fields. For $q$ orbitals at each site use $q\times q$ matrices with cyclotomic or real floating-point entries.
#! <List>
#! <Mark><C>reference</C></Mark><Item>The onsite reference $\varepsilon$, a self-adjoint involution satisfying the symmetries.</Item>
#! <Mark><C>generators</C></Mark><Item>The onsite matrices in the order of <C>GeneratorsOfGroup(info.G)</C>, including any listed identity. For an antiunitary generator $U\mathsf K$, enter $U$.</Item>
#! <Mark><C>sitesInBall(r)</C></Mark><Item>A function returning the complete finite list of sites $|x|\le r$ as Cartesian coordinate lists. <A>R</A> is a positive radius in the same units.</Item>
#! <Mark><C>neighbors(x)</C></Mark><Item>A function listing all neighbors with possible nonzero couplings, in both hopping directions. The reader also queries the onsite block.</Item>
#! <Mark><C>block(x,y)</C></Mark><Item>The matrix $H_{x,y}$ mapping the orbitals at $y$ to those at $x$. Return a zero matrix for an absent hopping and impose $H_{y,x}=H_{x,y}^*$.</Item>
#! </List>
#! The routine forms a finite zero-dimensional Hamiltonian using the upper-hemisphere weights on sites $|x|&lt;R$. The value at this radius describes that finite Hamiltonian. Comparing radii tests numerical stability over the sizes used.
#! <P/>
#! Check <C>answer.status</C> first. For <C>"classified"</C>, <C>classification</C> is the GAP group, <C>element</C> its element, and <C>coordinates</C> the element's coordinates. Read each coordinate with its entry in <C>moduli</C>. A modulus of 0 denotes $\mathbb Z$, 1 the trivial factor, and 2 denotes $\mathbb Z/2$. Numerical results have <C>finite_only=true</C> and <C>certified=false</C>. A status such as <C>"invalid_input"</C>, <C>"near_zero"</C> or <C>"resource_limit"</C> has no class coordinates. Inspect the returned reason or diagnostics when available.
#! @InsertChunk RS lattice example
#! <P/>
#! The optional fourth argument is a record. For example, <C>rec(maxSites:=1000)</C> caps the size of the enumerated ball. Defaults are <C>maxSites:=20000</C>, <C>maxNeighbors:=4096</C> per site, <C>maxQueries:=1000000</C> local blocks, <C>maxOrbitDimension:=2048</C> for an orbit decomposition, and <C>maxDimension:=4096</C> for each reduced matrix. <C>rtol</C> and <C>atol</C> set the relative and absolute numerical thresholds (defaults $10^{-8}$ and $10^{-10}$). The option <C>python</C> selects an interpreter with the package's numerical dependencies. In Python the same calculation is <C>classify_real_space(backend, model, R=...)</C>. A successful <C>result.label</C> has <C>moduli</C> and <C>coordinates</C>.
DeclareGlobalFunction("RSClassifyRealSpace");
