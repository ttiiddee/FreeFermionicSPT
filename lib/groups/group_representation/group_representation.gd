# There is a bug in gap, so I add this.
DeclareOperation( "MyRestrictedMapping", [IsGroupHomomorphism, IsGroup] );

################################################################
# Extension of group by 2-cocycle

# ExtentionOfGroupByCocycle( G, omega )
# G is a group, omega is a 2-cocycle.
DeclareOperation( "ExtentionOfGroupByCocycle", [ IsGroup, IsStandardGCochain ] );

# ExtendedGroup( A )
# A is a twisted group algebra. It returns an extension of the group by 2-cocyle omege.
DeclareAttribute( "ExtendedGroup", IsTwistedGroupAlgebra );

# LiftingMapping( A )
# The lifting map from G to the extended group.
DeclareAttribute( "LiftingMapping", IsTwistedGroupAlgebra );

################################################################
# CharacterMapping

# for a mapping of character
DeclareCategory( "IsCharacterMapping", IsMapping );

# Original character of a CharacterMapping.
DeclareAttribute( "OriginalIrr", IsCharacterMapping );

# Irr( A )
# It returns a list of mappings of characters.
DeclareAttribute( "Irr", IsTwistedGroupAlgebra );

# InnerProduct( chi1, chi2 )
DeclareOperation( "InnerProduct", [ IsCharacterMapping, IsCharacterMapping ] );

# InnerProduct( chi1, chi2, G )
# InnerProduct as a character of group G
DeclareOperation( "InnerProduct", [ IsCharacterMapping, IsCharacterMapping, IsGroup ] );

###########################################################
# TwistedGroupCliffordAlgebraRepMapping
# This is not the representation in GAP. It's just the ordinary representation in math.

DeclareCategory( "IsTwistedGroupCliffordAlgebraRepMapping", IsAlgebraWithOneHomomorphism );

DeclareCategory( "IsTwistedGroupCliffordAlgebraIrrepMapping", IsTwistedGroupCliffordAlgebraRepMapping );

DeclareCategory( "IsTwistedGroupAlgebraRepMapping", IsTwistedGroupCliffordAlgebraRepMapping );

DeclareCategory( "IsTwistedGroupAlgebraIrrepMapping", IsTwistedGroupAlgebraRepMapping and IsTwistedGroupCliffordAlgebraIrrepMapping );

DeclareAttribute( "Dimension", IsTwistedGroupAlgebraRepMapping );

# Irr( rho )
# It returns the charcter mapping of a representation.
DeclareAttribute( "Irr", IsTwistedGroupAlgebraRepMapping );

# Isomorphism( rho1, rho2 )
# For two TwistedGroupAlgebraIrrep, it returns a matrix or fail.
DeclareOperation( "Isomorphism", [ IsTwistedGroupAlgebraIrrepMapping, IsTwistedGroupAlgebraIrrepMapping ] );

#############################################################
# WedderburnDecomposition

# WedderburnDecomposition( A )
# A is an algebra. It returns a list of irreps.
DeclareAttribute( "WedderburnDecomposition", IsAlgebra );

# SimpleModules( A )
# A is an algebra. It returns a list of simple modules.
DeclareAttribute( "SimpleModules", IsAlgebra );

# Z2WedderburnDecomposition( A )
# A is an algebra with some kinds of Z2-grading. It returns a list of irreps.
#! @ChapterInfo Representations, $\mathbb{Z}_2$-graded Wedderburn-Artin Decompositions
#! @Arguments A
#! @Returns a list of algebra homomorphisms
#! @Description This is the $\mathbb{Z}_2$-graded Wedderburn-Artin decomposition of $A_{\mathrm{sym}}^{(V,Q)}$.
DeclareAttribute( "Z2WedderburnDecomposition", IsAlgebra );

# Internal factorization of the complete WA map, before the Pin separation map.
# FFSPTSeparatedWedderburnDecomposition( A )
# Cache populated by Z2WedderburnDecomposition(A), not an independently built
# decomposition. Entry i has domain Range(SeperationOfVariable(A)); composing
# it with that separation map gives complete WA entry i. The cache lets integer
# trace normalization compare actual gradings without expanding an inverse map.
DeclareAttribute("FFSPTSeparatedWedderburnDecomposition", IsTwistedGroupCliffordAlgebra);

############################################################
# for twisted group algebra

# WedderburnDecomposition( A, chi )
# A is a TwistedGroupAlgebra, chi is a character mapping.
DeclareOperation( "WedderburnDecomposition", [ IsTwistedGroupAlgebra, IsCharacterMapping ] );

################################################################
# for graded underlying graded twisted group algebra

DeclareAttribute( "Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo", IsTwistedGroupCliffordAlgebra );

DeclareAttribute( "Z2Z2WADecompOfUnderlyingTwistedGroupAlgebra", IsTwistedGroupCliffordAlgebra );

# It returns rec(D := D, dim := dim, matrixgrading := matrixgrading, isomorphism := isomorphism).
# D is a Z2-graded division algebra, dim is the dimension of the WA component, matrixgrading is a list of grading elements with length equal to dim, isomorphism is the isomorphism from the Z2xZ2-graded division algebra to a simple Z2-graded algebra.
#! @BeginGroup `Z2WADecompOfUnderlyingTwistedGroupAlgebra`
#! @ChapterInfo Representations, $\mathbb{Z}_2$-graded Wedderburn-Artin Decompositions
#! @Arguments A
#! @Description There is an isomorphism $A_{\mathrm{sym}}^{(V,Q)}\cong Cl_Q\hat{\otimes}_{\mathbb{R}}\mathbb{C}[G,\omega',s]$. This is the $\mathbb{Z}_2$-graded Wedderburn-Artin decomposition of $\mathbb{C}[G,\omega',s]$.
#! The `Info` returns a list of `rec(D := D, dim := dim, matrixgrading := matrixgrading, isomorphism := isomorphism)`.
#! `D` is a $\mathbb{Z}_2$-graded division algebra, `dim` is the dimension of the WA component, `matrixgrading` is a list of grading elements with length equal to `dim`, `isomorphism` is the isomorphism from the $\mathbb{Z}_2\times \mathbb{Z}_2$-graded division algebra to a simple $\mathbb{Z}_2$-graded algebra.
DeclareAttribute( "Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo", IsTwistedGroupCliffordAlgebra );
#! @ChapterInfo Representations, $\mathbb{Z}_2$-graded Wedderburn-Artin Decompositions
#! @Arguments A
DeclareAttribute( "Z2WADecompOfUnderlyingTwistedGroupAlgebra", IsTwistedGroupCliffordAlgebra );
#! @EndGroup

#! @ChapterInfo Representations, $\mathbb{Z}_2$-graded Wedderburn-Artin Decompositions
#! @Arguments rho, f
#! @Returns an element in $\mathbb{C}[G,\omega',s]$
#! @Description `rho` must be a WA component of $\mathbb{C}[G,\omega',s]$. It returns the inverse image of `f`, where `f` is an element in `Range(rho)`, and we obtain an element in $\mathbb{C}[G,\omega',s]$.
DeclareOperation( "PhiInverse", [ IsAlgebraHomomorphism, IsMatrix ] );

# Toolkits( A, a )
# A = C[G, omega, s] is a twisted group algebra, a surjective map a:G -> Gr is a grading group.
# It returns a record with Lifting, PhaseFactor, ThetaComponent, TwistedCharacter, TwistedRep and Indicator. 
# Lifting(c) is a representative of Gc for c in Gr. 
# PhaseFactor(g, c, d) is the phase factor in front of (g_c)^{-1} * g * g_d. 
# TwistedCharacter(chi, c) is the character mapping twisted by g_c. 
# TwistedRep(rho, c) is the representation twisted by g_c. 
# Indicator(chi, c) is the Frobenius-Schur indicator but with summation in G_c. 
# ThetaComponent(rho1, z, c, d) is (\theta_i)_{cd} where z = z_i.
# RhoComponent(rho0, g, c, d) is used to construct (\rho(g))_{cd}.
# It returns a list [rst, 0 or 1]. rst is a matrix, 1 for antilinear map. If it is 1, then (\rho(g))_{cd} = rst * K.
# ToDMatrix(op, map, y) transform a matrix over F to a matrix over D.
# op is a list [M, 0 or 1]. M is matrix over F := RealDivisionAlgebra(2), 1 means antilinear. map is an alg homo from D to the matrix algebra. y is the grading of the pure matrix algebra.
DeclareOperation( "Toolkits", [ IsTwistedGroupAlgebra, IsGroupHomomorphism ] );

# This is used to install the grading of graded matrix algebra, which is a list of group elements in Gr.
#! @ChapterInfo Representations, $\mathbb{Z}_2$-graded Wedderburn-Artin Decompositions
#! @Arguments matalg
#! @Returns a list of group elements in $\mathbb{Z}_2$
#! @Description It returns the list of group elements in $\mathbb{Z}_2$ that corresponds to the grading of the $\mathbb{Z}_2$-graded matrix algebra `matalg`, i.e. $\bar{c}=(c_1,\dots,c_d)\in \mathbb{Z}_2^d$ in $M_d(A)(\bar{c})$.
DeclareAttribute( "MatrixGrading", IsAlgebraWithOne );

# This is used to install the grading of graded modules, which is a list of group elements in Gr.
DeclareAttribute( "VectorGrading", IsVectorSpace );

############################################################
# for A_sym^V

# rec(gensCl, gensG, M)
# gensCl is the Clifford generators. gensG is the group generators. M is the mass term.
# gensG[i] can be antilinear, so it is a list [mat, flag]. flag = 1 means it is antilinear, 0 means linear. The element should represent mat * K, where K is the complex conjugate operator.
DeclareAttribute( "Hamiltonians", IsTwistedGroupCliffordAlgebra );