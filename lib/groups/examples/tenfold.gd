##########################################################
# TenfoldSymmetryInfo

# TenfoldSymmetryInfo( Gcry, list, spin, theta )
# It returns a record of SymmetryInfo.
# Gcry is a CrystallinePointGroup.
# list = [T, C, P] C and T = -1, 0 or 1, P = 0, 1.
# spin = 0 or 1, where 0 is for spinless fermions and 1 is for spin-1/2 fermions.
# theta is a 1-dimensional Gcry-representation. The image takes values in a 1-dimension matrix group. 
#! @BeginGroup `TenfoldSymmetryInfo`
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments Gcry, list, spin, theta
#! @Returns a record
#! @Description
DeclareOperation( "TenfoldSymmetryInfo", [ IsCrystallinePointGroup, IsList, IsInt, IsGroupHomomorphism ] );

# TenfoldSymmetryInfo( Gcry, list, spin )
# theta is trivial by default.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments Gcry, list, spin
DeclareOperation( "TenfoldSymmetryInfo", [ IsCrystallinePointGroup, IsList, IsInt ] );

# TenfoldSymmetryInfo( Gcry, list, theta )
# spin-1/2 by default.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments Gcry, list, theta
DeclareOperation( "TenfoldSymmetryInfo", [ IsCrystallinePointGroup, IsList, IsGroupHomomorphism ] );

# TenfoldSymmetryInfo( Gcry, list )
#! @ChapterInfo Algebras in Free Fermionic Syetems, `TwistedGroupCliffordAlgebra`
#! @Arguments Gcry, list
DeclareOperation( "TenfoldSymmetryInfo", [ IsCrystallinePointGroup, IsList ] );
#! @EndGroup