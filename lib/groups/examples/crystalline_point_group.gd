########################################################
# CrystallinePointGroup

DeclareProperty( "IsCrystallinePointGroup", IsGroup );

# NamesOfGenerators( G )
# It returns the list of names of generators.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments G
#! @Returns the list of names of generators
DeclareAttribute( "NamesOfGenerators", IsCrystallinePointGroup );

# CanonicalModule( G )
# It returns a algebra representation of TwistedGroupAlgebra.
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments G
#! @Returns a `LeftTwistedGroupAlgebraModule` of `TwistedGroupAlgebra`
DeclareAttribute( "CanonicalModule", IsCrystallinePointGroup );

#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments G
#! @Returns a string of Schoenflies name
DeclareAttribute( "SchoenfliesName", IsCrystallinePointGroup );

# CrystallinePointGroupOp( gens, gensnames, schname )
# Construct a CrystallinePointGroup.
# gens is the generators of group, gensnames is the name of generators, schname is the Schoenflies name.
DeclareOperation( "CrystallinePointGroupOp", [ IsList, IsList, IsString ] );

# CrystallinePointGroupCn( n )
# C_n
#! @BeginGroup CrystallinePointGroup
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments n
#! @Returns a group
DeclareOperation( "CrystallinePointGroupCn", [ IsInt ] );

# CrystallinePointGroupSn( n )
# S_n
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments n
DeclareOperation( "CrystallinePointGroupSn", [ IsInt ] );

# CrystallinePointGroupCnh( n )
# C_{nh}
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments n
DeclareOperation( "CrystallinePointGroupCnh", [ IsInt ] );

# CrystallinePointGroupCnv( n )
# C_{nv}
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments n
DeclareOperation( "CrystallinePointGroupCnv", [ IsInt ] );

# CrystallinePointGroupDn( n )
# D_{n}
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments n
DeclareOperation( "CrystallinePointGroupDn", [ IsInt ] );

# CrystallinePointGroupDnh( n )
# D_{nh}
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments n
DeclareOperation( "CrystallinePointGroupDnh", [ IsInt ] );

# CrystallinePointGroupDnd( n )
# D_{nd}
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments n
DeclareOperation( "CrystallinePointGroupDnd", [ IsInt ] );

# CrystallinePointGroupT()
# T
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments
DeclareOperation( "CrystallinePointGroupT", [ ] );

# CrystallinePointGroupTh()
# Th
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments
DeclareOperation( "CrystallinePointGroupTh", [ ] );

# CrystallinePointGroupTd()
# Td
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments
DeclareOperation( "CrystallinePointGroupTd", [ ] );

# CrystallinePointGroupO()
# O
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments
DeclareOperation( "CrystallinePointGroupO", [ ] );

# CrystallinePointGroupOh()
# Oh
#! @ChapterInfo Algebras in Free Fermionic Syetems, `CrystallinePointGroup`
#! @Arguments
DeclareOperation( "CrystallinePointGroupOh", [ ] );
#! @EndGroup

##########################################################
# Generators of CrystallinePointGroup

# RotationMatrix( n[, dim, axis ] )
# n is the n-folding rotation, dim is the dimension, axis is a list of two number of the plane that the rotation happens.
# Default dim is 3. Default axis = [1, 2].
DeclareOperation( "RotationMatrix", [ IsInt, IsInt, IsList ] );

DeclareOperation( "RotationMatrix", [ IsInt, IsInt ] );

DeclareOperation( "RotationMatrix", [ IsInt, IsList ] );

DeclareOperation( "RotationMatrix", [ IsInt ] );

# ReflectionMatrix( dim, axis )
# dim is the dimension, axis is the axis that reflects along.
DeclareOperation( "ReflectionMatrix", [ IsInt, IsList ] );

##########################################################
# Useful functions

# Exp( x )
# Cos( x )
# Sin( x )
# x = p/q is a rational number, e.g. we calculate e^{2*\pi*x} for Exp(x).

