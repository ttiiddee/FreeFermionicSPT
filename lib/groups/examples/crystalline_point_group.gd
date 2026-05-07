########################################################
# CrystallinePointGroup

DeclareProperty( "IsCrystallinePointGroup", IsGroup );

# NamesOfGenerators( G )
# It returns the list of names of generators.
DeclareAttribute( "NamesOfGenerators", IsCrystallinePointGroup );

# CanonicalModule( G )
# It returns a algebra representation of TwistedGroupAlgebra.
DeclareAttribute( "CanonicalModule", IsCrystallinePointGroup );

DeclareAttribute( "SchoenfliesName", IsCrystallinePointGroup );

# CrystallinePointGroupOp( gens, gensnames, schname )
# Construct a CrystallinePointGroup.
# gens is the generators of group, gensnames is the name of generators, schname is the Schoenflies name.
DeclareOperation( "CrystallinePointGroupOp", [ IsList, IsList, IsString ] );

# CrystallinePointGroupCn( n )
# C_n
DeclareOperation( "CrystallinePointGroupCn", [ IsInt ] );

# CrystallinePointGroupSn( n )
# S_n
DeclareOperation( "CrystallinePointGroupSn", [ IsInt ] );

# CrystallinePointGroupCnh( n )
# C_{nh}
DeclareOperation( "CrystallinePointGroupCnh", [ IsInt ] );

# CrystallinePointGroupCnv( n )
# C_{nv}
DeclareOperation( "CrystallinePointGroupCnv", [ IsInt ] );

# CrystallinePointGroupDn( n )
# D_{n}
DeclareOperation( "CrystallinePointGroupDn", [ IsInt ] );

# CrystallinePointGroupDnh( n )
# D_{nh}
DeclareOperation( "CrystallinePointGroupDnh", [ IsInt ] );

# CrystallinePointGroupDnd( n )
# D_{nd}
DeclareOperation( "CrystallinePointGroupDnd", [ IsInt ] );

# CrystallinePointGroupT()
# T
DeclareOperation( "CrystallinePointGroupT", [ ] );

# CrystallinePointGroupTh()
# Th
DeclareOperation( "CrystallinePointGroupTh", [ ] );

# CrystallinePointGroupTd()
# Td
DeclareOperation( "CrystallinePointGroupTd", [ ] );

# CrystallinePointGroupO()
# O
DeclareOperation( "CrystallinePointGroupO", [ ] );

# CrystallinePointGroupOh()
# Oh
DeclareOperation( "CrystallinePointGroupOh", [ ] );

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

