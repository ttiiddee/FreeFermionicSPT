#############################################################
# for Clifford algebra

# Not finished. And I don't think I should use this. See n = 3 Length(a) = 1 case.
# It returns a list of rec(CliffordAlgebra := cl, dim := dim, WhichCliffordAlgebra := pq).
# When pq has length 1, the Clifford algebra is over complex.
DeclareAttribute( "CliffordGradedWedderburnDecompositionInfo", IsTwistedGroupCliffordAlgebra );

DeclareAttribute( "CliffordGradedWedderburnDecomposition", IsTwistedGroupCliffordAlgebra );

# Z2WADecompOfCliffordAlgebraInfo( list )
# For Clifford algebras
# If list has length 1, then the Clifford algebra is over C. otherwise, over R.
DeclareOperation( "Z2WADecompOfCliffordAlgebraInfo", [ IsList ] );