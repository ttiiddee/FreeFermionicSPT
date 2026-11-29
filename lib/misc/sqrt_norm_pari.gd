# Adapted from https://github.com/OldAnchovyTopping/realrep
# Adapted from https://github.com/gap-packages/alnuth/blob/e13a7c36159c1475d0d2d63b9dea54fb36873fec/gap/kantin.gi

# CyclotomicToPolynomialString( cyc )
# It returns a polynomial which x stands for E(n). n is the conductor. E.g. -E(3)-3*E(3)^2 becomes "(0)*x^0+(-1)*x^1+(-3)*x^2".
DeclareOperation( "CyclotomicToPolynomialString", [ IsCyclotomic ] );

# PariSqrt( cyc : returnFail := true )
# Find an exact cyclotomic square root through PARI/GP. By default a reported
# no-root/backend failure raises; returnFail=true instead returns fail for this
# case. fail does not certify that a root is mathematically impossible.
# The external PARI executable must be configured.
DeclareOperation( "PariSqrt", [ IsCyclotomic ] );

DeclareOperation( "PariNormEq", [ IsCyclotomic ] );

DeclareSynonym( "NormEquation", PariNormEq );