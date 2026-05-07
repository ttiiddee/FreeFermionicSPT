# Adapted from https://github.com/OldAnchovyTopping/realrep
# Adapted from https://github.com/gap-packages/alnuth/blob/e13a7c36159c1475d0d2d63b9dea54fb36873fec/gap/kantin.gi

# CyclotomicToPolynomialString( cyc )
# It returns a polynomial which x stands for E(n). n is the conductor. E.g. -E(3)-3*E(3)^2 becomes "(0)*x^0+(-1)*x^1+(-3)*x^2".
DeclareOperation( "CyclotomicToPolynomialString", [ IsCyclotomic ] );

DeclareOperation( "PariSqrt", [ IsCyclotomic ] );

DeclareOperation( "PariNormEq", [ IsCyclotomic ] );

DeclareSynonym( "NormEquation", PariNormEq );