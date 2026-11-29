# CalculationOfAnomalyPatternsTenfold( Gcry, list, spin, theta )
# It searches the data file and find the result. If it cannot find, then it calculates the result and store the result to the data file.
# Gcry is a crystalline point group.
# list = [T, C, P] C and T = -1, 0 or 1, P = 0, 1.
# spin = 0 or 1, where 0 is for spinless fermions and 1 is for spin-1/2 fermions.
# theta is a 1-dimensional Gcry-representation. The image takes values in a 1-dimension matrix group.  
DeclareOperation( "CalculationOfAnomalyPatternsTenfold", [ IsCrystallinePointGroup, IsList, IsInt, IsGroupHomomorphism ] );

DeclareOperation( "CalculationOfAnomalyPatternsTenfold", [ IsCrystallinePointGroup, IsList, IsInt ] );

DeclareOperation( "CalculationOfAnomalyPatternsTenfold", [ IsCrystallinePointGroup, IsList, IsGroupHomomorphism ] );

DeclareOperation( "CalculationOfAnomalyPatternsTenfold", [ IsCrystallinePointGroup, IsList ] );

# CalculationOfAnomalyPatternsTenfoldAgain( Gcry, list, spin, theta )
# Gcry is a crystalline point group.
# list = [T, C, P] C and T = -1, 0 or 1, P = 0, 1.
# spin = 0 or 1, where 0 is for spinless fermions and 1 is for spin-1/2 fermions.
# theta is a 1-dimensional Gcry-representation. The image takes values in a 1-dimension matrix group. 
DeclareOperation( "CalculationOfAnomalyPatternsTenfoldAgain", [ IsCrystallinePointGroup, IsList, IsInt, IsGroupHomomorphism ] );

DeclareOperation( "CalculationOfAnomalyPatternsTenfoldAgain", [ IsCrystallinePointGroup, IsList, IsInt ] );

DeclareOperation( "CalculationOfAnomalyPatternsTenfoldAgain", [ IsCrystallinePointGroup, IsList, IsGroupHomomorphism ] );

DeclareOperation( "CalculationOfAnomalyPatternsTenfoldAgain", [ IsCrystallinePointGroup, IsList ] );

DeclareOperation( "CalculateAllAgain", [] );
# Internal schema ordering and legacy cache helpers.
DeclareGlobalFunction("CalculationOfAnomalyPatternsTenfoldHelperFunctions");
