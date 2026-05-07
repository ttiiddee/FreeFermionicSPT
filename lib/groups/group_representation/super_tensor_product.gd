DeclareAttribute( "FromTensorProduct", IsAlgebra );

DeclareGlobalVariable( "TensorProductOfRealZ2NDivisionAlgebrasCache" );

DeclareOperation( "TensorProductOfRealZ2NDivisionAlgebras", [ IsRealZ2NDivisionAlgebra, IsRealZ2NDivisionAlgebra ] );

DeclareOperation( "SuperTensorProductInfo", [ IsAlgebra, IsAlgebra ] );

DeclareOperation( "SuperTensorProduct", [ IsAlgebra, IsAlgebra ] );

###########################################################
# Not finished

DeclareGlobalVariable( "SuperTensorProductOfRealZ2NDivisionAlgebrasCache" );

DeclareOperation( "SuperTensorProductOfRealZ2NDivisionAlgebras", [ IsRealZ2NDivisionAlgebra, IsRealZ2NDivisionAlgebra ] );

DeclareOperation( "SuperTensorProductOfGradedMatrixAlgebras", [ IsAlgebraWithOne and HasMatrixGrading and HasActingAlgebraOfFreeModule, IsAlgebraWithOne and HasMatrixGrading and HasActingAlgebraOfFreeModule ] );