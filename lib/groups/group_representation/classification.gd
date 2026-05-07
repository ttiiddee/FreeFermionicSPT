###############################################################
# for Classification

# It returns a list [a1, a2,...]. When ai = 0, it corresponds Z. When ai = n, it corresponds to Z/nZ. We left all Z/1Z here, but it is actually 0.
DeclareAttribute( "ClassificationInfo", IsTwistedGroupCliffordAlgebra );

# It returns the classification abelian group.
DeclareAttribute( "Classification", IsTwistedGroupCliffordAlgebra );

DeclareAttribute( "ClassificationSymmetryClass", IsTwistedGroupCliffordAlgebra );

DeclareOperation( "ClassificationOfSubgroupInfo", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );

DeclareOperation( "ClassificationOfSubgroup", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );

DeclareOperation( "InducedMappingOnClassification", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );

DeclareOperation( "ClassificationOfMoreSphereInfo", [ IsTwistedGroupCliffordAlgebra, IsLeftTwistedGroupAlgebraModule ] );

DeclareOperation( "ClassificationOfMoreSphere", [ IsTwistedGroupCliffordAlgebra, IsLeftTwistedGroupAlgebraModule ] );