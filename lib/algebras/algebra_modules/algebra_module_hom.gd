################################################################
# AlgebraModuleHomomorphism

DeclareProperty( "IsAlgebraModuleGeneralMapping",IsLeftModuleGeneralMapping );

DeclareProperty( "IsAlgebraModuleHomomorphism",IsAlgebraModuleGeneralMapping );

DeclareProperty( "IsLeftAlgebraModuleHomomorphism",IsAlgebraModuleHomomorphism );

DeclareProperty( "IsRightAlgebraModuleHomomorphism",IsAlgebraModuleHomomorphism );

# AlgebraModuleGeneralMappingByImages( <M>, <N>, <gens>, <imgs> )
DeclareOperation( "AlgebraModuleGeneralMappingByImages", [ IsAlgebraModule, IsAlgebraModule, IsHomogeneousList, IsHomogeneousList ] );

# LeftAlgebraModuleHomomorphismByImages( <M>, <N>, <gens>, <imgs> )
DeclareOperation( "LeftAlgebraModuleHomomorphismByImages", [ IsAlgebraModule and IsLeftAlgebraModuleElementCollection, IsAlgebraModule and IsLeftAlgebraModuleElementCollection, IsHomogeneousList, IsHomogeneousList ] );

# LeftAlgebraModuleHomomorphismByImagesNC( <M>, <N>, <gens>, <imgs> )
DeclareOperation( "LeftAlgebraModuleHomomorphismByImagesNC", [ IsAlgebraModule and IsLeftAlgebraModuleElementCollection, IsAlgebraModule and IsLeftAlgebraModuleElementCollection, IsHomogeneousList, IsHomogeneousList ] );

# RightAlgebraModuleHomomorphismByImages( <M>, <N>, <gens>, <imgs> )
DeclareOperation( "RightAlgebraModuleHomomorphismByImages", [ IsAlgebraModule and IsRightAlgebraModuleElementCollection, IsAlgebraModule and IsRightAlgebraModuleElementCollection, IsHomogeneousList, IsHomogeneousList ] );

# RightAlgebraModuleHomomorphismByImagesNC( <M>, <N>, <gens>, <imgs> )
DeclareOperation( "RightAlgebraModuleHomomorphismByImagesNC", [ IsAlgebraModule and IsRightAlgebraModuleElementCollection, IsAlgebraModule and IsRightAlgebraModuleElementCollection, IsHomogeneousList, IsHomogeneousList ] );