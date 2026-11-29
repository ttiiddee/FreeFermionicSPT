################################################################
# AlgebraModuleHomomorphism

DeclareProperty( "IsAlgebraModuleGeneralMapping",IsLeftModuleGeneralMapping );

DeclareProperty( "IsAlgebraModuleHomomorphism",IsAlgebraModuleGeneralMapping );

DeclareProperty( "IsLeftAlgebraModuleHomomorphism",IsAlgebraModuleHomomorphism );

DeclareProperty( "IsRightAlgebraModuleHomomorphism",IsAlgebraModuleHomomorphism );

#R  IsAlgebraModuleGeneralMappingByImagesDefaultRep
##
##  is a default representation of algebra module general mappings between two
##  algebra modules $M$ and $N$ where $F$ is equal to the left acting
##  domain of $M$ and of $N$.
##
##  Algebra module generators of $M$ and $N$ images are stored in the attribute
##  `MappingGeneratorsImages'.
##
##  The general mapping is defined as the closure of the relation that joins
##  the $i$-th generator of $M$ and the $i$-th generator of $N$
##  w.r.t. linearity and multiplication.
##
##  It is handled using the attribute `AsLeftModuleGeneralMappingByImages'.
##

DeclareRepresentation( "IsAlgebraModuleGeneralMappingByImagesDefaultRep",
    IsAlgebraModuleGeneralMapping and IsAdditiveElementWithInverse
    and IsAttributeStoringRep, [] );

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