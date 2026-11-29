###############################################################
# for Classification

# It returns a list [a1, a2,...]. When ai = 0, it corresponds Z. When ai = n, it corresponds to Z/nZ. We left all Z/1Z here, but it is actually 0.
#! @BeginGroup `Classification`
#! @ChapterInfo Representations, Classifications
#! @Arguments A
#! @Description `ClassificationInfo(A)` returns a list `[a1, a2,...]`. When `ai = 0`, it corresponds $\mathbb{Z}$. When `ai = n`, it corresponds to $\mathbb{Z}_n$. $\mathbb{Z}_1$ is actually 0.
DeclareAttribute( "ClassificationInfo", IsTwistedGroupCliffordAlgebra );

# It returns the classification abelian group.
#! @ChapterInfo Representations, Classifications
#! @Arguments A
#! @Description `Classification(A)` returns a `FGAb`. Each nontrivial coordinate is the class of the standard graded column module in the corresponding complete `Z2WedderburnDecomposition(A)` component. In particular, `Hamiltonians(A)[i].M` is its grading, with +1 on the even part. Integer coordinates in all classification maps use this same convention.
DeclareAttribute( "Classification", IsTwistedGroupCliffordAlgebra );

# Internal caches for exact, separated character formulas. Integer grading
# data is built only when an integer-valued restriction actually needs it.
# FFSPTClassificationTraceData( A )
# Internal cached record of separated Clifford/internal WA data, ordinary
# characters, central probes and real trace scales, in ClassificationInfo order.
DeclareAttribute("FFSPTClassificationTraceData", IsTwistedGroupCliffordAlgebra);
# FFSPTClassificationGradedTraceData( A )
# Internal cached list: integer factors have canonically oriented grading
# probes/characters; other entries are fail. Built only for maps needing Z traces.
DeclareAttribute("FFSPTClassificationGradedTraceData", IsTwistedGroupCliffordAlgebra);
#! @ChapterInfo Representations, Classifications
#! @Arguments A
#! @Description `ClassificationSymmetryClass(A)` returns a list of `["real", n]` or `["complex", m]`. `n` takes valuesin $0\dots 7$ and `m` takes values in 0 or 1, which correspond to 8 real classes and 2 complex classes.
DeclareAttribute( "ClassificationSymmetryClass", IsTwistedGroupCliffordAlgebra );
#! @EndGroup

#! @BeginGroup `ClassificationOfSubgroup`
#! @ChapterInfo Representations, Classifications
#! @Arguments A, H
#! @Description The algebra inclusion from the subgroup algebra B into A induces the restriction K(A) to K(B). Rows are B coordinates and columns are A coordinates, in the standard graded-column convention. `ClassificationOfSubgroupInfo(A, H)` returns a record `rec(matrix := m, B := B, mapping := induced_mapping, kernel := Kernel(induced_mapping))`.
DeclareOperation( "ClassificationOfSubgroupInfo", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );
#! @ChapterInfo Representations, Classifications
#! @Arguments A, H
#! @Description `ClassificationOfSubgroup(A, H)` returns the `SubFGAb` of `Classification(A)` that is trivial as an element in `Classification(B)`, where `B` is the subalgebra of `A` determined by the subgroup `H`.
DeclareOperation( "ClassificationOfSubgroup", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );
#! @EndGroup

# InducedMappingOnClassification( A, H )
#! @ChapterInfo Representations, Classifications
#! @Arguments A, H
#! @Returns a homomorphism from `Classification(A)` to `Classification(B)`
#! @Description Return the mapping field of `ClassificationOfSubgroupInfo(A,H)`,
#! where B is the subgroup algebra. Columns use the source generators and rows
#! use the target generators in the same complete-WA grading convention.
DeclareOperation( "InducedMappingOnClassification", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );

#! @BeginGroup `ClassificationOfMoreSphere`
#! @ChapterInfo Representations, Classifications
#! @Arguments A, W
#! @Description With B constructed from V plus W, forgetting the added W Clifford generators induces K(B) to K(A). Rows are A coordinates and columns are B coordinates. The implementation includes the relative Pin lifts of the two separation maps. `ClassificationOfMoreSphereInfo(A, W)` returns a record `rec(matrix := m, B := B, mapping := induced_mapping, images := Images(induced_mapping))`.
DeclareOperation( "ClassificationOfMoreSphereInfo", [ IsTwistedGroupCliffordAlgebra, IsLeftTwistedGroupAlgebraModule ] );
#! @ChapterInfo Representations, Classifications
#! @Arguments A, W
#! @Description `ClassificationOfMoreSphere(A, W)` returns the `SubFGAb` of `Classification(A)` that is the image of `Classification(B)`, where `B` is an extended algebra defined by $V\oplus W$.
DeclareOperation( "ClassificationOfMoreSphere", [ IsTwistedGroupCliffordAlgebra, IsLeftTwistedGroupAlgebraModule ] );
#! @EndGroup

# Internal exact classification helpers; not part of the public interface.
DeclareGlobalFunction( "FFSPTClassificationGradingMatrix" );
DeclareGlobalFunction( "FFSPTEmbedClassificationClifford" );
DeclareGlobalFunction( "FFSPTClassificationRestrictionMatrix" );
