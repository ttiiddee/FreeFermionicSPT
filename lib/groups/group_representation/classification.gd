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
#! @Description `Classification(A)` returns a `FGAb`.
DeclareAttribute( "Classification", IsTwistedGroupCliffordAlgebra );
#! @ChapterInfo Representations, Classifications
#! @Arguments A
#! @Description `ClassificationSymmetryClass(A)` returns a list of `["real", n]` or `["complex", m]`. `n` takes valuesin $0\dots 7$ and `m` takes values in 0 or 1, which correspond to 8 real classes and 2 complex classes.
DeclareAttribute( "ClassificationSymmetryClass", IsTwistedGroupCliffordAlgebra );
#! @EndGroup

#! @BeginGroup `ClassificationOfSubgroup`
#! @ChapterInfo Representations, Classifications
#! @Arguments A, H
#! @Description `ClassificationOfSubgroupInfo(A, H)` returns a record `rec(matrix := m, B := B, mapping := induced_mapping, kernel := Kernel(induced_mapping))`.
DeclareOperation( "ClassificationOfSubgroupInfo", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );
#! @ChapterInfo Representations, Classifications
#! @Arguments A, H
#! @Description `ClassificationOfSubgroup(A, H)` returns the `SubFGAb` of `Classification(A)` that is trivial as an element in `Classification(B)`, where `B` is the subalgebra of `A` determined by the subgroup `H`.
DeclareOperation( "ClassificationOfSubgroup", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );
#! @EndGroup

DeclareOperation( "InducedMappingOnClassification", [ IsTwistedGroupCliffordAlgebra, IsGroup ] );

#! @BeginGroup `ClassificationOfMoreSphere`
#! @ChapterInfo Representations, Classifications
#! @Arguments A, W
#! @Description `ClassificationOfMoreSphereInfo(A, W)` returns a record `rec(matrix := m, B := B, mapping := induced_mapping, images := Images(induced_mapping))`.
DeclareOperation( "ClassificationOfMoreSphereInfo", [ IsTwistedGroupCliffordAlgebra, IsLeftTwistedGroupAlgebraModule ] );
#! @ChapterInfo Representations, Classifications
#! @Arguments A, W
#! @Description `ClassificationOfMoreSphere(A, W)` returns the `SubFGAb` of `Classification(A)` that is the image of `Classification(B)`, where `B` is an extended algebra defined by $V\oplus W$.
DeclareOperation( "ClassificationOfMoreSphere", [ IsTwistedGroupCliffordAlgebra, IsLeftTwistedGroupAlgebraModule ] );
#! @EndGroup