# Direct low-dimensional constructors follow the 3D point-group interface.
# The anomalyFrame option gives standard-coordinate axes as rows in the
# original orthogonal basis; its default is the identity matrix.

#! @ChapterInfo Anomaly Patterns, Low-dimensional constructors
#! @Arguments A
#! @Returns an anomaly-pattern poset for the two-point boundary
#! @Description Construct X0 and X1 for a one-dimensional real-space action.
#! X1 is one endpoint orbit; it is equivalent to the full boundary under
#! equivariant maps in both directions. The full physical group is retained.
DeclareOperation("AnomalyPatternsLine",[IsTwistedGroupCliffordAlgebra]);

#! @ChapterInfo Anomaly Patterns, Low-dimensional constructors
#! @Arguments A, n
#! @Returns an anomaly-pattern poset for a planar rotation action
#! @Description Use a two-dimensional real-space action with rotation image Cn.
#! X0 is empty, X1 is a generic point orbit, and X2 is the full circle for n>1.
#! For n=1 the point and circle are identified by mutual equivariant maps.
DeclareOperation("AnomalyPatternsPlanarCn",[IsTwistedGroupCliffordAlgebra,IsInt]);

#! @ChapterInfo Anomaly Patterns, Low-dimensional constructors
#! @Arguments A, n
#! @Returns an anomaly-pattern poset for a planar reflection action
#! @Description Use a two-dimensional real-space action with image Dn, generated
#! by a rotation through 2*pi/n and a reflection fixing the first coordinate.
#! This is the planar reflection action, distinct from the 3D Dn constructor.
#! The finite-region representatives have 3, 4, or 6 labels for n=1, odd n>1,
#! or even n, respectively. The optional anomalyFrame aligns the input action;
#! all three direct constructors check the entire spatial matrix image in that
#! frame. They retain the original algebra and the same lowdim-v1 metadata as
#! the automatic entry, which chooses the constructor and frame itself.
DeclareOperation("AnomalyPatternsPlanarDn",[IsTwistedGroupCliffordAlgebra,IsInt]);

# Internal exact validation and common metadata; no pattern calculation here.
DeclareGlobalFunction("FFSPTAPLowDimGeometry");
