# Unified, finite symmetry templates. All builders return the established
# G,s,h,omega,V record accepted by TwistedGroupCliffordAlgebra.
# BuildSymmetryInfo( spec )
#! @ChapterInfo Using symmetry templates, Constructing symmetry data
#! @Arguments spec
#! @Returns a symmetry record with fields `G`, `s`, `h`, `omega` and `V`
#! @Description Construct the group, gradings, multiplier and Clifford module from a finite physical symmetry specification.
#! @InsertChunk Template builder reference
DeclareGlobalFunction("BuildSymmetryInfo");

# ValidateSymmetryInfo( info )
#! @ChapterInfo Using symmetry templates, Checking symmetry data
#! @Arguments info
#! @Returns a record with a Boolean `valid` and a list of strings `errors`
#! @Description Check whether a record supplies consistent finite symmetry data to the algebra routines.
#! @InsertChunk Template validator reference
DeclareGlobalFunction("ValidateSymmetryInfo");

# Internal helpers; these names are not part of the public package API.
DeclareGlobalFunction("FFSPTSTFail");
DeclareGlobalFunction("FFSPTSTField");
DeclareGlobalFunction("FFSPTSTBit");
DeclareGlobalFunction("FFSPTSTNontrivial");
DeclareGlobalFunction("FFSPTSTAdditivePhase");
DeclareGlobalFunction("FFSPTSTLogPhase");
DeclareGlobalFunction("FFSPTSTContext");
DeclareGlobalFunction("FFSPTSTValues");
DeclareGlobalFunction("FFSPTSTMatrixDimension");
DeclareGlobalFunction("FFSPTSTCheckMatrix");
DeclareGlobalFunction("FFSPTSTOrthogonalAction");
DeclareGlobalFunction("FFSPTSTSpatialRestriction");
DeclareGlobalFunction("FFSPTSTParity");
DeclareGlobalFunction("FFSPTSTGrading");
DeclareGlobalFunction("FFSPTSTModule");
DeclareGlobalFunction("FFSPTSTInfo");
DeclareGlobalFunction("FFSPTSTPointGroup");
DeclareGlobalFunction("FFSPTSTAZ");
DeclareGlobalFunction("FFSPTSTRequireValid");
DeclareGlobalFunction("FFSPTSTPairing");
