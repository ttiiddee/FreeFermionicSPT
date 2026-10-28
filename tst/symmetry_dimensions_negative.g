# Set FFSPT_DIM_NEGATIVE_CASE, then read this file in a fresh --quitonbreak GAP.
if not IsBound(FFSPT_DIM_NEGATIVE_CASE) then Error("Set FFSPT_DIM_NEGATIVE_CASE"); fi;
FFSPT_RunDimensionNegative := function(which)
    local entry;
    if which="negative-dimension" then
        BuildSymmetryInfo(rec(template:="point",group:="C1",dimension:=-1));
    elif which="noninteger-dimension" then
        BuildSymmetryInfo(rec(template:="point",group:="C1",dimension:=1/2));
    elif which="too-many-dimensions" then
        BuildSymmetryInfo(rec(template:="point",group:="C1",dimension:=4));
    elif which="basis-dimension-conflict" then
        BuildSymmetryInfo(rec(template:="point",group:="C1",dimension:=2,spatialBasis:=[[1,0,0]]));
    elif which="basis-wrong-width" then
        BuildSymmetryInfo(rec(template:="point",group:="C1",spatialBasis:=[[1,0]]));
    elif which="basis-nonreal" then
        BuildSymmetryInfo(rec(template:="point",group:="C1",spatialBasis:=[[E(4),0,0]]));
    elif which="basis-nonorthonormal" then
        BuildSymmetryInfo(rec(template:="point",group:="C1",spatialBasis:=[[1,1,0]]));
    elif which="basis-dependent" then
        BuildSymmetryInfo(rec(template:="point",group:="C1",spatialBasis:=[[1,0,0],[1,0,0]]));
    elif which="noninvariant-point" then
        BuildSymmetryInfo(rec(template:="point",group:="C3",dimension:=1));
    elif which="noninvariant-magnetic" then
        BuildSymmetryInfo(rec(template:="magnetic-point",group:="3",dimension:=1));
    elif which="noninvariant-spin" then
        entry:=First(FiniteSpinPointGroupCatalog(),e->e.parent=16 and e.type="non");
        BuildSymmetryInfo(rec(template:="spin-point",group:=entry.id,dimension:=1));
    else
        Error("Unknown negative dimension test case");
    fi;
    Print("UNEXPECTED SUCCESS: ",which,"\n");
    FORCE_QUIT_GAP(0);
end;
FFSPT_RunDimensionNegative(FFSPT_DIM_NEGATIVE_CASE);
