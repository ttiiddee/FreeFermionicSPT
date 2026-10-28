# Run each case in a fresh GAP process with --quitonbreak. Set
# FFSPT_ST_NEGATIVE_CASE before reading this file. Every branch must fail.
if not IsBound(FFSPT_ST_NEGATIVE_CASE) then
    Error("Set FFSPT_ST_NEGATIVE_CASE before running negative tests");
fi;

FFSPT_ST_RunNegative := function(which)
    local point, cyclic, scalar, data, z2, gray, projectPoint, projectTime,
          generator, character;
    point := CrystallinePointGroupCn(2);
    cyclic := Group((1,2));
    if which="unknown-group-name" then
        BuildSymmetryInfo(rec(template:="point",group:="C4vv",lift:="spinless"));
    elif which="missing-pairing" then
        BuildSymmetryInfo(rec(template:="point",group:=point,
            lift:="spinless",system:="bdg"));
    elif which="zero-order-parameter" then
        BuildSymmetryInfo(rec(template:="point",group:=point,
            lift:="spinless",system:="bdg",pairing:=rec(kind:="order-parameter",
                representation:=x->IdentityMat(2),vector:=[0,0])));
    elif which="nonrepresentation" then
        BuildSymmetryInfo(rec(template:="point",group:=point,
            lift:="spinless",system:="bdg",pairing:=rec(kind:="character",
                representation:=[E(3)])));
    elif which="nonorthogonal-space" then
        BuildSymmetryInfo(rec(template:="magnetic-point",group:=cyclic,
            realSpace:=[[[1,1],[0,-1]]],antiunitary:=[0],lift:="spinless"));
    elif which="bad-spin-dimension" then
        BuildSymmetryInfo(rec(template:="spin-point",group:=cyclic,
            realSpace:=[IdentityMat(3)],spinSpace:=[-IdentityMat(2)],lift:="spin-half"));
    elif which="custom-missing-V" then
        data := TenfoldSymmetryInfo(point,[0,0,0],0);
        Unbind(data.V);
        BuildSymmetryInfo(rec(template:="custom",data:=data));
    elif which="incompatible-magnetic-character" then
        point := CrystallinePointGroupCn(3);
        generator := GeneratorsOfGroup(point)[1];
        character := GroupHomomorphismByImages(point,Group([[E(3)]]),
            [generator],[[[E(3)]]]);
        z2 := GroupOfZ2N(1);
        gray := DirectProduct(point,z2);
        projectPoint := Projection(gray,1);
        projectTime := Projection(gray,2);
        BuildSymmetryInfo(rec(template:="magnetic-point",group:=gray,
            realSpace:=x->Image(projectPoint,x),
            antiunitary:=x->not IsOne(Image(projectTime,x)),lift:="spinless",
            system:="bdg",pairing:=rec(kind:="character",
                representation:=x->Image(character,Image(projectPoint,x))[1][1])));
    elif which="az-time-square-conflict" then
        BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spin-half",
            azClass:="AII",timeReversalSquare:=1));
    elif which="az-particle-square-conflict" then
        BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spinless",
            azClass:="D",particleHoleSquare:=-1));
    elif which="point-extra-real-space" then
        BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spinless",
            realSpace:=[IdentityMat(3)]));
    elif which="point-extra-spin-space" then
        BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spin-half",
            spinSpace:=[IdentityMat(3)]));
    elif which="omega-with-standard-lift" then
        data := TenfoldSymmetryInfo(point,[0,0,0],0);
        BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spinless",
            omega:=data.omega));
    elif which="unknown-magnetic-name" then
        BuildSymmetryInfo(rec(template:="magnetic-point",group:="4'm'm-bad"));
    elif which="unknown-spin-id" then
        BuildSymmetryInfo(rec(template:="spin-point",group:="32.9999"));
    elif which="continuous-spin-group" then
        BuildSymmetryInfo(rec(template:="spin-point",group:="1.1.1.L"));
    elif which="continuous-spin-group-tr" then
        BuildSymmetryInfo(rec(template:="spin-point",group:="1.1.1.L1'"));
    elif which="catalog-action-override" then
        BuildSymmetryInfo(rec(template:="magnetic-point",group:="2'",
            realSpace:=[IdentityMat(3)]));
    elif which="invalid-spin-litvin-index" then
        FiniteSpinPointGroupData(599);
    elif which="invalid-mag-bns" then
        MagneticPointGroupData("1.999.999");
    else
        Error("Unknown negative symmetry-template test case");
    fi;
    Print("UNEXPECTED SUCCESS: ",which,"\n");
    FORCE_QUIT_GAP(0);
end;

FFSPT_ST_RunNegative(FFSPT_ST_NEGATIVE_CASE);
