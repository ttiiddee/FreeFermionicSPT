# Run from the package root. Tests use the actual installed algebra backend.
if LoadPackage("freefermionicSPT") <> true then Error("package load failed"); fi;
RS_TEST_ALGEBRA := function(n, kind)
    local G,Z2,s,h,omega,V,anti,odd,spatial,rg;
    Z2 := GroupOfZ2N(1);
    if kind = "A" then G := Group(());
    elif kind = "rotation" then G := Group((1,2,3,4));
    else G := Group((1,2)); fi;
    anti := kind = "D" or kind = "C" or kind = "AI" or kind = "AII";
    odd := kind = "D" or kind = "C" or kind = "AIII";
    s := GroupHomomorphismByFunction(G,Z2,function(g)
        if anti and not IsOne(g) then return GeneratorsOfGroup(Z2)[1]; fi;
        return One(Z2);
    end);
    h := GroupHomomorphismByFunction(G,Z2,function(g)
        if odd and not IsOne(g) then return GeneratorsOfGroup(Z2)[1]; fi;
        return One(Z2);
    end);
    omega := StandardGCochainCached(G,s,function(g,k)
        if (kind = "AII" or kind = "C") and not IsOne(g) and not IsOne(k) then return ZmodnZObj(1,2); fi;
        return ZmodnZObj(0,2);
    end,2,ZmodnZ(2));
    spatial := function(g)
        local sign;
        if kind = "rotation" then
            return [[0,-1],[1,0]]^(Position(List([0..3],i->(1,2,3,4)^i),g)-1);
        fi;
        sign := 1;
        if not IsOne(g) and (anti or kind = "reflection") then sign := -1; fi;
        return sign*IdentityMat(n);
    end;
    if n = 0 then
        rg := GroupAlgebra(RealCyclotomics,G);
        V := LeftTrivialGroupAlgebraModule(rg,0);
    else
        V := LeftGroupAlgebraModuleNC(RealCyclotomics,G,GeneratorsOfGroup(G),List(GeneratorsOfGroup(G),spatial));
    fi;
    SetOrthogonalBasis(V,Basis(V)); SetSignatureOfMetric(V,[0,n]);
    return TwistedGroupCliffordAlgebra(rec(G:=G,s:=s,h:=h,omega:=omega,V:=V));
end;
RS_TEST_PAIRS := [[0,"A"],[0,"D"],[0,"AI"],[0,"AII"],[1,"D"],
                  [1,"AIII"],[1,"reflection"],[2,"A"],[2,"rotation"],
                  [0,"internal"],[1,"internal"],[2,"internal"],[3,"internal"],[4,"internal"]];;
if IsBoundGlobal("RS_TEST_EXTENDED_MORITA") and ValueGlobal("RS_TEST_EXTENDED_MORITA") then
    Append(RS_TEST_PAIRS,List([2..5],i->[i,"D"]));
    Add(RS_TEST_PAIRS,[3,"C"]);
fi;
for pair in RS_TEST_PAIRS do
    A := RS_TEST_ALGEBRA(pair[1],pair[2]);;
    data := RSClassificationData(A);;
    reps := Hamiltonians(A);;
    for j in [1..Length(reps)] do
        rep := reps[j];;
        groups := FFSPT_RS_GroupMatrices(A,rep);;
        for k in [1..Length(data.moduleProjections)] do
            projection := FFSPT_RS_Evaluate(A,data.moduleProjections[k],rep,groups);;
            if projection[2] <> NullMat(Length(rep.M),Length(rep.M)) then
                Error("simple-module projection is not complex linear");
            fi;
            multiplicity := 2*TraceMat(projection[1])/data.realDimensions[k];;
            if (j=k and multiplicity<>1) or (j<>k and multiplicity<>0) then
                Error("canonical representation fails full module inventory");
            fi;
        od;
        ref := RSClassifyMass(A,rep,rep.M);;
        flip := RSClassifyMass(A,rep,-rep.M);;
        expected := List(data.moduli,x->0);;
        if data.moduli[j] <> 1 then expected[j] := 1; fi;
        if ref.coordinates <> List(data.moduli,x->0) or flip.coordinates <> expected then
            Error("canonical mass recovery failed");
        fi;
    od;
    filename := Filename(DirectoriesPackageLibrary("freefermionicSPT","lib/real_space/tests/data"),
                         Concatenation(pair[2],String(pair[1]),".json"));;
    if IsBoundGlobal("RS_TEST_FIXTURE_DIR") then
        filename := Concatenation(ValueGlobal("RS_TEST_FIXTURE_DIR"),"/",pair[2],String(pair[1]),".json");;
    fi;
    if not IsBoundGlobal("RS_TEST_WRITE_FIXTURES") or ValueGlobal("RS_TEST_WRITE_FIXTURES") then
        RSWriteClassificationData(A,filename);;
    fi;
    Print("RS exact ",pair,": ",data.moduli," OK\n");
od;
Print("RS exact backend tests passed\n");
A := RS_TEST_ALGEBRA(1,"D");;
rep := rec(M:=[[0,1],[1,0]],gensCl:=[[[1,0],[0,-1]]],gensG:=[[[[1,0],[0,-1]],1]]);;
if RSClassifyMass(A,rep,-rep.M).coordinates <> [1] then
    Error("independent minimal class-D module lost its Z/2 generator");
fi;
Print("RS independent real module normalization passed\n");
# Published examples in prb_submission_final/4.decomp_of_AV.tex:
# spin-1/2 S2 x Z2^C with C^2=1, for even and odd pairing.
Gcry := CrystallinePointGroupSn(2);;
for oddPairing in [false,true] do
    if oddPairing then
        theta := GroupHomomorphismByImages(Gcry,Group([[-1]]),GeneratorsOfGroup(Gcry),
                                           List(GeneratorsOfGroup(Gcry),g->[[-1]]));;
        info := TenfoldSymmetryInfo(Gcry,[0,1,0],1,theta);;
        expectedModuli := [0];; expectedDimension := 4;; expectedFlip := [1];;
    else
        info := TenfoldSymmetryInfo(Gcry,[0,1,0],1);;
        expectedModuli := [1];; expectedDimension := 8;; expectedFlip := [0];;
    fi;
    A := TwistedGroupCliffordAlgebra(info);;
    data := RSClassificationData(A);;
    reps := Hamiltonians(A);;
    if Dimension(A) <> 64 or data.moduli <> expectedModuli or Length(reps) <> 1 then
        Error("published S2 algebra classification mismatch");
    fi;
    if Length(reps[1].M) <> expectedDimension
       or RSClassifyMass(A,reps[1],reps[1].M).coordinates <> [0]
       or RSClassifyMass(A,reps[1],-reps[1].M).coordinates <> expectedFlip then
        Error("published S2 module dimension or finite class mismatch");
    fi;
od;
Print("RS published S2 even/odd pairing examples passed\n");
