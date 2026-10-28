# Low-dimensional entry points retain the ambient electronic symmetry data.
FFSPT_RunSymmetryDimensionTests := function()
    local check,phase,action,preserve,restrict,core,classes,expected,row,i,d,
          info,ambient,full,point,reduced,rotated,B,g,h,mirror,inversion,
          data,spinRow,physical,C,character,gray,pairAction,eta,pairing,
          reducedPair,ambientPair,normal,product,nativeGroup,nativeR,lift;
    check := function(condition,message)
        if not condition then Error(Concatenation("symmetry-dimension regression: ",message)); fi;
    end;
    phase := function(a,x,y) return AsCyclotomic(a.omega(x,y)); end;
    action := function(a,x)
        if Dimension(a.V)=0 then return []; fi;
        return MatrixOfAction(OrthogonalBasis(a.V),
            TwistedGroupAlgebraElement(ActingAlgebra(a.V),x));
    end;
    preserve := function(a,b)
        local iso,x,y;
        check(Size(a.G)=Size(b.G),"restriction changed the abstract group order");
        iso:=GroupHomomorphismByImages(b.G,a.G,GeneratorsOfGroup(b.G),GeneratorsOfGroup(a.G));
        check(iso<>fail and IsBijective(iso),"ambient and restricted groups no longer agree");
        for x in Elements(b.G) do
            check(IsOne(Image(b.s,x))=IsOne(Image(a.s,Image(iso,x))),"antiunitary parity changed");
            check(IsOne(Image(b.h,x))=IsOne(Image(a.h,Image(iso,x))),"Hamiltonian parity changed");
            for y in Elements(b.G) do
                check(phase(b,x,y)=phase(a,Image(iso,x),Image(iso,y)),
                      "spatial restriction changed the electron cocycle");
            od;
        od;
        return iso;
    end;
    restrict := function(a,b,basis)
        local iso,x,m;
        iso:=preserve(a,b);
        check(Dimension(b.V)=Length(basis),"restricted module has wrong dimension");
        for x in Elements(b.G) do
            if IsEmpty(basis) then m:=[];
            else m:=basis*action(a,Image(iso,x))*TransposedMat(basis); fi;
            check(action(b,x)=m,"restricted momentum action has wrong basis or parity");
        od;
    end;
    core := function(a)
        local report,x,y,z,rhs;
        report:=ValidateSymmetryInfo(a);
        check(report.valid and IsEmpty(report.errors),"restricted symmetry data is invalid");
        for x in Elements(a.G) do for y in Elements(a.G) do for z in Elements(a.G) do
            rhs:=phase(a,y,z);
            if not IsOne(Image(a.s,x)) then rhs:=ComplexConjugate(rhs); fi;
            check(phase(a,x,y)*phase(a,x*y,z)=rhs*phase(a,x,y*z),
                  "restricted multiplier violates the twisted cocycle law");
        od; od; od;
    end;

    # Cyclic-factor encoding: 0 = Z, 1 = trivial, 2 = Z/2. The expected
    # table is independent of the template implementation and its Bott code.
    # These are abstract groups: the physical 2Z normalization of AII in 0D,
    # CII in 1D and C in 2D is not a different abstract group or a Chern/winding
    # normalization test.
    classes:=["A","AIII","AI","BDI","D","DIII","AII","CII","C","CI"];
    expected:=[[0,1,0,2,2,1,0,1,1,1],
               [1,0,1,0,2,2,1,0,1,1],
               [0,1,1,1,0,2,2,1,0,1]];
    for i in [1..Length(classes)] do
        ambient:=BuildSymmetryInfo(rec(template:="point",group:="C1",lift:="spinless",azClass:=classes[i]));
        full:=BuildSymmetryInfo(rec(template:="point",group:="C1",lift:="spinless",azClass:=classes[i],dimension:=3));
        restrict(ambient,full,IdentityMat(3));
        for d in [0,1,2] do
            info:=BuildSymmetryInfo(rec(template:="point",group:="C1",lift:="spinless",azClass:=classes[i],dimension:=d));
            restrict(ambient,info,IdentityMat(3){[1..d]});
            core(info);
            check(ClassificationInfo(TwistedGroupCliffordAlgebra(info))=[expected[d+1][i]],
                  Concatenation("incorrect tenfold class ",classes[i]," in dimension ",String(d)));
        od;
    od;
    Print("FFSPT dimensions: 30 low-dimensional tenfold classifications verified\n");

    # Collapsing momentum space does not identify distinct electronic sectors.
    ambient:=BuildSymmetryInfo(rec(template:="point",group:="Ci",lift:="spin-half"));
    info:=BuildSymmetryInfo(rec(template:="point",group:="Ci",lift:="spin-half",dimension:=0));
    restrict(ambient,info,[]);
    check(Size(info.G)=2 and ClassificationInfo(TwistedGroupCliffordAlgebra(info))=[0,0],
          "zero-dimensional inversion sectors were collapsed");
    info:=BuildSymmetryInfo(rec(template:="point",group:="C4v",lift:="spin-half",spatialBasis:=[]));
    check(Dimension(info.V)=0 and Size(info.G)=8,"empty spatial basis lost the internal point group");
    core(info);
    ambient:=BuildSymmetryInfo(rec(template:="spin-point",group:="1.1.1.P1'",lift:="spin-half"));
    info:=BuildSymmetryInfo(rec(template:="spin-point",group:="1.1.1.P1'",lift:="spin-half",dimension:=0));
    restrict(ambient,info,[]);
    check(Size(info.G)=4,"zero-dimensional pure-spin kernel was collapsed");
    core(info);
    Print("FFSPT dimensions: zero-dimensional internal symmetries retained\n");

    # Preserve the older explicit-input path, including matrices that already
    # have dimension 0, 1 or 2 and the empty generator list of the trivial group.
    nativeGroup:=Group((1,2));
    for d in [0,1,2] do
        nativeR:=[];
        if d=1 then nativeR:=[[-1]];
        elif d=2 then nativeR:=DiagonalMat([-1,1]); fi;
        for lift in ["spinless","spin-half"] do
            info:=BuildSymmetryInfo(rec(template:="magnetic-point",group:=nativeGroup,
                realSpace:=[nativeR],antiunitary:=[0],dimension:=d,lift:=lift));
            check(Dimension(info.V)=d and action(info,GeneratorsOfGroup(nativeGroup)[1])=nativeR,
                  "native explicit spatial action was altered");
            core(info);
        od;
    od;
    nativeGroup:=Group([],());
    check(IsEmpty(GeneratorsOfGroup(nativeGroup)),"empty-generator fixture is not empty");
    for lift in ["spinless","spin-half"] do
        info:=BuildSymmetryInfo(rec(template:="magnetic-point",group:=nativeGroup,
            realSpace:=[],antiunitary:=[],dimension:=0,lift:=lift));
        check(Size(info.G)=1 and Dimension(info.V)=0 and
              ClassificationInfo(TwistedGroupCliffordAlgebra(info))=[0],
              "empty-generator zero-dimensional input regressed");
        core(info);
    od;
    Print("FFSPT dimensions: native low-dimensional actions and empty generators verified\n");

    # Cs reflects z in the existing 3D convention. Its ambient spin-half lift
    # squares to -1; Ci squares to +1 even when both restrict to x -> -x.
    ambient:=BuildSymmetryInfo(rec(template:="point",group:="Cs",lift:="spin-half"));
    reduced:=BuildSymmetryInfo(rec(template:="point",group:="Cs",lift:="spin-half",spatialBasis:=[[0,0,1]]));
    restrict(ambient,reduced,[[0,0,1]]);
    mirror:=First(Elements(reduced.G),x->not IsOne(x));
    check(action(reduced,mirror)=[[-1]] and phase(reduced,mirror,mirror)=-1,
          "one-dimensional Cs reflection lost its ambient spin lift");
    info:=BuildSymmetryInfo(rec(template:="point",group:="Ci",lift:="spin-half",dimension:=1));
    inversion:=First(Elements(info.G),x->not IsOne(x));
    check(action(info,inversion)=[[-1]] and phase(info,inversion,inversion)=1,
          "one-dimensional inversion was replaced by a different reflection lift");
    info:=BuildSymmetryInfo(rec(template:="point",group:="Cs",lift:="spin-half",dimension:=1));
    mirror:=First(Elements(info.G),x->not IsOne(x));
    check(Size(info.G)=2 and action(info,mirror)=[[1]] and phase(info,mirror,mirror)=-1,
          "default x-axis restriction discarded a nontrivial spatial kernel");
    core(reduced); core(info);
    Print("FFSPT dimensions: one-dimensional embeddings preserve distinct spin lifts\n");

    point:=CrystallinePointGroupCnv(4);
    ambient:=BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spin-half"));
    full:=BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spin-half",dimension:=3));
    restrict(ambient,full,IdentityMat(3));
    reduced:=BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spin-half",dimension:=2));
    restrict(ambient,reduced,[[1,0,0],[0,1,0]]);
    g:=First(Elements(point),x->x=[[0,-1,0],[1,0,0],[0,0,1]]);
    product:=Product([0..3],j->phase(reduced,g^j,g));
    check(product=-1,"C4 spin-half rotation no longer has fourth power minus one");
    B:=[[3/5,4/5,0],[-4/5,3/5,0]];
    rotated:=BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spin-half",spatialBasis:=B));
    restrict(ambient,rotated,B);
    check(SortedList(ClassificationInfo(TwistedGroupCliffordAlgebra(reduced)))=
          SortedList(ClassificationInfo(TwistedGroupCliffordAlgebra(rotated))),
          "rotating the two-dimensional spatial basis changed the classification");
    info:=BuildSymmetryInfo(rec(template:="point",group:="Ci",lift:="spin-half",dimension:=2));
    inversion:=First(Elements(info.G),x->not IsOne(x));
    check(action(info,inversion)=-IdentityMat(2) and phase(info,inversion,inversion)=1,
          "two-dimensional restriction changed inversion into the C2 spin lift");
    core(reduced); core(rotated); core(info);
    Print("FFSPT dimensions: two-dimensional point actions and basis changes verified\n");

    ambient:=BuildSymmetryInfo(rec(template:="magnetic-point",group:="2'",lift:="spin-half"));
    reduced:=BuildSymmetryInfo(rec(template:="magnetic-point",group:="2'",lift:="spin-half",dimension:=2));
    restrict(ambient,reduced,[[1,0,0],[0,1,0]]);
    g:=First(Elements(reduced.G),x->not IsOne(x));
    check(not IsOne(Image(reduced.s,g)) and phase(reduced,g,g)=1 and
          action(reduced,g)=DiagonalMat([-1,1]),"two-dimensional C2*T data changed");
    for spinRow in ["3.7","1.1.1.P1'"] do
        data:=FiniteSpinPointGroupData(spinRow);
        ambient:=BuildSymmetryInfo(rec(template:="spin-point",group:=spinRow,lift:="spin-half"));
        reduced:=BuildSymmetryInfo(rec(template:="spin-point",group:=spinRow,lift:="spin-half",dimension:=2));
        restrict(ambient,reduced,[[1,0,0],[0,1,0]]);
        check(Size(reduced.G)=Size(data.group),"two-dimensional spin group lost its kernel");
        core(reduced);
    od;
    check(Size(reduced.G)=4 and ForAll(Elements(reduced.G),x->
          action(reduced,x)=(-1)^data.antiunitary(x)*IdentityMat(2)),
          "pure-spin operations gained an incorrect two-dimensional spatial action");
    Print("FFSPT dimensions: magnetic and finite spin data retain ambient cocycles\n");

    character:=g->DeterminantMat(g);
    ambientPair:=BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spin-half",system:="bdg",
        pairing:=rec(kind:="character",representation:=character)));
    reducedPair:=BuildSymmetryInfo(rec(template:="point",group:=point,lift:="spin-half",system:="bdg",dimension:=2,
        pairing:=rec(kind:="character",representation:=character)));
    restrict(ambientPair,reducedPair,[[1,0,0],[0,1,0]]);
    mirror:=First(Elements(point),g->DeterminantMat(g)=-1);
    physical:=Image(reducedPair.construction.physicalEmbedding,mirror);
    C:=reducedPair.construction.particleHole;
    check(Size(reducedPair.G)=16 and action(reducedPair,C)=-IdentityMat(2),"two-dimensional BdG data has wrong order/action");
    check(phase(reducedPair,physical,C)/phase(reducedPair,C,physical)=-1,
          "two-dimensional sign pairing lost its mixed particle-hole phase");
    core(reducedPair);
    gray:=MagneticPointGroupData("4mm1'");
    pairAction:=g->gray.realSpace(g){[1,2]}{[1,2]};
    for eta in [[1,0],[1,E(4)]] do
        pairing:=rec(kind:="order-parameter",representation:=pairAction,vector:=eta);
        ambientPair:=BuildSymmetryInfo(rec(template:="magnetic-point",group:="4mm1'",lift:="spinless",system:="bdg",pairing:=pairing));
        reducedPair:=BuildSymmetryInfo(rec(template:="magnetic-point",group:="4mm1'",lift:="spinless",system:="bdg",dimension:=2,pairing:=pairing));
        restrict(ambientPair,reducedPair,[[1,0,0],[0,1,0]]);
        check(reducedPair.construction.residualGroup=ambientPair.construction.residualGroup and
              Size(reducedPair.construction.residualGroup)=8,"dimension changed the order-parameter stabilizer");
        core(reducedPair);
    od;
    Print("FFSPT dimensions: sign and multidimensional BdG pairing preserved\n");
    Print("FFSPT symmetry dimension tests passed\n");
end;
FFSPT_RunSymmetryDimensionTests();
