# Independent regressions for the public offline symmetry catalogues.
FFSPT_RunSymmetryCatalogTests := function()
    local check, checkCore, phase, anti, action, signature, names, entries,
          name, entry, data, other, counts, kind, elements, kernel, x, y,
          generators, identity, spinTypes, expectedKernels, index, row,
          info, physical, particleHole, source, c3Data, character, generator,
          grayData, pairAction, realInfo, chiralInfo, residual, time,
          mirror, rotation, properSpin, report;

    check := function(condition,message)
        if not condition then
            Error(Concatenation("symmetry-catalog regression: ",message));
        fi;
    end;
    identity := IdentityMat(3);
    phase := function(d,g,h) return AsCyclotomic(d.omega(g,h)); end;
    anti := function(d,g) return not IsOne(Image(d.s,g)); end;
    action := function(d,g)
        return MatrixOfAction(OrthogonalBasis(d.V),
            TwistedGroupAlgebraElement(ActingAlgebra(d.V),g));
    end;
    checkCore := function(d)
        local result, es, g, h, k, rhs;
        result := ValidateSymmetryInfo(d);
        check(result.valid and IsEmpty(result.errors),"named compiler output is invalid");
        es := Elements(d.G);
        for g in es do
            check(phase(d,One(d.G),g)=1 and phase(d,g,One(d.G))=1,
                  "named multiplier is not normalized");
            for h in es do
                for k in es do
                    rhs := phase(d,h,k);
                    if anti(d,g) then rhs := ComplexConjugate(rhs); fi;
                    check(phase(d,g,h)*phase(d,g*h,k)=rhs*phase(d,g,h*k),
                          "named multiplier fails independent twisted-cocycle check");
                od;
            od;
        od;
    end;
    signature := function(d,spin)
        if spin then
            return Set(List(Elements(d.group),g->[d.realSpace(g),d.spinSpace(g)]));
        fi;
        return Set(List(Elements(d.group),g->[d.realSpace(g),d.antiunitary(g)]));
    end;

    # Construct every group and check the public operation maps. Expected
    # orders come from the published catalogue metadata, not generator counts.
    names := MagneticPointGroupNames();
    check(Length(names)=122 and Length(Set(names))=122,"magnetic catalogue is incomplete");
    counts := [0,0,0];
    for name in names do
        check(ForAll(name,c->IntChar(c)<128),"non-ASCII magnetic identifier");
        data := MagneticPointGroupData(name);
        check(data.catalog.name=name,"magnetic name did not round trip");
        check(Size(data.group)=data.catalog.order,"magnetic group order mismatch");
        elements := Elements(data.group);
        kernel := Filtered(elements,g->data.realSpace(g)=identity);
        if ForAll(elements,g->data.antiunitary(g)=0) then kind:=1;
        elif ForAny(kernel,g->data.antiunitary(g)=1) then kind:=2;
        else kind:=3;
        fi;
        check(data.catalog.type=["I","II","III"][kind],"incorrect magnetic type");
        check(Length(kernel)=[1,2,1][kind],"incorrect magnetic spatial kernel");
        counts[kind] := counts[kind]+1;
        generators := GeneratorsOfGroup(data.group);
        for x in generators do
            check(data.realSpace(x)*TransposedMat(data.realSpace(x))=identity,
                  "magnetic action is not exactly orthogonal");
            for y in generators do
                check(data.realSpace(x*y)=data.realSpace(x)*data.realSpace(y),
                      "magnetic spatial action violates multiplication");
                check(data.antiunitary(x*y)=(data.antiunitary(x)+data.antiunitary(y)) mod 2,
                      "magnetic parity violates multiplication");
            od;
        od;
    od;
    check(counts=[32,32,58],"incorrect magnetic type counts");
    data := MagneticPointGroupData("m'-3'm'");
    check(signature(data,false)=signature(MagneticPointGroupData("32.5.122"),false),
          "magnetic BNS alias changed operations");
    check(signature(data,false)=signature(MagneticPointGroupData(122),false),
          "magnetic integer alias changed operations");
    check(signature(MagneticPointGroupData(" 2' "),false)=
          signature(MagneticPointGroupData("2'"),false),"magnetic whitespace normalization failed");
    Print("FFSPT catalogs: all 122 magnetic groups, types and aliases verified\n");

    entries := FiniteSpinPointGroupCatalog();
    check(Length(entries)=1127,"finite spin catalogue is incomplete");
    check(Length(Set(List(entries,e->e.id)))=1127,"duplicate spin identifiers");
    spinTypes := ["non","nonTR","cop","copTR"];
    expectedKernels := [1,2,2,4];
    counts := [0,0,0,0];
    for entry in entries do
        check(not entry.continuous,"continuous group included in finite catalogue");
        check(ForAll(entry.id,c->IntChar(c)<128) and ForAll(entry.name,c->IntChar(c)<128),
              "non-ASCII finite spin identifier or name");
        index := Position(spinTypes,entry.type);
        check(index<>fail,"unknown finite spin category");
        counts[index] := counts[index]+1;
        data := FiniteSpinPointGroupData(entry.id);
        check(data.catalog.id=entry.id,"spin identifier did not round trip");
        check(Size(data.group)=entry.order,"finite spin group order mismatch");
        elements := Elements(data.group);
        kernel := Filtered(elements,g->data.realSpace(g)=identity);
        check(Length(kernel)=expectedKernels[index],"spin-only spatial kernel was lost");
        if entry.type in ["nonTR","copTR"] then
            check(ForAny(kernel,g->data.spinSpace(g)=-identity),"physical time reversal was lost");
        fi;
        for x in GeneratorsOfGroup(data.group) do
            check(data.realSpace(x)*TransposedMat(data.realSpace(x))=identity and
                  data.spinSpace(x)*TransposedMat(data.spinSpace(x))=identity,
                  "spin catalogue action is not exactly orthogonal");
            check(data.antiunitary(x)=(1-DeterminantMat(data.spinSpace(x)))/2,
                  "spin catalogue parity disagrees with spin determinant");
            for y in GeneratorsOfGroup(data.group) do
                check(data.realSpace(x*y)=data.realSpace(x)*data.realSpace(y) and
                      data.spinSpace(x*y)=data.spinSpace(x)*data.spinSpace(y),
                      "spin catalogue action violates multiplication");
            od;
        od;
    od;
    check(counts=[598,162,253,114],"incorrect finite spin category counts");
    check(signature(FiniteSpinPointGroupData(1),true)=
          signature(FiniteSpinPointGroupData("1.1"),true),"Litvin integer alias is ambiguous");
    Print("FFSPT catalogs: all 1127 finite spin groups and spin-only kernels verified\n");

    # A type-III magnetic generator C2*T and physical T have different squares
    # for spin-half electrons even though both are abstract order-two elements.
    for row in [["2'",1],["1'",-1]] do
        data := MagneticPointGroupData(row[1]);
        info := BuildSymmetryInfo(rec(template:="magnetic-point",group:=row[1],lift:="spin-half"));
        check(Size(info.G)=2,"named magnetic compiler changed group order");
        source := First(Elements(info.construction.normalGroup),g->g<>One(info.construction.normalGroup));
        physical := Image(info.construction.physicalEmbedding,source);
        check(anti(info,physical) and phase(info,physical,physical)=row[2],
              "named magnetic antiunitary square is incorrect");
        check(action(info,physical)=-data.realSpace(source),
              "named magnetic momentum action has wrong time-reversal sign");
        checkCore(info);
    od;
    for row in [["1.1",1],["1.1.1'",2],["1.1.1.P",2],["1.1.1.P1'",4]] do
        data := FiniteSpinPointGroupData(row[1]);
        info := BuildSymmetryInfo(rec(template:="spin-point",group:=row[1],lift:="spin-half"));
        check(Size(info.G)=row[2] and Dimension(info.V)=3,"named spin compiler changed dimension/order");
        check(info.construction.catalog.id=row[1],"named spin provenance was lost");
        checkCore(info);
        for source in Elements(data.group) do
            physical := Image(info.construction.physicalEmbedding,source);
            if data.spinSpace(source)=-identity then
                check(anti(info,physical) and phase(info,physical,physical)=-1,
                      "spin-half physical time reversal must square to minus one");
            elif data.spinSpace(source)=DiagonalMat([1,1,-1]) then
                check(anti(info,physical) and phase(info,physical,physical)=1,
                      "spin reflection antiunitary must square to plus one");
            elif data.spinSpace(source)=DiagonalMat([-1,-1,1]) then
                check(not anti(info,physical) and phase(info,physical,physical)=-1,
                      "pure pi spin rotation lost its spin-half lift");
                check(action(info,physical)=identity,"pure spin rotation acquired spatial action");
            fi;
        od;
    od;
    check(Dimension(TwistedGroupCliffordAlgebra(info))>0,
          "named symmetry data is not consumable by the existing Clifford backend");
    Print("FFSPT catalogs: named compiler, spin lifts and Clifford input verified\n");

    info := BuildSymmetryInfo(rec(template:="spin-point",group:="1.1.1'",lift:="spin-half",
        system:="bdg",pairing:=rec(kind:="trivial")));
    check(Size(info.G)=4,"named spin BdG extension has incorrect order");
    checkCore(info);
    particleHole := info.construction.particleHole;
    check(phase(info,particleHole,particleHole)=1,"named trivial BdG pairing changed C squared");

    c3Data := MagneticPointGroupData("3");
    character := g->c3Data.realSpace(g)[1][1]+E(4)*c3Data.realSpace(g)[2][1];
    info := BuildSymmetryInfo(rec(template:="magnetic-point",group:="3",lift:="spinless",
        system:="bdg",pairing:=rec(kind:="character",representation:=character)));
    generator := First(Elements(c3Data.group),g->character(g)=E(3));
    check(generator<>fail and Size(info.G)=6,"named C3 pairing fixture is incorrect");
    physical := Image(info.construction.physicalEmbedding,generator);
    particleHole := info.construction.particleHole;
    check(phase(info,physical,particleHole)/phase(info,particleHole,physical)=E(3),
          "named complex pairing lost the mixed particle-hole phase");
    checkCore(info);

    # The same two-component representation yields different residual groups
    # for a real vector and a chiral vector, including magnetic operations.
    grayData := MagneticPointGroupData("4mm1'");
    pairAction := g->grayData.realSpace(g){[1,2]}{[1,2]};
    realInfo := BuildSymmetryInfo(rec(template:="magnetic-point",group:="4mm1'",lift:="spinless",
        system:="bdg",pairing:=rec(kind:="order-parameter",representation:=pairAction,vector:=[1,0])));
    chiralInfo := BuildSymmetryInfo(rec(template:="magnetic-point",group:="4mm1'",lift:="spinless",
        system:="bdg",pairing:=rec(kind:="order-parameter",representation:=pairAction,vector:=[1,E(4)])));
    time := First(Elements(grayData.group),g->grayData.realSpace(g)=identity and grayData.antiunitary(g)=1);
    rotation := First(Elements(grayData.group),g->grayData.antiunitary(g)=0 and
        grayData.realSpace(g)=[[0,-1,0],[1,0,0],[0,0,1]]);
    mirror := First(Elements(grayData.group),g->grayData.antiunitary(g)=0 and
        grayData.realSpace(g)=DiagonalMat([-1,1,1]));
    check(time<>fail and rotation<>fail and mirror<>fail,"gray C4v fixture operations missing");
    check(Size(realInfo.construction.residualGroup)=8 and Size(chiralInfo.construction.residualGroup)=8,
          "named multidimensional pairing has incorrect residual order");
    check(time in realInfo.construction.residualGroup and not rotation in realInfo.construction.residualGroup,
          "real order parameter has incorrect residual symmetry");
    residual := chiralInfo.construction.residualGroup;
    check(not time in residual and rotation in residual and not mirror in residual and mirror*time in residual,
          "chiral order parameter has incorrect magnetic residual symmetry");
    checkCore(realInfo);
    checkCore(chiralInfo);
    Print("FFSPT catalogs: named trivial, complex and multidimensional pairings verified\n");
    Print("FFSPT symmetry catalog tests passed\n");
end;

FFSPT_RunSymmetryCatalogTests();
