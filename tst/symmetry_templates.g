# Independent regressions for the public symmetry-template compiler.
# This file deliberately uses no private FFSPT template implementation helpers.

FFSPT_RunSymmetryTemplateTests := function()
    local check, phase, anti, odd, action, checkCore, compare,
          classes, row, spin, lift, point, oldInfo, info, normal,
          n, generator, chi, character, pairing, g, h, k, physical,
          particleHole, phi, expected, product, pair, theta, algebra,
          cyclic, matrices, gray, z2, projectPoint, projectTime,
          rotation, mirror, time, realAction, pairAction, realInfo,
          chiralInfo, realSubgroup, chiralSubgroup, klein, gens,
          realMatrices, spinMatrices, spinInfo, pureSpin, antiInfo,
          customInfo, invalid, report, name, size, badGenerator,
          normalParity, customMultiplier, projectiveCharacter, originalPhase,
          signParity, zeroInfo, forgedParity,
          cyclicPowers, electronPhases, pairingExponents;

    check := function(condition, message)
        if not condition then
            Error(Concatenation("symmetry-template regression: ", message));
        fi;
    end;
    phase := function(data, x, y)
        return AsCyclotomic(data.omega(x, y));
    end;
    anti := function(data, x)
        return not IsOne(Image(data.s, x));
    end;
    odd := function(data, x)
        return not IsOne(Image(data.h, x));
    end;
    action := function(data, x)
        return MatrixOfAction(OrthogonalBasis(data.V),
            TwistedGroupAlgebraElement(ActingAlgebra(data.V), x));
    end;
    checkCore := function(data)
        local validation, elements, x, y, z, rightPhase;
        validation := ValidateSymmetryInfo(data);
        check(validation.valid, "compiler produced invalid symmetry data");
        check(Length(validation.errors) = 0,
              "valid symmetry data unexpectedly has validation errors");
        elements := Elements(data.G);
        for x in elements do
            check(phase(data, One(data.G), x) = 1 and
                  phase(data, x, One(data.G)) = 1,
                  "multiplier is not normalized");
            for y in elements do
                for z in elements do
                    rightPhase := phase(data, y, z);
                    if anti(data, x) then
                        rightPhase := ComplexConjugate(rightPhase);
                    fi;
                    check(phase(data, x, y) * phase(data, x*y, z) =
                          rightPhase * phase(data, x, y*z),
                          "independent twisted-cocycle identity failed");
                od;
            od;
        od;
    end;
    compare := function(newData, oldData)
        local mapping, x, y, imageX, imageY;
        check(Size(newData.G) = Size(oldData.G),
              "legacy and compiled groups have different orders");
        mapping := GroupHomomorphismByImages(newData.G, oldData.G,
            GeneratorsOfGroup(newData.G), GeneratorsOfGroup(oldData.G));
        check(mapping <> fail and IsBijective(mapping),
              "legacy generator correspondence is not an isomorphism");
        for x in Elements(newData.G) do
            imageX := Image(mapping, x);
            check(anti(newData, x) = anti(oldData, imageX),
                  "legacy antiunitary grading changed");
            check(odd(newData, x) = odd(oldData, imageX),
                  "legacy Hamiltonian grading changed");
            check(action(newData, x) = action(oldData, imageX),
                  "legacy momentum action changed");
            for y in Elements(newData.G) do
                imageY := Image(mapping, y);
                check(phase(newData, x, y) = phase(oldData, imageX, imageY),
                      "legacy multiplier gauge changed");
            od;
        od;
    end;

    # The old entry point is an independent compatibility oracle for all ten
    # AZ classes, both standard spin lifts, and all group elements.
    classes := [ ["A",[0,0,0]], ["AIII",[0,0,1]],
        ["AI",[1,0,0]], ["BDI",[1,1,0]], ["D",[0,1,0]],
        ["DIII",[-1,1,0]], ["AII",[-1,0,0]],
        ["CII",[-1,-1,0]], ["C",[0,-1,0]], ["CI",[1,-1,0]] ];
    point := CrystallinePointGroupCn(2);
    for row in classes do
        for spin in [0,1] do
            if spin = 0 then lift := "spinless";
            else lift := "spin-half"; fi;
            oldInfo := TenfoldSymmetryInfo(point,row[2],spin);
            info := BuildSymmetryInfo(rec(template:="point",group:=point,
                lift:=lift,azClass:=row[1]));
            compare(info,oldInfo);
            checkCore(info);
        od;
    od;
    Print("FFSPT templates: tenfold/spin-lift legacy regression passed\n");

    # Names are genuine user inputs, not documentation-only conveniences.
    info := BuildSymmetryInfo(rec(template:="point",group:="C4v",lift:="spinless"));
    normal := BuildSymmetryInfo(rec(template:="point",
        group:=CrystallinePointGroupCnv(4),lift:="spinless"));
    compare(info,normal);
    for pair in [["C4v",8],["Oh",48],["Ci",2],["-1",2]] do
        info := BuildSymmetryInfo(rec(template:="point",group:=pair[1],lift:="spinless"));
        check(Size(info.G)=pair[2],Concatenation("incorrect named group: ",pair[1]));
        check(Dimension(info.V)=3,"named crystal point group lost its 3D action");
    od;
    Print("FFSPT templates: point-group names and objects agree\n");

    # A complex pairing character must change the mixed C relation rather
    # than being silently coerced to its sign. Check C3 and C4 independently.
    for n in [3,4] do
        point := CrystallinePointGroupCn(n);
        generator := GeneratorsOfGroup(point)[1];
        character := GroupHomomorphismByImages(point,Group([[E(n)]]),
            [generator],[[[E(n)]]]);
        info := BuildSymmetryInfo(rec(template:="point",group:=point,
            lift:="spinless",system:="bdg",
            pairing:=rec(kind:="character",representation:=character)));
        check(Size(info.G)=2*n,"complex pairing introduced an incorrect total group");
        checkCore(info);
        physical := Image(info.construction.physicalEmbedding,generator);
        particleHole := info.construction.particleHole;
        check(phase(info,physical,particleHole)/phase(info,particleHole,physical)=E(n),
              "complex pairing does not satisfy U_g C = chi(g) C U_g");
        check(anti(info,particleHole) and odd(info,particleHole),
              "BdG C must be antiunitary and Hamiltonian-reversing");
        check(phase(info,particleHole,particleHole)=1,
              "unreduced BdG C must square to +1");
        check(action(info,particleHole)=-IdentityMat(3),
              "BdG C must invert momentum");
    od;
    Print("FFSPT templates: complex C3/C4 pairing algebra verified\n");

    # A non-real normal-electron multiplier requires a projective pairing
    # representation with multiplier alpha^2. A concrete realization is
    # U_g = exp(i*pi/4) I and C=K: U_g^2=i, U_g C=i C U_g.
    cyclic := Group((1,2));
    generator := GeneratorsOfGroup(cyclic)[1];
    z2 := GroupOfZ2N(1);
    normalParity := GroupHomomorphismByFunction(cyclic,z2,x->One(z2));
    customMultiplier := StandardGCochainCached(cyclic,normalParity,function(x,y)
        if not IsOne(x) and not IsOne(y) then return ZmodnZObj(1,4); fi;
        return ZmodnZObj(0,4);
    end,2,ZmodnZ(4));
    projectiveCharacter := function(x)
        if IsOne(x) then return 1; fi;
        return E(4);
    end;
    info := BuildSymmetryInfo(rec(template:="magnetic-point",group:=cyclic,
        realSpace:=[IdentityMat(3)],antiunitary:=[0],lift:="custom",
        omega:=customMultiplier,system:="bdg",
        pairing:=rec(kind:="character",representation:=projectiveCharacter)));
    physical := Image(info.construction.physicalEmbedding,generator);
    particleHole := info.construction.particleHole;
    check(phase(info,physical,physical)=E(4),
          "custom non-real electron multiplier was lost in the BdG lift");
    check(phase(info,physical,particleHole)/phase(info,particleHole,physical)=E(4),
          "projective pairing did not generate its required mixed phase");
    checkCore(info);

    # An order-five coboundary on C3 separates alpha^2 from alpha^-2 (the
    # preceding alpha=i fixture cannot distinguish those two conventions).
    cyclic := Group((1,2,3));
    generator := GeneratorsOfGroup(cyclic)[1];
    cyclicPowers := [One(cyclic),generator,generator^2];
    electronPhases := [0,1/5,0];
    pairingExponents := [0,11,10];
    normalParity := GroupHomomorphismByFunction(cyclic,z2,x->One(z2));
    customMultiplier := StandardGCochainCached(cyclic,normalParity,function(x,y)
        local ix, iy, ixy;
        ix := Position(cyclicPowers,x);
        iy := Position(cyclicPowers,y);
        ixy := Position(cyclicPowers,x*y);
        return QmodZObj(electronPhases[ix]+electronPhases[iy]-electronPhases[ixy]);
    end,2,QmodZ);
    projectiveCharacter := x->E(15)^pairingExponents[Position(cyclicPowers,x)];
    info := BuildSymmetryInfo(rec(template:="magnetic-point",group:=cyclic,
        realSpace:=[IdentityMat(3)],antiunitary:=[0],lift:="custom",
        omega:=customMultiplier,system:="bdg",particleHoleSquare:=-1,
        pairing:=rec(kind:="character",representation:=projectiveCharacter)));
    physical := Image(info.construction.physicalEmbedding,generator);
    particleHole := info.construction.particleHole;
    check(phase(info,physical,physical)=E(5)^2,
          "order-five electron coboundary was not preserved");
    check(phase(info,physical,particleHole)/phase(info,particleHole,physical)=E(15)^11,
          "general projective pairing used the wrong alpha-square convention");
    check(phase(info,particleHole,particleHole)=-1,
          "explicit effective C-square convention was lost");
    checkCore(info);

    # An antiunitary pairing phase is gauge dependent and need not be a root
    # of unity. Normalize it without rejecting an exact unit-modulus input.
    cyclic := Group((1,2));
    generator := GeneratorsOfGroup(cyclic)[1];
    originalPhase := (3+4*E(4))/5;
    character := function(x)
        if IsOne(x) then return 1; fi;
        return originalPhase;
    end;
    info := BuildSymmetryInfo(rec(template:="magnetic-point",group:=cyclic,
        realSpace:=[IdentityMat(3)],antiunitary:=[1],lift:="spinless",
        system:="bdg",pairing:=rec(kind:="character",representation:=character)));
    check(info.construction.inputPairingPhase(generator)=originalPhase,
          "original antiunitary pairing phase was not retained");
    check(info.construction.pairingPhase(generator)=1,
          "antiunitary pairing phase was not gauge normalized");
    physical := Image(info.construction.physicalEmbedding,generator);
    particleHole := info.construction.particleHole;
    check(phase(info,physical,particleHole)/phase(info,particleHole,physical)=1,
          "gauge-normalized antiunitary pairing has the wrong mixed phase");
    checkCore(info);
    Print("FFSPT templates: custom multipliers and phase gauges verified\n");

    # A single two-dimensional pairing representation has distinct nematic
    # and chiral residual symmetries. Include normal-state T explicitly so
    # that breaking T and preserving mirror*T are both observable.
    point := CrystallinePointGroupCnv(4);
    z2 := GroupOfZ2N(1);
    gray := DirectProduct(point,z2);
    projectPoint := Projection(gray,1);
    projectTime := Projection(gray,2);
    rotation := Image(Embedding(gray,1),GeneratorsOfGroup(point)[1]);
    mirror := Image(Embedding(gray,1),GeneratorsOfGroup(point)[2]);
    time := Image(Embedding(gray,2),GeneratorsOfGroup(z2)[1]);
    realAction := x -> Image(projectPoint,x);
    pairAction := function(x)
        local matrix;
        matrix := Image(projectPoint,x);
        return List([1,2],i->matrix[i]{[1,2]});
    end;
    realInfo := BuildSymmetryInfo(rec(template:="magnetic-point",group:=gray,
        realSpace:=realAction,antiunitary:=x->not IsOne(Image(projectTime,x)),
        lift:="spinless",system:="bdg",pairing:=rec(kind:="order-parameter",
            representation:=pairAction,vector:=[1,0])));
    chiralInfo := BuildSymmetryInfo(rec(template:="magnetic-point",group:=gray,
        realSpace:=realAction,antiunitary:=x->not IsOne(Image(projectTime,x)),
        lift:="spinless",system:="bdg",pairing:=rec(kind:="order-parameter",
            representation:=pairAction,vector:=[1,E(4)])));
    realSubgroup := realInfo.construction.residualGroup;
    chiralSubgroup := chiralInfo.construction.residualGroup;
    check(Size(realSubgroup)=8 and Size(chiralSubgroup)=8,
          "C4v E order parameters have incorrect residual-group orders");
    check(time in realSubgroup and not rotation in realSubgroup,
          "real order parameter should preserve T and break C4");
    check(rotation in chiralSubgroup and not time in chiralSubgroup,
          "chiral order parameter should preserve C4 and break T");
    check(not mirror in chiralSubgroup and mirror*time in chiralSubgroup,
          "chiral order parameter should preserve mirror*T but not mirror");
    check(Size(realInfo.G)=16 and Size(chiralInfo.G)=16,
          "BdG extension should be applied after residual-group reduction");
    checkCore(realInfo);
    checkCore(chiralInfo);
    Print("FFSPT templates: multidimensional pairing residual groups verified\n");

    # Magnetic type III contains just E and C2*T: no independent T or C2
    # may be introduced. Its spin-half antiunitary square is +1.
    cyclic := Group((1,2));
    generator := GeneratorsOfGroup(cyclic)[1];
    matrices := [DiagonalMat([-1,-1,1])];
    info := BuildSymmetryInfo(rec(template:="magnetic-point",group:=cyclic,
        realSpace:=matrices,antiunitary:=[1],lift:="spin-half"));
    check(Size(info.G)=2,"type-III magnetic group gained an independent T");
    physical := Image(info.construction.physicalEmbedding,generator);
    check(anti(info,physical) and not odd(info,physical),
          "magnetic C2*T has incorrect gradings");
    check(action(info,physical)=DiagonalMat([1,1,-1]),
          "C2*T momentum action must be -R");
    check(phase(info,physical,physical)=1,
          "spin-half C2*T must square to +1");
    checkCore(info);

    # Distinct elements with the same real-space action must survive. The
    # second Z2 is a pure spin pi rotation and has a nontrivial spin lift.
    klein := Group((1,2),(3,4));
    gens := GeneratorsOfGroup(klein);
    realMatrices := [DiagonalMat([-1,-1,1]),IdentityMat(3)];
    spinMatrices := [IdentityMat(3),DiagonalMat([1,-1,-1])];
    spinInfo := BuildSymmetryInfo(rec(template:="spin-point",group:=klein,
        realSpace:=realMatrices,spinSpace:=spinMatrices,lift:="spin-half"));
    check(Size(spinInfo.G)=4,"pure-spin kernel was lost by taking the spatial image");
    pureSpin := Image(spinInfo.construction.physicalEmbedding,gens[2]);
    check(action(spinInfo,pureSpin)=IdentityMat(3),
          "pure unitary spin rotation moved momentum");
    check(phase(spinInfo,pureSpin,pureSpin)=-1,
          "spin-half pi rotation must square to -1");
    checkCore(spinInfo);

    # Effective T = C2_spin*T preserves a spin plane and squares to +1,
    # whereas physical T has S=-I and squares to -1 on spin-half electrons.
    for pair in [[DiagonalMat([1,1,-1]),1],[-IdentityMat(3),-1]] do
        antiInfo := BuildSymmetryInfo(rec(template:="spin-point",group:=cyclic,
            realSpace:=[IdentityMat(3)],spinSpace:=[pair[1]],lift:="spin-half"));
        physical := Image(antiInfo.construction.physicalEmbedding,generator);
        check(anti(antiInfo,physical),"improper spin operation must be antiunitary");
        check(phase(antiInfo,physical,physical)=pair[2],
              "independent spin action gave the wrong antiunitary square");
        checkCore(antiInfo);
    od;
    Print("FFSPT templates: magnetic/spin kernels and squares verified\n");

    # A homomorphism to multiplicative {+1,-1} uses +1 for the identity,
    # unlike a list of additive 0/1 bits. Do not conflate the two formats.
    signParity := GroupHomomorphismByImages(cyclic,Group([ [[-1]] ]),
        [generator],[[[-1]]]);
    info := BuildSymmetryInfo(rec(template:="magnetic-point",group:=cyclic,
        realSpace:=[IdentityMat(3)],antiunitary:=signParity,lift:="spinless"));
    physical := Image(info.construction.physicalEmbedding,generator);
    check(not anti(info,One(info.G)) and anti(info,physical),
          "sign-valued parity homomorphism confused identity +1 with bit 1");
    check(action(info,physical)=-IdentityMat(3),
          "sign-valued antiunitary homomorphism gave the wrong momentum action");
    checkCore(info);

    # Zero-dimensional data is explicit and must not fall back to the old
    # implicit three-dimensional module. This is a 0D class-AI system.
    zeroInfo := BuildSymmetryInfo(rec(template:="magnetic-point",group:=cyclic,
        realSpace:=x->[],dimension:=0,antiunitary:=[1],lift:="spinless"));
    check(Dimension(zeroInfo.V)=0,"explicit zero-dimensional action was lost");
    checkCore(zeroInfo);
    algebra := TwistedGroupCliffordAlgebra(zeroInfo);
    check(Dimension(algebra)=4,"zero-dimensional symmetry algebra has wrong dimension");
    check(ClassificationInfo(algebra)=[0],"zero-dimensional class AI should classify as Z");
    Print("FFSPT templates: sign-valued parity and zero-dimensional data verified\n");

    # Published S2 even/odd examples must remain usable by the existing
    # Clifford-algebra/classification backend, without real-space helpers.
    point := CrystallinePointGroupSn(2);
    for pair in [[1,[1]],[-1,[0]]] do
        theta := GroupHomomorphismByImages(point,Group([[pair[1]]]),
            GeneratorsOfGroup(point),List(GeneratorsOfGroup(point),x->[[pair[1]]]));
        info := BuildSymmetryInfo(rec(template:="point",group:=point,
            lift:="spin-half",system:="bdg",
            pairing:=rec(kind:="character",representation:=theta)));
        oldInfo := TenfoldSymmetryInfo(point,[0,1,0],1,theta);
        compare(info,oldInfo);
        algebra := TwistedGroupCliffordAlgebra(info);
        check(Dimension(algebra)=64,"published S2 Clifford algebra has wrong dimension");
        check(ClassificationInfo(algebra)=pair[2],
              "published S2 even/odd classification changed");
    od;
    customInfo := BuildSymmetryInfo(rec(template:="custom",data:=info));
    compare(customInfo,info);
    checkCore(customInfo);
    Print("FFSPT templates: published classifications and custom data verified\n");

    # Validation must reject a genuinely nonassociative normalized multiplier,
    # and must not silently fill a missing V with the old 3D default.
    info := BuildSymmetryInfo(rec(template:="point",group:="C3",lift:="spinless"));
    invalid := ShallowCopy(info);
    badGenerator := GeneratorsOfGroup(info.G)[1];
    invalid.omega := StandardGCochainCached(info.G,info.s,function(x,y)
        if x=badGenerator and y=badGenerator then return ZmodnZObj(1,3); fi;
        return ZmodnZObj(0,3);
    end,2,ZmodnZ(3));
    report := ValidateSymmetryInfo(invalid);
    check(not report.valid and Length(report.errors)>0,
          "validator accepted a normalized non-cocycle");
    invalid := ShallowCopy(info);
    Unbind(invalid.V);
    report := ValidateSymmetryInfo(invalid);
    check(not report.valid and Length(report.errors)>0,
          "validator accepted missing momentum data");

    # GroupHomomorphismByFunction trusts its caller. Validate actual products,
    # not merely the IsGroupHomomorphism flag. Keep omega's grading consistent
    # with the forged s so a different-grading check cannot hide this defect.
    z2 := GroupOfZ2N(1);
    forgedParity := GroupHomomorphismByFunction(info.G,z2,function(x)
        if IsOne(x) then return One(z2); fi;
        return GeneratorsOfGroup(z2)[1];
    end);
    check(IsGroupHomomorphism(forgedParity),
          "forged-grading fixture no longer has GAP's trusted homomorphism flag");
    invalid := ShallowCopy(info);
    invalid.s := forgedParity;
    invalid.omega := StandardGCochainCached(info.G,forgedParity,
        function(x,y) return ZmodnZObj(0,1); end,2,ZmodnZ(1));
    report := ValidateSymmetryInfo(invalid);
    check(not report.valid and Length(report.errors)>0,
          "validator trusted a forged antiunitary homomorphism flag");
    invalid := ShallowCopy(info);
    invalid.h := forgedParity;
    report := ValidateSymmetryInfo(invalid);
    check(not report.valid and Length(report.errors)>0,
          "validator trusted a forged Hamiltonian-grading homomorphism flag");
    Print("FFSPT templates: invalid gradings, multipliers, and missing data rejected\n");
    Print("FFSPT symmetry template tests passed\n");
    return true;
end;

FFSPT_RunSymmetryTemplateTests();
