# Exact validation for the direct low-dimensional constructors.
InstallGlobalFunction(FFSPTAPLowDimGeometry,function(A,family,n,frame)
    local W,d,G,mats,image,target,rotation;
    W:=RealSpaceModule(A); d:=Dimension(W); G:=UnderlyingGroup(A);
    if not IsFinite(G) then Error("anomaly patterns require a finite symmetry group"); fi;
    if (family="line" and d<>1) or (family<>"line" and d<>2) then
        Error("the direct anomaly constructor has the wrong spatial dimension");
    fi;
    mats:=FFSPTAPMatrices(W);
    image:=Set(List(mats,m->frame*m*TransposedMat(frame)));
    if family="line" then
        n:=Length(image);
        if not ForAll(image,m->m=[[1]] or m=[[-1]]) then
            Error("the line action must be orthogonal");
        fi;
    else
        if not IsPosInt(n) then Error("the planar rotation order must be positive"); fi;
        rotation:=RotationMatrix(n,2,[1,2]);
        if family="Cn" then target:=Set(Elements(Group(rotation)));
        else target:=Set(Elements(Group(rotation,DiagonalMat([1,-1])))); fi;
        if image<>target then
            Error("the planar spatial image does not match the requested family/order in anomalyFrame");
        fi;
    fi;
    return rec(status:="identified",dimension:=d,family:=family,n:=n,frame:=frame,
        groupOrder:=Size(G),spatialOrder:=Length(image),
        kernelOrder:=Number(mats,m->m=IdentityMat(d)),catalogVersion:="lowdim-v1",
        enumerationComplete:=true,regionScope:="finite-invariant-subcomplexes",
        equivalence:="mutual-equivariant-maps");
end);

# AnomalyPatternsLine(A): S0 has an empty class and one endpoint-orbit class.
InstallMethod(AnomalyPatternsLine,"for a TwistedGroupCliffordAlgebra",
    [IsTwistedGroupCliffordAlgebra],function(A)
    local W,frame,basisW,geometry,fam,set,rel,calc,rst;
    W:=RealSpaceModule(A); frame:=FFSPTAPFrame(W);
    geometry:=FFSPTAPLowDimGeometry(A,"line",0,frame);
    basisW:=FFSPTAPBasis(W,frame);
    fam:=NewFamily("AnomalyPatternsLineFam",IsAnomalyPattern);
    set:=List([0..1],function(i)
        local ap,getKGroup;
        ap:=AnomalyPattern(fam,Concatenation("X",String(i)));
        if i=0 then
            # X0: empty boundary region.
            getKGroup:=function()
                local cls;
                cls:=Classification(A);
                return SubFGAb(cls,GeneratorsOfAdditiveGroup(cls));
            end;
            SetGetKGroup(ap,getKGroup);
        elif i=1 then
            # X1: the full physical stabilizer of the positive endpoint.
            getKGroup:=function()
                local H;
                H:=StabilizerOfVector(W,basisW[1]);
                return ClassificationOfSubgroup(A,H);
            end;
            SetGetKGroup(ap,getKGroup);
        fi;
        return ap;
    end);
    rel:=[[set[2],set[1]]]; # X0 -> X1; pairs store [upper,lower].
    rst:=AnomalyPatterns(set,rel);
    calc:=function()
        ClosureOfAnomalyPatterns(rst);
        KGroup(GetAnomalyPatternByName(rst,"X0"));
        ClosureOfAnomalyPatterns(rst);
        KGroup(GetAnomalyPatternByName(rst,"X1"));
        ClosureOfAnomalyPatterns(rst);
    end;
    SetCalculationProcessOfAnomalyPatterns(rst,calc);
    if geometry.n=1 then
        geometry.descriptions:=["empty","one fixed endpoint (equivalent to both endpoints)"];
        geometry.representatives:=[rec(kind:="empty"),
            rec(kind:="endpoint-orbit",points:=[1],equivalentTo:=["full-boundary"])];
    else
        geometry.descriptions:=["empty","both endpoints, exchanged by the spatial action"];
        geometry.representatives:=[rec(kind:="empty"),
            rec(kind:="endpoint-orbit",points:=[-1,1],equivalentTo:=["full-boundary"])];
    fi;
    SetAnomalyPatternAlgebra(rst,A); SetAnomalyPatternGeometry(rst,geometry);
    return rst;
end);

# AnomalyPatternsPlanarCn(A,n): finite point orbits and the full circle.
InstallMethod(AnomalyPatternsPlanarCn,"for a TwistedGroupCliffordAlgebra",
    [IsTwistedGroupCliffordAlgebra,IsInt],function(A,n)
    local W,frame,geometry,last,fam,set,rel,calc,rst;
    W:=RealSpaceModule(A); frame:=FFSPTAPFrame(W);
    geometry:=FFSPTAPLowDimGeometry(A,"Cn",n,frame);
    last:=2; if n=1 then last:=1; fi;
    fam:=NewFamily("AnomalyPatternsPlanarCnFam",IsAnomalyPattern);
    set:=List([0..last],function(i)
        local ap,getKGroup;
        ap:=AnomalyPattern(fam,Concatenation("X",String(i)));
        if i=0 then
            # X0: empty boundary region.
            getKGroup:=function()
                local cls;
                cls:=Classification(A);
                return SubFGAb(cls,GeneratorsOfAdditiveGroup(cls));
            end;
            SetGetKGroup(ap,getKGroup);
        elif i=1 then
            # X1: generic orbit; its stabilizer is the entire spatial kernel.
            getKGroup:=function()
                local H;
                H:=StabilizerOfVector(W,FFSPTAPGenericPoint(W));
                return ClassificationOfSubgroup(A,H);
            end;
            SetGetKGroup(ap,getKGroup);
        elif i=2 then
            # X2: the whole representation circle, present for n>1.
            getKGroup:=function() return ClassificationOfMoreSphere(A,W); end;
            SetGetKGroup(ap,getKGroup);
        fi;
        return ap;
    end);
    rel:=[[set[2],set[1]]];
    if n>1 then Add(rel,[set[3],set[2]]); fi;
    rst:=AnomalyPatterns(set,rel);
    calc:=function()
        ClosureOfAnomalyPatterns(rst);
        KGroup(GetAnomalyPatternByName(rst,"X0"));
        ClosureOfAnomalyPatterns(rst);
        KGroup(GetAnomalyPatternByName(rst,"X1"));
        if n>1 then
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst,"X2"));
        fi;
        ClosureOfAnomalyPatterns(rst);
    end;
    SetCalculationProcessOfAnomalyPatterns(rst,calc);
    if n=1 then
        geometry.descriptions:=["empty","point (equivalent to the full circle for trivial spatial action)"];
        geometry.representatives:=[rec(kind:="empty"),rec(kind:="generic-orbit",equivalentTo:=["full-circle"])];
    else
        geometry.descriptions:=["empty","generic point orbit","full boundary circle"];
        geometry.representatives:=[rec(kind:="empty"),rec(kind:="generic-orbit"),rec(kind:="full-circle")];
    fi;
    SetAnomalyPatternAlgebra(rst,A); SetAnomalyPatternGeometry(rst,geometry);
    return rst;
end);

# AnomalyPatternsPlanarDn(A,n): mirror endpoints of a planar reflection sector.
# For odd n the two mirror orbits are conjugate; for even n they are distinct.
InstallMethod(AnomalyPatternsPlanarDn,"for a TwistedGroupCliffordAlgebra",
    [IsTwistedGroupCliffordAlgebra,IsInt],function(A,n)
    local W,frame,basisW,geometry,last,fam,set,rel,calc,rst;
    W:=RealSpaceModule(A); frame:=FFSPTAPFrame(W);
    geometry:=FFSPTAPLowDimGeometry(A,"Dn",n,frame);
    basisW:=FFSPTAPBasis(W,frame);
    if n mod 2=0 then last:=5;
    elif n>1 then last:=3; else last:=2; fi;
    fam:=NewFamily("AnomalyPatternsPlanarDnFam",IsAnomalyPattern);
    set:=List([0..last],function(i)
        local ap,getKGroup;
        ap:=AnomalyPattern(fam,Concatenation("X",String(i)));
        if i=0 then
            # X0: empty boundary region.
            getKGroup:=function()
                local cls;
                cls:=Classification(A);
                return SubFGAb(cls,GeneratorsOfAdditiveGroup(cls));
            end;
            SetGetKGroup(ap,getKGroup);
        elif i=1 then
            # X1: generic orbit, with the full spatial kernel as stabilizer.
            getKGroup:=function()
                local H;
                H:=StabilizerOfVector(W,FFSPTAPGenericPoint(W));
                return ClassificationOfSubgroup(A,H);
            end;
            SetGetKGroup(ap,getKGroup);
        elif i=2 then
            # X2: mirror endpoint A at angle zero.
            getKGroup:=function()
                local H;
                H:=StabilizerOfVector(W,basisW[1]);
                return ClassificationOfSubgroup(A,H);
            end;
            SetGetKGroup(ap,getKGroup);
        elif i=3 then
            if n mod 2=0 then
                # X3 (even n): mirror endpoint B at angle pi/n.
                getKGroup:=function()
                    local point,H;
                    point:=RotationMatrix(2*n,2,[1,2])*[1,0];
                    H:=StabilizerOfVector(W,LinearCombination(basisW,point));
                    return ClassificationOfSubgroup(A,H);
                end;
            else
                # X3 (odd n>1): the full representation circle.
                getKGroup:=function() return ClassificationOfMoreSphere(A,W); end;
            fi;
            SetGetKGroup(ap,getKGroup);
        elif i=4 then
            # X4 (even n): disjoint union of the two mirror endpoint orbits.
            getKGroup:=function() return Intersection(KGroup(set[3]),KGroup(set[4])); end;
            SetGetKGroup(ap,getKGroup);
        elif i=5 then
            # X5 (even n): the full representation circle.
            getKGroup:=function() return ClassificationOfMoreSphere(A,W); end;
            SetGetKGroup(ap,getKGroup);
        fi;
        return ap;
    end);
    rel:=[[set[2],set[1]],[set[3],set[2]]];
    if n mod 2=0 then
        Append(rel,[[set[4],set[2]],[set[5],set[3]],[set[5],set[4]],[set[6],set[5]]]);
    elif n>1 then Add(rel,[set[4],set[3]]); fi;
    rst:=AnomalyPatterns(set,rel);
    calc:=function()
        ClosureOfAnomalyPatterns(rst);
        KGroup(GetAnomalyPatternByName(rst,"X0"));
        ClosureOfAnomalyPatterns(rst);
        KGroup(GetAnomalyPatternByName(rst,"X1"));
        ClosureOfAnomalyPatterns(rst);
        KGroup(GetAnomalyPatternByName(rst,"X2"));
        if n>1 then
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst,"X3"));
        fi;
        if n mod 2=0 then
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst,"X4"));
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst,"X5"));
        fi;
        ClosureOfAnomalyPatterns(rst);
    end;
    SetCalculationProcessOfAnomalyPatterns(rst,calc);
    geometry.descriptions:=["empty","generic point orbit"];
    geometry.representatives:=[rec(kind:="empty"),rec(kind:="generic-orbit")];
    if n mod 2=0 then
        Append(geometry.descriptions,["mirror endpoint orbit A","mirror endpoint orbit B",
            "disjoint union of endpoint orbits A and B","full boundary circle"]);
        Append(geometry.representatives,[rec(kind:="mirror-orbit",orbit:="A"),
            rec(kind:="mirror-orbit",orbit:="B"),rec(kind:="mirror-union"),rec(kind:="full-circle")]);
    elif n>1 then
        Append(geometry.descriptions,["mirror endpoint orbit (A and B are equivariantly isomorphic)","full boundary circle"]);
        Append(geometry.representatives,[rec(kind:="mirror-orbit",orbit:="A",
            equivalentTo:=["mirror-B","mirror-union"]),rec(kind:="full-circle")]);
    else
        Add(geometry.descriptions,"fixed point (equivalent to the full circle)");
        Add(geometry.representatives,rec(kind:="mirror-orbit",orbit:="A",
            equivalentTo:=["mirror-B","mirror-union","full-circle"]));
    fi;
    SetAnomalyPatternAlgebra(rst,A); SetAnomalyPatternGeometry(rst,geometry);
    return rst;
end);
