# Geometry is identified from the full real-space matrix image, never IdGroup.
# Frames have rows equal to the new axes in the original orthogonal basis.
# Internal helper: W is RealSpaceModule(A). This only reads/validates the
# anomalyFrame option (identity by default); it does not find a frame.
InstallGlobalFunction(FFSPTAPFrame,function(W)
    local frame,d;
    d:=Dimension(W); frame:=ValueOption("anomalyFrame");
    if frame=fail then return IdentityMat(d); fi;
    if not IsMatrix(frame) or Length(frame)<>d or
       not ForAll(frame,r->Length(r)=d) or
       not ForAll(Flat(frame),x->IsCyclotomic(x) and ComplexConjugate(x)=x) or
       frame*TransposedMat(frame)<>IdentityMat(d) then
        Error("anomalyFrame must be an exact real orthogonal matrix");
    fi;
    return Immutable(frame);
end);

# Return the ordered vector list b'_i=sum_j frame[i][j]*b_j. W and its stored
# basis are unchanged. Callers must supply an already validated frame.
InstallGlobalFunction(FFSPTAPBasis,function(W,frame)
    local b;
    b:=OrthogonalBasis(W);
    return List(frame,row->LinearCombination(b,row));
end);

# FFSPTAPMatrices( W )
# Return all action matrices in Elements(G) order and the stored orthogonal basis.
InstallGlobalFunction(FFSPTAPMatrices,function(W)
    local G;
    G:=UnderlyingGroup(ActingAlgebra(W));
    return List(Elements(G),g->MatrixOfAction(OrthogonalBasis(W),
        TwistedGroupAlgebraElement(ActingAlgebra(W),g)));
end);

# FFSPTAPGenericPoint( W )
# Choose (1,t,...,t^(d-1)) outside every nonidentity fixed subspace of the finite
# matrix image. Each such subspace excludes only finitely many integer t.
InstallGlobalFunction(FFSPTAPGenericPoint,function(W)
    local mats,t,v,d;
    d:=Dimension(W); mats:=Set(FFSPTAPMatrices(W)); t:=1;
    repeat
        v:=List([0..d-1],i->t^i); t:=t+1;
    until ForAll(mats,m->m=IdentityMat(d) or m*v<>v);
    return LinearCombination(OrthogonalBasis(W),v);
end);

# FFSPTAPInput( input )
# Return the input algebra, or build it from complete symmetry data/a template.
InstallGlobalFunction(FFSPTAPInput,function(input)
    if IsTwistedGroupCliffordAlgebra(input) then return input; fi;
    if not IsRecord(input) then Error("expected an algebra, symmetry info, or symmetry template record"); fi;
    if IsBound(input.G) and IsBound(input.V) and IsBound(input.s) and
       IsBound(input.h) and IsBound(input.omega) then
        return TwistedGroupCliffordAlgebra(input);
    fi;
    return TwistedGroupCliffordAlgebra(BuildSymmetryInfo(input));
end);

# FFSPTAPFingerprint( mats )
# Return the multiset of element order, determinant and trace. This only filters
# candidate templates; exact conjugacy of the entire matrix image is checked later.
InstallGlobalFunction(FFSPTAPFingerprint,mats->Collected(List(mats,m->
    [Order(m),DeterminantMat(m),TraceMat(m)])));

# FFSPTAPUnit( v )
# Return v normalized over RealCyclotomics, or fail if no root was obtained.
# Positive norm does not guarantee a square root in the cyclotomic field.
InstallGlobalFunction(FFSPTAPUnit,function(v)
    local q;
    q:=v*v;
    if IsRat(q) then q:=Sqrt(q);
    else q:=PariSqrt(q : returnFail:=true); fi;
    if q=fail or q=0 or q^2<>v*v then return fail; fi;
    return v/q;
end);

InstallGlobalFunction(FFSPTAPCross,function(v,w)
    return [v[2]*w[3]-v[3]*w[2],v[3]*w[1]-v[1]*w[3],v[1]*w[2]-v[2]*w[1]];
end);

# FFSPTAPAxes( mats, d )
# Collect distinct one-dimensional +/-1 eigenspaces as candidate axes/normals.
# Return only axes that can be normalized in the supported coefficient field.
InstallGlobalFunction(FFSPTAPAxes,function(mats,d)
    local axes,m,e,ns,v,k;
    axes:=[];
    for m in mats do
        for e in [1,-1] do
            ns:=NullspaceMat(m-e*IdentityMat(d));
            if Length(ns)=1 then
                v:=ns[1]; k:=PositionProperty(v,x->x<>0); v:=v/v[k];
                AddSet(axes,v);
            fi;
        od;
    od;
    # An exact real cyclotomic orthogonal matrix can have an eigenaxis whose
    # unit vector is not cyclotomic. Such an axis cannot supply our frame.
    return Filtered(List(axes,FFSPTAPUnit),v->v<>fail);
end);

# FFSPTAPMatchFrame( mats, target, d )
# Search for an orthogonal row frame F with {F*m*F^t}=target, or return fail.
# Frames align geometry; they do not transform the original algebra's K basis.
InstallGlobalFunction(FFSPTAPMatchFrame,function(mats,target,d)
    local test,axes,v,w,base,perm,signs,F,j,vec;
    test:=F->Set(List(mats,m->F*m*TransposedMat(F)))=target;
    F:=IdentityMat(d);
    if test(F) then return F; fi;
    axes:=FFSPTAPAxes(mats,d);
    if d=2 then
        for v in axes do
            F:=[v,[-v[2],v[1]]];
            if test(F) then return F; fi;
        od;
        return fail;
    fi;
    # Axial groups may have only one distinguished axis. Complete it freely.
    if Length(axes)=1 then
        v:=axes[1];
        j:=First([1..3],i->
            IdentityMat(3)[i]-(IdentityMat(3)[i]*v)*v<>[0,0,0]);
        w:=FFSPTAPUnit(IdentityMat(3)[j]-(IdentityMat(3)[j]*v)*v);
        if w=fail then return fail; fi;
        Add(axes,w);
    fi;
    # Every supported 3D standard frame has two perpendicular rotation axes
    # or mirror normals. Verify the ENTIRE conjugated group, not just generators.
    for v in axes do for w in axes do
        if v*w=0 then
            base:=[v,w,FFSPTAPCross(v,w)];
            for perm in PermutationsList([1,2,3]) do
                for signs in [[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]] do
                    F:=List([1..3],i->signs[i]*base[perm[i]]);
                    if test(F) then return F; fi;
                od;
            od;
        fi;
    od; od;
    return fail;
end);

# FFSPTAPTemplates3( order )
# Return existing axial/cubic 3D constructors of the given spatial image order.
# Icosahedral groups have no pattern template in this implementation.
InstallGlobalFunction(FFSPTAPTemplates3,function(order)
    local out,add,n;
    out:=[];
    add:=function(family,n,G,fun)
        if Size(G)=order then
            Add(out,rec(family:=family,n:=n,matrices:=Set(Elements(G)),constructor:=fun));
        fi;
    end;
    # Include the existing axial families at arbitrary finite n, and the five
    # supported cubic groups. Icosahedral geometry has no existing template.
    add("Cn",order,CrystallinePointGroupCn(order),AnomalyPatternsCn);
    if order mod 2=0 then
        add("Sn",order,CrystallinePointGroupSn(order),AnomalyPatternsSn);
        n:=order/2;
        add("Cnh",n,CrystallinePointGroupCnh(n),AnomalyPatternsCnh);
        if n>=2 then
            add("Cnv",n,CrystallinePointGroupCnv(n),AnomalyPatternsCnv);
            add("Dn",n,CrystallinePointGroupDn(n),AnomalyPatternsDn);
        fi;
    fi;
    if order mod 4=0 and order>=8 then
        n:=order/4;
        add("Dnh",n,CrystallinePointGroupDnh(n),AnomalyPatternsDnh);
        add("Dnd",n,CrystallinePointGroupDnd(n),AnomalyPatternsDnd);
    fi;
    if order=12 then add("T",0,CrystallinePointGroupT(),AnomalyPatternsT); fi;
    if order=24 then
        add("Th",0,CrystallinePointGroupTh(),AnomalyPatternsTh);
        add("Td",0,CrystallinePointGroupTd(),AnomalyPatternsTd);
        add("O",0,CrystallinePointGroupO(),AnomalyPatternsO);
    fi;
    if order=48 then add("Oh",0,CrystallinePointGroupOh(),AnomalyPatternsOh); fi;
    return out;
end);

# FFSPTAPIdentify( A )
# Identify the finite spatial matrix image of RealSpaceModule(A), retaining
# the kernel size and original group. Return identified/unsupported geometry.
# The Clifford data must describe the intended physical spatial dimensions.
InstallGlobalFunction(FFSPTAPIdentify,function(A)
    local W,d,G,mats,image,result,templates,t,frame,fp,n,rot,refl;
    W:=RealSpaceModule(A); d:=Dimension(W); G:=UnderlyingGroup(A);
    if not IsFinite(G) then Error("automatic anomaly patterns require a finite symmetry group"); fi;
    mats:=FFSPTAPMatrices(W); image:=Set(mats);
    result:=rec(status:="unsupported",dimension:=d,groupOrder:=Size(G),
        spatialOrder:=Length(image),kernelOrder:=Number(mats,m->m=IdentityMat(d)));
    if not d in [1,2,3] then result.reason:="only bulk dimensions 1, 2, 3 have geometry templates"; return result; fi;
    if not ForAll(image,m->ForAll(Flat(m),x->IsCyclotomic(x) and ComplexConjugate(x)=x)
        and m*TransposedMat(m)=IdentityMat(d)) then
        result.reason:="real-space action must be exact and orthogonal in its supplied basis"; return result;
    fi;
    if d=1 then
        result.family:="line"; result.n:=Length(image); result.frame:=IdentityMat(1);
        result.status:="identified"; return result;
    fi;
    if d=2 then
        n:=Number(image,m->DeterminantMat(m)=1);
        rot:=RotationMatrix(n,2,[1,2]);
        if n=Length(image) then
            result.family:="Cn"; t:=Set(Elements(Group(rot)));
        else
            result.family:="Dn";
            t:=Set(Elements(Group(rot,DiagonalMat([1,-1]))));
        fi;
        frame:=FFSPTAPMatchFrame(image,t,2);
        if frame<>fail then
            result.n:=n; result.frame:=frame; result.status:="identified";
        else result.reason:="no planar orthogonal frame could be constructed over RealCyclotomics"; fi;
        return result;
    fi;
    templates:=FFSPTAPTemplates3(Length(image)); fp:=FFSPTAPFingerprint(image);
    for t in templates do
        if FFSPTAPFingerprint(t.matrices)=fp then
            frame:=FFSPTAPMatchFrame(image,t.matrices,3);
            if frame<>fail then
                result.family:=t.family; result.n:=t.n; result.frame:=frame;
                result.status:="identified"; return result;
            fi;
        fi;
    od;
    result.reason:="no supported 3D template with a constructible orthogonal frame over RealCyclotomics was found";
    return result;
end);

# IdentifyAnomalyGeometry( input )
# Public status-only wrapper: compile the input and report geometry without
# building a poset or computing any K group.
InstallGlobalFunction(IdentifyAnomalyGeometry,function(input)
    return FFSPTAPIdentify(FFSPTAPInput(input));
end);

# FFSPTAPRegister( aps, A, family, n, frame )
# Direct constructors retain the same physical metadata as the automatic entry.
# Their supplied family/frame remain the caller's geometric convention.
InstallGlobalFunction(FFSPTAPRegister,function(aps,A,family,n,frame)
    local W,mats;
    W:=RealSpaceModule(A); mats:=Set(FFSPTAPMatrices(W));
    SetAnomalyPatternAlgebra(aps,A);
    SetAnomalyPatternGeometry(aps,rec(status:="identified",family:=family,n:=n,
        dimension:=Dimension(W),frame:=frame,groupOrder:=Size(UnderlyingGroup(A)),
        spatialOrder:=Length(mats),kernelOrder:=Size(UnderlyingGroup(A))/Length(mats)));
end);

# AnomalyPatterns( A )
# Select the geometry constructor and pass F through the anomalyFrame option.
# Preserve A and F on the poset for interpretation and later optional refinement.
InstallMethod(AnomalyPatterns,[IsTwistedGroupCliffordAlgebra],function(A)
    local geometry,templates,t,aps;
    geometry:=FFSPTAPIdentify(A);
    if geometry.status<>"identified" then Error(geometry.reason); fi;
    if geometry.dimension=1 then
        aps:=AnomalyPatternsLine(A : anomalyFrame:=geometry.frame);
    elif geometry.dimension=2 and geometry.family="Cn" then
        aps:=AnomalyPatternsPlanarCn(A,geometry.n : anomalyFrame:=geometry.frame);
    elif geometry.dimension=2 then
        aps:=AnomalyPatternsPlanarDn(A,geometry.n : anomalyFrame:=geometry.frame);
    else
        templates:=FFSPTAPTemplates3(geometry.spatialOrder);
        t:=First(templates,x->x.family=geometry.family and x.n=geometry.n);
        if t.n=0 then aps:=t.constructor(A : anomalyFrame:=geometry.frame);
        else aps:=t.constructor(A,t.n : anomalyFrame:=geometry.frame); fi;
    fi;
    if not HasAnomalyPatternGeometry(aps) then SetAnomalyPatternGeometry(aps,geometry); fi;
    if not HasAnomalyPatternAlgebra(aps) then SetAnomalyPatternAlgebra(aps,A); fi;
    return aps;
end);

# AnomalyPatterns( spec )
# The record overload compiles complete symmetry data or a physical template.
InstallMethod(AnomalyPatterns,[IsRecord],input->AnomalyPatterns(FFSPTAPInput(input)));

# FFSPTAPGeneratorCoordinates( K )
# Return nonzero subgroup generators as coordinate lists in the original ambient K group.
InstallGlobalFunction(FFSPTAPGeneratorCoordinates,function(K)
    return Set(List(Filtered(GeneratorsOfAdditiveGroup(K),g->not IsZero(g)),g->List(ExtRepOfObj(g))));
end);

# AnomalyPatternData( input )
# Run the shared closure/legacy/path schedule, with optional resource limits.
# Return canonical-coordinate data and explicit bounds for unresolved patterns.
InstallGlobalFunction(AnomalyPatternData,function(input)
    local aps,A,complete,rows,ap,row,geometry,set,relations;
    if IsAnomalyPatterns(input) then aps:=input; else aps:=AnomalyPatterns(input); fi;
    if not HasAnomalyPatternAlgebra(aps) then
        Error("use an algebra-based anomaly constructor to retain its metadata");
    fi;
    A:=AnomalyPatternAlgebra(aps); complete:=CalculationOfAnomalyPatterns(aps);
    # CalculationOfAnomalyPatterns owns the complete scheduling, so direct
    # callers and this data wrapper use the same closure/path/closure sequence.
    geometry:=AnomalyPatternGeometry(aps); rows:=[];
    set:=ShallowCopy(Set(aps)); Sort(set,function(x,y)
        return Int(Name(x){[2..Length(Name(x))]})<Int(Name(y){[2..Length(Name(y))]}); end);
    for ap in set do
        row:=rec(name:=Name(ap),computed:=HasKGroup(ap));
        if IsBound(geometry.descriptions) then
            row.description:=geometry.descriptions[Position(set,ap)];
        fi;
        if IsBound(geometry.representatives) then
            row.representative:=StructuralCopy(geometry.representatives[Position(set,ap)]);
        fi;
        if HasKGroup(ap) then row.generators:=FFSPTAPGeneratorCoordinates(KGroup(ap));
        else
            if HasLowerBoundKGroup(ap) then row.lowerGenerators:=FFSPTAPGeneratorCoordinates(LowerBoundKGroup(ap)); fi;
            if HasUpperBoundKGroup(ap) then row.upperGenerators:=FFSPTAPGeneratorCoordinates(UpperBoundKGroup(ap)); fi;
        fi;
        Add(rows,row);
    od;
    relations:=Concatenation(List(set,x->List(Set(UpperCovers(aps,x)),y->[Name(x),Name(y)])));
    row:=rec(geometry:=geometry,classification:=ClassificationInfo(A),
        complete:=complete,patterns:=rows,covers:=relations);
    if HasAnomalyMassAudit(aps) then row.massAudit:=AnomalyMassAudit(aps); fi;
    return row;
end);
