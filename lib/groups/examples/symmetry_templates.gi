# Finite symmetry templates. Phases in the existing algebra API are additive.
# Pairing convention: U_g C = chi(g) C U_g, U_(g,c) = U_g C^c.

BindGlobal("FFSPT_ST_Fail", function(message)
    Error(Concatenation("BuildSymmetryInfo: ", message));
end);

BindGlobal("FFSPT_ST_Field", function(record, name, default)
    if IsBound(record.(name)) then return record.(name); fi;
    return default;
end);

BindGlobal("FFSPT_ST_Bit", function(value)
    if value = false or value = 0 then return 0; fi;
    if value = true or value = 1 then return 1; fi;
    if IsMultiplicativeElementWithOne(value) then
        if IsOne(value) then return 0; fi;
        if IsOne(value^2) then return 1; fi;
    fi;
    FFSPT_ST_Fail("antiunitary values must be 0/1, booleans, or elements of Z2");
end);

BindGlobal("FFSPT_ST_Nontrivial",function(value)
    if IsOne(value) then return 0; fi;
    return 1;
end);

BindGlobal("FFSPT_ST_AdditivePhase", function(value)
    if IsQmodZElement(value) then return value; fi;
    if IsRat(value) then return QmodZObj(value); fi;
    return QmodZObj(value);
end);

BindGlobal("FFSPT_ST_LogPhase", function(value)
    local n, k, root, current;
    if not IsCyclotomic(value) or value * ComplexConjugate(value) <> 1 then
        FFSPT_ST_Fail("pairing phases must be exact cyclotomic unit phases");
    fi;
    n := 2 * Conductor(value);
    root := E(n); current := 1;
    for k in [0..n-1] do
        if current = value then return QmodZObj(k/n); fi;
        current := current * root;
    od;
    FFSPT_ST_Fail("a unitary pairing phase is not a root of unity");
end);

BindGlobal("FFSPT_ST_Context", function(G)
    local elements, gens, mult;
    if not IsGroup(G) or not IsFinite(G) then
        FFSPT_ST_Fail("group must be a finite GAP group");
    fi;
    elements := Elements(G); gens := GeneratorsOfGroup(G);
    mult := List(elements, g -> List(elements, h -> Position(elements, g*h)));
    return rec(G:=G, elements:=elements, gens:=gens, mult:=mult,
               identity:=Position(elements,One(G)), size:=Length(elements));
end);

# Generator lists are expanded by a deterministic Cayley traversal. A separate
# all-pairs check below also checks relations not used in the traversal.
BindGlobal("FFSPT_ST_Values", function(ctx, input, identity, compose, label)
    local values, queue, head, i, j, k, g, gen;
    if IsFunction(input) then return List(ctx.elements, input); fi;
    if IsMapping(input) then
        if Source(input) <> ctx.G then
            FFSPT_ST_Fail(Concatenation(label," has a different source group"));
        fi;
        return List(ctx.elements, g -> Image(input,g));
    fi;
    if not IsList(input) or Length(input) <> Length(ctx.gens) then
        FFSPT_ST_Fail(Concatenation(label," must be a function, mapping, or list of generator images"));
    fi;
    values := []; values[ctx.identity] := identity;
    queue := [ctx.identity]; head := 1;
    while head <= Length(queue) do
        i := queue[head]; g := ctx.elements[i]; head := head+1;
        for j in [1..Length(ctx.gens)] do
            gen := ctx.gens[j]; k := Position(ctx.elements,g*gen);
            if not IsBound(values[k]) then
                values[k] := compose(g,gen,values[i],input[j]);
                Add(queue,k);
            elif values[k] <> compose(g,gen,values[i],input[j]) then
                FFSPT_ST_Fail(Concatenation(label," violates a group relation"));
            fi;
        od;
    od;
    return values;
end);

BindGlobal("FFSPT_ST_MatrixDimension", function(ctx, input, fallback, label)
    local sample;
    if IsFunction(input) then sample := input(One(ctx.G));
    elif IsMapping(input) then sample := Image(input,One(ctx.G));
    elif IsList(input) and Length(input)>0 then sample := input[1];
    elif fallback <> fail then return fallback;
    else FFSPT_ST_Fail(Concatenation(label," needs an explicit dimension for an empty generator list")); fi;
    if not IsList(sample) then FFSPT_ST_Fail(Concatenation(label," must return matrices")); fi;
    return Length(sample);
end);

BindGlobal("FFSPT_ST_CheckMatrix", function(m,d,label)
    if not IsList(m) or Length(m)<>d or
       not ForAll(m,row -> IsList(row) and Length(row)=d and ForAll(row,IsCyclotomic)) then
        FFSPT_ST_Fail(Concatenation(label," must be square matrices over exact cyclotomics"));
    fi;
end);

BindGlobal("FFSPT_ST_OrthogonalAction", function(ctx,input,dimension,label)
    local d, values, m, i, j;
    d := FFSPT_ST_MatrixDimension(ctx,input,dimension,label);
    if dimension<>fail and d<>dimension then FFSPT_ST_Fail(Concatenation(label," has a different dimension than specified")); fi;
    values := FFSPT_ST_Values(ctx,input,IdentityMat(d),function(g,h,a,b)
        if d=0 then return []; fi; return a*b;
    end,label);
    for m in values do
        FFSPT_ST_CheckMatrix(m,d,label);
        if not ForAll(Flat(m),x->ComplexConjugate(x)=x) or (d>0 and m*TransposedMat(m)<>IdentityMat(d)) then
            FFSPT_ST_Fail(Concatenation(label," must be real orthogonal matrices"));
        fi;
    od;
    for i in [1..ctx.size] do for j in [1..ctx.size] do
        if d>0 and values[i]*values[j]<>values[ctx.mult[i][j]] then
            FFSPT_ST_Fail(Concatenation(label," is not a group action"));
        fi;
    od; od;
    return values;
end);

# Restrict only the spatial representation. The electron lift is computed from
# the ambient action first, and the abstract group is never replaced by its image.
# Rows of B are an orthonormal basis of the chosen invariant subspace.
BindGlobal("FFSPT_ST_SpatialRestriction", function(matrices,spec)
    local n,d,B,R,A,restricted;
    n:=Length(matrices[1]);
    if IsBound(spec.spatialBasis) then
        B:=spec.spatialBasis;
        if not IsList(B) or not ForAll(B,row->IsList(row) and Length(row)=n and
           ForAll(row,x->IsCyclotomic(x) and ComplexConjugate(x)=x)) then
            FFSPT_ST_Fail("spatialBasis must contain exact real row vectors of the ambient dimension");
        fi;
        d:=Length(B);
        if IsBound(spec.dimension) and spec.dimension<>d then
            FFSPT_ST_Fail("dimension disagrees with the number of spatialBasis vectors");
        fi;
    else
        d:=FFSPT_ST_Field(spec,"dimension",n);
        if d>n then FFSPT_ST_Fail("dimension exceeds the ambient spatial dimension"); fi;
        B:=IdentityMat(n){[1..d]};
    fi;
    if d>n then FFSPT_ST_Fail("spatialBasis exceeds the ambient spatial dimension"); fi;
    if d>0 and B*TransposedMat(B)<>IdentityMat(d) then
        FFSPT_ST_Fail("spatialBasis must be orthonormal");
    fi;
    restricted:=[];
    for R in matrices do
        if d=0 then A:=[];
        else
            A:=B*R*TransposedMat(B);
            if B*R<>A*B then
                FFSPT_ST_Fail("the selected spatial subspace is not invariant under the full input group");
            fi;
        fi;
        Add(restricted,A);
    od;
    return rec(matrices:=restricted,basis:=StructuralCopy(B),dimension:=d,ambientDimension:=n);
end);

BindGlobal("FFSPT_ST_Parity", function(ctx,input)
    local values,i,j;
    if IsMapping(input) then
        if not IsGroupHomomorphism(input) or Source(input)<>ctx.G or Size(Image(input))>2 then
            FFSPT_ST_Fail("antiunitary must be a Z2 group homomorphism on the input group");
        fi;
        values:=List(ctx.elements,g->FFSPT_ST_Nontrivial(Image(input,g)));
    else
        values := FFSPT_ST_Values(ctx,input,0,function(g,h,a,b)
            return (FFSPT_ST_Bit(a)+FFSPT_ST_Bit(b)) mod 2;
        end,"antiunitary");
        values := List(values,FFSPT_ST_Bit);
    fi;
    for i in [1..ctx.size] do for j in [1..ctx.size] do
        if values[ctx.mult[i][j]]<>(values[i]+values[j]) mod 2 then
            FFSPT_ST_Fail("antiunitary is not a group homomorphism");
        fi;
    od; od;
    return values;
end);

BindGlobal("FFSPT_ST_Grading", function(ctx,values)
    local Z2;
    Z2 := GroupOfZ2N(1);
    return GroupHomomorphismByFunction(ctx.G,Z2,function(g)
        if values[Position(ctx.elements,g)]=0 then return One(Z2); fi;
        return GeneratorsOfGroup(Z2)[1];
    end);
end);

BindGlobal("FFSPT_ST_Module", function(ctx,matrices,signature)
    local V,d;
    d := Length(matrices[ctx.identity]);
    if d=0 then V := LeftTrivialGroupAlgebraModule(GroupAlgebra(RealCyclotomics,ctx.G),0);
    else V := LeftGroupAlgebraModuleNC(RealCyclotomics,ctx.G,ctx.gens,
                      List(ctx.gens,g->matrices[Position(ctx.elements,g)])); fi;
    SetOrthogonalBasis(V,Basis(V)); SetSignatureOfMetric(V,signature);
    return V;
end);

BindGlobal("FFSPT_ST_Info", function(ctx,parity,odd,alpha,momentum)
    local s,h,omega,V,denominator,finiteAlpha;
    s := FFSPT_ST_Grading(ctx,parity); h := FFSPT_ST_Grading(ctx,odd);
    # The representation backend constructs a finite extension. Q/Z is only
    # used for arithmetic in the compiler; emit a finite coefficient group.
    denominator:=Lcm(List(Flat(alpha),x->DenominatorRat(ExtRepOfObj(x))));
    finiteAlpha:=List(alpha,row->List(row,x->ZmodnZObj(denominator*ExtRepOfObj(x),denominator)));
    omega := StandardGCochainCached(ctx.G,s,function(g,k)
        return finiteAlpha[Position(ctx.elements,g)][Position(ctx.elements,k)];
    end,2,ZmodnZ(denominator));
    V := FFSPT_ST_Module(ctx,momentum,[0,Length(momentum[ctx.identity])]);
    return rec(G:=ctx.G,s:=s,h:=h,omega:=omega,V:=V);
end);

BindGlobal("FFSPT_ST_PointGroup", function(value)
    local names,aliases,pos,n;
    if not IsString(value) then return value; fi;
    value:=Filtered(value,c->not c in [' ','_','\t','\n','\r']);
    names := ["C1","Ci","C2","Cs","C2h","D2","C2v","D2h",
              "C4","S4","C4h","D4","C4v","D2d","D4h",
              "C3","S6","D3","C3v","D3d","C6","C3h","C6h",
              "D6","C6v","D3h","D6h","T","Th","O","Td","Oh"];
    aliases := ["1","-1","2","m","2/m","222","mm2","mmm",
                "4","-4","4/m","422","4mm","-42m","4/mmm",
                "3","-3","32","3m","-3m","6","-6","6/m",
                "622","6mm","-6m2","6/mmm","23","m-3","432","-43m","m-3m"];
    pos := Position(List(aliases,LowercaseString),LowercaseString(value));
    if pos<>fail then value:=names[pos]; fi;
    pos := Position(List(names,LowercaseString),LowercaseString(value));
    if LowercaseString(value)="c3i" then pos:=17; fi;
    if LowercaseString(value)="s2" then pos:=2; fi;
    if LowercaseString(value)="c1h" then pos:=4; fi;
    if pos=fail then FFSPT_ST_Fail(Concatenation("unknown crystallographic point-group name: ",value)); fi;
    value:=names[pos];
    if value="Ci" then return CrystallinePointGroupSn(2); fi;
    if value="Cs" then return CrystallinePointGroupCnh(1); fi;
    if value="T" then return CrystallinePointGroupT(); fi;
    if value="Th" then return CrystallinePointGroupTh(); fi;
    if value="O" then return CrystallinePointGroupO(); fi;
    if value="Td" then return CrystallinePointGroupTd(); fi;
    if value="Oh" then return CrystallinePointGroupOh(); fi;
    n := Int(value{[2]});
    if value[1]='S' then return CrystallinePointGroupSn(n); fi;
    if value[1]='C' then
        if Length(value)=2 then return CrystallinePointGroupCn(n); fi;
        if value[3]='v' then return CrystallinePointGroupCnv(n); fi;
        return CrystallinePointGroupCnh(n);
    fi;
    if Length(value)=2 then return CrystallinePointGroupDn(n); fi;
    if value[3]='d' then return CrystallinePointGroupDnd(n); fi;
    return CrystallinePointGroupDnh(n);
end);

BindGlobal("FFSPT_ST_AZ", function(name)
    local names,values,pos;
    names:=["A","AIII","AI","BDI","D","DIII","AII","CII","C","CI"];
    values:=[[0,0,0],[0,0,1],[1,0,0],[1,1,0],[0,1,0],[-1,1,0],[-1,0,0],[-1,-1,0],[0,-1,0],[1,-1,0]];
    if not IsString(name) then FFSPT_ST_Fail("azClass must be a tenfold name"); fi;
    pos:=Position(names,UppercaseString(name));
    if pos=fail then FFSPT_ST_Fail("unknown AZ class"); fi;
    return values[pos];
end);

InstallGlobalFunction(ValidateSymmetryInfo,function(info)
    local errors,ctx,required,name,s,h,alpha,i,j,k,zero,V,mats,g,b,d,q,metric,m;
    errors:=[];
    if not IsRecord(info) then return rec(valid:=false,errors:=["symmetry data must be a record"]); fi;
    required:=["G","s","h","omega","V"];
    for name in required do if not IsBound(info.(name)) then Add(errors,Concatenation("missing field ",name)); fi; od;
    if Length(errors)>0 then return rec(valid:=false,errors:=errors); fi;
    if not IsGroup(info.G) or not IsFinite(info.G) then
        return rec(valid:=false,errors:=["G must be finite"]);
    fi;
    ctx:=FFSPT_ST_Context(info.G);
    for name in ["s","h"] do
        if not IsGroupHomomorphism(info.(name)) or Source(info.(name))<>info.G or
           Size(Image(info.(name)))>2 then Add(errors,Concatenation(name," must be a Z2 grading on G")); fi;
    od;
    if Length(errors)>0 then return rec(valid:=false,errors:=errors); fi;
    s:=List(ctx.elements,g->FFSPT_ST_Nontrivial(Image(info.s,g)));
    h:=List(ctx.elements,g->FFSPT_ST_Nontrivial(Image(info.h,g)));
    for i in [1..ctx.size] do for j in [1..ctx.size] do
        if s[ctx.mult[i][j]]<>(s[i]+s[j]) mod 2 or h[ctx.mult[i][j]]<>(h[i]+h[j]) mod 2 then
            Add(errors,"s and h must satisfy their Z2 homomorphism identities"); break;
        fi;
    od; if Length(errors)>0 then break; fi; od;
    if Length(errors)>0 then return rec(valid:=false,errors:=errors); fi;
    if not IsStandardGCochain(info.omega) then
        Add(errors,"omega must be an additive StandardGCochain");
    elif info.omega!.Group<>info.G or info.omega!.Degree<>2 then
        Add(errors,"omega must be a degree-two cochain on G");
    else
        if Source(info.omega!.Grading)<>info.G or ForAny(ctx.elements,g->IsOne(Image(info.omega!.Grading,g))<>IsOne(Image(info.s,g))) then
            Add(errors,"omega uses a different antiunitary grading");
        fi;
        alpha:=List(ctx.elements,g->List(ctx.elements,b->FFSPT_ST_AdditivePhase(info.omega(g,b))));
        zero:=QmodZObj(0);
        if not ForAll([1..ctx.size],i->alpha[ctx.identity][i]=zero and alpha[i][ctx.identity]=zero) then
            Add(errors,"omega is not normalized");
        fi;
        for i in [1..ctx.size] do
            for j in [1..ctx.size] do
                for k in [1..ctx.size] do
                    if alpha[i][j]+alpha[ctx.mult[i][j]][k] <>
                       (-1)^s[i]*alpha[j][k]+alpha[i][ctx.mult[j][k]] then
                        Add(errors,"omega violates the s-twisted cocycle identity");
                        break;
                    fi;
                od;
                if Length(errors)>0 then break; fi;
            od;
            if Length(errors)>0 then break; fi;
        od;
    fi;
    V:=info.V;
    if not IsLeftTwistedGroupAlgebraModule(V) or not HasOrthogonalBasis(V) or not HasSignatureOfMetric(V) then
        Add(errors,"V must be an orthogonal group algebra module with a metric signature");
    elif UnderlyingGroup(ActingAlgebra(V))<>info.G then
        Add(errors,"V has a different acting group");
    else
        d:=Dimension(V); q:=SignatureOfMetric(V);
        if not IsList(q) or Length(q)<>2 or not ForAll(q,x->IsInt(x) and x>=0) or Sum(q)<>d then
            Add(errors,"V metric signature has the wrong dimension");
        elif d>0 then
            metric:=DiagonalMat(Concatenation(List([1..q[1]],i->-1),List([1..q[2]],i->1)));
            mats:=List(ctx.elements,g->MatrixOfAction(OrthogonalBasis(V),
                     TwistedGroupAlgebraElement(ActingAlgebra(V),g)));
            for m in mats do
                if not IsMatrix(m) or DimensionsMat(m)<>[d,d] or
                   not ForAll(Flat(m),x->IsCyclotomic(x) and ComplexConjugate(x)=x) then
                    Add(errors,"V action matrices must be real exact d-by-d matrices"); break;
                fi;
                if TransposedMat(m)*metric*m<>metric then Add(errors,"V action does not preserve its metric"); break; fi;
            od;
            if Length(errors)=0 then
                if mats[ctx.identity]<>IdentityMat(d) then Add(errors,"V identity does not act as the identity"); fi;
                for i in [1..ctx.size] do
                    for j in [1..ctx.size] do
                        if mats[i]*mats[j]<>mats[ctx.mult[i][j]] then
                            Add(errors,"V is not an ordinary group representation"); break;
                        fi;
                    od;
                    if Length(errors)>0 then break; fi;
                od;
            fi;
        fi;
    fi;
    return rec(valid:=Length(errors)=0,errors:=errors);
end);

BindGlobal("FFSPT_ST_RequireValid",function(info)
    local result;
    result:=ValidateSymmetryInfo(info);
    if not result.valid then FFSPT_ST_Fail(JoinStringsWithSeparator(result.errors,"; ")); fi;
    return info;
end);

BindGlobal("FFSPT_ST_Pairing",function(ctx,parity,alpha,pairing)
    local kind,input,d,values,eta,eta0,i,j,m,expected,w,phase,indices,H,phases,
          rawPhases,a0,gauge,zero,chi,chiValues,genInput,name,allowed;
    if not IsRecord(pairing) or not IsBound(pairing.kind) then FFSPT_ST_Fail("pairing needs a kind"); fi;
    kind:=pairing.kind;
    allowed:=["kind"];
    if kind<>"trivial" then Add(allowed,"representation"); fi;
    if kind="order-parameter" then Add(allowed,"vector"); fi;
    for name in RecNames(pairing) do
        if not name in allowed then FFSPT_ST_Fail(Concatenation("unexpected pairing field: ",name)); fi;
    od;
    if kind="trivial" then
        d:=1; values:=List(ctx.elements,g->[[1]]); eta:=[1];
    else
        if not IsBound(pairing.representation) then FFSPT_ST_Fail("pairing needs representation"); fi;
        input:=pairing.representation;
        if kind="character" then
            if IsList(input) and not IsMapping(input) then
                input:=List(input,function(x)
                    if IsCyclotomic(x) then return [[x]]; fi;
                    return x;
                end);
            elif IsMapping(input) then
                if Source(input)<>ctx.G then FFSPT_ST_Fail("pairing representation has a different source group"); fi;
                genInput:=input;
                input:=function(g) local x; x:=Image(genInput,g); if IsCyclotomic(x) then return [[x]]; fi; return x; end;
            elif IsFunction(input) then
                genInput:=input;
                input:=function(g) local x; x:=genInput(g); if IsCyclotomic(x) then return [[x]]; fi; return x; end;
            fi;
            d:=1; eta:=[1];
        elif kind="order-parameter" then
            if not IsBound(pairing.vector) or not IsList(pairing.vector) or
               Length(pairing.vector)=0 or not ForAll(pairing.vector,IsCyclotomic) or
               ForAll(pairing.vector,IsZero) then FFSPT_ST_Fail("pairing vector must be nonzero and exact"); fi;
            eta:=ShallowCopy(pairing.vector); d:=Length(eta);
        else FFSPT_ST_Fail("unknown pairing kind"); fi;
        values:=FFSPT_ST_Values(ctx,input,IdentityMat(d),function(g,h,a,b)
            local x,y;
            x:=Position(ctx.elements,g); y:=Position(ctx.elements,h);
            if parity[x]=1 then b:=ComplexConjugate(b); fi;
            return a*b/AsCyclotomic(2*alpha[x][y]);
        end,"pairing representation");
    fi;
    for m in values do FFSPT_ST_CheckMatrix(m,d,"pairing representation"); od;
    if values[ctx.identity]<>IdentityMat(d) then FFSPT_ST_Fail("pairing representation has a nonidentity value at 1"); fi;
    for i in [1..ctx.size] do for j in [1..ctx.size] do
        m:=values[j]; if parity[i]=1 then m:=ComplexConjugate(m); fi;
        if values[i]*m<>AsCyclotomic(2*alpha[i][j])*values[ctx.mult[i][j]] then
            FFSPT_ST_Fail("pairing representation is incompatible with the electron multiplier (expected alpha^2)");
        fi;
    od; od;
    eta0:=PositionProperty(eta,x->not IsZero(x)); indices:=[]; rawPhases:=[];
    for i in [1..ctx.size] do
        w:=eta; if parity[i]=1 then w:=ComplexConjugate(eta); fi;
        w:=values[i]*w; phase:=w[eta0]/eta[eta0];
        if w=phase*eta then
            if phase*ComplexConjugate(phase)<>1 then FFSPT_ST_Fail("residual pairing eigenvalue is not a unit phase"); fi;
            Add(indices,i); rawPhases[i]:=phase;
        fi;
    od;
    if Length(indices)=ctx.size then H:=ctx.G;
    else H:=Subgroup(ctx.G,List(indices,i->ctx.elements[i])); fi;
    if Size(H)<>Length(indices) then FFSPT_ST_Fail("pairing ray stabilizer is not closed"); fi;
    # Normalize antiunitary phases by a common factor. This is an order-parameter
    # gauge change, not a restriction to roots of unity on input eta.
    a0:=First(indices,i->parity[i]=1); gauge:=1;
    if a0<>fail then gauge:=rawPhases[a0]; fi;
    phases:=[];
    for i in indices do
        phase:=rawPhases[i]; if parity[i]=1 then phase:=phase/gauge; fi;
        phases[i]:=FFSPT_ST_LogPhase(phase);
    od;
    return rec(group:=H,indices:=indices,phases:=phases,rawPhases:=rawPhases,
               antiunitaryGauge:=gauge,kind:=kind,vector:=eta);
end);

InstallGlobalFunction(BuildSymmetryInfo,function(spec)
    local template,system,point,G,ctx,R,S,parity,lift,alpha,spinModule,spinOmega,
          i,j,s,omega,odd,momentum,info,az,kappa,normalInfo,pairing,residual,H,
          full,fullctx,projH,projC,embedH,C,z2,idx,cbit,phi,fullParity,fullOdd,
          fullAlpha,fullMomentum,baseIndex,construction,checkT,t,sourceGroup,
          legacy,normalT,spatialInput,magneticType,P,antiInput,raw,name,allowed,catalogData,spatial,ambientR;
    if not IsRecord(spec) or not IsBound(spec.template) then FFSPT_ST_Fail("spec needs template"); fi;
    allowed:=["template","group","realSpace","spinSpace","lift","system","pairing","omega",
              "dimension","spatialBasis","antiunitary","azClass","particleHoleSquare","timeReversalSquare","data"];
    for name in RecNames(spec) do
        if not name in allowed then FFSPT_ST_Fail(Concatenation("unknown spec field: ",name)); fi;
    od;
    template:=spec.template;
    if template="custom" then
        if ForAny(RecNames(spec),name->not name in ["template","data"]) then
            FFSPT_ST_Fail("custom template accepts only complete data");
        fi;
        if not IsBound(spec.data) then FFSPT_ST_Fail("custom template needs complete data"); fi;
        if IsBound(spec.pairing) then FFSPT_ST_Fail("custom data is already complete; pairing belongs to a normal-state template"); fi;
        raw:=FFSPT_ST_RequireValid(ShallowCopy(spec.data));
        if not IsFinite(Coefficient(raw.omega)) then
            ctx:=FFSPT_ST_Context(raw.G);
            alpha:=List(ctx.elements,g->List(ctx.elements,t->FFSPT_ST_AdditivePhase(raw.omega(g,t))));
            i:=Lcm(List(Flat(alpha),x->DenominatorRat(ExtRepOfObj(x))));
            alpha:=List(alpha,row->List(row,x->ZmodnZObj(i*ExtRepOfObj(x),i)));
            raw.omega:=StandardGCochainCached(raw.G,raw.s,function(g,h)
                return alpha[Position(ctx.elements,g)][Position(ctx.elements,h)];
            end,2,ZmodnZ(i));
        fi;
        return raw;
    fi;
    if not template in ["point","magnetic-point","spin-point"] then FFSPT_ST_Fail("unknown template"); fi;
    if IsBound(spec.dimension) and (not IsInt(spec.dimension) or spec.dimension<0) then
        FFSPT_ST_Fail("dimension must be a nonnegative integer");
    fi;
    if IsBound(spec.data) then FFSPT_ST_Fail("data is only used by the custom template"); fi;
    if template="point" and ForAny(["realSpace","spinSpace","antiunitary"],name->IsBound(spec.(name))) then
        FFSPT_ST_Fail("point template derives its spatial action; use magnetic-point or spin-point for explicit actions");
    fi;
    if template="magnetic-point" and IsBound(spec.spinSpace) then FFSPT_ST_Fail("spinSpace requires the spin-point template"); fi;
    if not IsBound(spec.group) then FFSPT_ST_Fail("template needs group"); fi;
    sourceGroup:=spec.group; catalogData:=fail;
    if template in ["magnetic-point","spin-point"] and (IsString(spec.group) or IsInt(spec.group)) then
        if ForAny(["realSpace","spinSpace","antiunitary"],name->IsBound(spec.(name))) then
            FFSPT_ST_Fail("catalog groups provide their own actions; use an explicit group to override them");
        fi;
        if template="magnetic-point" then catalogData:=MagneticPointGroupData(spec.group);
        else catalogData:=FiniteSpinPointGroupData(spec.group); fi;
        spec:=ShallowCopy(spec);
        spec.group:=catalogData.group; spec.realSpace:=catalogData.realSpace;
        spec.antiunitary:=catalogData.antiunitary;
        if template="spin-point" then spec.spinSpace:=catalogData.spinSpace; fi;
    fi;
    lift:=FFSPT_ST_Field(spec,"lift","spin-half");
    if not lift in ["spinless","spin-half","custom"] then FFSPT_ST_Fail("unknown lift"); fi;
    if lift<>"custom" and IsBound(spec.omega) then FFSPT_ST_Fail("omega requires lift := custom"); fi;
    system:=FFSPT_ST_Field(spec,"system","normal");
    if not system in ["normal","bdg"] then FFSPT_ST_Fail("system must be normal or bdg"); fi;
    az:=fail; if IsBound(spec.azClass) then az:=FFSPT_ST_AZ(spec.azClass); fi;
    checkT:=fail; normalT:=FFSPT_ST_Field(spec,"timeReversalSquare",0);
    if not normalT in [-1,0,1] then FFSPT_ST_Fail("timeReversalSquare must be -1, 0 or 1"); fi;
    kappa:=FFSPT_ST_Field(spec,"particleHoleSquare",1);
    if not kappa in [-1,1] then FFSPT_ST_Fail("particleHoleSquare must be +1 or -1"); fi;
    if system="normal" and IsBound(spec.pairing) then FFSPT_ST_Fail("pairing requires system := bdg"); fi;
    if template="point" then
        point:=FFSPT_ST_PointGroup(spec.group);
        if not IsCrystallinePointGroup(point) then FFSPT_ST_Fail("point template needs a crystallographic point group"); fi;
        if az<>fail then
            if IsBound(spec.timeReversalSquare) and normalT<>az[1] then FFSPT_ST_Fail("timeReversalSquare contradicts azClass"); fi;
            if IsBound(spec.particleHoleSquare) and kappa<>az[2] then FFSPT_ST_Fail("particleHoleSquare contradicts azClass"); fi;
        fi;
        # Preserve all established AZ conventions, including old cocycle sections.
        if az<>fail and not IsBound(spec.system) and not IsBound(spec.pairing) and lift<>"custom" then
            i:=0; if lift="spin-half" then i:=1; fi;
            legacy:=TenfoldSymmetryInfo(point,az,i);
            H:=Kernel(legacy.h);
            legacy.construction:=rec(template:=template,legacyAZ:=spec.azClass,normalGroup:=H,
                residualGroup:=H,residualEmbedding:=IdentityMapping(H),
                physicalEmbedding:=GroupHomomorphismByFunction(H,legacy.G,g->g),pairingPhase:=g->1,
                inputPairingPhase:=g->1,antiunitaryPairingGauge:=1,brokenElements:=[],lift:=lift,
                sourceGroup:=spec.group,normalElements:=Elements(H));
            if HasDirectProductInfo(legacy.G) then
                legacy.construction.realSpace:=List(Elements(H),g->Image(Projection(legacy.G,1),g));
            else legacy.construction.realSpace:=Elements(H); fi;
            if az[1]<>0 then
                legacy.construction.normalTimeReversal:=Image(Embedding(legacy.G,2),GeneratorsOfGroup(GroupOfZ2N(1))[1]);
            fi;
            if az[2]<>0 then
                j:=2; if az[1]<>0 then j:=3; fi;
                legacy.construction.particleHole:=Image(Embedding(legacy.G,j),GeneratorsOfGroup(GroupOfZ2N(1))[1]);
                legacy.construction.particleHoleSquare:=az[2];
            fi;
            # Keep the established electron multiplier and AZ generator sections.
            # Only the momentum Clifford module changes with spatial dimension.
            ctx:=FFSPT_ST_Context(legacy.G);
            if HasDirectProductInfo(legacy.G) then
                R:=List(ctx.elements,g->Image(Projection(legacy.G,1),g));
            else R:=ctx.elements; fi;
            spatial:=FFSPT_ST_SpatialRestriction(R,spec);
            momentum:=List([1..ctx.size],i->
                (-1)^FFSPT_ST_Nontrivial(Image(legacy.s,ctx.elements[i]))*spatial.matrices[i]);
            if IsBound(spec.dimension) or IsBound(spec.spatialBasis) then
                legacy.V:=FFSPT_ST_Module(ctx,momentum,[0,spatial.dimension]);
            fi;
            legacy.construction.ambientRealSpace:=legacy.construction.realSpace;
            legacy.construction.realSpace:=List(Elements(H),g->spatial.matrices[Position(ctx.elements,g)]);
            legacy.construction.dimension:=spatial.dimension;
            legacy.construction.ambientDimension:=spatial.ambientDimension;
            legacy.construction.spatialBasis:=spatial.basis;
            return FFSPT_ST_RequireValid(legacy);
        fi;
        if az<>fail then
            if system="normal" and az[2]<>0 then FFSPT_ST_Fail("a superconducting AZ class needs system := bdg"); fi;
            if system="bdg" then
                if az[2]=0 then FFSPT_ST_Fail("BdG azClass must be a superconducting AZ class"); fi;
                if IsBound(spec.particleHoleSquare) and kappa<>az[2] then FFSPT_ST_Fail("particleHoleSquare contradicts azClass"); fi;
                kappa:=az[2];
            fi;
            if normalT<>0 and normalT<>az[1] then FFSPT_ST_Fail("timeReversalSquare contradicts azClass"); fi;
            normalT:=az[1];
        fi;
        if lift="custom" and (normalT<>0 or (az<>fail and az[3]<>0)) then
            FFSPT_ST_Fail("custom lifts with additional AZ generators require an explicit magnetic-point group");
        fi;
        if normalT<>0 or (az<>fail and az[3]<>0) then
            i:=0; if lift="spin-half" then i:=1; fi;
            j:=0; if az<>fail then j:=az[3]; fi;
            normalInfo:=TenfoldSymmetryInfo(point,[normalT,0,j],i);
            G:=normalInfo.G; ctx:=FFSPT_ST_Context(G);
            R:=List(ctx.elements,g->Image(Projection(G,1),g));
            parity:=List(ctx.elements,g->FFSPT_ST_Nontrivial(Image(normalInfo.s,g)));
            alpha:=List(ctx.elements,g->List(ctx.elements,t->FFSPT_ST_AdditivePhase(normalInfo.omega(g,t))));
            odd:=List(ctx.elements,g->FFSPT_ST_Nontrivial(Image(normalInfo.h,g)));
            if normalT<>0 then
                t:=Image(Embedding(G,2),GeneratorsOfGroup(GroupOfZ2N(1))[1]);
                if az<>fail then checkT:=t; fi;
            fi;
        else
            G:=point; ctx:=FFSPT_ST_Context(G); R:=ShallowCopy(ctx.elements);
            parity:=List(ctx.elements,g->0); odd:=ShallowCopy(parity);
        fi;
    else
        if az<>fail or normalT<>0 then FFSPT_ST_Fail("for magnetic/spin templates include internal T in the input group explicitly"); fi;
        G:=spec.group; ctx:=FFSPT_ST_Context(G);
        if not IsBound(spec.realSpace) then FFSPT_ST_Fail("template needs realSpace"); fi;
        i:=FFSPT_ST_MatrixDimension(ctx,spec.realSpace,FFSPT_ST_Field(spec,"dimension",fail),"realSpace");
        R:=FFSPT_ST_OrthogonalAction(ctx,spec.realSpace,i,"realSpace");
        if template="spin-point" then
            if not IsBound(spec.spinSpace) then FFSPT_ST_Fail("spin-point needs spinSpace"); fi;
            S:=FFSPT_ST_OrthogonalAction(ctx,spec.spinSpace,3,"spinSpace");
            if Length(S[ctx.identity])<>3 then FFSPT_ST_Fail("spinSpace must be three dimensional"); fi;
            parity:=List(S,m->(1-DeterminantMat(m))/2);
            if IsBound(spec.antiunitary) and FFSPT_ST_Parity(ctx,spec.antiunitary)<>parity then
                FFSPT_ST_Fail("antiunitary disagrees with det(spinSpace)");
            fi;
        else
            if not IsBound(spec.antiunitary) then FFSPT_ST_Fail("magnetic-point needs antiunitary"); fi;
            parity:=FFSPT_ST_Parity(ctx,spec.antiunitary);
        fi;
        odd:=List(ctx.elements,g->0);
    fi;
    if system="normal" and IsBound(spec.particleHoleSquare) then FFSPT_ST_Fail("particleHoleSquare requires BdG symmetry"); fi;
    if not IsBound(alpha) then
        if lift="custom" then
            if not IsBound(spec.omega) then FFSPT_ST_Fail("custom lift needs additive omega"); fi;
            omega:=spec.omega;
            if not IsStandardGCochain(omega) or omega!.Group<>ctx.G or omega!.Degree<>2 then
                FFSPT_ST_Fail("custom omega must be a degree-two StandardGCochain on the input group");
            fi;
            if Source(omega!.Grading)<>ctx.G or ForAny([1..ctx.size],i->
                FFSPT_ST_Nontrivial(Image(omega!.Grading,ctx.elements[i]))<>parity[i]) then
                FFSPT_ST_Fail("custom omega uses a different antiunitary grading");
            fi;
            alpha:=List(ctx.elements,g->List(ctx.elements,t->FFSPT_ST_AdditivePhase(omega(g,t))));
        elif lift="spinless" then
            alpha:=List(ctx.elements,g->List(ctx.elements,t->QmodZObj(0)));
        else
            if template="spin-point" then
                S:=List([1..ctx.size],i->(-1)^parity[i]*S[i]);
                spinModule:=FFSPT_ST_Module(ctx,S,[3,0]);
            else spinModule:=FFSPT_ST_Module(ctx,R,[Length(R[ctx.identity]),0]); fi;
            spinOmega:=Fermionic2CocycleCached(spinModule);
            alpha:=List([1..ctx.size],i->List([1..ctx.size],j->
                FFSPT_ST_AdditivePhase(spinOmega(ctx.elements[i],ctx.elements[j]))+QmodZObj(parity[i]*parity[j]/2)));
        fi;
    fi;
    ambientR:=R;
    spatial:=FFSPT_ST_SpatialRestriction(R,spec);
    R:=spatial.matrices;
    momentum:=List([1..ctx.size],i->(-1)^parity[i]*R[i]);
    info:=FFSPT_ST_Info(ctx,parity,odd,alpha,momentum);
    FFSPT_ST_RequireValid(info);
    construction:=rec(template:=template,normalGroup:=G,realSpace:=R,lift:=lift,
                      sourceGroup:=sourceGroup,normalElements:=ctx.elements,
                      ambientRealSpace:=ambientR,dimension:=spatial.dimension,
                      ambientDimension:=spatial.ambientDimension,spatialBasis:=spatial.basis);
    if catalogData<>fail then construction.catalog:=catalogData.catalog; fi;
    if IsBound(t) then construction.normalTimeReversal:=t; fi;
    if system="normal" then
        construction.residualGroup:=G; construction.residualEmbedding:=IdentityMapping(G);
        construction.physicalEmbedding:=IdentityMapping(G); construction.pairingPhase:=g->1;
        info.construction:=construction; return info;
    fi;
    if not IsBound(spec.pairing) then FFSPT_ST_Fail("system := bdg requires an explicit pairing"); fi;
    if ForAny(odd,x->x<>0) then FFSPT_ST_Fail("pairing needs a normal-state group with h=0"); fi;
    residual:=FFSPT_ST_Pairing(ctx,parity,alpha,spec.pairing); H:=residual.group;
    if checkT<>fail and not checkT in H then FFSPT_ST_Fail("pairing breaks the time reversal required by azClass"); fi;
    z2:=GroupOfZ2N(1); full:=DirectProduct(H,z2); fullctx:=FFSPT_ST_Context(full);
    projH:=Projection(full,1); projC:=Projection(full,2); embedH:=Embedding(full,1);
    C:=Image(Embedding(full,2),GeneratorsOfGroup(z2)[1]);
    baseIndex:=List(fullctx.elements,g->Position(ctx.elements,Image(projH,g)));
    cbit:=List(fullctx.elements,g->FFSPT_ST_Nontrivial(Image(projC,g)));
    fullParity:=List([1..fullctx.size],i->(parity[baseIndex[i]]+cbit[i]) mod 2);
    fullOdd:=ShallowCopy(cbit);
    fullMomentum:=List([1..fullctx.size],i->(-1)^fullParity[i]*R[baseIndex[i]]);
    j:=0; if kappa=-1 then j:=1/2; fi;
    fullAlpha:=List([1..fullctx.size],i->List([1..fullctx.size],k->
        alpha[baseIndex[i]][baseIndex[k]]-cbit[i]*(-1)^parity[baseIndex[i]]*residual.phases[baseIndex[k]]+
        QmodZObj(cbit[i]*cbit[k]*j)));
    info:=FFSPT_ST_Info(fullctx,fullParity,fullOdd,fullAlpha,fullMomentum);
    construction.residualGroup:=H;
    construction.residualEmbedding:=GroupHomomorphismByFunction(H,G,g->g);
    construction.physicalEmbedding:=embedH; construction.particleHole:=C;
    construction.particleHoleSquare:=kappa;
    construction.pairingPhase:=g->AsCyclotomic(residual.phases[Position(ctx.elements,g)]);
    construction.inputPairingPhase:=g->residual.rawPhases[Position(ctx.elements,g)];
    construction.antiunitaryPairingGauge:=residual.antiunitaryGauge;
    construction.brokenElements:=Filtered(ctx.elements,g->not g in H);
    info.construction:=construction;
    return FFSPT_ST_RequireValid(info);
end);
