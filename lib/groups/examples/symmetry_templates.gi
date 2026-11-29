# Finite symmetry templates. Phases in the existing algebra API are additive.
# Pairing convention: U_g C = chi(g) C U_g, U_(g,c) = U_g C^c.

# FFSPTSTFail( message )
# Raise a template error with a consistent public-entry prefix.
InstallGlobalFunction(FFSPTSTFail, function(message)
    Error(Concatenation("BuildSymmetryInfo: ", message));
end);

# FFSPTSTField( record, name, default )
# Return a named field when bound; otherwise return the supplied default.
InstallGlobalFunction(FFSPTSTField, function(record, name, default)
    if IsBound(record.(name)) then return record.(name); fi;
    return default;
end);

# FFSPTSTBit( value )
# Convert an input boolean, 0/1, or multiplicative Z2 element to an integer bit.
# Multiplicative identity means zero; homomorphism identities are checked later.
InstallGlobalFunction(FFSPTSTBit, function(value)
    if value = false or value = 0 then return 0; fi;
    if value = true or value = 1 then return 1; fi;
    if IsMultiplicativeElementWithOne(value) then
        if IsOne(value) then return 0; fi;
        if IsOne(value^2) then return 1; fi;
    fi;
    FFSPTSTFail("antiunitary values must be 0/1, booleans, or elements of Z2");
end);

# FFSPTSTNontrivial( value )
# Read a bit from an already validated multiplicative Z2 grading value.
InstallGlobalFunction(FFSPTSTNontrivial, function(value)
    if IsOne(value) then return 0; fi;
    return 1;
end);

# FFSPTSTAdditivePhase( value )
# Convert an additive cocycle coefficient to Q/Z for intermediate arithmetic.
# A rational input is a phase fraction, not a multiplicative complex phase.
InstallGlobalFunction(FFSPTSTAdditivePhase, function(value)
    if IsQmodZElement(value) then return value; fi;
    if IsRat(value) then return QmodZObj(value); fi;
    return QmodZObj(value);
end);

# FFSPTSTLogPhase( value )
# Return the additive Q/Z logarithm of an exact root of unity. Reject a unit
# cyclotomic number which is not a root of unity; no numerical logarithm is used.
InstallGlobalFunction(FFSPTSTLogPhase, function(value)
    local n, k, root, current;
    if not IsCyclotomic(value) or value * ComplexConjugate(value) <> 1 then
        FFSPTSTFail("pairing phases must be exact cyclotomic unit phases");
    fi;
    n := 2 * Conductor(value);
    root := E(n); current := 1;
    for k in [0..n-1] do
        if current = value then return QmodZObj(k/n); fi;
        current := current * root;
    od;
    FFSPTSTFail("a unitary pairing phase is not a root of unity");
end);

# FFSPTSTContext( G )
# Return the element/generator order, multiplication indices and identity index
# used by every dense table. G must be finite; its spatial image is not substituted.
InstallGlobalFunction(FFSPTSTContext, function(G)
    local elements, gens, mult;
    if not IsGroup(G) or not IsFinite(G) then
        FFSPTSTFail("group must be a finite GAP group");
    fi;
    elements := Elements(G); gens := GeneratorsOfGroup(G);
    mult := List(elements, g -> List(elements, h -> Position(elements, g*h)));
    return rec(G:=G, elements:=elements, gens:=gens, mult:=mult,
               identity:=Position(elements,One(G)), size:=Length(elements));
end);

# Generator lists are expanded by a deterministic Cayley traversal. A separate
# all-pairs check below also checks relations not used in the traversal.
# FFSPTSTValues( ctx, input, identity, compose, label )
# Expand a function, group mapping, or generator-image list to ctx.elements order.
# compose(g,h,a,b) supplies the ordinary or semilinear multiplication rule.
InstallGlobalFunction(FFSPTSTValues, function(ctx, input, identity, compose, label)
    local values, queue, head, i, j, k, g, gen;
    if IsFunction(input) then return List(ctx.elements, input); fi;
    if IsMapping(input) then
        if Source(input) <> ctx.G then
            FFSPTSTFail(Concatenation(label," has a different source group"));
        fi;
        return List(ctx.elements, g -> Image(input,g));
    fi;
    if not IsList(input) or Length(input) <> Length(ctx.gens) then
        FFSPTSTFail(Concatenation(label," must be a function, mapping, or list of generator images"));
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
                FFSPTSTFail(Concatenation(label," violates a group relation"));
            fi;
        od;
    od;
    return values;
end);

# FFSPTSTMatrixDimension( ctx, input, fallback, label )
# Determine matrix size from an identity/generator image. Empty generator input
# needs the explicit fallback; subsequent checks validate every matrix.
InstallGlobalFunction(FFSPTSTMatrixDimension, function(ctx, input, fallback, label)
    local sample;
    if IsFunction(input) then sample := input(One(ctx.G));
    elif IsMapping(input) then sample := Image(input,One(ctx.G));
    elif IsList(input) and Length(input)>0 then sample := input[1];
    elif fallback <> fail then return fallback;
    else FFSPTSTFail(Concatenation(label," needs an explicit dimension for an empty generator list")); fi;
    if not IsList(sample) then FFSPTSTFail(Concatenation(label," must return matrices")); fi;
    return Length(sample);
end);

# FFSPTSTCheckMatrix( m, d, label )
# Require an exact d-by-d cyclotomic matrix; allow [] for the zero-dimensional case.
InstallGlobalFunction(FFSPTSTCheckMatrix, function(m,d,label)
    if not IsList(m) or Length(m)<>d or
       not ForAll(m,row -> IsList(row) and Length(row)=d and ForAll(row,IsCyclotomic)) then
        FFSPTSTFail(Concatenation(label," must be square matrices over exact cyclotomics"));
    fi;
end);

# FFSPTSTOrthogonalAction( ctx, input, dimension, label )
# Return real orthogonal matrices in ctx.elements order after checking dimensions
# and all products. dimension=fail lets the matrix input determine the size.
InstallGlobalFunction(FFSPTSTOrthogonalAction, function(ctx,input,dimension,label)
    local d, values, m, i, j;
    d := FFSPTSTMatrixDimension(ctx,input,dimension,label);
    if dimension<>fail and d<>dimension then FFSPTSTFail(Concatenation(label," has a different dimension than specified")); fi;
    values := FFSPTSTValues(ctx,input,IdentityMat(d),function(g,h,a,b)
        if d=0 then return []; fi; return a*b;
    end,label);
    for m in values do
        FFSPTSTCheckMatrix(m,d,label);
        if not ForAll(Flat(m),x->ComplexConjugate(x)=x) or (d>0 and m*TransposedMat(m)<>IdentityMat(d)) then
            FFSPTSTFail(Concatenation(label," must be real orthogonal matrices"));
        fi;
    od;
    for i in [1..ctx.size] do for j in [1..ctx.size] do
        if d>0 and values[i]*values[j]<>values[ctx.mult[i][j]] then
            FFSPTSTFail(Concatenation(label," is not a group action"));
        fi;
    od; od;
    return values;
end);

# Restrict only the spatial representation. The electron lift is computed from
# the ambient action first, and the abstract group is never replaced by its image.
# Rows of B are an orthonormal basis of the chosen invariant subspace.
# FFSPTSTSpatialRestriction( matrices, spec )
# Return matrices, basis, dimension and ambientDimension for the selected invariant
# subspace. With row basis B, use A=B*R*B^t and check B*R=A*B for every operation.
InstallGlobalFunction(FFSPTSTSpatialRestriction, function(matrices,spec)
    local n,d,B,R,A,restricted;
    n:=Length(matrices[1]);
    if IsBound(spec.spatialBasis) then
        B:=spec.spatialBasis;
        if not IsList(B) or not ForAll(B,row->IsList(row) and Length(row)=n and
           ForAll(row,x->IsCyclotomic(x) and ComplexConjugate(x)=x)) then
            FFSPTSTFail("spatialBasis must contain exact real row vectors of the ambient dimension");
        fi;
        d:=Length(B);
        if IsBound(spec.dimension) and spec.dimension<>d then
            FFSPTSTFail("dimension disagrees with the number of spatialBasis vectors");
        fi;
    else
        d:=FFSPTSTField(spec,"dimension",n);
        if d>n then FFSPTSTFail("dimension exceeds the ambient spatial dimension"); fi;
        B:=IdentityMat(n){[1..d]};
    fi;
    if d>n then FFSPTSTFail("spatialBasis exceeds the ambient spatial dimension"); fi;
    if d>0 and B*TransposedMat(B)<>IdentityMat(d) then
        FFSPTSTFail("spatialBasis must be orthonormal");
    fi;
    restricted:=[];
    for R in matrices do
        if d=0 then A:=[];
        else
            A:=B*R*TransposedMat(B);
            if B*R<>A*B then
                FFSPTSTFail("the selected spatial subspace is not invariant under the full input group");
            fi;
        fi;
        Add(restricted,A);
    od;
    return rec(matrices:=restricted,basis:=StructuralCopy(B),dimension:=d,ambientDimension:=n);
end);

# FFSPTSTParity( ctx, input )
# Expand and validate the antiunitary homomorphism, returning integer bits in
# ctx.elements order. Invalid generator relations or all-pairs products raise.
InstallGlobalFunction(FFSPTSTParity, function(ctx,input)
    local values,i,j;
    if IsMapping(input) then
        if not IsGroupHomomorphism(input) or Source(input)<>ctx.G or Size(Image(input))>2 then
            FFSPTSTFail("antiunitary must be a Z2 group homomorphism on the input group");
        fi;
        values:=List(ctx.elements,g->FFSPTSTNontrivial(Image(input,g)));
    else
        values := FFSPTSTValues(ctx,input,0,function(g,h,a,b)
            return (FFSPTSTBit(a)+FFSPTSTBit(b)) mod 2;
        end,"antiunitary");
        values := List(values,FFSPTSTBit);
    fi;
    for i in [1..ctx.size] do for j in [1..ctx.size] do
        if values[ctx.mult[i][j]]<>(values[i]+values[j]) mod 2 then
            FFSPTSTFail("antiunitary is not a group homomorphism");
        fi;
    od; od;
    return values;
end);

# FFSPTSTGrading( ctx, values )
# Turn a checked integer-bit table into the package's multiplicative Z2 mapping.
InstallGlobalFunction(FFSPTSTGrading, function(ctx,values)
    local Z2;
    Z2 := GroupOfZ2N(1);
    return GroupHomomorphismByFunction(ctx.G,Z2,function(g)
        if values[Position(ctx.elements,g)]=0 then return One(Z2); fi;
        return GeneratorsOfGroup(Z2)[1];
    end);
end);

# FFSPTSTModule( ctx, matrices, signature )
# Build the exact real group module with the supplied ordered orthogonal basis
# and metric signature [negative,positive], including a zero-dimensional module.
InstallGlobalFunction(FFSPTSTModule, function(ctx,matrices,signature)
    local V,d;
    d := Length(matrices[ctx.identity]);
    if d=0 then V := LeftTrivialGroupAlgebraModule(GroupAlgebra(RealCyclotomics,ctx.G),0);
    else V := LeftGroupAlgebraModuleNC(RealCyclotomics,ctx.G,ctx.gens,
                      List(ctx.gens,g->matrices[Position(ctx.elements,g)])); fi;
    SetOrthogonalBasis(V,Basis(V)); SetSignatureOfMetric(V,signature);
    return V;
end);

# FFSPTSTInfo( ctx, parity, odd, alpha, momentum )
# Assemble G,s,h,omega,V from checked tables. alpha is additive Q/Z and momentum
# is the Clifford action; emit omega in the finite cyclic group of its denominators.
InstallGlobalFunction(FFSPTSTInfo, function(ctx,parity,odd,alpha,momentum)
    local s,h,omega,V,denominator,finiteAlpha;
    s := FFSPTSTGrading(ctx,parity); h := FFSPTSTGrading(ctx,odd);
    # The representation backend constructs a finite extension. Q/Z is only
    # used for arithmetic in the compiler; emit a finite coefficient group.
    denominator:=Lcm(List(Flat(alpha),x->DenominatorRat(ExtRepOfObj(x))));
    finiteAlpha:=List(alpha,row->List(row,x->ZmodnZObj(denominator*ExtRepOfObj(x),denominator)));
    omega := StandardGCochainCached(ctx.G,s,function(g,k)
        return finiteAlpha[Position(ctx.elements,g)][Position(ctx.elements,k)];
    end,2,ZmodnZ(denominator));
    V := FFSPTSTModule(ctx,momentum,[0,Length(momentum[ctx.identity])]);
    return rec(G:=ctx.G,s:=s,h:=h,omega:=omega,V:=V);
end);

# FFSPTSTPointGroup( value )
# Resolve a supported ordinary crystallographic name/alias to its standard matrix
# group. Non-string input is passed back for the public builder to validate.
InstallGlobalFunction(FFSPTSTPointGroup, function(value)
    local names,n;
    if not IsString(value) then return value; fi;
    names:=FFSPTSTPointNames(value,3);
    if names=fail then FFSPTSTFail(Concatenation("unknown crystallographic point-group name: ",value)); fi;
    value:=names.schoenflies;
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

# FFSPTSTAZ( name )
# Return the established [T^2,C^2,chiral] tenfold preset; zero means an absent
# T or C. The ordinary-point compatibility path preserves the old conventions.
InstallGlobalFunction(FFSPTSTAZ, function(name)
    local names,values,pos;
    names:=["A","AIII","AI","BDI","D","DIII","AII","CII","C","CI"];
    values:=[[0,0,0],[0,0,1],[1,0,0],[1,1,0],[0,1,0],[-1,1,0],[-1,0,0],[-1,-1,0],[0,-1,0],[1,-1,0]];
    if not IsString(name) then FFSPTSTFail("azClass must be a tenfold name"); fi;
    pos:=Position(names,UppercaseString(name));
    if pos=fail then FFSPTSTFail("unknown AZ class"); fi;
    return values[pos];
end);

# ValidateSymmetryInfo( info )
# Return valid/errors after full finite-group checks. The cocycle uses s for
# conjugation, while the metric on V uses its declared negative/positive order.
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
    ctx:=FFSPTSTContext(info.G);
    for name in ["s","h"] do
        if not IsGroupHomomorphism(info.(name)) or Source(info.(name))<>info.G or
           Size(Image(info.(name)))>2 then Add(errors,Concatenation(name," must be a Z2 grading on G")); fi;
    od;
    if Length(errors)>0 then return rec(valid:=false,errors:=errors); fi;
    s:=List(ctx.elements,g->FFSPTSTNontrivial(Image(info.s,g)));
    h:=List(ctx.elements,g->FFSPTSTNontrivial(Image(info.h,g)));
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
        alpha:=List(ctx.elements,g->List(ctx.elements,b->FFSPTSTAdditivePhase(info.omega(g,b))));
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

# FFSPTSTRequireValid( info )
# Return the same record after validation, or raise the collected diagnostics.
InstallGlobalFunction(FFSPTSTRequireValid, function(info)
    local result;
    result:=ValidateSymmetryInfo(info);
    if not result.valid then FFSPTSTFail(JoinStringsWithSeparator(result.errors,"; ")); fi;
    return info;
end);

# FFSPTSTPairing( ctx, parity, alpha, pairing )
# Return the order-parameter ray stabilizer H, its element indices and pairing
# phases. Validate D_g conjugate^s(g)(D_h)=exp(2*pi*i*2*alpha(g,h))*D_(gh).
# Keep raw eigenphases as metadata and use a common antiunitary gauge for the
# additive phases consumed by the BdG cocycle. Broken operations are excluded.
InstallGlobalFunction(FFSPTSTPairing, function(ctx,parity,alpha,pairing)
    local kind,input,d,values,eta,eta0,i,j,m,expected,w,phase,indices,H,phases,
          rawPhases,a0,gauge,zero,chi,chiValues,genInput,name,allowed;
    if not IsRecord(pairing) or not IsBound(pairing.kind) then FFSPTSTFail("pairing needs a kind"); fi;
    kind:=pairing.kind;
    allowed:=["kind"];
    if kind<>"trivial" then Add(allowed,"representation"); fi;
    if kind="order-parameter" then Add(allowed,"vector"); fi;
    for name in RecNames(pairing) do
        if not name in allowed then FFSPTSTFail(Concatenation("unexpected pairing field: ",name)); fi;
    od;
    if kind="trivial" then
        d:=1; values:=List(ctx.elements,g->[[1]]); eta:=[1];
    else
        if not IsBound(pairing.representation) then FFSPTSTFail("pairing needs representation"); fi;
        input:=pairing.representation;
        if kind="character" then
            if IsList(input) and not IsMapping(input) then
                input:=List(input,function(x)
                    if IsCyclotomic(x) then return [[x]]; fi;
                    return x;
                end);
            elif IsMapping(input) then
                if Source(input)<>ctx.G then FFSPTSTFail("pairing representation has a different source group"); fi;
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
               ForAll(pairing.vector,IsZero) then FFSPTSTFail("pairing vector must be nonzero and exact"); fi;
            eta:=ShallowCopy(pairing.vector); d:=Length(eta);
        else FFSPTSTFail("unknown pairing kind"); fi;
        values:=FFSPTSTValues(ctx,input,IdentityMat(d),function(g,h,a,b)
            local x,y;
            x:=Position(ctx.elements,g); y:=Position(ctx.elements,h);
            if parity[x]=1 then b:=ComplexConjugate(b); fi;
            return a*b/AsCyclotomic(2*alpha[x][y]);
        end,"pairing representation");
    fi;
    for m in values do FFSPTSTCheckMatrix(m,d,"pairing representation"); od;
    if values[ctx.identity]<>IdentityMat(d) then FFSPTSTFail("pairing representation has a nonidentity value at 1"); fi;
    for i in [1..ctx.size] do for j in [1..ctx.size] do
        m:=values[j]; if parity[i]=1 then m:=ComplexConjugate(m); fi;
        if values[i]*m<>AsCyclotomic(2*alpha[i][j])*values[ctx.mult[i][j]] then
            FFSPTSTFail("pairing representation is incompatible with the electron multiplier (expected alpha^2)");
        fi;
    od; od;
    # A symmetry survives precisely when its semilinear action preserves the
    # chosen ray: D_g conjugate^s(g)(eta)=chi(g)*eta with |chi(g)|=1.
    eta0:=PositionProperty(eta,x->not IsZero(x)); indices:=[]; rawPhases:=[];
    for i in [1..ctx.size] do
        w:=eta; if parity[i]=1 then w:=ComplexConjugate(eta); fi;
        w:=values[i]*w; phase:=w[eta0]/eta[eta0];
        if w=phase*eta then
            if phase*ComplexConjugate(phase)<>1 then FFSPTSTFail("residual pairing eigenvalue is not a unit phase"); fi;
            Add(indices,i); rawPhases[i]:=phase;
        fi;
    od;
    if Length(indices)=ctx.size then H:=ctx.G;
    else H:=Subgroup(ctx.G,List(indices,i->ctx.elements[i])); fi;
    if Size(H)<>Length(indices) then FFSPTSTFail("pairing ray stabilizer is not closed"); fi;
    # Normalize antiunitary phases by a common factor. This is an order-parameter
    # gauge change, not a restriction to roots of unity on input eta.
    a0:=First(indices,i->parity[i]=1); gauge:=1;
    if a0<>fail then gauge:=rawPhases[a0]; fi;
    phases:=[];
    for i in indices do
        phase:=rawPhases[i]; if parity[i]=1 then phase:=phase/gauge; fi;
        phases[i]:=FFSPTSTLogPhase(phase);
    od;
    return rec(group:=H,indices:=indices,phases:=phases,rawPhases:=rawPhases,
               antiunitaryGauge:=gauge,kind:=kind,vector:=eta);
end);

# BuildSymmetryInfo( spec )
# Compile physical template -> normal-state data -> optional pairing stabilizer
# -> BdG data. Return the standard algebra record and construction metadata;
# no classification is computed here. The public declaration lists the inputs.
InstallGlobalFunction(BuildSymmetryInfo,function(spec)
    local template,system,point,G,ctx,R,S,parity,lift,alpha,spinModule,spinOmega,
          i,j,s,omega,odd,momentum,info,az,kappa,normalInfo,pairing,residual,H,
          full,fullctx,projH,projC,embedH,C,z2,idx,cbit,phi,fullParity,fullOdd,
          fullAlpha,fullMomentum,baseIndex,construction,checkT,t,sourceGroup,
          legacy,normalT,spatialInput,magneticType,P,antiInput,raw,name,allowed,catalogData,spatial,ambientR;
    if not IsRecord(spec) or not IsBound(spec.template) then FFSPTSTFail("spec needs template"); fi;
    allowed:=["template","group","realSpace","spinSpace","lift","system","pairing","omega",
              "dimension","spatialBasis","catalogDimension","antiunitary","azClass","particleHoleSquare","timeReversalSquare","data"];
    for name in RecNames(spec) do
        if not name in allowed then FFSPTSTFail(Concatenation("unknown spec field: ",name)); fi;
    od;
    template:=spec.template;
    if template="custom" then
        if ForAny(RecNames(spec),name->not name in ["template","data"]) then
            FFSPTSTFail("custom template accepts only complete data");
        fi;
        if not IsBound(spec.data) then FFSPTSTFail("custom template needs complete data"); fi;
        if IsBound(spec.pairing) then FFSPTSTFail("custom data is already complete; pairing belongs to a normal-state template"); fi;
        raw:=FFSPTSTRequireValid(ShallowCopy(spec.data));
        if not IsFinite(Coefficient(raw.omega)) then
            ctx:=FFSPTSTContext(raw.G);
            alpha:=List(ctx.elements,g->List(ctx.elements,t->FFSPTSTAdditivePhase(raw.omega(g,t))));
            i:=Lcm(List(Flat(alpha),x->DenominatorRat(ExtRepOfObj(x))));
            alpha:=List(alpha,row->List(row,x->ZmodnZObj(i*ExtRepOfObj(x),i)));
            raw.omega:=StandardGCochainCached(raw.G,raw.s,function(g,h)
                return alpha[Position(ctx.elements,g)][Position(ctx.elements,h)];
            end,2,ZmodnZ(i));
        fi;
        return raw;
    fi;
    if not template in ["point","magnetic-point","spin-point"] then FFSPTSTFail("unknown template"); fi;
    if IsBound(spec.dimension) and (not IsInt(spec.dimension) or spec.dimension<0) then
        FFSPTSTFail("dimension must be a nonnegative integer");
    fi;
    if IsBound(spec.data) then FFSPTSTFail("data is only used by the custom template"); fi;
    if template="point" and ForAny(["realSpace","spinSpace","antiunitary"],name->IsBound(spec.(name))) then
        FFSPTSTFail("point template derives its spatial action; use magnetic-point or spin-point for explicit actions");
    fi;
    if template="magnetic-point" and IsBound(spec.spinSpace) then FFSPTSTFail("spinSpace requires the spin-point template"); fi;
    if not IsBound(spec.group) then FFSPTSTFail("template needs group"); fi;
    if IsBound(spec.catalogDimension) then
        if not IsInt(spec.catalogDimension) or not spec.catalogDimension in [1,2,3] then
            FFSPTSTFail("catalogDimension must be 1, 2, or 3");
        fi;
        if not IsString(spec.group) and not IsInt(spec.group) then
            FFSPTSTFail("catalogDimension selects named catalog inputs; use dimension for explicit groups");
        fi;
    fi;
    # Resolve catalog IDs to the full operation group before any spatial
    # restriction; spin-only and antiunitary elements must remain distinguishable.
    sourceGroup:=spec.group; catalogData:=fail;
    if template in ["magnetic-point","spin-point"] and (IsString(spec.group) or IsInt(spec.group)) then
        if ForAny(["realSpace","spinSpace","antiunitary"],name->IsBound(spec.(name))) then
            FFSPTSTFail("catalog groups provide their own actions; use an explicit group to override them");
        fi;
        if template="magnetic-point" then
            catalogData:=MagneticPointGroupData(spec.group,FFSPTSTField(spec,"catalogDimension",3));
        elif IsBound(spec.catalogDimension) then
            catalogData:=FiniteSpinPointGroupData(spec.group,spec.catalogDimension);
        else catalogData:=FiniteSpinPointGroupData(spec.group); fi;
        spec:=ShallowCopy(spec);
        spec.group:=catalogData.group; spec.realSpace:=catalogData.realSpace;
        spec.antiunitary:=catalogData.antiunitary;
        if template="spin-point" then spec.spinSpace:=catalogData.spinSpace; fi;
        if IsBound(catalogData.ambientRealSpace) then
            if IsBound(spec.spatialBasis) then
                FFSPTSTFail("the spin embedding ID already fixes spatialBasis; use an untagged parent ID for a custom basis");
            fi;
            if IsBound(spec.dimension) and spec.dimension<>catalogData.catalog.dimension then
                FFSPTSTFail("dimension disagrees with the spin embedding ID");
            fi;
            spec.realSpace:=catalogData.ambientRealSpace;
            spec.spatialBasis:=catalogData.spatialBasis;
            spec.dimension:=catalogData.catalog.dimension;
        fi;
    fi;
    lift:=FFSPTSTField(spec,"lift","spin-half");
    if not lift in ["spinless","spin-half","custom"] then FFSPTSTFail("unknown lift"); fi;
    if lift<>"custom" and IsBound(spec.omega) then FFSPTSTFail("omega requires lift := custom"); fi;
    system:=FFSPTSTField(spec,"system","normal");
    if not system in ["normal","bdg"] then FFSPTSTFail("system must be normal or bdg"); fi;
    az:=fail; if IsBound(spec.azClass) then az:=FFSPTSTAZ(spec.azClass); fi;
    checkT:=fail; normalT:=FFSPTSTField(spec,"timeReversalSquare",0);
    if not normalT in [-1,0,1] then FFSPTSTFail("timeReversalSquare must be -1, 0 or 1"); fi;
    kappa:=FFSPTSTField(spec,"particleHoleSquare",1);
    if not kappa in [-1,1] then FFSPTSTFail("particleHoleSquare must be +1 or -1"); fi;
    if system="normal" and IsBound(spec.pairing) then FFSPTSTFail("pairing requires system := bdg"); fi;
    if template="point" then
        if IsBound(spec.catalogDimension) then
            catalogData:=PointGroupData(spec.group,spec.catalogDimension);
            point:=catalogData.group;
        elif IsString(spec.group) then
            catalogData:=PointGroupData(spec.group);
            point:=catalogData.group;
        else point:=FFSPTSTPointGroup(spec.group); fi;
        if not IsCrystallinePointGroup(point) then FFSPTSTFail("point template needs a crystallographic point group"); fi;
        if az<>fail then
            if IsBound(spec.timeReversalSquare) and normalT<>az[1] then FFSPTSTFail("timeReversalSquare contradicts azClass"); fi;
            if IsBound(spec.particleHoleSquare) and kappa<>az[2] then FFSPTSTFail("particleHoleSquare contradicts azClass"); fi;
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
            ctx:=FFSPTSTContext(legacy.G);
            if HasDirectProductInfo(legacy.G) then
                R:=List(ctx.elements,g->Image(Projection(legacy.G,1),g));
            else R:=ctx.elements; fi;
            spatial:=FFSPTSTSpatialRestriction(R,spec);
            momentum:=List([1..ctx.size],i->
                (-1)^FFSPTSTNontrivial(Image(legacy.s,ctx.elements[i]))*spatial.matrices[i]);
            if IsBound(spec.dimension) or IsBound(spec.spatialBasis) then
                legacy.V:=FFSPTSTModule(ctx,momentum,[0,spatial.dimension]);
            fi;
            legacy.construction.ambientRealSpace:=legacy.construction.realSpace;
            legacy.construction.realSpace:=List(Elements(H),g->spatial.matrices[Position(ctx.elements,g)]);
            legacy.construction.dimension:=spatial.dimension;
            legacy.construction.ambientDimension:=spatial.ambientDimension;
            legacy.construction.spatialBasis:=spatial.basis;
            if catalogData<>fail then legacy.construction.catalog:=catalogData.catalog; fi;
            return FFSPTSTRequireValid(legacy);
        fi;
        if az<>fail then
            if system="normal" and az[2]<>0 then FFSPTSTFail("a superconducting AZ class needs system := bdg"); fi;
            if system="bdg" then
                if az[2]=0 then FFSPTSTFail("BdG azClass must be a superconducting AZ class"); fi;
                if IsBound(spec.particleHoleSquare) and kappa<>az[2] then FFSPTSTFail("particleHoleSquare contradicts azClass"); fi;
                kappa:=az[2];
            fi;
            if normalT<>0 and normalT<>az[1] then FFSPTSTFail("timeReversalSquare contradicts azClass"); fi;
            normalT:=az[1];
        fi;
        if lift="custom" and (normalT<>0 or (az<>fail and az[3]<>0)) then
            FFSPTSTFail("custom lifts with additional AZ generators require an explicit magnetic-point group");
        fi;
        if normalT<>0 or (az<>fail and az[3]<>0) then
            i:=0; if lift="spin-half" then i:=1; fi;
            j:=0; if az<>fail then j:=az[3]; fi;
            normalInfo:=TenfoldSymmetryInfo(point,[normalT,0,j],i);
            G:=normalInfo.G; ctx:=FFSPTSTContext(G);
            R:=List(ctx.elements,g->Image(Projection(G,1),g));
            parity:=List(ctx.elements,g->FFSPTSTNontrivial(Image(normalInfo.s,g)));
            alpha:=List(ctx.elements,g->List(ctx.elements,t->FFSPTSTAdditivePhase(normalInfo.omega(g,t))));
            odd:=List(ctx.elements,g->FFSPTSTNontrivial(Image(normalInfo.h,g)));
            if normalT<>0 then
                t:=Image(Embedding(G,2),GeneratorsOfGroup(GroupOfZ2N(1))[1]);
                if az<>fail then checkT:=t; fi;
            fi;
        else
            G:=point; ctx:=FFSPTSTContext(G); R:=ShallowCopy(ctx.elements);
            parity:=List(ctx.elements,g->0); odd:=ShallowCopy(parity);
        fi;
    else
        if az<>fail or normalT<>0 then FFSPTSTFail("for magnetic/spin templates include internal T in the input group explicitly"); fi;
        G:=spec.group; ctx:=FFSPTSTContext(G);
        if not IsBound(spec.realSpace) then FFSPTSTFail("template needs realSpace"); fi;
        i:=FFSPTSTMatrixDimension(ctx,spec.realSpace,FFSPTSTField(spec,"dimension",fail),"realSpace");
        R:=FFSPTSTOrthogonalAction(ctx,spec.realSpace,i,"realSpace");
        if template="spin-point" then
            if not IsBound(spec.spinSpace) then FFSPTSTFail("spin-point needs spinSpace"); fi;
            S:=FFSPTSTOrthogonalAction(ctx,spec.spinSpace,3,"spinSpace");
            if Length(S[ctx.identity])<>3 then FFSPTSTFail("spinSpace must be three dimensional"); fi;
            parity:=List(S,m->(1-DeterminantMat(m))/2);
            if IsBound(spec.antiunitary) and FFSPTSTParity(ctx,spec.antiunitary)<>parity then
                FFSPTSTFail("antiunitary disagrees with det(spinSpace)");
            fi;
        else
            if not IsBound(spec.antiunitary) then FFSPTSTFail("magnetic-point needs antiunitary"); fi;
            parity:=FFSPTSTParity(ctx,spec.antiunitary);
        fi;
        odd:=List(ctx.elements,g->0);
    fi;
    if system="normal" and IsBound(spec.particleHoleSquare) then FFSPTSTFail("particleHoleSquare requires BdG symmetry"); fi;
    # Choose the electron multiplier before reducing spatial dimension.
    # For spin-point input, (-1)^s S removes the time-reversal sign from the
    # magnetic-moment action; the extra half phase records the antiunitary lift.
    if not IsBound(alpha) then
        if lift="custom" then
            if not IsBound(spec.omega) then FFSPTSTFail("custom lift needs additive omega"); fi;
            omega:=spec.omega;
            if not IsStandardGCochain(omega) or omega!.Group<>ctx.G or omega!.Degree<>2 then
                FFSPTSTFail("custom omega must be a degree-two StandardGCochain on the input group");
            fi;
            if Source(omega!.Grading)<>ctx.G or ForAny([1..ctx.size],i->
                FFSPTSTNontrivial(Image(omega!.Grading,ctx.elements[i]))<>parity[i]) then
                FFSPTSTFail("custom omega uses a different antiunitary grading");
            fi;
            alpha:=List(ctx.elements,g->List(ctx.elements,t->FFSPTSTAdditivePhase(omega(g,t))));
        elif lift="spinless" then
            alpha:=List(ctx.elements,g->List(ctx.elements,t->QmodZObj(0)));
        else
            if template="spin-point" then
                S:=List([1..ctx.size],i->(-1)^parity[i]*S[i]);
                spinModule:=FFSPTSTModule(ctx,S,[3,0]);
            else spinModule:=FFSPTSTModule(ctx,R,[Length(R[ctx.identity]),0]); fi;
            spinOmega:=Fermionic2CocycleCached(spinModule);
            alpha:=List([1..ctx.size],i->List([1..ctx.size],j->
                FFSPTSTAdditivePhase(spinOmega(ctx.elements[i],ctx.elements[j]))+QmodZObj(parity[i]*parity[j]/2)));
        fi;
    fi;
    # The algebra stores momentum/Clifford action V=(-1)^s R. Restrict only R
    # to the requested invariant subspace, retaining the ambient electron lift.
    ambientR:=R;
    spatial:=FFSPTSTSpatialRestriction(R,spec);
    R:=spatial.matrices;
    momentum:=List([1..ctx.size],i->(-1)^parity[i]*R[i]);
    info:=FFSPTSTInfo(ctx,parity,odd,alpha,momentum);
    FFSPTSTRequireValid(info);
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
    if not IsBound(spec.pairing) then FFSPTSTFail("system := bdg requires an explicit pairing"); fi;
    if ForAny(odd,x->x<>0) then FFSPTSTFail("pairing needs a normal-state group with h=0"); fi;
    residual:=FFSPTSTPairing(ctx,parity,alpha,spec.pairing); H:=residual.group;
    if checkT<>fail and not checkT in H then FFSPTSTFail("pairing breaks the time reversal required by azClass"); fi;
    # Add intrinsic particle-hole C after taking the pairing ray stabilizer.
    # Abstractly this is H x Z2; C^2 and its commutation with U_g live in omega.
    z2:=GroupOfZ2N(1); full:=DirectProduct(H,z2); fullctx:=FFSPTSTContext(full);
    projH:=Projection(full,1); projC:=Projection(full,2); embedH:=Embedding(full,1);
    C:=Image(Embedding(full,2),GeneratorsOfGroup(z2)[1]);
    baseIndex:=List(fullctx.elements,g->Position(ctx.elements,Image(projH,g)));
    cbit:=List(fullctx.elements,g->FFSPTSTNontrivial(Image(projC,g)));
    fullParity:=List([1..fullctx.size],i->(parity[baseIndex[i]]+cbit[i]) mod 2);
    fullOdd:=ShallowCopy(cbit);
    fullMomentum:=List([1..fullctx.size],i->(-1)^fullParity[i]*R[baseIndex[i]]);
    j:=0; if kappa=-1 then j:=1/2; fi;
    # For the section U_(g,c)=U_g C^c and U_g C=chi(g) C U_g, the additive
    # multiplier is alpha(g,h)-c*(-1)^s(g)*phi(h)+c*d*epsilon.
    # Here chi=exp(2*pi*i*phi), and epsilon is 0 or 1/2 according to C^2.
    fullAlpha:=List([1..fullctx.size],i->List([1..fullctx.size],k->
        alpha[baseIndex[i]][baseIndex[k]]-cbit[i]*(-1)^parity[baseIndex[i]]*residual.phases[baseIndex[k]]+
        QmodZObj(cbit[i]*cbit[k]*j)));
    info:=FFSPTSTInfo(fullctx,fullParity,fullOdd,fullAlpha,fullMomentum);
    construction.residualGroup:=H;
    construction.residualEmbedding:=GroupHomomorphismByFunction(H,G,g->g);
    construction.physicalEmbedding:=embedH; construction.particleHole:=C;
    construction.particleHoleSquare:=kappa;
    construction.pairingPhase:=g->AsCyclotomic(residual.phases[Position(ctx.elements,g)]);
    construction.inputPairingPhase:=g->residual.rawPhases[Position(ctx.elements,g)];
    construction.antiunitaryPairingGauge:=residual.antiunitaryGauge;
    construction.brokenElements:=Filtered(ctx.elements,g->not g in H);
    info.construction:=construction;
    return FFSPTSTRequireValid(info);
end);
