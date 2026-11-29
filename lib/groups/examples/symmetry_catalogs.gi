# Offline magnetic and finite spin point-group catalogs.
# The regular permutation action keeps operations with equal spatial parts
# distinct. In particular, pure spin and time-reversal operations survive.

MakeImmutable(FFSPTSTMagneticCatalogData);
MakeImmutable(FFSPTSTSpinCatalogData);
MakeImmutable(FFSPTSTSpinContinuousIds);

# FFSPTSTCatalogKey( name )
# Normalize case and whitespace for a catalog string key.
InstallGlobalFunction(FFSPTSTCatalogKey, function(name)
    return LowercaseString(Filtered(name,c->not c in [' ','\t','\n','\r']));
end);

# FFSPTSTCatalogMetadata( entry )
# Return independent copies of descriptive fields, excluding generator/operation tables.
InstallGlobalFunction(FFSPTSTCatalogMetadata, function(entry)
    local result,name;
    result:=rec();
    for name in RecNames(entry) do
        if not name in ["generators","operations"] then
            result.(name):=StructuralCopy(entry.(name));
        fi;
    od;
    # A spin-group ID encodes more than its spatial parent. Provide both
    # ordinary labels for that ambient 3D parent without renaming the group.
    if IsBound(entry.parent) and IsBound(entry.spinParent) then
        result.spatialParent:=FFSPTSTPointNames(entry.parent,3);
        if result.spatialParent=fail then
            FFSPTSTFail("invalid spatial parent in the finite spin catalog");
        fi;
    fi;
    return result;
end);

# FFSPTSTCatalogBlock( R, S )
# Return diag(R,S), retaining both operation labels during finite group closure.
InstallGlobalFunction(FFSPTSTCatalogBlock, function(R,S)
    local n,m,result,i,j;
    n:=Length(R); m:=Length(S); result:=NullMat(n+m,n+m);
    for i in [1..n] do for j in [1..n] do result[i][j]:=R[i][j]; od; od;
    for i in [1..m] do for j in [1..m] do result[n+i][n+j]:=S[i][j]; od; od;
    return result;
end);

# FFSPTSTCatalogGroup( entry, spin )
# Reconstruct the finite operation group as a faithful regular permutation action.
# For magnetic entries retain (R,antiunitary); for spin entries retain (R,S).
# Return action callbacks and metadata, checking the closure against entry.order.
InstallGlobalFunction(FFSPTSTCatalogGroup, function(entry,spin)
    local matrices,gen,d,n,ops,head,product,perms,G,data,expected,selected;
    n:=FFSPTSTField(entry,"dimension",3);
    if not n in [1,2,3] then FFSPTSTFail("catalog dimension must be 1, 2, or 3"); fi;
    matrices:=[]; d:=n+1; if spin then d:=n+3; fi;
    for gen in entry.generators do
        FFSPTSTCheckMatrix(gen.realSpace,n,"catalog real-space operation");
        if gen.realSpace*TransposedMat(gen.realSpace)<>IdentityMat(n) or
           not ForAll(Flat(gen.realSpace),x->ComplexConjugate(x)=x) then
            FFSPTSTFail("catalog contains a nonorthogonal spatial operation");
        fi;
        if spin then
            FFSPTSTCheckMatrix(gen.spinSpace,3,"catalog spin-space operation");
            if gen.spinSpace*TransposedMat(gen.spinSpace)<>IdentityMat(3) or
               not ForAll(Flat(gen.spinSpace),x->ComplexConjugate(x)=x) then
                FFSPTSTFail("catalog contains a nonorthogonal spin operation");
            fi;
            Add(matrices,FFSPTSTCatalogBlock(gen.realSpace,gen.spinSpace));
        else
            if not gen.antiunitary in [0,1] then FFSPTSTFail("invalid catalog time-reversal bit"); fi;
            Add(matrices,FFSPTSTCatalogBlock(gen.realSpace,[[(-1)^gen.antiunitary]]));
        fi;
    od;
    expected:=entry.order;
    if not IsPosInt(expected) then FFSPTSTFail("catalog order must be a positive integer"); fi;
    ops:=[IdentityMat(d)]; head:=1;
    while head<=Length(ops) do
        for gen in matrices do
            product:=ops[head]*gen;
            if not product in ops then
                Add(ops,product);
                if Length(ops)>expected then FFSPTSTFail("catalog generators exceed the published group order"); fi;
            fi;
        od;
        head:=head+1;
    od;
    if Length(ops)<>expected then FFSPTSTFail("catalog generators do not reach the published group order"); fi;
    perms:=List(matrices,m->PermList(List(ops,x->Position(ops,x*m))));
    # Stable generator order makes list-valued pairing inputs reproducible.
    G:=Group(()); selected:=[];
    for gen in perms do
        if not gen in G then Add(selected,gen); G:=Group(selected); fi;
    od;
    if Size(G)<>expected then FFSPTSTFail("catalog regular action has an inconsistent order"); fi;
    MakeImmutable(ops);
    data:=rec(group:=G,realSpace:=g->List([1..n],i->ops[1^g][i]{[1..n]}),
              catalog:=FFSPTSTCatalogMetadata(entry),sourceGenerators:=perms);
    if spin then
        data.spinSpace:=g->List([n+1..n+3],i->ops[1^g][i]{[n+1..n+3]});
        data.antiunitary:=g->(1-DeterminantMat(data.spinSpace(g)))/2;
    else data.antiunitary:=g->(1-ops[1^g][n+1][n+1])/2; fi;
    return data;
end);

# Public catalog functions accept an optional spatial catalog dimension.
# Defaults remain the original three-dimensional catalogs. A catalog dimension
# selects the source table, whereas BuildSymmetryInfo.dimension restricts its action.
InstallGlobalFunction(FFSPTSTCatalogDimension, function(d)
    if not IsInt(d) or not d in [1,2,3] then
        FFSPTSTFail("catalog dimension must be 1, 2, or 3");
    fi;
    return d;
end);

InstallGlobalFunction(PointGroupNames,function(arg)
    local d,notation,key,table;
    if Length(arg)>1 then FFSPTSTFail("PointGroupNames accepts at most one dimension"); fi;
    d:=3; if Length(arg)=1 then d:=FFSPTSTCatalogDimension(arg[1]); fi;
    table:=FFSPTSTPointNameTable(d);
    notation:=ValueOption("notation");
    if notation=fail then
        if d<3 then notation:="Hermann-Mauguin"; else notation:="Schoenflies"; fi;
    fi;
    if not IsString(notation) then FFSPTSTFail("notation must be Hermann-Mauguin or Schoenflies"); fi;
    key:=LowercaseString(Filtered(notation,c->not c in [' ','_','-']));
    if key in ["hermannmauguin","hm"] then
        return List(table,r->ShallowCopy(r.hermannMauguin));
    elif key in ["schoenflies","sch"] then
        return List(table,r->ShallowCopy(r.schoenflies));
    fi;
    FFSPTSTFail("notation must be Hermann-Mauguin or Schoenflies");
end);

InstallGlobalFunction(PointGroupData,function(arg)
    local name,d,entry,G,metadata,names;
    if not Length(arg) in [1,2] then FFSPTSTFail("PointGroupData needs name and optional dimension"); fi;
    name:=arg[1]; d:=3;
    if Length(arg)=2 then d:=FFSPTSTCatalogDimension(arg[2]); fi;
    names:=FFSPTSTPointNames(name,d);
    if names=fail then
        if d<3 then FFSPTSTFail("unknown native point-group symbol or local index in this dimension"); fi;
        FFSPTSTFail("unknown ordinary point-group name or local index in this dimension");
    fi;
    if d<3 then
        entry:=ValueGlobal("FFSPTSTLowDimPointEntry")(names.hermannMauguin,d);
        G:=ValueGlobal("FFSPTSTLowDimPointGroup")(entry);
        metadata:=FFSPTSTCatalogMetadata(entry);
    else
        G:=FFSPTSTPointGroup(names.schoenflies);
        metadata:=rec(kind:="point",name:=names.schoenflies,dimension:=3,
                      order:=Size(G),scope:="crystallographic-point");
    fi;
    FFSPTSTAddPointNames(metadata,names);
    return rec(group:=G,realSpace:=g->g,antiunitary:=g->0,
               sourceGenerators:=ShallowCopy(GeneratorsOfGroup(G)),catalog:=metadata);
end);

InstallGlobalFunction(MagneticPointGroupNames,function(arg)
    local d;
    if Length(arg)>1 then FFSPTSTFail("MagneticPointGroupNames accepts at most one dimension"); fi;
    d:=3; if Length(arg)=1 then d:=FFSPTSTCatalogDimension(arg[1]); fi;
    if d<3 then
        return List(Filtered(FFSPTSTLowDimMagneticCatalogData,e->e.dimension=d),e->ShallowCopy(e.name));
    fi;
    return List(FFSPTSTMagneticCatalogData,e->ShallowCopy(e.name));
end);

InstallGlobalFunction(MagneticPointGroupData,function(arg)
    local name,d,candidates,key,entry;
    if not Length(arg) in [1,2] then FFSPTSTFail("MagneticPointGroupData needs name and optional dimension"); fi;
    name:=arg[1]; d:=3;
    if Length(arg)=2 then d:=FFSPTSTCatalogDimension(arg[2]); fi;
    if d<3 then
        entry:=ValueGlobal("FFSPTSTLowDimMagneticEntry")(name,d);
        return FFSPTSTCatalogGroup(entry,false);
    fi;
    if IsInt(name) then
        candidates:=Filtered(FFSPTSTMagneticCatalogData,e->e.number=name);
    elif IsString(name) then
        key:=FFSPTSTCatalogKey(name);
        candidates:=Filtered(FFSPTSTMagneticCatalogData,e->
            FFSPTSTCatalogKey(e.name)=key or (IsBound(e.bns) and e.bns=key));
    else FFSPTSTFail("magnetic catalog key must be a Hermann-Mauguin symbol, BNS identifier, or catalog index"); fi;
    if Length(candidates)<>1 then FFSPTSTFail("unknown or ambiguous magnetic point group; use MagneticPointGroupNames()"); fi;
    return FFSPTSTCatalogGroup(candidates[1],false);
end);

InstallGlobalFunction(FiniteSpinPointGroupCatalog,function(arg)
    local d;
    if Length(arg)>1 then FFSPTSTFail("FiniteSpinPointGroupCatalog accepts at most one dimension"); fi;
    d:=3; if Length(arg)=1 then d:=FFSPTSTCatalogDimension(arg[1]); fi;
    if d<3 then return ValueGlobal("FFSPTSTRestrictedSpinCatalog")(d); fi;
    return List(FFSPTSTSpinCatalogData,FFSPTSTCatalogMetadata);
end);

InstallGlobalFunction(FiniteSpinPointGroupData,function(arg)
    local id,d,candidates,key;
    if not Length(arg) in [1,2] then FFSPTSTFail("FiniteSpinPointGroupData needs an ID and optional dimension"); fi;
    id:=arg[1]; d:=fail;
    if Length(arg)=2 then d:=FFSPTSTCatalogDimension(arg[2]); fi;
    if IsString(id) and Position(id,'@')<>fail then
        return ValueGlobal("FFSPTSTRestrictedSpinData")(id,d);
    fi;
    if d<>fail and d<3 then
        FFSPTSTFail("low-dimensional spin inputs need an embedding ID from FiniteSpinPointGroupCatalog(d), for example parentID@xy");
    fi;
    if IsInt(id) then
        candidates:=Filtered(FFSPTSTSpinCatalogData,e->e.type="non" and IsBound(e.litvin) and e.litvin=id);
    elif IsString(id) then
        key:=FFSPTSTCatalogKey(id);
        if key in List(FFSPTSTSpinContinuousIds,FFSPTSTCatalogKey) then
            FFSPTSTFail("this collinear spin point group has continuous spin-only symmetry and is not a finite input");
        fi;
        candidates:=Filtered(FFSPTSTSpinCatalogData,e->FFSPTSTCatalogKey(e.id)=key);
    else FFSPTSTFail("spin catalog key must be a Bilbao identifier or a Litvin integer"); fi;
    if Length(candidates)<>1 then
        FFSPTSTFail("unknown, ambiguous, or continuous spin point group; use FiniteSpinPointGroupCatalog()");
    fi;
    return FFSPTSTCatalogGroup(candidates[1],true);
end);
