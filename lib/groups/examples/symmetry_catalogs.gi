# Offline magnetic and finite spin point-group catalogs.
# The regular permutation action keeps operations with equal spatial parts
# distinct. In particular, pure spin and time-reversal operations survive.

MakeImmutable(FFSPT_ST_MAGNETIC_CATALOG);
MakeImmutable(FFSPT_ST_SPIN_CATALOG);
MakeImmutable(FFSPT_ST_SPIN_CONTINUOUS_IDS);

BindGlobal("FFSPT_ST_CatalogKey",function(name)
    return LowercaseString(Filtered(name,c->not c in [' ','\t','\n','\r']));
end);

BindGlobal("FFSPT_ST_CatalogMetadata",function(entry)
    local result,name;
    result:=rec();
    for name in RecNames(entry) do
        if not name in ["generators","operations"] then
            result.(name):=StructuralCopy(entry.(name));
        fi;
    od;
    return result;
end);

BindGlobal("FFSPT_ST_CatalogBlock",function(R,S)
    local n,m,result,i,j;
    n:=Length(R); m:=Length(S); result:=NullMat(n+m,n+m);
    for i in [1..n] do for j in [1..n] do result[i][j]:=R[i][j]; od; od;
    for i in [1..m] do for j in [1..m] do result[n+i][n+j]:=S[i][j]; od; od;
    return result;
end);

BindGlobal("FFSPT_ST_CatalogGroup",function(entry,spin)
    local matrices,gen,d,ops,head,product,perms,G,data,expected,selected;
    matrices:=[]; d:=4; if spin then d:=6; fi;
    for gen in entry.generators do
        FFSPT_ST_CheckMatrix(gen.realSpace,3,"catalog real-space operation");
        if gen.realSpace*TransposedMat(gen.realSpace)<>IdentityMat(3) or
           not ForAll(Flat(gen.realSpace),x->ComplexConjugate(x)=x) then
            FFSPT_ST_Fail("catalog contains a nonorthogonal spatial operation");
        fi;
        if spin then
            FFSPT_ST_CheckMatrix(gen.spinSpace,3,"catalog spin-space operation");
            if gen.spinSpace*TransposedMat(gen.spinSpace)<>IdentityMat(3) or
               not ForAll(Flat(gen.spinSpace),x->ComplexConjugate(x)=x) then
                FFSPT_ST_Fail("catalog contains a nonorthogonal spin operation");
            fi;
            Add(matrices,FFSPT_ST_CatalogBlock(gen.realSpace,gen.spinSpace));
        else
            if not gen.antiunitary in [0,1] then FFSPT_ST_Fail("invalid catalog time-reversal bit"); fi;
            Add(matrices,FFSPT_ST_CatalogBlock(gen.realSpace,[[(-1)^gen.antiunitary]]));
        fi;
    od;
    expected:=entry.order;
    if not IsPosInt(expected) then FFSPT_ST_Fail("catalog order must be a positive integer"); fi;
    ops:=[IdentityMat(d)]; head:=1;
    while head<=Length(ops) do
        for gen in matrices do
            product:=ops[head]*gen;
            if not product in ops then
                Add(ops,product);
                if Length(ops)>expected then FFSPT_ST_Fail("catalog generators exceed the published group order"); fi;
            fi;
        od;
        head:=head+1;
    od;
    if Length(ops)<>expected then FFSPT_ST_Fail("catalog generators do not reach the published group order"); fi;
    perms:=List(matrices,m->PermList(List(ops,x->Position(ops,x*m))));
    # Stable generator order makes list-valued pairing inputs reproducible.
    G:=Group(()); selected:=[];
    for gen in perms do
        if not gen in G then Add(selected,gen); G:=Group(selected); fi;
    od;
    if Size(G)<>expected then FFSPT_ST_Fail("catalog regular action has an inconsistent order"); fi;
    MakeImmutable(ops);
    data:=rec(group:=G,realSpace:=g->List([1..3],i->ops[1^g][i]{[1..3]}),
              catalog:=FFSPT_ST_CatalogMetadata(entry),sourceGenerators:=perms);
    if spin then
        data.spinSpace:=g->List([4..6],i->ops[1^g][i]{[4..6]});
        data.antiunitary:=g->(1-DeterminantMat(data.spinSpace(g)))/2;
    else data.antiunitary:=g->(1-ops[1^g][4][4])/2; fi;
    return data;
end);

InstallGlobalFunction(MagneticPointGroupNames,function()
    return List(FFSPT_ST_MAGNETIC_CATALOG,e->ShallowCopy(e.name));
end);

InstallGlobalFunction(MagneticPointGroupData,function(name)
    local candidates,key,entry;
    if IsInt(name) then
        candidates:=Filtered(FFSPT_ST_MAGNETIC_CATALOG,e->e.number=name);
    elif IsString(name) then
        key:=FFSPT_ST_CatalogKey(name);
        candidates:=Filtered(FFSPT_ST_MAGNETIC_CATALOG,e->
            FFSPT_ST_CatalogKey(e.name)=key or (IsBound(e.bns) and e.bns=key));
    else FFSPT_ST_Fail("magnetic catalog key must be a Hermann-Mauguin symbol, BNS identifier, or catalog index"); fi;
    if Length(candidates)<>1 then FFSPT_ST_Fail("unknown or ambiguous magnetic point group; use MagneticPointGroupNames()"); fi;
    entry:=candidates[1];
    return FFSPT_ST_CatalogGroup(entry,false);
end);

InstallGlobalFunction(FiniteSpinPointGroupCatalog,function()
    return List(FFSPT_ST_SPIN_CATALOG,FFSPT_ST_CatalogMetadata);
end);

InstallGlobalFunction(FiniteSpinPointGroupData,function(id)
    local candidates,key;
    if IsInt(id) then
        candidates:=Filtered(FFSPT_ST_SPIN_CATALOG,e->e.type="non" and IsBound(e.litvin) and e.litvin=id);
    elif IsString(id) then
        key:=FFSPT_ST_CatalogKey(id);
        if key in List(FFSPT_ST_SPIN_CONTINUOUS_IDS,FFSPT_ST_CatalogKey) then
            FFSPT_ST_Fail("this collinear spin point group has continuous spin-only symmetry and is not a finite input");
        fi;
        candidates:=Filtered(FFSPT_ST_SPIN_CATALOG,e->FFSPT_ST_CatalogKey(e.id)=key);
    else FFSPT_ST_Fail("spin catalog key must be a Bilbao identifier or a Litvin integer"); fi;
    if Length(candidates)<>1 then
        FFSPT_ST_Fail("unknown, ambiguous, or continuous spin point group; use FiniteSpinPointGroupCatalog()");
    fi;
    return FFSPT_ST_CatalogGroup(candidates[1],true);
end);
