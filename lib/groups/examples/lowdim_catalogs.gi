# Native one- and two-dimensional point-group catalog helpers.
# The data describe faithful spatial point groups; magnetic gray groups retain
# the independent antiunitary operation even when its spatial matrix is identity.
MakeImmutable(FFSPTSTLowDimPointCatalogData);
MakeImmutable(FFSPTSTLowDimMagneticCatalogData);

# FFSPTSTLowDimEntry( entries, name, dimension )
# Resolve a local number or exact normalized symbol within one dimension.
# The aliases do not identify rotated coordinate settings.
InstallGlobalFunction(FFSPTSTLowDimEntry, function(entries,name,dimension)
    local candidates,key;
    if not dimension in [1,2] then
        FFSPTSTFail("native low-dimensional catalogs require dimension 1 or 2");
    fi;
    if IsInt(name) then
        candidates:=Filtered(entries,e->e.dimension=dimension and e.number=name);
    elif IsString(name) then
        key:=FFSPTSTCatalogKey(name);
        candidates:=Filtered(entries,e->e.dimension=dimension and
            (FFSPTSTCatalogKey(e.name)=key or
             ForAny(e.aliases,a->FFSPTSTCatalogKey(a)=key)));
    else
        FFSPTSTFail("a native point-group key must be a symbol or local catalog index");
    fi;
    if Length(candidates)<>1 then
        FFSPTSTFail("unknown native point-group symbol or local index in this dimension");
    fi;
    return candidates[1];
end);

InstallGlobalFunction(FFSPTSTLowDimPointEntry, function(name,dimension)
    local names;
    names:=FFSPTSTPointNames(name,dimension);
    if names=fail then FFSPTSTFail("unknown native point-group symbol or local index in this dimension"); fi;
    return FFSPTSTLowDimEntry(FFSPTSTLowDimPointCatalogData,names.hermannMauguin,dimension);
end);

InstallGlobalFunction(FFSPTSTLowDimMagneticEntry, function(name,dimension)
    return FFSPTSTLowDimEntry(FFSPTSTLowDimMagneticCatalogData,name,dimension);
end);

# FFSPTSTLowDimPointGroup( entry )
# Construct the actual d-by-d matrix group, not a restricted 3D matrix group.
InstallGlobalFunction(FFSPTSTLowDimPointGroup, function(entry)
    local matrices,labels,G,names,metadata;
    matrices:=List(entry.generators,g->StructuralCopy(g.realSpace));
    labels:=List(entry.generators,g->ShallowCopy(g.name));
    if IsEmpty(matrices) then
        matrices:=[IdentityMat(entry.dimension)]; labels:=["e"];
    fi;
    names:=FFSPTSTPointNames(entry.name,entry.dimension);
    G:=CrystallinePointGroupOp(matrices,labels,names.schoenflies);
    if Size(G)<>entry.order then
        FFSPTSTFail("native point-group generators have the wrong order");
    fi;
    metadata:=FFSPTSTCatalogMetadata(entry);
    G!.FFSPTSTLowDimCatalog:=FFSPTSTAddPointNames(metadata,names);
    return G;
end);
