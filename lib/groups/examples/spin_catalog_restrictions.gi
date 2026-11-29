# Named coordinate restrictions of the finite three-dimensional spin catalog.
# These are labelled embeddings, not a complete or deduplicated classification
# of spin point groups in dimensions one and two. The full parent group and
# its three-dimensional spin action are retained, including the spatial kernel.

InstallValue(FFSPTSTSpinRestrictionEmbeddings,[
    rec(embedding:="x",dimension:=1,indices:=[1],complement:=[2,3],
        spatialBasis:=[[1,0,0]]),
    rec(embedding:="y",dimension:=1,indices:=[2],complement:=[1,3],
        spatialBasis:=[[0,1,0]]),
    rec(embedding:="z",dimension:=1,indices:=[3],complement:=[1,2],
        spatialBasis:=[[0,0,1]]),
    rec(embedding:="xy",dimension:=2,indices:=[1,2],complement:=[3],
        spatialBasis:=[[1,0,0],[0,1,0]]),
    rec(embedding:="xz",dimension:=2,indices:=[1,3],complement:=[2],
        spatialBasis:=[[1,0,0],[0,0,1]]),
    rec(embedding:="yz",dimension:=2,indices:=[2,3],complement:=[1],
        spatialBasis:=[[0,1,0],[0,0,1]])
]);
MakeImmutable(FFSPTSTSpinRestrictionEmbeddings);

# The catalog matrices act on column vectors. A coordinate subspace is
# invariant exactly when the columns selected by its basis have no entries
# in the complementary rows. Testing generators suffices for the whole group.
InstallGlobalFunction(FFSPTSTSpinEmbeddingIsInvariant, function(entry,embedding)
    return ForAll(entry.generators,gen->ForAll(embedding.indices,
        i->ForAll(embedding.complement,j->gen.realSpace[j][i]=0)));
end);

InstallGlobalFunction(FFSPTSTSpinEmbeddingMetadata, function(entry,embedding)
    local metadata;
    metadata:=FFSPTSTCatalogMetadata(entry);
    metadata.parentId:=ShallowCopy(entry.id);
    metadata.parentName:=ShallowCopy(entry.name);
    metadata.id:=Concatenation(entry.id,"@",embedding.embedding);
    metadata.name:=Concatenation(entry.name," on ",embedding.embedding);
    metadata.dimension:=embedding.dimension;
    metadata.ambientDimension:=3;
    metadata.spinDimension:=3;
    metadata.embedding:=ShallowCopy(embedding.embedding);
    metadata.spatialBasis:=List(embedding.spatialBasis,ShallowCopy);
    metadata.spatialKernelQuotiented:=false;
    metadata.scope:="labelled invariant coordinate restrictions of finite SPGENPOS parents; not a complete or deduplicated low-dimensional spin-group classification";
    return metadata;
end);

# Enumerating metadata tests only generator matrices; it never constructs the
# regular permutation groups. Entries are returned in parent catalog order,
# then x,y,z or xy,xz,yz order. Every call returns independent metadata records.
InstallGlobalFunction(FFSPTSTRestrictedSpinCatalog, function(d)
    local result,entry,embedding;
    if not IsInt(d) or not d in [1,2] then
        FFSPTSTFail("restricted spin catalog dimension must be 1 or 2");
    fi;
    result:=[];
    for entry in FFSPTSTSpinCatalogData do
        for embedding in FFSPTSTSpinRestrictionEmbeddings do
            if embedding.dimension=d and
               FFSPTSTSpinEmbeddingIsInvariant(entry,embedding) then
                Add(result,FFSPTSTSpinEmbeddingMetadata(entry,embedding));
            fi;
        od;
    od;
    return result;
end);

# The explicit @ tag selects an embedding even when a parent preserves more
# than one axis or plane. d=fail infers the dimension from that tag; a supplied
# dimension must agree. Untagged parent IDs cannot choose an embedding.
InstallGlobalFunction(FFSPTSTRestrictedSpinData, function(id,d)
    local key,parts,candidates,entry,embedding,data,ambient,indices;
    if not IsString(id) then
        FFSPTSTFail("a low-dimensional spin input needs a tagged ID such as 8.87@xy; use FiniteSpinPointGroupCatalog(d)");
    fi;
    key:=FFSPTSTCatalogKey(id);
    parts:=SplitString(key,"@");
    if Length(parts)<>2 or Concatenation(parts[1],"@",parts[2])<>key then
        FFSPTSTFail("a low-dimensional spin input needs an explicit @x, @y, @z, @xy, @xz, or @yz embedding; use FiniteSpinPointGroupCatalog(d)");
    fi;
    candidates:=Filtered(FFSPTSTSpinRestrictionEmbeddings,
        e->e.embedding=parts[2]);
    if Length(candidates)<>1 then
        FFSPTSTFail("unknown spin embedding; use @x, @y, @z, @xy, @xz, or @yz");
    fi;
    embedding:=candidates[1];
    if d=fail then d:=embedding.dimension; fi;
    if not IsInt(d) or not d in [1,2] or d<>embedding.dimension then
        FFSPTSTFail("spin catalog dimension disagrees with the tagged embedding");
    fi;
    candidates:=Filtered(FFSPTSTSpinCatalogData,
        e->FFSPTSTCatalogKey(e.id)=parts[1]);
    if Length(candidates)<>1 then
        FFSPTSTFail("unknown or nonfinite parent spin group; use FiniteSpinPointGroupCatalog(d)");
    fi;
    entry:=candidates[1];
    if not FFSPTSTSpinEmbeddingIsInvariant(entry,embedding) then
        FFSPTSTFail("the full parent spin group does not preserve this coordinate embedding; use FiniteSpinPointGroupCatalog(d)");
    fi;
    data:=FFSPTSTCatalogGroup(entry,true);
    ambient:=data.realSpace;
    indices:=ShallowCopy(embedding.indices);
    MakeImmutable(indices);
    data.ambientRealSpace:=ambient;
    data.realSpace:=function(g)
        local matrix;
        matrix:=ambient(g);
        return List(indices,i->matrix[i]{indices});
    end;
    data.dimension:=d;
    data.ambientDimension:=3;
    data.spatialBasis:=List(embedding.spatialBasis,ShallowCopy);
    data.catalog:=FFSPTSTSpinEmbeddingMetadata(entry,embedding);
    return data;
end);
