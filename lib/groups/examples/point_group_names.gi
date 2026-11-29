# Ordinary crystallographic point-group names, independent of matrix settings.
# 1D/2D Schoenflies labels refer to the embedding diag(R,I) in O(3).
# Thus planar dihedral Dn is a geometric-family/legacy alias of Cnv, not the
# same spatial representation as the 3D rotation group Dn.
# A display-only alias identifies the group TYPE but is never accepted as an
# input alias if it would silently change the Cartesian coordinate setting.
InstallValue(FFSPTSTPointNameData,[
    rec(dimension:=1,number:=1,hermannMauguin:="1",schoenflies:="C1",aliases:=[],displayAliases:=[]),
    rec(dimension:=1,number:=2,hermannMauguin:="m",schoenflies:="Cs",aliases:=["-1","C1v","C1h"],displayAliases:=[]),
    rec(dimension:=2,number:=1,hermannMauguin:="1",schoenflies:="C1",aliases:=[],displayAliases:=[]),
    rec(dimension:=2,number:=2,hermannMauguin:="2",schoenflies:="C2",aliases:=[],displayAliases:=[]),
    rec(dimension:=2,number:=3,hermannMauguin:="m",schoenflies:="Cs",aliases:=["D1","C1v","C1h"],displayAliases:=[]),
    rec(dimension:=2,number:=4,hermannMauguin:="2mm",schoenflies:="C2v",aliases:=["D2"],displayAliases:=[]),
    rec(dimension:=2,number:=5,hermannMauguin:="4",schoenflies:="C4",aliases:=[],displayAliases:=[]),
    rec(dimension:=2,number:=6,hermannMauguin:="4mm",schoenflies:="C4v",aliases:=["D4"],displayAliases:=[]),
    rec(dimension:=2,number:=7,hermannMauguin:="3",schoenflies:="C3",aliases:=[],displayAliases:=[]),
    rec(dimension:=2,number:=8,hermannMauguin:="3m",schoenflies:="C3v",aliases:=["D3"],displayAliases:=[]),
    rec(dimension:=2,number:=9,hermannMauguin:="6",schoenflies:="C6",aliases:=[],displayAliases:=[]),
    rec(dimension:=2,number:=10,hermannMauguin:="6mm",schoenflies:="C6v",aliases:=["D6"],displayAliases:=[]),
    rec(dimension:=3,number:=1,hermannMauguin:="1",schoenflies:="C1",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=2,hermannMauguin:="-1",schoenflies:="Ci",aliases:=["S2"],displayAliases:=[]),
    rec(dimension:=3,number:=3,hermannMauguin:="2",schoenflies:="C2",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=4,hermannMauguin:="m",schoenflies:="Cs",aliases:=["C1h"],displayAliases:=["C1v"]),
    rec(dimension:=3,number:=5,hermannMauguin:="2/m",schoenflies:="C2h",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=6,hermannMauguin:="222",schoenflies:="D2",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=7,hermannMauguin:="mm2",schoenflies:="C2v",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=8,hermannMauguin:="mmm",schoenflies:="D2h",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=9,hermannMauguin:="4",schoenflies:="C4",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=10,hermannMauguin:="-4",schoenflies:="S4",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=11,hermannMauguin:="4/m",schoenflies:="C4h",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=12,hermannMauguin:="422",schoenflies:="D4",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=13,hermannMauguin:="4mm",schoenflies:="C4v",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=14,hermannMauguin:="-42m",schoenflies:="D2d",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=15,hermannMauguin:="4/mmm",schoenflies:="D4h",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=16,hermannMauguin:="3",schoenflies:="C3",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=17,hermannMauguin:="-3",schoenflies:="S6",aliases:=["C3i"],displayAliases:=[]),
    rec(dimension:=3,number:=18,hermannMauguin:="32",schoenflies:="D3",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=19,hermannMauguin:="3m",schoenflies:="C3v",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=20,hermannMauguin:="-3m",schoenflies:="D3d",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=21,hermannMauguin:="6",schoenflies:="C6",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=22,hermannMauguin:="-6",schoenflies:="C3h",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=23,hermannMauguin:="6/m",schoenflies:="C6h",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=24,hermannMauguin:="622",schoenflies:="D6",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=25,hermannMauguin:="6mm",schoenflies:="C6v",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=26,hermannMauguin:="-6m2",schoenflies:="D3h",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=27,hermannMauguin:="6/mmm",schoenflies:="D6h",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=28,hermannMauguin:="23",schoenflies:="T",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=29,hermannMauguin:="m-3",schoenflies:="Th",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=30,hermannMauguin:="432",schoenflies:="O",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=31,hermannMauguin:="-43m",schoenflies:="Td",aliases:=[],displayAliases:=[]),
    rec(dimension:=3,number:=32,hermannMauguin:="m-3m",schoenflies:="Oh",aliases:=[],displayAliases:=[])
]);
MakeImmutable(FFSPTSTPointNameData);

InstallGlobalFunction(FFSPTSTPointNameKey, function(name)
    return LowercaseString(Filtered(name,c->not c in [' ','_','\t','\n','\r']));
end);

# Return an independent table for d; the order agrees with PointGroupNames.
InstallGlobalFunction(FFSPTSTPointNameTable, function(d)
    if not IsInt(d) or not d in [1,2,3] then
        Error("point-group naming dimension must be 1, 2, or 3");
    fi;
    return List(Filtered(FFSPTSTPointNameData,r->r.dimension=d),r->rec(
        dimension:=r.dimension,number:=r.number,
        hermannMauguin:=ShallowCopy(r.hermannMauguin),
        schoenflies:=ShallowCopy(r.schoenflies),
        aliases:=List(r.aliases,ShallowCopy),
        displayAliases:=List(r.displayAliases,ShallowCopy)));
end);

# Return the standard pair for an input alias or local index; unknown names
# return fail. Display-only aliases deliberately do not participate in lookup.
InstallGlobalFunction(FFSPTSTPointNames, function(name,d)
    local table,key,matches;
    table:=FFSPTSTPointNameTable(d);
    if IsInt(name) then
        if name in [1..Length(table)] then return table[name]; fi;
        return fail;
    fi;
    if not IsString(name) then return fail; fi;
    key:=FFSPTSTPointNameKey(name);
    matches:=Filtered(table,r->key=FFSPTSTPointNameKey(r.hermannMauguin) or
        key=FFSPTSTPointNameKey(r.schoenflies) or
        ForAny(r.aliases,a->key=FFSPTSTPointNameKey(a)));
    if Length(matches)=1 then return matches[1]; fi;
    return fail;
end);

# Add both standardized labels without changing the caller's existing name/key.
InstallGlobalFunction(FFSPTSTAddPointNames, function(metadata,names)
    metadata.hermannMauguin:=ShallowCopy(names.hermannMauguin);
    metadata.schoenflies:=ShallowCopy(names.schoenflies);
    metadata.names:=rec(hermannMauguin:=ShallowCopy(names.hermannMauguin),
                        schoenflies:=ShallowCopy(names.schoenflies));
    return metadata;
end);
