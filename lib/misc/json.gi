# I want to do some calculation and store the data in the form of json.

# The calculation is made as following:
# Gcry := CrystallinePointGroupDnh(n);;
# symmetryinfo := TenfoldSymmetryInfo(Gcry, [-1, 0, 0]);;
# A := TwistedGroupCliffordAlgebra(symmetryinfo);;
# Q:=AnomalyPatternsDnh(A,n);
# CalculationOfAnomalyPatterns(Q);

# Explaination:
# Here Dnh can be replaced by other point groups:
# Cn Sn Cnh Cnv Dn Dnh Dnd T Th Td O Oh
# For T Th Td O Oh, don't input n in the function.
# TenfoldSymmetryInfo( Gcry, list, spin, theta )
# It returns a record of SymmetryInfo.
# Gcry is a CrystallinePointGroup.
# list = [T, C, P] C and T = -1, 0 or 1, P = 0, 1.
# spin = 0 or 1, where 0 is for spinless fermions and 1 is for spin-1/2 fermions.
# theta is a 1-dimensional Gcry-representation. The image takes values in a 1-dimension matrix group.
# spin and theta can be omitted. By default they are spin=1 and theta is trivial.
# theta has some difficulty to be stored. You can store the values of its character. As an example of how the values of characters work:
# G := SymmetricGroup(4);
# tbl := CharacterTable(G);
# reps := List(ConjugacyClasses(tbl), Representative);
# # values := List(reps, g -> TraceMat(Image(hom, g)));
# Character(tbl, values);
# The AnomalyPatterns Q is a poset of AnomalyPattern. Use Set(Q) to get the list of AnomalyPattern.

# The output:
# The main data I want to store is the KGroup of an anomaly pattern.
# kgrp := KGroup(GetAnomalyPatternByName(Q, name));
# cl := IndependentGeneratorsOfAdditiveGroup(kgrp);
# name is always a string "Xi", i is an integer from 0 to Length(Set(Q))-1.
# cl is a list of FGAb elements. Use ExtRepOfObj(cl[i]) to get a vector object over integers, and then use Unpack to get a plain list of integers. We need to store the plain list.

# What I want to store:
# The key of json should contain: 
# Gcry, tenfold, spin, theta. Gcry is a string of point group name. tenfold is the list [T, C, P].
# classification. classification is obtained by Classification(A). Then we use UnderlyingMatrix to get a matrix object over integers. Then we take the diagonal entries as the classification.
# anomalypatterns is a list. Each element in anomalypatterns should be a json with key name and KGroup. As above, name is "Xi", KGroup is a list of vectors over integers.

# The functions I want to realize:
# CalculationOfAnomalyPatternsTenfold(Gcry, list, spin, theta)
# It searches the data file and find the result. If it cannot find, then it calculates the result and store the result to the data file.
# CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list, spin, theta)
# It always calculate the result and store the new result. And compares the result to that in the data file if exists. If the result is different, then it prints a warning and outputs both results.
# Use SchoenfliesName(Gcry) to get the string of the point group names.

# The data file should be ordered in a specific way. It is ordered by Ccry: Cn Sn Cnh Cnv Dn Dnh Dnd T Th Td O Oh, and then list: [0,0,0] [0,0,1] [1,0,0] [1,1,1] [0,1,0] [-1,1,1] [-1,0,0] [-1,-1,1] [0,-1,0] [1,-1,1], in the last 8 lists, the last term is not important, it is determined by the first two. spin: 1, 0. theta: ordered in the natural way is okay, but the trivial rep should be the first i.e. all elements of the list value is 1. 

# The directory of the package should be DirectoriesPackageLibrary( "freefermionicspt" )[1]. It will looks like dir("./pkg/freefermionicSPT/lib/").
# To get the root directory, DirectoriesPackageLibrary("freefermionicspt", ".")[1].
# The data file is stored in "pkg/freefermionicSPT/data/anomaly_patterns_data.json". Using Filename(DirectoriesPackageLibrary("freefermionicspt", ".")[1], "data/anomaly_patterns_data.json"); to get the directory.

# Some useful functions:
# It defines a mapping between the JSON markup language and GAP. The built-in datatypes of GAP provide an easy mapping to and from JSON. This package uses the following mapping between GAP and JSON.
# JSON lists are mapped to GAP lists
# JSON dictionaries are mapped to GAP records
# JSON strings are mapped to GAP strings
# Integers are mapped to GAP integers, non-integer numbers are mapped to Floats
# true, false and null are mapped to true, false and fail respectively
# Note that this library is *NOT* intended to provide a general purpose library for transmitting any GAP object. If you wish to do this, look at the openmath package, or IO_Pickle in the IO package.
# GapToJsonStream( stream, value )	( function )
# Converts the value to JSON, and outputs it to stream. This function disables GAP's usual line splitting while JSON is being outputted.
# GapToJsonString( value )	( function )
# Returns: string
# Converts a GAP value to a JSON string.
# JsonStringToGap( string )	( function )
# Returns: value
# Converts a JSON string into a GAP value.
# JsonStreamToGap( stream )	( function )
# Returns: value
# Reads a single JSON object from a stream and converts it to a GAP value.

# Helper function returning a record with all auxiliary routines and constants
InstallGlobalFunction(CalculationOfAnomalyPatternsTenfoldHelperFunctions, function()
    local StartsWith, EndsWith, ParseSchoenfliesName, CompareEntries,
          groupTypeOrder, listOrder, EntryDimension;

    StartsWith := function(str, pref)
        return Length(str) >= Length(pref) and str{[1 .. Length(pref)]} = pref;
    end;

    EndsWith := function(str, suf)
        local l;
        l := Length(suf);
        return Length(str) >= l and str{[Length(str) - l + 1 .. Length(str)]} = suf;
    end;

    ParseSchoenfliesName := function(name)
        local special, type, digits, n;
        special := ["T", "Th", "Td", "O", "Oh"];
        if name in special then
            return [name, 0];
        fi;
        if EndsWith(name, "h") and not (name in special) then
            if StartsWith(name, "D") then
                type := "Dnh";
            elif StartsWith(name, "C") then
                type := "Cnh";
            else
                Error("Unknown point group name: ", name);
            fi;
        elif EndsWith(name, "v") then
            type := "Cnv";
        elif EndsWith(name, "d") then
            type := "Dnd";
        else
            if StartsWith(name, "D") then
                type := "Dn";
            elif StartsWith(name, "C") then
                type := "Cn";
            elif StartsWith(name, "S") then
                type := "Sn";
            else
                Error("Unknown point group name: ", name);
            fi;
        fi;
        digits := Filtered(name, IsDigitChar);
        n := Int(digits);
        if n = fail then
            Error("Cannot extract n from ", name);
        fi;
        return [type, n];
    end;

    groupTypeOrder := ["Cn", "Sn", "Cnh", "Cnv", "Dn", "Dnh", "Dnd",
                       "T", "Th", "Td", "O", "Oh"];
    listOrder := [[0,0,0], [0,0,1], [1,0,0], [1,1,1], [0,1,0],
                  [-1,1,1], [-1,0,0], [-1,-1,1], [0,-1,0], [1,-1,1]];

    # Historical rows omit the dimension and are three-dimensional. New
    # datasets keep it explicitly, including when a group has the same name.
    EntryDimension := function(entry)
        if IsBound(entry.geometry) and IsRecord(entry.geometry) and
           IsBound(entry.geometry.dimension) then return entry.geometry.dimension; fi;
        if IsBound(entry.dimension) then return entry.dimension; fi;
        if IsBound(entry.catalogDimension) then return entry.catalogDimension; fi;
        if IsBound(entry.catalog) and IsRecord(entry.catalog) and
           IsBound(entry.catalog.dimension) then return entry.catalog.dimension; fi;
        if IsBound(entry.input) and IsRecord(entry.input) and
           IsBound(entry.input.catalogDimension) then return entry.input.catalogDimension; fi;
        return 3;
    end;

    CompareEntries := function(a, b)
        local aParsed, bParsed, aType, aN, bType, bN, idxA, idxB,
              aListIdx, bListIdx, i, aKind, bKind, aSystem, bSystem,
              aDimension, bDimension, lowKey;
        aDimension:=EntryDimension(a); bDimension:=EntryDimension(b);
        # Keep the original 3D ordering before the new low-dimensional blocks.
        if aDimension<>bDimension then
            if aDimension=3 then return true; fi;
            if bDimension=3 then return false; fi;
            return aDimension<bDimension;
        fi;
        if aDimension<>3 then
            # Native Cs/Ci/HM names and tagged embeddings do not belong to
            # the legacy 3D Schoenflies parser. Stable IDs break any ties.
            lowKey:=function(row)
                local kind,spin,system,tenfold,pairing,id;
                kind:="point"; spin:=0; system:=""; tenfold:=[]; pairing:=[]; id:="";
                if IsBound(row.kind) then kind:=row.kind; fi;
                if IsBound(row.spin) then spin:=row.spin; fi;
                if IsBound(row.system) then system:=row.system; fi;
                if IsBound(row.tenfold) then tenfold:=row.tenfold; fi;
                if IsBound(row.thetaValues) then pairing:=row.thetaValues; fi;
                if IsBound(row.id) then id:=row.id; fi;
                return [kind,row.Gcry,-spin,system,tenfold,pairing,id];
            end;
            return lowKey(a)<lowKey(b);
        fi;
        # Keep legacy tenfold rows before other input families. Magnetic names
        # use Hermann--Mauguin notation and must not enter the Schoenflies parser.
        aKind := "point"; bKind := "point";
        if IsBound(a.kind) then aKind := a.kind; fi;
        if IsBound(b.kind) then bKind := b.kind; fi;
        if aKind <> bKind then
            return aKind = "point" or (bKind <> "point" and aKind < bKind);
        fi;
        if aKind <> "point" then
            aSystem := ""; bSystem := "";
            if IsBound(a.system) then aSystem := a.system; fi;
            if IsBound(b.system) then bSystem := b.system; fi;
            return [a.Gcry,a.spin,aSystem] < [b.Gcry,b.spin,bSystem];
        fi;
        aParsed := ParseSchoenfliesName(a.Gcry);
        bParsed := ParseSchoenfliesName(b.Gcry);
        aType := aParsed[1]; aN := aParsed[2];
        bType := bParsed[1]; bN := bParsed[2];

        idxA := Position(groupTypeOrder, aType);
        idxB := Position(groupTypeOrder, bType);
        if idxA < idxB then return true; fi;
        if idxA > idxB then return false; fi;

        if aN < bN then return true; fi;
        if aN > bN then return false; fi;

        aListIdx := Position(listOrder, a.tenfold);
        bListIdx := Position(listOrder, b.tenfold);
        if aListIdx < bListIdx then return true; fi;
        if aListIdx > bListIdx then return false; fi;

        # spin: 1 before 0
        if a.spin = 1 and b.spin = 0 then return true; fi;
        if a.spin = 0 and b.spin = 1 then return false; fi;

        # thetaValues: trivial representation (all ones) comes first
        if ForAll(a.thetaValues, x -> x = 1) and not ForAll(b.thetaValues, x -> x = 1) then
            return true;
        elif not ForAll(a.thetaValues, x -> x = 1) and ForAll(b.thetaValues, x -> x = 1) then
            return false;
        fi;

        # thetaValues: compare lists of numbers lexicographically
        for i in [1 .. Minimum(Length(a.thetaValues), Length(b.thetaValues))] do
            if a.thetaValues[i] < b.thetaValues[i] then return true; fi;
            if a.thetaValues[i] > b.thetaValues[i] then return false; fi;
        od;
        return Length(a.thetaValues) < Length(b.thetaValues);
    end;

    return rec(
        StartsWith := StartsWith,
        EndsWith := EndsWith,
        ParseSchoenfliesName := ParseSchoenfliesName,
        EntryDimension := EntryDimension,
        CompareEntries := CompareEntries,
        groupTypeOrder := groupTypeOrder,
        listOrder := listOrder
    );
end);


# CalculationOfAnomalyPatternsTenfold( Gcry, list, spin, theta )
# It searches the data file and find the result. If it cannot find, then it calculates the result and store the result to the data file.
# Gcry is a crystalline point group.
# list = [T, C, P] C and T = -1, 0 or 1, P = 0, 1.
# spin = 0 or 1, where 0 is for spinless fermions and 1 is for spin-1/2 fermions.
# theta is a 1-dimensional Gcry-representation. The image takes values in a 1-dimension matrix group.  
InstallMethod(CalculationOfAnomalyPatternsTenfold,
    "for a CrystallinePointGroup, a list, a Int and a GroupHomomorphism",
    [ IsCrystallinePointGroup, IsList, IsInt, IsGroupHomomorphism ],
function(Gcry, list, spin, theta)
    local helpers, CompareEntries, ParseSchoenfliesName, gname, tenfold,
          tbl, reps, thetaList, datafile, data, entry,
          parsed, type, n, symmetryinfo, A, Q, classObj, classMat,
          classification, setQ, i, pat, kgrp, cl, vecs, anomalypatterns,
          newEntry, pos;

    # This legacy cache is keyed by 3D Schoenflies names, not spatial dimension.
    # Native low-dimensional groups can share these names and must not read or
    # overwrite the corresponding 3D rows. The dimension-aware API is separate.
    if Dimension(CanonicalModule(Gcry))<>3 then
        Error("the tenfold JSON cache is three-dimensional; use AnomalyPatternData for low-dimensional inputs");
    fi;

    if list[1] <> 0 and list[2] <> 0 then
        list[3] := 1;
    fi;    

    helpers := CalculationOfAnomalyPatternsTenfoldHelperFunctions();
    CompareEntries := helpers.CompareEntries;
    ParseSchoenfliesName := helpers.ParseSchoenfliesName;

    gname := SchoenfliesName(Gcry);
    tenfold := list;

    # Character values of the 1‑dimensional representation θ
    tbl := CharacterTable(Gcry);
    reps := List(ConjugacyClasses(tbl), Representative);
    thetaList := List(reps, g -> TraceMat(Image(theta, g)));

    # Load existing data file
    datafile := Filename(DirectoriesPackageLibrary("freefermionicspt", ".")[1],
                         "data/anomaly_patterns_data.json");
    if IsReadableFile(datafile) then
        data := JsonStringToGap(StringFile(datafile));
        if not IsList(data) then data := []; fi;
    else
        data := [];
    fi;

    # Search for an existing entry
    for entry in data do
        if IsRecord(entry) and (not IsBound(entry.kind) or entry.kind = "point")
           and helpers.EntryDimension(entry)=3
           and IsBound(entry.tenfold) and IsBound(entry.thetaValues)
           and entry.Gcry = gname and entry.tenfold = tenfold
           and entry.spin = spin and entry.thetaValues = thetaList then
            return entry;
        fi;
    od;

    # ----- Compute new data -----
    symmetryinfo := TenfoldSymmetryInfo(Gcry, list, spin, theta);
    A := TwistedGroupCliffordAlgebra(symmetryinfo);

    parsed := ParseSchoenfliesName(gname);
    type := parsed[1];
    n := parsed[2];

    if type in ["T", "Th", "Td", "O", "Oh"] then
        Q := CallFuncList(ValueGlobal(Concatenation("AnomalyPatterns", type)), [A]);
    else
        Q := CallFuncList(ValueGlobal(Concatenation("AnomalyPatterns", type)), [A, n]);
    fi;

    classObj := Classification(A);
    classMat := UnderlyingMatrix(classObj);
    classification := DiagonalOfMat(classMat);

    CalculationOfAnomalyPatterns(Q);
    setQ := Set(Q);
    anomalypatterns := [];
    for i in [0 .. Length(setQ)-1] do
        pat := GetAnomalyPatternByName(Q, Concatenation("X", String(i)));
        if HasKGroup(pat) then
            kgrp := KGroup(pat);
            cl := IndependentGeneratorsOfAdditiveGroup(kgrp);
            vecs := List(cl, x -> Unpack(ExtRepOfObj(x)));
            Add(anomalypatterns, rec( name := Concatenation("X", String(i)),
                                  KGroup := vecs ));
        else
            Add(anomalypatterns, rec( name := Concatenation("X", String(i)) ));
        fi;
    od;

    newEntry := rec(
        Gcry := gname,
        tenfold := tenfold,
        spin := spin,
        thetaValues := thetaList,
        classification := classification,
        anomalypatterns := anomalypatterns
    );

    # Insert into data array in sorted order
    pos := 1;
    while pos <= Length(data) and CompareEntries(data[pos], newEntry) do
        pos := pos + 1;
    od;
    data := Concatenation(data{[1..pos-1]}, [newEntry], data{[pos..Length(data)]});

    # Write back to JSON file
    FileString(datafile, GapToJsonString(data));

    return newEntry;
end);

InstallMethod( CalculationOfAnomalyPatternsTenfold, "for a CrystallinePointGroup, a list, a Int", [ IsCrystallinePointGroup, IsList, IsInt ],
    function( Gcry, list, spin )
        local gens, imgs, mat_group, theta;
        
        # Create a trivial 1-dimensional representation
        gens := GeneratorsOfGroup(Gcry);
        imgs := List(gens, g -> [[1]]);
        mat_group := Group([[1]]);
        
        # GroupHomomorphismByImages is generally more efficient and standard for finitely generated groups in GAP
        theta := GroupHomomorphismByImages(Gcry, mat_group, gens, imgs);
        
        return CalculationOfAnomalyPatternsTenfold( Gcry, list, spin, theta );
    end 
);

InstallMethod( CalculationOfAnomalyPatternsTenfold, "for a CrystallinePointGroup, a list, a GroupHomomorphism", [ IsCrystallinePointGroup, IsList, IsGroupHomomorphism ],
    function( Gcry, list, theta )
        local spin;
        
        # Default spin is 1 (spin-1/2 fermions)
        spin := 1;
        
        return CalculationOfAnomalyPatternsTenfold( Gcry, list, spin, theta );
    end 
);

InstallMethod( CalculationOfAnomalyPatternsTenfold, "for a CrystallinePointGroup, a list", [ IsCrystallinePointGroup, IsList ],
    function( Gcry, list )
        local spin;
        
        # Default spin is 1 (spin-1/2 fermions)
        spin := 1;
        
        # We can directly call the (Gcry, list, spin) method defined above, 
        # which will automatically handle the default trivial theta.
        return CalculationOfAnomalyPatternsTenfold( Gcry, list, spin );
    end 
);

# CalculationOfAnomalyPatternsTenfoldAgain( Gcry, list, spin, theta )
# Gcry is a crystalline point group.
# list = [T, C, P] C and T = -1, 0 or 1, P = 0, 1.
# spin = 0 or 1, where 0 is for spinless fermions and 1 is for spin-1/2 fermions.
# theta is a 1-dimensional Gcry-representation. The image takes values in a 1-dimension matrix group. 
InstallMethod(CalculationOfAnomalyPatternsTenfoldAgain,
    "for a CrystallinePointGroup, a list, a Int and a GroupHomomorphism",
    [ IsCrystallinePointGroup, IsList, IsInt, IsGroupHomomorphism ],
function(Gcry, list, spin, theta)
    local helpers, CompareEntries, ParseSchoenfliesName, gname, tenfold,
          tbl, reps, thetaList, datafile, data, entry, oldEntry,
          parsed, type, n, symmetryinfo, A, Q, classObj, classMat,
          classification, setQ, i, pat, kgrp, cl, vecs, anomalypatterns,
          newEntry, pos;

    # This legacy cache is keyed by 3D Schoenflies names, not spatial dimension.
    # Native low-dimensional groups can share these names and must not read or
    # overwrite the corresponding 3D rows. The dimension-aware API is separate.
    if Dimension(CanonicalModule(Gcry))<>3 then
        Error("the tenfold JSON cache is three-dimensional; use AnomalyPatternData for low-dimensional inputs");
    fi;

    if list[1] <> 0 and list[2] <> 0 then
        list[3] := 1;
    fi;    

    helpers := CalculationOfAnomalyPatternsTenfoldHelperFunctions();
    CompareEntries := helpers.CompareEntries;
    ParseSchoenfliesName := helpers.ParseSchoenfliesName;

    gname := SchoenfliesName(Gcry);
    tenfold := list;
    tbl := CharacterTable(Gcry);
    reps := List(ConjugacyClasses(tbl), Representative);
    thetaList := List(reps, g -> TraceMat(Image(theta, g)));

    # Load existing data
    datafile := Filename(DirectoriesPackageLibrary("freefermionicspt", ".")[1],
                         "data/anomaly_patterns_data.json");
    if IsReadableFile(datafile) then
        data := JsonStringToGap(StringFile(datafile));
        if not IsList(data) then data := []; fi;
    else
        data := [];
    fi;

    oldEntry := fail;
    for entry in data do
        if IsRecord(entry) and (not IsBound(entry.kind) or entry.kind = "point")
           and helpers.EntryDimension(entry)=3
           and IsBound(entry.tenfold) and IsBound(entry.thetaValues)
           and entry.Gcry = gname and entry.tenfold = tenfold
           and entry.spin = spin and entry.thetaValues = thetaList then
            oldEntry := entry;
            break;
        fi;
    od;

    # ----- Always recompute -----
    symmetryinfo := TenfoldSymmetryInfo(Gcry, list, spin, theta);
    A := TwistedGroupCliffordAlgebra(symmetryinfo);
    parsed := ParseSchoenfliesName(gname);
    type := parsed[1];
    n := parsed[2];
    if type in ["T", "Th", "Td", "O", "Oh"] then
        Q := CallFuncList(ValueGlobal(Concatenation("AnomalyPatterns", type)), [A]);
    else
        Q := CallFuncList(ValueGlobal(Concatenation("AnomalyPatterns", type)), [A, n]);
    fi;

    classObj := Classification(A);
    classMat := UnderlyingMatrix(classObj);
    classification := DiagonalOfMat(classMat);
    CalculationOfAnomalyPatterns(Q);
    setQ := Set(Q);
    anomalypatterns := [];
    for i in [0 .. Length(setQ)-1] do
        pat := GetAnomalyPatternByName(Q, Concatenation("X", String(i)));
        if HasKGroup(pat) then
            kgrp := KGroup(pat);
            cl := IndependentGeneratorsOfAdditiveGroup(kgrp);
            vecs := List(cl, x -> Unpack(ExtRepOfObj(x)));
            Add(anomalypatterns, rec( name := Concatenation("X", String(i)),
                                  KGroup := vecs ));
        else
            Add(anomalypatterns, rec( name := Concatenation("X", String(i)) ));
        fi;
    od;

    newEntry := rec(
        Gcry := gname,
        tenfold := tenfold,
        spin := spin,
        thetaValues := thetaList,
        classification := classification,
        anomalypatterns := anomalypatterns
    );

    if oldEntry <> fail then
        if newEntry.classification <> oldEntry.classification or
           newEntry.anomalypatterns <> oldEntry.anomalypatterns then
            Print("Warning: Recomputed result differs from stored data.\n",
                  "  Gcry = ", gname, ", tenfold = ", tenfold,
                  ", spin = ", spin, ", thetaValues = ", thetaList, "\n",
                  "Stored classification: ", oldEntry.classification, "\n",
                  "Recomputed classification: ", newEntry.classification, "\n",
                  "Stored anomalypatterns: ", oldEntry.anomalypatterns, "\n",
                  "Recomputed anomalypatterns: ", newEntry.anomalypatterns, "\n");
        fi;
    else
        Print("No existing entry for these parameters; recomputed result is new.\n");
    fi;

    # renew data
    if oldEntry <> fail then
        # find old entry and replace it
        pos := Position(data, oldEntry);
        data[pos] := newEntry;
    else
        # insert the new entry
        pos := 1;
        while pos <= Length(data) and CompareEntries(data[pos], newEntry) do
            pos := pos + 1;
        od;
        data := Concatenation(data{[1..pos-1]}, [newEntry], data{[pos..Length(data)]});
    fi;

    # write back to datafile
    FileString(datafile, GapToJsonString(data));

    return newEntry;
end);

InstallMethod( CalculationOfAnomalyPatternsTenfoldAgain, "for a CrystallinePointGroup, a list, a Int", [ IsCrystallinePointGroup, IsList, IsInt ],
    function( Gcry, list, spin )
        local gens, imgs, mat_group, theta;
        
        # Create a trivial 1-dimensional representation
        gens := GeneratorsOfGroup(Gcry);
        imgs := List(gens, g -> [[1]]);
        mat_group := Group([[1]]);
        
        # GroupHomomorphismByImages is generally more efficient and standard for finitely generated groups in GAP
        theta := GroupHomomorphismByImages(Gcry, mat_group, gens, imgs);
        
        return CalculationOfAnomalyPatternsTenfoldAgain( Gcry, list, spin, theta );
    end 
);

InstallMethod( CalculationOfAnomalyPatternsTenfoldAgain, "for a CrystallinePointGroup, a list, a GroupHomomorphism", [ IsCrystallinePointGroup, IsList, IsGroupHomomorphism ],
    function( Gcry, list, theta )
        local spin;
        
        # Default spin is 1 (spin-1/2 fermions)
        spin := 1;
        
        return CalculationOfAnomalyPatternsTenfoldAgain( Gcry, list, spin, theta );
    end 
);

InstallMethod( CalculationOfAnomalyPatternsTenfoldAgain, "for a CrystallinePointGroup, a list", [ IsCrystallinePointGroup, IsList ],
    function( Gcry, list )
        local spin;
        
        # Default spin is 1 (spin-1/2 fermions)
        spin := 1;
        
        # We can directly call the (Gcry, list, spin) method defined above, 
        # which will automatically handle the default trivial theta.
        return CalculationOfAnomalyPatternsTenfoldAgain( Gcry, list, spin );
    end 
);

InstallMethod( CalculateAllAgain, [ ],
    function()
        local tenfold, n, Gcry, list;

        tenfold := [[0,0,0], [0,0,1], [1,0,0], [1,1,1], [0,1,0], [-1,1,1], [-1,0,0], [-1,-1,1], [0,-1,0], [1,-1,1]];
        for n in [1,2,3,4,6] do
            Gcry := CrystallinePointGroupCn(n);;
            for list in tenfold do
                CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
            od;
        od;
        for n in [2,4,6] do
            Gcry := CrystallinePointGroupSn(n);;
            for list in tenfold do
                CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
            od;
        od;
        for n in [2,3,4,6] do
            Gcry := CrystallinePointGroupCnh(n);;
            for list in tenfold do
                CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
            od;
        od;
        for n in [1,2,3,4,6] do
            Gcry := CrystallinePointGroupCnv(n);;
            for list in tenfold do
                CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
            od;
        od;
        for n in [2,3,4,6] do
            Gcry := CrystallinePointGroupDn(n);;
            for list in tenfold do
                CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
            od;
        od;
        for n in [2,3,4,6] do
            Gcry := CrystallinePointGroupDnh(n);;
            for list in tenfold do
                CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
            od;
        od;
        for n in [2,3] do
            Gcry := CrystallinePointGroupDnd(n);;
            for list in tenfold do
                CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
            od;
        od;
        Gcry := CrystallinePointGroupT();;
        for list in tenfold do
            CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
        od;
        Gcry := CrystallinePointGroupTh();;
        for list in tenfold do
            CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
        od;
        Gcry := CrystallinePointGroupTd();;
        for list in tenfold do
            CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
        od;
        Gcry := CrystallinePointGroupO();;
        for list in tenfold do
            CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
        od;
        Gcry := CrystallinePointGroupOh();;
        for list in tenfold do
            CalculationOfAnomalyPatternsTenfoldAgain(Gcry, list);
        od;
    end 
);