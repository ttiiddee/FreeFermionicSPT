# We define the function GetPointGroup.

# First, ensure the Cryst package is loaded
if not IsPackageLoaded("cryst") then
    if LoadPackage("cryst") <> true then
        Error("Cryst package could not be loaded. Please ensure it is installed correctly.");
    fi;
fi;

# Initialize the list to store point group data
pointGroupData3D := [];

# Helper function to create and add records
# It assumes dimension 3
AddPointGroupInfo := function(schoenflies_name, hm_name, it_num, crystal_sys, arg...)
    local record, point_group;

    if Length(arg) = 0 then
        point_group := [];
    elif Length(arg) = 1 then
        point_group := arg[1];
    fi;

    record := rec(
        schoenflies := schoenflies_name,
        hm_name := hm_name,
        it_sg := it_num,
        crystal_system := crystal_sys,
        point_group := point_group,
    );
    Add(pointGroupData3D, record);
end;

# Get the point group from the Schoenflies name or index number. Index number is starting from 1.
GetPointGroup := function(n)
    # You can get the point group data either from the index 1..32 or from the schoenflies_name. It returns a record rec(point_group, it_sg, schoenflies, crystal_system). `point_group` is a group homomorphism f from P to a subgroup of O(d), we don't really use O(d) because there is no O(d) for Cyclotomics, we use P itself as the codomain. `it_sg` is the number of the corresponding space group.
    local S, P, record_found, it_num, i, f, index, schoenflies_name;

    if IsString(n) then
        # If Schoenflies name is provided, find its index
        schoenflies_name := n;
        record_found := false;
        for i in [1 .. Length(pointGroupData3D)] do
            if pointGroupData3D[i].schoenflies = schoenflies_name then
                index := i;
                record_found := true;
                break;
            fi;
        od;
        if not record_found then
            Error("Schoenflies name '", schoenflies_name, "' not found in the data.");
        fi;
    elif IsInt(n) and n>0 and n<33 then
        index := n;
    else
        Error("error: GetPointGroup: The input data has wrong type.");
    fi;

    # Get the IT number from pointGroupData3D
    it_num := pointGroupData3D[index].it_sg;
    # We use the default setting for the space group
    S := SpaceGroupIT(3, it_num);
    if S = fail then
        Print("Warning: Could not retrieve Space Group IT# ", it_num, "\n");
        P := fail; # Mark as fail if space group retrieval fails
    elif pointGroupData3D[index].point_group = [] then
        # Get the point group from the space group
        P := PointGroup(S);
    else
        P := pointGroupData3D[index].point_group;
    fi;

    # We define a group homomorphism f from P to a subgroup of O(d), we don't really use O(d) because there is no O(d) for Cyclotomics, we use P itself as the codomain
    f := GroupHomomorphismByImages(P, P);

    # Return the resulting point group and other data in pointGroupData3D
    return rec(
        point_group := f,
        it_sg := it_num,
        schoenflies := pointGroupData3D[index].schoenflies,
        crystal_system := pointGroupData3D[index].crystal_system
    );
end;

# --- Populate the data based on your table ---

c := n -> [[cos(1/n), -sin(1/n),  0],
           [sin(1/n),  cos(1/n),  0],
           [0       ,  0       ,  1]];
s := n -> [[cos(1/n), -sin(1/n),  0],
           [sin(1/n),  cos(1/n),  0],
           [0       ,  0       , -1]];

# **Triclinic**
AddPointGroupInfo("C1", 1, 1, "Triclinic");
AddPointGroupInfo("Ci", "-1", 2, "Triclinic"); # Schoenflies also S2

# **Monoclinic**
AddPointGroupInfo("C2", "2", 3, "Monoclinic");
AddPointGroupInfo("Cs", "m", 6, "Monoclinic");  # Schoenflies also C1h
AddPointGroupInfo("C2h", "2/m", 10, "Monoclinic");

# **Orthorhombic**
AddPointGroupInfo("D2", "222", 16, "Orthorhombic");
AddPointGroupInfo("C2v", "mm2", 25, "Orthorhombic");
AddPointGroupInfo("D2h", "mmm", 47, "Orthorhombic");

# **Tetragonal**
AddPointGroupInfo("C4", "4", 75, "Tetragonal");
AddPointGroupInfo("S4", "-4", 81, "Tetragonal");
AddPointGroupInfo("C4h", "4/m", 83, "Tetragonal");
AddPointGroupInfo("D4", "422", 89, "Tetragonal");
AddPointGroupInfo("C4v", "4mm", 99, "Tetragonal");
AddPointGroupInfo("D2d", "-42m", 111, "Tetragonal");
AddPointGroupInfo("D4h", "4/mmm", 123, "Tetragonal");

# **Trigonal**
AddPointGroupInfo("C3", "3", 143, "Trigonal", Group(c(3)) );
AddPointGroupInfo("S6", "-3", 147, "Trigonal", Group(s(6)) );  # Schoenflies also C3i
AddPointGroupInfo("D3", "32", 149, "Trigonal", Group(
    c(3),#c3 
    [[1,  0,  0],
     [0, -1,  0],
     [0,  0, -1]] #c2
    )); # Using P312 (149) as example
AddPointGroupInfo("C3v", "3m", 156, "Trigonal", Group(c(3), [[1,0,0],[0,-1,0],[0,0,1]] ));# Using P3m1 (156) as example
AddPointGroupInfo("D3d", "-3m", 162, "Trigonal", Group(
    c(3), #c3 
    [[1,  0,  0],
     [0, -1,  0],
     [0,  0, -1]], #c2
    s(6) #s6 
    ));# Using P-31m (162) as example

# **Hexagonal**
AddPointGroupInfo("C6", "6", 168, "Hexagonal", Group(c(6)));
AddPointGroupInfo("C3h", "-6", 174, "Hexagonal");
AddPointGroupInfo("C6h", "6/m", 175, "Hexagonal");
AddPointGroupInfo("D6", "622", 177, "Hexagonal");
AddPointGroupInfo("C6v", "6mm", 183, "Hexagonal");
AddPointGroupInfo("D3h", "-6m2", 187, "Hexagonal", Group(c(3), 
    [[1,  0,  0],
     [0, -1,  0],
     [0,  0, -1]], #c2
    [[1,  0,  0],
     [0,  1,  0],
     [0,  0, -1]] #h
    ) );
AddPointGroupInfo("D6h", "6/mmm", 191, "Hexagonal");

# **Cubic**
AddPointGroupInfo("T", "23", 195, "Cubic", Group(s(4)^2,[[0, 0, 1],[1, 0, 0],[0, 1, 0]]));
AddPointGroupInfo("Th", "m-3", 200, "Cubic");
AddPointGroupInfo("O", "432", 207, "Cubic");
AddPointGroupInfo("Td", "-43m", 215, "Cubic", Group(s(4),[[0, 0, 1],[1, 0, 0],[0, 1, 0]]));
AddPointGroupInfo("Oh", "m-3m", 221, "Cubic");