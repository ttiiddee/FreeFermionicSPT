# Editable tutorial model for Sec. 1.3-3. Read this file in GAP.
#! @BeginCode Own H GAP blocks
LoadPackage("freefermionicSPT");;
sx := [[0,1],[1,0]];;
sz := [[1,0],[0,-1]];;
hop := [[1,1],[-1,-1]]/2;;

onsite := function(n)
    if n = 0 then return sz/4; fi;
    return 0*sz;
end;;

block := function(x,y)
    local n, m;
    n := x[1]; m := y[1];
    if m = n then return onsite(n); fi;
    if m = n+1 then return hop; fi;
    if m = n-1 then return TransposedMat(ComplexConjugate(hop)); fi;
    return 0*sz;
end;;
#! @EndCode

#! @BeginCode Own H GAP symmetry
# S fixes the site, is linear (s=0), reverses H (h=1) and squares to +I.
info := BuildSymmetryInfo(rec(template := "point", group := "C1",
    dimension := 1, lift := "spinless", azClass := "AIII"));;
#! @EndCode

#! @BeginCode Own H GAP model
action := function(g)
    if IsOne(g) then return IdentityMat(2); fi;
    return sx;
end;;
model := rec(
    reference := sz,
    generators := List(GeneratorsOfGroup(info.G), action),
    sitesInBall := r -> List([-Int(r)..Int(r)], n -> [n]),
    neighbors := x -> [x-[1], x, x+[1]],
    block := block
);;
ans := RSClassifyRealSpace(info, model, 2);;
Print(ans.status, "\n");
if ans.status = "classified" then
    Print(ans.coordinates, " in group with moduli ", ans.moduli, "\n");
fi;
#! @EndCode
