# Sec. 4.1. The same two-orbital chain with chiral or particle-hole symmetry.
LoadPackage("freefermionicSPT");;
(function()
    local I2, sigmaX, sigmaY, sigmaZ, t1, t2, hop, block,
          chain, az, info, generators, model, answer;
    I2 := IdentityMat(2);
    sigmaX := [[0,1],[1,0]];
    sigmaY := [[0,-E(4)],[E(4),0]];
    sigmaZ := DiagonalMat([1,-1]);

    # H[n,n]=t1 sigma_z, H[n,n+1]=hop, H[n+1,n]=hop^*; epsilon=sigma_z.
    t1 := 0;  t2 := 1;
    hop := t2*(sigmaZ + E(4)*sigmaY)/2;

    # Sites are [n] with n an integer. The reverse bond is the Hermitian adjoint.
    block := function(x,y)
        if x = y then return t1*sigmaZ; fi;
        if y = x+[1] then return hop; fi;
        if y = x-[1] then return TransposedMat(ComplexConjugate(hop)); fi;
        return 0*sigmaZ;
    end;

    for chain in [["SSH","AIII"], ["Majorana","D"]] do
        az := chain[2];
        info := BuildSymmetryInfo(rec(template:="point", group:="C1",
                    dimension:=1, lift:="spinless", azClass:=az));
        # Both physical symmetries fix every site, square to +I and reverse H.
        # SSH uses the linear S=sigma_x; Majorana uses the antiunitary C=sigma_x K.
        generators := List(GeneratorsOfGroup(info.G), function(g)
            if IsOne(g) then return I2; fi;
            return sigmaX;
        end);
        model := rec(reference := sigmaZ, generators := generators,
            sitesInBall := r -> List([-Int(r)..Int(r)], n -> [n]),
            neighbors := x -> [x-[1], x, x+[1]], block := block);
        answer := RSClassifyRealSpace(info, model, 2);
        if answer.status <> "classified" then Error(az, ": ", answer); fi;
        Print(chain[1], " at R=2: ", answer.coordinates, "  moduli ", answer.moduli, "\n");
    od;
end)();
