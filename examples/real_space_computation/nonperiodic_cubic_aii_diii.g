# Sec. 4.3 and Appendix D.2. Nonperiodic AII and DIII models on the unit cubic lattice.
LoadPackage("freefermionicSPT");;
(function()
    local I2, sigmaX, sigmaY, sigmaZ, gamma0, gamma, nu,
          onsite, sitesInBall, steps, forward, blocks, block, U_T, U_C, az, info, generators, model, algebra, R, answer;
    I2 := IdentityMat(2);
    sigmaX := [[0,1],[1,0]];
    sigmaY := [[0,-E(4)],[E(4),0]];
    sigmaZ := DiagonalMat([1,-1]);

    gamma0 := KroneckerProduct(I2, sigmaZ);
    gamma := List([sigmaX,sigmaY,sigmaZ], s -> KroneckerProduct(s, sigmaX));
    # nu(n) uses the total number of ones in the binary expansions of |n_j|.
    nu := n -> (-1)^Sum(n, q -> Number(CoefficientsQadic(AbsInt(q),2), IsOne))/(1+n*n);
    onsite := n -> (-2+nu(n)/10)*gamma0;
    # Sites are integer triples in the Cartesian ball x*x <= r^2.
    sitesInBall := function(r)
        local axis, sites, x;
        axis := [-Int(r)..Int(r)];
        sites := [];
        for x in IteratorOfCartesianProduct([axis,axis,axis]) do
            if x*x <= r^2 then Add(sites,x); fi;
        od;
        return sites;
    end;
    steps := IdentityMat(3);
    forward := List([1..3], j -> (-gamma0-E(4)*gamma[j])/2);
    blocks := Concatenation(forward, List(forward, m -> TransposedMat(ComplexConjugate(m))));
    steps := Concatenation(steps, -steps);
    block := function(x,y)
        local k;
        if x = y then return onsite(x); fi;
        k := Position(steps,y-x);
        if k = fail then return 0*gamma0; fi;
        return blocks[k];
    end;

    U_T := E(4)*KroneckerProduct(sigmaY,I2);
    U_C := KroneckerProduct(sigmaY,sigmaY);
    for az in ["AII", "DIII"] do
        info := BuildSymmetryInfo(rec(template:="point", group:="C1",
                    dimension:=3, lift:="spinless", azClass:=az));
        # Both fix each site. T=U_T K preserves H and squares to -I.
        # DIII also imposes C=U_C K, which reverses H and squares to +I.
        generators := List(GeneratorsOfGroup(info.G), function(g)
            if IsOne(g) then return IdentityMat(4); fi;
            if IsOne(info.h(g)) then return U_T; fi;
            return U_C;
        end);
        model := rec(reference := gamma0, generators := generators, sitesInBall := sitesInBall,
            neighbors := x -> Concatenation([x], List(steps, v -> x+v)), block := block);
        algebra := TwistedGroupCliffordAlgebra(info);
        for R in [2,3] do
            answer := RSClassifyRealSpace(algebra, model, R);
            if answer.status <> "classified" then Error(az, ": ", answer); fi;
            Print(az, " at R=", R, ": ", answer.coordinates, "  moduli ", answer.moduli, "\n");
        od;
    od;
end)();
