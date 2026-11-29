# Sec. 4.4 and Appendix D.3. A BdG Hamiltonian with magnetic spin point group 8.87.
LoadPackage("freefermionicSPT");;
(function()
    local I2, sigmaX, sigmaY, sigmaZ, tensor, gamma0, gamma,
          onsite, sitesInBall, steps, forward, blocks, block, U_mx, U_my, U_mz, U_C, U_yz, generators, info, algebra, model, R, answer;
    I2 := IdentityMat(2);
    sigmaX := [[0,1],[1,0]];
    sigmaY := [[0,-E(4)],[E(4),0]];
    sigmaZ := DiagonalMat([1,-1]);

    # The three tensor factors are Nambu, orbital and spin, in that order.
    tensor := function(a,b,c) return KroneckerProduct(a,KroneckerProduct(b,c)); end;
    gamma0 := tensor(sigmaZ,I2,I2);
    gamma := [tensor(sigmaX,sigmaX,sigmaX), -tensor(sigmaY,sigmaZ,sigmaZ),
              tensor(sigmaX,I2,sigmaZ)];
    onsite := n -> 2*gamma0;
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

    # The mirrors reverse x, y and z respectively. The pairing signs are (-1,+1,-1).
    # The matrices for the two primed mirrors and C multiply complex conjugation.
    U_mx :=  E(4)*tensor(I2,I2,sigmaZ);
    U_my :=  E(4)*tensor(I2,I2,sigmaY);
    U_mz := -E(4)*tensor(I2,I2,sigmaZ);
    U_C  := tensor(sigmaX,I2,I2);

    # The catalog generators are my' mz', mx my' mz', mx my'. Their pairing
    # signs are (-1,+1,-1), from chi(mx,my',mz')=(-1,+1,-1) in Appendix D.3.
    info := BuildSymmetryInfo(rec(
        template := "spin-point", group := "8.87", lift := "spin-half",
        system := "bdg", particleHoleSquare := 1,
        pairing := rec(kind := "character", representation := [-1,1,-1])
    ));

    # my' is antiunitary, so the product my' mz' conjugates the matrix of mz'.
    # The template normalizes the antiunitary pairing phases. In that convention
    # the particle-hole operator is i times the paper's C, with the same square +I.
    U_yz := U_my*ComplexConjugate(U_mz);
    generators := [U_yz, U_mx*U_yz, U_mx*U_my, E(4)*U_C];
    algebra := TwistedGroupCliffordAlgebra(info);
    model := rec(reference := gamma0, generators := generators,
        sitesInBall := sitesInBall,
        neighbors := x -> Concatenation([x], List(steps, v -> x+v)), block := block);

    for R in [2,3] do
        answer := RSClassifyRealSpace(algebra, model, R);
        if answer.status <> "classified" then Error("8.87: ", answer); fi;
        Print("8.87 BdG at R=", R, ": ", answer.coordinates, "  moduli ", answer.moduli, "\n");
    od;
end)();
