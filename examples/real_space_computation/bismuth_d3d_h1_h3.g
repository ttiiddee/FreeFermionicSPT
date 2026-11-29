# Sec. 4.2 and Appendix D.1. H1, H3 and their direct sum in the D3d bismuth models.
LoadPackage("freefermionicSPT");;
(function()
    local sitesInBall, bismuthModel, I2, sigmaX, sigmaY, sigmaZ, gamma0, g1, g2, g3,
          basis, i, hops, U_s6_1, U_s6_3, U_mx, U_T, reference, onsite, H1, H3,
          stack, info, algebra, R, example, answer, elements;
    # This basis puts the catalog mirror my on the paper's x axis. The three
    # generators act as s6^-1, mx, T in Appendix D.1. Only T is antiunitary.
    info := BuildSymmetryInfo(rec(
        template := "point", group := "D3d", lift := "spin-half", azClass := "AII",
        spatialBasis := [[0,-1,0],[1,0,0],[0,0,1]]
    ));
    I2 := IdentityMat(2);
    sigmaX := [[0,1],[1,0]];
    sigmaY := [[0,-E(4)],[E(4),0]];
    sigmaZ := DiagonalMat([1,-1]);
    gamma0 := KroneckerProduct(I2,sigmaZ);
    g1 := KroneckerProduct(sigmaZ,sigmaX);
    g2 := -KroneckerProduct(I2,sigmaY);
    g3 := KroneckerProduct(sigmaX,sigmaX);
    basis := [[1,0,0],[1/2,ER(3)/2,0],[0,0,1]];
    reference := -gamma0;
    onsite := -3*gamma0;

    # Each row is [integer displacement, H1[n,n+delta], H3[n,n+delta]].
    # The rows of basis are the physical primitive vectors; reverse bonds are adjoints.
    i := E(4);
    hops := [
        [[ 1, 0,0], gamma0/2-2*i*g1/3,                gamma0/2+i*g1],
        [[ 0, 1,0], gamma0/2-i*g1/3-i*ER(3)*g2/3,    gamma0/2-i*g1],
        [[-1, 1,0], gamma0/2+i*g1/3-i*ER(3)*g2/3,    gamma0/2+i*g1],
        [[ 0, 0,1], gamma0-i*g3,                      gamma0-i*g3],
        [[ 1, 1,0], 0*g2,                             i*g2/(3*ER(3))],
        [[-1, 2,0], 0*g2,                            -i*g2/(3*ER(3))],
        [[-2, 1,0], 0*g2,                             i*g2/(3*ER(3))]
    ];

    U_s6_1 := DiagonalMat([E(3)^-1,-E(3),E(3),-E(3)^-1]);
    U_s6_3 := gamma0;
    U_mx := i*KroneckerProduct(sigmaX,I2);
    U_T := KroneckerProduct(sigmaY,I2);  # matrix part of time reversal

    # n=(a,b,c) labels x=n*basis with squared length a^2+a*b+b^2+c^2.
    sitesInBall := function(r)
        local bound, axis, sites, n, a, b, c;
        bound := Int(2*r)+1;  # Each primitive coordinate has absolute value <= 2r.
        axis := [-bound..bound];
        sites := [];
        for n in IteratorOfCartesianProduct([axis,axis,axis]) do
            a := n[1]; b := n[2]; c := n[3];
            if a^2+a*b+b^2+c^2 <= r^2 then Add(sites,n*basis); fi;
        od;
        return sites;
    end;

    bismuthModel := function(ref, generators, onsiteBlock, forward)
        local steps, blocks, block;
        steps := List(forward, row -> row[1]*basis);
        blocks := List(forward, row -> row[2]);
        steps := Concatenation(steps, -steps);
        blocks := Concatenation(blocks, List(blocks, m -> TransposedMat(ComplexConjugate(m))));
        block := function(x,y)
            local k;
            if x=y then return onsiteBlock; fi;
            k := Position(steps,y-x);
            if k=fail then return 0*ref; fi;
            return blocks[k];
        end;
        return rec(reference := ref, generators := generators, sitesInBall := sitesInBall,
            neighbors := x -> Concatenation([x],List(steps,v -> x+v)), block := block);
    end;
    H1 := bismuthModel(reference, [U_s6_1^-1,U_mx,U_T], onsite,
        List(Filtered(hops, row -> not IsZero(row[2])), row -> [row[1],row[2]]));
    H3 := bismuthModel(reference, [U_s6_3^-1,U_mx,U_T], onsite,
        List(hops, row -> [row[1],row[3]]));
    stack := bismuthModel(DirectSumMat(reference,reference),
        [DirectSumMat(U_s6_1^-1,U_s6_3^-1), DirectSumMat(U_mx,U_mx), DirectSumMat(U_T,U_T)],
        DirectSumMat(onsite,onsite), List(hops, row -> [row[1],DirectSumMat(row[2],row[3])]));

    # Reuse one algebra so all three models have the same GAP generators.
    algebra := TwistedGroupCliffordAlgebra(info);

    for R in [2,3] do
        elements := [];
        for example in [["H1",H1], ["H3",H3], ["H1 + H3",stack]] do
            answer := RSClassifyRealSpace(algebra, example[2], R);
            if answer.status <> "classified" then Error(example[1], ": ", answer); fi;
            Add(elements, answer.element);
            Print(example[1], " at R=", R, ": ", answer.coordinates, "  moduli ", answer.moduli, "\n");
        od;
        if elements[1]+elements[2] <> elements[3] then Error("direct-sum indices disagree"); fi;
    od;
end)();
