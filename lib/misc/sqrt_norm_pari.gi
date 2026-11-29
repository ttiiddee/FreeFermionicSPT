# Adapted from https://github.com/OldAnchovyTopping/realrep
# Adapted from https://github.com/gap-packages/alnuth/blob/e13a7c36159c1475d0d2d63b9dea54fb36873fec/gap/kantin.gi

InstallMethod( Sqrt, "for a cyclotomic number", [ IsCyclotomic ], 
    function(cyc)
        if IsRat(cyc) then
            TryNextMethod();
        fi;

        return PariSqrt(cyc);
    end 
);

# CyclotomicToPolynomialString( cyc )
# It returns a polynomial which x stands for E(n). n is the conductor. E.g. -E(3)-3*E(3)^2 becomes "(0)*x^0+(-1)*x^1+(-3)*x^2".
InstallMethod( CyclotomicToPolynomialString, "for a cyclotomic number", [ IsCyclotomic ],
    function(cyc)
        local coeffs, str, i;

        coeffs := CoeffsCyc(cyc, Conductor(cyc));
        str := [];
        for i in [1..Length(coeffs)] do
            Add(str, Concatenation(["(", String(coeffs[i]), ")", "*x^", String(i-1)]));
            if i < Length(coeffs) then
                Add(str, "+");
            fi;
        od;

        str := Concatenation(str);

        return str;
    end 
);

# PariSqrt( cyc : returnFail := true )
# Transport the exact cyclotomic input to GP and decode its cyclotomic root.
# Optional fail is used by geometry searches that can skip unavailable axes;
# ordinary Sqrt/PariSqrt calls retain their error behavior.
InstallMethod(PariSqrt, "for a cyclotomic number", [ IsCyclotomic ],
    function(cyc)
        local dir, inputs, output, paricode, x, rst;

        # The package Alnuth is automatically loaded, so we can use AL_EXECUTABLE directly.
        # Test, whether AL_EXECUTABLE is set:
        if AL_EXECUTABLE = fail then
            Error( "AL_EXECUTABLE, the executable for PARI/GP, has to be set" );
        fi;

        # add the prepared code fragments for the calculations in PARI/GP
        dir := DirectoriesPackageLibrary("freefermionicSPT", "gp");
        # paricode := InputTextFile(Filename(AL_PATH, "norm_equation.gp"));
        paricode := InputTextFile(Filename(dir, "sqrt.gp"));

        inputs := Concatenation(["\n g = ", CyclotomicToPolynomialString(cyc), ";\n ", "n = ", String(Conductor(cyc)), ";\n ", "rst = iferr(sqrtInUniversalCyclotomics(g, n), ff_sqrt_error, [0]);\n ", "print(rst);"]);

        # execute PARI/GP
        Info(InfoAlnuth, 1, "executing PARI/GP with sqrt.gp");
        output := "";
        Process(
            DirectoryCurrent(),
            AL_EXECUTABLE,
            InputTextString(Concatenation(ReadAll(paricode), inputs)),
            OutputTextString(output, false),
            Concatenation(["-f", "-q"], [AL_STACKSIZE])
        );
        # close open input stream from file with GP code
        CloseStream(paricode);

        # Here we first take the cyclotomic degree N of the result from the output string, then we replace it by E(N).
        # Since we need to use EvalString to extract the second term of pari's output, x must be defined. Here, we replace x by 1.
        x := String(1);
        rst := ReplacedString(output, "x", x);
        rst := EvalString(rst);
        if not ( rst[1] = 1 ) then
            # A finite orthogonal representation need not admit a normalized
            # eigenbasis over cyclotomics. Geometry callers may decline it.
            if ValueOption("returnFail") = true then return fail; fi;
            Error("PariSqrt(cyc): no cyclotomic root was obtained (no root or PARI failure).");
        fi;
        x := Concatenation("E(", String(rst[2]), ")");
        rst := ReplacedString(output, "x", x);
        rst := EvalString(rst);

        return rst[3];
    end 
);

InstallMethod(PariNormEq, "for a cyclotomic number", [ IsCyclotomic ],
    function(cyc)
        local dir, inputs, output, paricode, x, rst;

        # The package Alnuth is automatically loaded, so we can use AL_EXECUTABLE directly.
        # Test, whether AL_EXECUTABLE is set:
        if AL_EXECUTABLE = fail then
            Error( "AL_EXECUTABLE, the executable for PARI/GP, has to be set" );
        fi;

        # add the prepared code fragments for the calculations in PARI/GP
        dir := DirectoriesPackageLibrary("freefermionicSPT", "gp");
        # paricode := InputTextFile(Filename(AL_PATH, "norm_equation.gp"));
        paricode := InputTextFile(Filename(dir, "norm.gp"));

        inputs := Concatenation(["\n g = ", CyclotomicToPolynomialString(cyc), ";\n ", "n = ", String(Conductor(cyc)), ";\n ", "[hassolution, m, f] = normInUniversalCyclotomicsNC(g, n);\n ", "print([hassolution, m, lift(f)]);"]);

        # execute PARI/GP
        Info(InfoAlnuth, 1, "executing PARI/GP with norm.gp");
        output := "";
        Process(
            DirectoryCurrent(),
            AL_EXECUTABLE,
            InputTextString(Concatenation(ReadAll(paricode), inputs)),
            OutputTextString(output, false),
            Concatenation(["-f", "-q"], [AL_STACKSIZE])
        );
        # close open input stream from file with GP code
        CloseStream(paricode);

        # Here we first take the cyclotomic degree N of the result from the output string, then we replace it by E(N).
        x := String(1);
        rst := ReplacedString(output, "x", x);
        rst := EvalString(rst);
        if not ( rst[1] = 1 ) then
            Error("PariSqrt(cyc) has no solutions.");
        fi;
        x := String(E(rst[2]));
        rst := ReplacedString(output, "x", x);
        rst := EvalString(rst);

        return rst[3];
    end 
);