# Geometry-frame convention for the existing point-group constructors.
# W=RealSpaceModule(A) carries the actual spatial action. The anomalyFrame
# option supplies rows of standard template axes in OrthogonalBasis(W);
# default identity preserves the original standard-coordinate interface.
# Use the same frame on each restricted WH because subgroup restriction keeps
# the Clifford coordinate order. Classification maps always use the original A.

# AnomalyPatternsCn( A, n )
InstallMethod( AnomalyPatternsCn, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupCn(n);
        cn := GeneratorsOfGroup(Gcry)[1];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..3],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local U, cls;

                    U := SubAlgebraModule(W, [ basisW[1], basisW[2] ]);
                    SetOrthogonalBasis(U, Basis(U, [ basisW[1], basisW[2] ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;

                    cls := ClassificationOfMoreSphere(A, U);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        rel := [
            [set[2], set[1]],   # X1 covers X0            
            [set[3], set[2]],   # X2 covers X1
            [set[4], set[3]]    # X3 covers X2
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Cn",n,frame);

        return rst;
    end 
);

# AnomalyPatternsSn( A, n )
InstallMethod( AnomalyPatternsSn, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, sn, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupSn(n);
        sn := GeneratorsOfGroup(Gcry)[1];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..6],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2 = G x_H S(U): the two exchanged latitude circles.
                # H is the full pole stabilizer, including onsite symmetries.
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local H, restriction, B, WH, basisH, U;

                    H := StabilizerOfVector(W, basisW[3]);
                    restriction := ClassificationOfSubgroupInfo(A, H);
                    B := restriction.B;
                    WH := RealSpaceModule(B);
                    basisH := FFSPTAPBasis(WH, frame);
                    U := SubAlgebraModule(WH, [basisH[1], basisH[2]]);
                    SetOrthogonalBasis(U, Basis(U, [basisH[1], basisH[2]]));
                    SetSignatureOfMetric(U, [0, 2]);
                    # Pull back the sphere image along K(A) -> K(B).
                    return PreImages(restriction.mapping,
                        ClassificationOfMoreSphere(B, U));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local U, cls;

                    U := SubAlgebraModule(W, [ basisW[1], basisW[2] ]);
                    SetOrthogonalBasis(U, Basis(U, [ basisW[1], basisW[2] ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;

                    cls := ClassificationOfMoreSphere(A, U);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 6 then
                # X6
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        # Manuscript generating arrows; caption equivalences are not imposed.
        # set[i+1] is X_i, and [upper, lower] represents lower -> upper.
        rel := [
            [set[2], set[1]], # X0 -> X1
            [set[3], set[2]], # X1 -> X2
            [set[4], set[3]], # X2 -> X3
            [set[5], set[3]], # X2 -> X4
            [set[6], set[4]], # X3 -> X5
            [set[6], set[5]], # X4 -> X5
            [set[7], set[6]] # X5 -> X6
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2: induced latitude circle, using restriction plus sphere.
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_6
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            if IsNiceInternalSymmetry(A) then
                # X_5
                kgrp_calc := GetAnomalyPatternByName(rst, "X5");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X4")))
                    );
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Sn",n,frame);

        return rst;
    end 
);

# AnomalyPatternsCnv( A, n )
InstallMethod( AnomalyPatternsCnv, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, my, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupCnv(n);
        cn := GeneratorsOfGroup(Gcry)[1];
        my := GeneratorsOfGroup(Gcry)[2];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..5],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := RotationMatrix(2 * n, 3, [1, 2]) * [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 5 then
                # X5
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local U, cls;

                    U := SubAlgebraModule(W, [ basisW[1], basisW[2] ]);
                    SetOrthogonalBasis(U, Basis(U, [ basisW[1], basisW[2] ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;

                    cls := ClassificationOfMoreSphere(A, U);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        rel := [
            [set[2], set[1]],   # X1 covers X0            
            [set[3], set[2]],   # X2 covers X1
            [set[6], set[3]],   # X5 covers X2
            [set[4], set[2]],   # X3 covers X1
            [set[6], set[4]],   # X5 covers X3
            [set[5], set[6]]    # X4 covers X5
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X5"));

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Cnv",n,frame);

        return rst;
    end 
);

# AnomalyPatternsCnh( A, n )
InstallMethod( AnomalyPatternsCnh, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, mz, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupCnh(n);
        cn := GeneratorsOfGroup(Gcry)[1];
        mz := GeneratorsOfGroup(Gcry)[2];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..9],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local U, cls;

                    U := SubAlgebraModule(W, [ basisW[1], basisW[2] ]);
                    SetOrthogonalBasis(U, Basis(U, [ basisW[1], basisW[2] ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;

                    cls := ClassificationOfMoreSphere(A, U);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 5 then
                # X5
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 9 then
                # X9
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    U := SubAlgebraModule(WH, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        rel := [
            [set[2], set[1]],   # X1 covers X0 (Added as requested)
            
            [set[3], set[2]],   # X2 covers X1 (Arrow 1 -> 2)
            [set[4], set[2]],   # X3 covers X1 (Arrow 1 -> 3)
            
            [set[6], set[3]],   # X5 covers X2 (Arrow 2 -> 5)
            [set[5], set[3]],   # X4 covers X2 (Arrow 2 -> 4)
            [set[7], set[3]],   # X6 covers X2 (Arrow 2 -> 6)
            
            [set[5], set[4]],   # X4 covers X3 (Arrow 3 -> 4)
            [set[7], set[4]],   # X6 covers X3 (Arrow 3 -> 6)
            
            [set[8], set[6]],   # X7 covers X5 (Arrow 5 -> 7)
            [set[9], set[5]],   # X8 covers X4 (Arrow 4 -> 8)
            [set[5], set[7]],   # X4 covers X6 (Arrow 6 -> 4)
            [set[8], set[7]],   # X7 covers X6 (Arrow 6 -> 7)
            
            [set[9], set[8]],   # X8 covers X7 (Arrow 7 -> 8)
            
            [set[10], set[9]]   # X9 covers X8 (Arrow 8 -> 9)
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_9
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X9"));
            if IsNiceInternalSymmetry(A) then
                # X_6
                kgrp_calc := GetAnomalyPatternByName(rst, "X6");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X3"))
                    ));
                fi;
                # X_7
                kgrp_calc := GetAnomalyPatternByName(rst, "X7");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X6"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Cnh",n,frame);

        return rst;
    end 
);

# AnomalyPatternsDn( A, n )
InstallMethod( AnomalyPatternsDn, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, c2, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupDn(n);
        cn := GeneratorsOfGroup(Gcry)[1];
        c2 := GeneratorsOfGroup(Gcry)[2];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..16],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point := [1, 0, 0];
                    point := RotationMatrix(4, 3, [1, 2])^(-1) * point; 
                    point := LinearCombination(FFSPTAPBasis(WH,frame), point);
                    U := SubAlgebraModule(WH, [ point, FFSPTAPBasis(WH,frame)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, FFSPTAPBasis(WH,frame)[3] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := RotationMatrix(2*n, 3, [1, 2]) * [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point := RotationMatrix(2*n, 3, [1, 2]) * [1, 0, 0];
                    point := RotationMatrix(4, 3, [1, 2])^(-1) * point; 
                    point := LinearCombination(FFSPTAPBasis(WH,frame), point);
                    U := SubAlgebraModule(WH, [ point, FFSPTAPBasis(WH,frame)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, FFSPTAPBasis(WH,frame)[3] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    U := SubAlgebraModule(WH, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 6 then
                # X6
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 7 then
                # X7
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := RotationMatrix(2*n, 3, [1,2]) * [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 8 then
                # X8
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 12 then
                # X12
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local U, cls;

                    U := SubAlgebraModule(W, [ basisW[1], basisW[2] ]);
                    SetOrthogonalBasis(U, Basis(U, [ basisW[1], basisW[2] ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;

                    cls := ClassificationOfMoreSphere(A, U);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 16 then
                # X16
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        rel := [
            [set[2], set[1]],   # X1 covers X0
            [set[3], set[2]],   # X2 covers X1
            [set[4], set[2]],   # X3 covers X1
            [set[5], set[2]],   # X4 covers X1
            [set[6], set[2]],   # X5 covers X1
            [set[7], set[2]],   # X6 covers X1
            [set[8], set[2]],   # X7 covers X1
            [set[9], set[2]],   # X8 covers X1
            [set[10], set[2]],  # X9 covers X1
            [set[11], set[2]],  # X10 covers X1
            [set[12], set[2]],  # X11 covers X1
            [set[13], set[2]],  # X12 covers X1
            [set[14], set[2]],  # X13 covers X1
            [set[16], set[2]],  # X15 covers X1
            [set[17], set[2]],  # X16 covers X1
            
            [set[6], set[3]],   # X5 covers X2
            [set[7], set[3]],   # X6 covers X2
            [set[10], set[3]],  # X9 covers X2
            [set[11], set[3]],  # X10 covers X2
            [set[12], set[3]],  # X11 covers X2
            [set[13], set[3]],  # X12 covers X2
            [set[14], set[3]],  # X13 covers X2
            [set[15], set[3]],  # X14 covers X2
            [set[16], set[3]],  # X15 covers X2
            [set[17], set[3]],  # X16 covers X2

            [set[6], set[4]],   # X5 covers X3
            [set[8], set[4]],   # X7 covers X3
            [set[10], set[4]],  # X9 covers X3
            [set[11], set[4]],  # X10 covers X3
            [set[12], set[4]],  # X11 covers X3
            [set[13], set[4]],  # X12 covers X3
            [set[14], set[4]],  # X13 covers X3
            [set[15], set[4]],  # X14 covers X3
            [set[16], set[4]],  # X15 covers X3
            [set[17], set[4]],  # X16 covers X3

            [set[6], set[5]],   # X5 covers X4
            [set[9], set[5]],   # X8 covers X4
            [set[10], set[5]],  # X9 covers X4
            [set[11], set[5]],  # X10 covers X4
            [set[12], set[5]],  # X11 covers X4
            [set[13], set[5]],  # X12 covers X4
            [set[14], set[5]],  # X13 covers X4
            [set[15], set[5]],  # X14 covers X4
            [set[16], set[5]],  # X15 covers X4
            [set[17], set[5]],  # X16 covers X4

            [set[10], set[6]],  # X9 covers X5
            [set[11], set[6]],  # X10 covers X5
            [set[12], set[6]],  # X11 covers X5
            [set[13], set[6]],  # X12 covers X5
            [set[14], set[6]],  # X13 covers X5
            [set[15], set[6]],  # X14 covers X5
            [set[16], set[6]],  # X15 covers X5
            [set[17], set[6]],  # X16 covers X5

            [set[10], set[7]],  # X9 covers X6
            [set[13], set[7]],  # X12 covers X6
            [set[14], set[7]],  # X13 covers X6
            [set[16], set[7]],  # X15 covers X6
            [set[17], set[7]],  # X16 covers X6

            [set[11], set[8]],  # X10 covers X7
            [set[13], set[8]],  # X12 covers X7
            [set[15], set[8]],  # X14 covers X7
            [set[16], set[8]],  # X15 covers X7
            [set[17], set[8]],  # X16 covers X7

            [set[12], set[9]],  # X11 covers X8
            [set[14], set[9]],  # X13 covers X8
            [set[15], set[9]],  # X14 covers X8
            [set[16], set[9]],  # X15 covers X8
            [set[17], set[9]],  # X16 covers X8

            [set[13], set[10]], # X12 covers X9
            [set[14], set[10]], # X13 covers X9
            [set[16], set[10]], # X15 covers X9
            [set[17], set[10]], # X16 covers X9

            [set[13], set[11]], # X12 covers X10
            [set[15], set[11]], # X14 covers X10
            [set[16], set[11]], # X15 covers X10
            [set[17], set[11]], # X16 covers X10

            [set[14], set[12]], # X13 covers X11
            [set[15], set[12]], # X14 covers X11
            [set[16], set[12]], # X15 covers X11
            [set[17], set[12]], # X16 covers X11

            [set[16], set[13]], # X15 covers X12
            [set[17], set[13]], # X16 covers X12

            [set[16], set[14]], # X15 covers X13
            [set[17], set[14]], # X16 covers X13

            [set[16], set[15]], # X15 covers X14
            [set[17], set[15]], # X16 covers X14

            [set[17], set[16]]  # X16 covers X15
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_6
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_12
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X12"));
            # X_16
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X16"));
            if IsNiceInternalSymmetry(A) then
                # X_5
                kgrp_calc := GetAnomalyPatternByName(rst, "X5");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X4"))
                    ));
                fi;
                # X_9
                kgrp_calc := GetAnomalyPatternByName(rst, "X9");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X6"))
                    ));
                fi;
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X8"))
                    ));
                fi;
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X11"))
                    ));
                fi;
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X7")),
                        KGroup(GetAnomalyPatternByName(rst, "X11"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Dn",n,frame);

        return rst;
    end 
);

# AnomalyPatternsDnh( A, n )
InstallMethod( AnomalyPatternsDnh, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, c2, mz, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupDnh(n);
        cn := GeneratorsOfGroup(Gcry)[1];
        c2 := GeneratorsOfGroup(Gcry)[2];
        mz := GeneratorsOfGroup(Gcry)[3];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..29],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [1, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := RotationMatrix(2*n, 3, [1,2]) * [1, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := RotationMatrix(4*n, 3, [1,2]) * [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 5 then
                # X5
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 6 then
                # X6
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 7 then
                # X7
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := RotationMatrix(2*n, 3, [1,2]) * [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 8 then
                # X8
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    U := SubAlgebraModule(WH, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 9 then
                # X9
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point := [1, 0, 0];
                    point := RotationMatrix(4, 3, [1, 2])^(-1) * point; 
                    point := LinearCombination(FFSPTAPBasis(WH,frame), point);
                    U := SubAlgebraModule(WH, [ point, FFSPTAPBasis(WH,frame)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, FFSPTAPBasis(WH,frame)[3] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 10 then
                # X10
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := RotationMatrix(2*n, 3, [1,2]) * [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point := RotationMatrix(2*n, 3, [1,2]) * [1, 0, 0];
                    point := RotationMatrix(4, 3, [1, 2])^(-1) * point; 
                    point := LinearCombination(FFSPTAPBasis(WH,frame), point);
                    U := SubAlgebraModule(WH, [ point, FFSPTAPBasis(WH,frame)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, FFSPTAPBasis(WH,frame)[3] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 19 then
                # X19
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local U, cls;

                    U := SubAlgebraModule(W, [ basisW[1], basisW[2] ]);
                    SetOrthogonalBasis(U, Basis(U, [ basisW[1], basisW[2] ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;

                    cls := ClassificationOfMoreSphere(A, U);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 29 then
                # X29
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i in [22, 23, 24] then
                # Mixed three-vertex graphs: one complete mirror edge and
                # interior connections. X22/X23/X24 retain the L/R/B edge.
                # No direct mass solver is installed; use order bounds only.
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        # set[i+1] is X_i. Relations are [upper, lower], so
        # [set[j+1], set[i+1]] denotes the arrow X_i -> X_j.
        # Manuscript generating arrows; caption equivalences are not imposed.
        # set[i+1] is X_i, and [upper, lower] represents lower -> upper.
        rel := [
            [set[2], set[1]], # X0 -> X1
            [set[3], set[2]], # X1 -> X2
            [set[4], set[2]], # X1 -> X3
            [set[5], set[2]], # X1 -> X4
            [set[9], set[3]], # X2 -> X8
            [set[10], set[3]], # X2 -> X9
            [set[9], set[4]], # X3 -> X8
            [set[11], set[4]], # X3 -> X10
            [set[10], set[5]], # X4 -> X9
            [set[11], set[5]], # X4 -> X10
            [set[14], set[6]], # X5 -> X13
            [set[13], set[7]], # X6 -> X12
            [set[12], set[8]], # X7 -> X11
            [set[6], set[9]], # X8 -> X5
            [set[21], set[9]], # X8 -> X20
            [set[7], set[10]], # X9 -> X6
            [set[21], set[10]], # X9 -> X20
            [set[8], set[11]], # X10 -> X7
            [set[21], set[11]], # X10 -> X20
            [set[16], set[12]], # X11 -> X15
            [set[17], set[12]], # X11 -> X16
            [set[15], set[13]], # X12 -> X14
            [set[17], set[13]], # X12 -> X16
            [set[15], set[14]], # X13 -> X14
            [set[16], set[14]], # X13 -> X15
            [set[18], set[15]], # X14 -> X17
            [set[22], set[15]], # X14 -> X21
            [set[19], set[16]], # X15 -> X18
            [set[22], set[16]], # X15 -> X21
            [set[20], set[17]], # X16 -> X19
            [set[22], set[17]], # X16 -> X21
            [set[23], set[18]], # X17 -> X22
            [set[24], set[19]], # X18 -> X23
            [set[25], set[20]], # X19 -> X24
            [set[12], set[21]], # X20 -> X11
            [set[13], set[21]], # X20 -> X12
            [set[14], set[21]], # X20 -> X13
            [set[23], set[22]], # X21 -> X22
            [set[24], set[22]], # X21 -> X23
            [set[25], set[22]], # X21 -> X24
            [set[26], set[23]], # X22 -> X25
            [set[27], set[23]], # X22 -> X26
            [set[26], set[24]], # X23 -> X25
            [set[28], set[24]], # X23 -> X27
            [set[27], set[25]], # X24 -> X26
            [set[28], set[25]], # X24 -> X27
            [set[29], set[26]], # X25 -> X28
            [set[29], set[27]], # X26 -> X28
            [set[29], set[28]], # X27 -> X28
            [set[30], set[29]] # X28 -> X29
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_6
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_9
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X9"));
            # X_10
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X10"));
            # X_19
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X19"));
            # X_29
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X29"));
            if IsNiceInternalSymmetry(A) then
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X7")),
                        KGroup(GetAnomalyPatternByName(rst, "X9"))
                    ));
                fi;
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X10"))
                    ));
                fi;
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X9"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X6"))
                    ));
                fi;
                # X_15
                kgrp_calc := GetAnomalyPatternByName(rst, "X15");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_16
                kgrp_calc := GetAnomalyPatternByName(rst, "X16");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_20
                kgrp_calc := GetAnomalyPatternByName(rst, "X20");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X4"))
                    ));
                fi;
                # X_21
                kgrp_calc := GetAnomalyPatternByName(rst, "X21");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Dnh",n,frame);

        return rst;
    end 
);

# AnomalyPatternsDnd( A, n )
InstallMethod( AnomalyPatternsDnd, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, s2n, my, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupDnd(n);
        s2n := GeneratorsOfGroup(Gcry)[1];
        my := GeneratorsOfGroup(Gcry)[2];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..13],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := RotationMatrix(4*n, 3, [1, 2]) * [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 5 then
                # X5
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [0, 0, 1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 10 then
                # X10
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local U, cls;

                    U := SubAlgebraModule(W, [ basisW[1], basisW[2] ]);
                    SetOrthogonalBasis(U, Basis(U, [ basisW[1], basisW[2] ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;

                    cls := ClassificationOfMoreSphere(A, U);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 13 then
                # X13
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := RotationMatrix(4*n, 3, [1, 2]) * [1, 0, 0];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point := RotationMatrix(4*n, 3, [1, 2]) * [1, 0, 0];
                    point := RotationMatrix(4, 3, [1, 2])^(-1) * point; 
                    point := LinearCombination(FFSPTAPBasis(WH,frame), point);
                    U := SubAlgebraModule(WH, [ point, FFSPTAPBasis(WH,frame)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, FFSPTAPBasis(WH,frame)[3] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        rel := [
            [set[2], set[1]],   # X1 covers X0
            
            [set[3], set[2]],   # X2 covers X1
            [set[4], set[2]],   # X3 covers X1
            
            [set[5], set[3]],   # X4 covers X2
            [set[8], set[3]],   # X7 covers X2
            
            [set[7], set[4]],   # X6 covers X3
            
            [set[11], set[5]],  # X10 covers X4
            
            [set[8], set[7]],   # X7 covers X6
            [set[6], set[7]],   # X5 covers X6
            
            [set[11], set[8]],  # X10 covers X7
            [set[9], set[8]],   # X8 covers X7
            
            [set[9], set[6]],   # X8 covers X5
            
            [set[12], set[11]], # X11 covers X10
            
            [set[12], set[9]],  # X11 covers X8
            [set[10], set[9]],  # X9 covers X8
            
            [set[13], set[12]], # X12 covers X11
            [set[13], set[10]], # X12 covers X9
            
            [set[14], set[13]]  # X13 covers X12
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc, point;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_10
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X10"));
            # X_13
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X13"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            if IsNiceInternalSymmetry(A) then
                # X_7
                kgrp_calc := GetAnomalyPatternByName(rst, "X7");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X3"))
                    ));
                fi;
                # X_8
                kgrp_calc := GetAnomalyPatternByName(rst, "X8");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X5"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X4")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X4")),
                        KGroup(GetAnomalyPatternByName(rst, "X5"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Dnd",n,frame);

        return rst;
    end 
);

# AnomalyPatternsT( A )
InstallMethod( AnomalyPatternsT, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, c2, c3, v1, v2, v3, v4, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupT();
        c2 := GeneratorsOfGroup(Gcry)[1];
        c3 := GeneratorsOfGroup(Gcry)[2];

        v1 := [0,0,1];
        v2 := [1,1,1];
        v3 := RotationMatrix(4,3,[1,2]) * [1, 1, 1];
        v4 := [0,1,0];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..16],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local Ry, Rz, BasisMatrix, e1, e2, point, point1, point2, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    Ry := [
                    [ 1/ER(3),       0, -ER(2)/ER(3) ],
                    [ 0,             1,  0           ],
                    [ ER(2)/ER(3),   0,  1/ER(3)     ]
                    ];
                    Rz := RotationMatrix(-8, 3, [1, 2]);
                    BasisMatrix := Ry * Rz;
                    e1 := BasisMatrix[1];
                    e2 := BasisMatrix[2];

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point1 := LinearCombination(FFSPTAPBasis(WH,frame), e1);
                    point2 := LinearCombination(FFSPTAPBasis(WH,frame), e2);
                    U := SubAlgebraModule(WH, [ point1, point2 ]);;
                    SetOrthogonalBasis(U, Basis(U, [ point1, point2 ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local Ry, Rz, BasisMatrix, e1, e2, point, point1, point2, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    Ry := [
                    [ 1/ER(3),       0, -ER(2)/ER(3) ],
                    [ 0,             1,  0           ],
                    [ ER(2)/ER(3),   0,  1/ER(3)     ]
                    ];
                    Rz := RotationMatrix(-8, 3, [1, 2]);
                    BasisMatrix := Ry * Rz;
                    e1 := RotationMatrix(4,3,[1,2]) * BasisMatrix[1];
                    e2 := RotationMatrix(4,3,[1,2]) * BasisMatrix[2];

                    point := v3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point1 := LinearCombination(FFSPTAPBasis(WH,frame), e1);
                    point2 := LinearCombination(FFSPTAPBasis(WH,frame), e2);
                    U := SubAlgebraModule(WH, [ point1, point2 ]);;
                    SetOrthogonalBasis(U, Basis(U, [ point1, point2 ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    U := SubAlgebraModule(WH, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 6 then
                # X6
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 7 then
                # X7
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 8 then
                # X8
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 16 then
                # X16
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        rel := [
            [set[2], set[1]],   # X1 covers X0
            [set[3], set[2]],   # X2 covers X1
            [set[4], set[2]],   # X3 covers X1
            [set[5], set[2]],   # X4 covers X1
            [set[6], set[2]],   # X5 covers X1
            [set[7], set[2]],   # X6 covers X1
            [set[8], set[2]],   # X7 covers X1
            [set[9], set[2]],   # X8 covers X1
            [set[10], set[2]],  # X9 covers X1
            [set[11], set[2]],  # X10 covers X1
            [set[12], set[2]],  # X11 covers X1
            [set[13], set[2]],  # X12 covers X1
            [set[14], set[2]],  # X13 covers X1
            [set[16], set[2]],  # X15 covers X1
            [set[17], set[2]],  # X16 covers X1
            
            [set[6], set[3]],   # X5 covers X2
            [set[7], set[3]],   # X6 covers X2
            [set[10], set[3]],  # X9 covers X2
            [set[11], set[3]],  # X10 covers X2
            [set[12], set[3]],  # X11 covers X2
            [set[13], set[3]],  # X12 covers X2
            [set[14], set[3]],  # X13 covers X2
            [set[15], set[3]],  # X14 covers X2
            [set[16], set[3]],  # X15 covers X2
            [set[17], set[3]],  # X16 covers X2

            [set[6], set[4]],   # X5 covers X3
            [set[8], set[4]],   # X7 covers X3
            [set[10], set[4]],  # X9 covers X3
            [set[11], set[4]],  # X10 covers X3
            [set[12], set[4]],  # X11 covers X3
            [set[13], set[4]],  # X12 covers X3
            [set[14], set[4]],  # X13 covers X3
            [set[15], set[4]],  # X14 covers X3
            [set[16], set[4]],  # X15 covers X3
            [set[17], set[4]],  # X16 covers X3

            [set[6], set[5]],   # X5 covers X4
            [set[9], set[5]],   # X8 covers X4
            [set[10], set[5]],  # X9 covers X4
            [set[11], set[5]],  # X10 covers X4
            [set[12], set[5]],  # X11 covers X4
            [set[13], set[5]],  # X12 covers X4
            [set[14], set[5]],  # X13 covers X4
            [set[15], set[5]],  # X14 covers X4
            [set[16], set[5]],  # X15 covers X4
            [set[17], set[5]],  # X16 covers X4

            [set[10], set[6]],  # X9 covers X5
            [set[11], set[6]],  # X10 covers X5
            [set[12], set[6]],  # X11 covers X5
            [set[13], set[6]],  # X12 covers X5
            [set[14], set[6]],  # X13 covers X5
            [set[15], set[6]],  # X14 covers X5
            [set[16], set[6]],  # X15 covers X5
            [set[17], set[6]],  # X16 covers X5

            [set[10], set[7]],  # X9 covers X6
            [set[13], set[7]],  # X12 covers X6
            [set[14], set[7]],  # X13 covers X6
            [set[16], set[7]],  # X15 covers X6
            [set[17], set[7]],  # X16 covers X6

            [set[11], set[8]],  # X10 covers X7
            [set[13], set[8]],  # X12 covers X7
            [set[15], set[8]],  # X14 covers X7
            [set[16], set[8]],  # X15 covers X7
            [set[17], set[8]],  # X16 covers X7

            [set[12], set[9]],  # X11 covers X8
            [set[14], set[9]],  # X13 covers X8
            [set[15], set[9]],  # X14 covers X8
            [set[16], set[9]],  # X15 covers X8
            [set[17], set[9]],  # X16 covers X8

            [set[13], set[10]], # X12 covers X9
            [set[14], set[10]], # X13 covers X9
            [set[16], set[10]], # X15 covers X9
            [set[17], set[10]], # X16 covers X9

            [set[13], set[11]], # X12 covers X10
            [set[15], set[11]], # X14 covers X10
            [set[16], set[11]], # X15 covers X10
            [set[17], set[11]], # X16 covers X10

            [set[14], set[12]], # X13 covers X11
            [set[15], set[12]], # X14 covers X11
            [set[16], set[12]], # X15 covers X11
            [set[17], set[12]], # X16 covers X11

            [set[16], set[13]], # X15 covers X12
            [set[17], set[13]], # X16 covers X12

            [set[16], set[14]], # X15 covers X13
            [set[17], set[14]], # X16 covers X13

            [set[16], set[15]], # X15 covers X14
            [set[17], set[15]], # X16 covers X14

            [set[17], set[16]]  # X16 covers X15
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_6
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_16
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X16"));
            if IsNiceInternalSymmetry(A) then
                # X_5
                kgrp_calc := GetAnomalyPatternByName(rst, "X5");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X4"))
                    ));
                fi;
                # X_9
                kgrp_calc := GetAnomalyPatternByName(rst, "X9");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X6"))
                    ));
                fi;
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X8"))
                    ));
                fi;
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X10"))
                    ));
                fi;
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X11"))
                    ));
                fi;
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X7")),
                        KGroup(GetAnomalyPatternByName(rst, "X11"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"T",0,frame);

        return rst;
    end 
);

# AnomalyPatternsTh( A )
InstallMethod( AnomalyPatternsTh, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, c2, c3, mz, v1, v2, v3, v4, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupTh();
        c2 := GeneratorsOfGroup(Gcry)[1];
        c3 := GeneratorsOfGroup(Gcry)[2];
        mz := GeneratorsOfGroup(Gcry)[3];

        v1 := [0,0,1];
        v2 := [1,1,1];
        v3 := RotationMatrix(4,3,[1,2]) * [1, 1, 1];
        v4 := [0,1,0];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..13],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local Ry, Rz, BasisMatrix, e1, e2, point, point1, point2, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    Ry := [
                    [ 1/ER(3),       0, -ER(2)/ER(3) ],
                    [ 0,             1,  0           ],
                    [ ER(2)/ER(3),   0,  1/ER(3)     ]
                    ];
                    Rz := RotationMatrix(-8, 3, [1, 2]);
                    BasisMatrix := Ry * Rz;
                    e1 := BasisMatrix[1];
                    e2 := BasisMatrix[2];

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point1 := LinearCombination(FFSPTAPBasis(WH,frame), e1);
                    point2 := LinearCombination(FFSPTAPBasis(WH,frame), e2);
                    U := SubAlgebraModule(WH, [ point1, point2 ]);;
                    SetOrthogonalBasis(U, Basis(U, [ point1, point2 ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := [0,1,1];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 5 then
                # X5
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 6 then
                # X6
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    U := SubAlgebraModule(WH, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 13 then
                # X13
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );

        rel := [
            [set[2], set[1]],   # X1 covers X0
            
            # X2..X13 covers X1
            [set[3], set[2]],   # X2 covers X1
            [set[4], set[2]],   # X3 covers X1
            [set[5], set[2]],   # X4 covers X1
            [set[6], set[2]],   # X5 covers X1
            [set[7], set[2]],   # X6 covers X1
            [set[8], set[2]],   # X7 covers X1
            [set[9], set[2]],   # X8 covers X1
            [set[10], set[2]],  # X9 covers X1
            [set[11], set[2]],  # X10 covers X1
            [set[12], set[2]],  # X11 covers X1
            [set[13], set[2]],  # X12 covers X1
            [set[14], set[2]],  # X13 covers X1

            # X5, X7..X13 covers X2
            [set[6], set[3]],   # X5 covers X2
            [set[8], set[3]],   # X7 covers X2
            [set[9], set[3]],   # X8 covers X2
            [set[10], set[3]],  # X9 covers X2
            [set[11], set[3]],  # X10 covers X2
            [set[12], set[3]],  # X11 covers X2
            [set[13], set[3]],  # X12 covers X2
            [set[14], set[3]],  # X13 covers X2

            # X4, X6..X13 covers X3
            [set[5], set[4]],   # X4 covers X3
            [set[7], set[4]],   # X6 covers X3
            [set[8], set[4]],   # X7 covers X3
            [set[9], set[4]],   # X8 covers X3
            [set[10], set[4]],  # X9 covers X3
            [set[11], set[4]],  # X10 covers X3
            [set[12], set[4]],  # X11 covers X3
            [set[13], set[4]],  # X12 covers X3
            [set[14], set[4]],  # X13 covers X3

            # X8, X9, X11, X12, X13 covers X4
            [set[9], set[5]],   # X8 covers X4
            [set[10], set[5]],  # X9 covers X4
            [set[12], set[5]],  # X11 covers X4
            [set[13], set[5]],  # X12 covers X4
            [set[14], set[5]],  # X13 covers X4

            # X10..X13 covers X5
            [set[11], set[6]],  # X10 covers X5
            [set[12], set[6]],  # X11 covers X5
            [set[13], set[6]],  # X12 covers X5
            [set[14], set[6]],  # X13 covers X5

            # X4, X7..X13 covers X6
            [set[5], set[7]],   # X4 covers X6
            [set[8], set[7]],   # X7 covers X6
            [set[9], set[7]],   # X8 covers X6
            [set[10], set[7]],  # X9 covers X6
            [set[11], set[7]],  # X10 covers X6
            [set[12], set[7]],  # X11 covers X6
            [set[13], set[7]],  # X12 covers X6
            [set[14], set[7]],  # X13 covers X6

            # X8..X13 covers X7
            [set[9], set[8]],   # X8 covers X7
            [set[10], set[8]],  # X9 covers X7
            [set[11], set[8]],  # X10 covers X7
            [set[12], set[8]],  # X11 covers X7
            [set[13], set[8]],  # X12 covers X7
            [set[14], set[8]],  # X13 covers X7

            # X9, X11, X12, X13 covers X8
            [set[10], set[9]],  # X9 covers X8
            [set[12], set[9]],  # X11 covers X8
            [set[13], set[9]],  # X12 covers X8
            [set[14], set[9]],  # X13 covers X8

            # X12, X13 covers X9
            [set[13], set[10]], # X12 covers X9
            [set[14], set[10]], # X13 covers X9

            # X11, X12, X13 covers X10
            [set[12], set[11]], # X11 covers X10
            [set[13], set[11]], # X12 covers X10
            [set[14], set[11]], # X13 covers X10

            # X12, X13 covers X11
            [set[13], set[12]], # X12 covers X11
            [set[14], set[12]], # X13 covers X11

            # X13 covers X12
            [set[14], set[13]]  # X13 covers X12
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_6
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_16
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X13"));

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_7
                kgrp_calc := GetAnomalyPatternByName(rst, "X7");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X6"))
                    ));
                fi;
                # X_8
                kgrp_calc := GetAnomalyPatternByName(rst, "X8");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X4"))
                    ));
                fi;
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X5"))
                    ));
                fi;
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X8"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Th",0,frame);

        return rst;
    end 
);

# AnomalyPatternsTd( A )
InstallMethod( AnomalyPatternsTd, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, s4, c3, v1, v2, v3, l1, l2, l3, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupTd();
        s4 := GeneratorsOfGroup(Gcry)[1];
        c3 := GeneratorsOfGroup(Gcry)[2];

        v1 := [0,0,1];
        v2 := [1,1,1];
        v3 := RotationMatrix(4,3,[1,2]) * v2;
        l1 := [1,1,1+1/10];
        l2 := RotationMatrix(4,3,[1,2]) * l1;
        l3 := [0,1,1];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..29],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := l1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := l2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := l3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 5 then
                # X5
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 6 then
                # X6
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 7 then
                # X7
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 8 then
                # X8
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    U := SubAlgebraModule(WH, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 9 then
                # X9
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local Ry, Rz, BasisMatrix, e1, e2, point, point1, point2, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    Ry := [
                    [ 1/ER(3),       0, -ER(2)/ER(3) ],
                    [ 0,             1,  0           ],
                    [ ER(2)/ER(3),   0,  1/ER(3)     ]
                    ];
                    Rz := RotationMatrix(-8, 3, [1, 2]);
                    BasisMatrix := Ry * Rz;
                    e1 := BasisMatrix[1];
                    e2 := BasisMatrix[2];

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point1 := LinearCombination(FFSPTAPBasis(WH,frame), e1);
                    point2 := LinearCombination(FFSPTAPBasis(WH,frame), e2);
                    U := SubAlgebraModule(WH, [ point1, point2 ]);;
                    SetOrthogonalBasis(U, Basis(U, [ point1, point2 ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 10 then
                # X10
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local Ry, Rz, BasisMatrix, e1, e2, point, point1, point2, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    Ry := [
                    [ 1/ER(3),       0, -ER(2)/ER(3) ],
                    [ 0,             1,  0           ],
                    [ ER(2)/ER(3),   0,  1/ER(3)     ]
                    ];
                    Rz := RotationMatrix(-8, 3, [1, 2]);
                    BasisMatrix := Ry * Rz;
                    e1 := RotationMatrix(4,3,[1,2]) * BasisMatrix[1];
                    e2 := RotationMatrix(4,3,[1,2]) * BasisMatrix[2];

                    point := v3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point1 := LinearCombination(FFSPTAPBasis(WH,frame), e1);
                    point2 := LinearCombination(FFSPTAPBasis(WH,frame), e2);
                    U := SubAlgebraModule(WH, [ point1, point2 ]);;
                    SetOrthogonalBasis(U, Basis(U, [ point1, point2 ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 29 then
                # X29
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i in [22, 23, 24] then
                # Mixed three-vertex graphs: one complete mirror edge and
                # interior connections. X22/X23/X24 retain the L/R/B edge.
                # No direct mass solver is installed; use order bounds only.
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        # Manuscript generating arrows; caption equivalences are not imposed.
        # set[i+1] is X_i, and [upper, lower] represents lower -> upper.
        rel := [
            [set[2], set[1]], # X0 -> X1
            [set[3], set[2]], # X1 -> X2
            [set[4], set[2]], # X1 -> X3
            [set[5], set[2]], # X1 -> X4
            [set[9], set[3]], # X2 -> X8
            [set[10], set[3]], # X2 -> X9
            [set[9], set[4]], # X3 -> X8
            [set[11], set[4]], # X3 -> X10
            [set[10], set[5]], # X4 -> X9
            [set[11], set[5]], # X4 -> X10
            [set[14], set[6]], # X5 -> X13
            [set[13], set[7]], # X6 -> X12
            [set[12], set[8]], # X7 -> X11
            [set[6], set[9]], # X8 -> X5
            [set[21], set[9]], # X8 -> X20
            [set[7], set[10]], # X9 -> X6
            [set[21], set[10]], # X9 -> X20
            [set[8], set[11]], # X10 -> X7
            [set[21], set[11]], # X10 -> X20
            [set[16], set[12]], # X11 -> X15
            [set[17], set[12]], # X11 -> X16
            [set[15], set[13]], # X12 -> X14
            [set[17], set[13]], # X12 -> X16
            [set[15], set[14]], # X13 -> X14
            [set[16], set[14]], # X13 -> X15
            [set[18], set[15]], # X14 -> X17
            [set[22], set[15]], # X14 -> X21
            [set[19], set[16]], # X15 -> X18
            [set[22], set[16]], # X15 -> X21
            [set[20], set[17]], # X16 -> X19
            [set[22], set[17]], # X16 -> X21
            [set[23], set[18]], # X17 -> X22
            [set[24], set[19]], # X18 -> X23
            [set[25], set[20]], # X19 -> X24
            [set[12], set[21]], # X20 -> X11
            [set[13], set[21]], # X20 -> X12
            [set[14], set[21]], # X20 -> X13
            [set[23], set[22]], # X21 -> X22
            [set[24], set[22]], # X21 -> X23
            [set[25], set[22]], # X21 -> X24
            [set[26], set[23]], # X22 -> X25
            [set[27], set[23]], # X22 -> X26
            [set[26], set[24]], # X23 -> X25
            [set[28], set[24]], # X23 -> X27
            [set[27], set[25]], # X24 -> X26
            [set[28], set[25]], # X24 -> X27
            [set[29], set[26]], # X25 -> X28
            [set[29], set[27]], # X26 -> X28
            [set[29], set[28]], # X27 -> X28
            [set[30], set[29]] # X28 -> X29
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_6
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_9
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X9"));
            # X_10
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X10"));
            # X_29
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X29"));
            if IsNiceInternalSymmetry(A) then
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X7")),
                        KGroup(GetAnomalyPatternByName(rst, "X9"))
                    ));
                fi;
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X10"))
                    ));
                fi;
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X9"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X6"))
                    ));
                fi;
                # X_15
                kgrp_calc := GetAnomalyPatternByName(rst, "X15");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_16
                kgrp_calc := GetAnomalyPatternByName(rst, "X16");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_20
                kgrp_calc := GetAnomalyPatternByName(rst, "X20");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X4"))
                    ));
                fi;
                # X_21
                kgrp_calc := GetAnomalyPatternByName(rst, "X21");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Td",0,frame);

        return rst;
    end 
);

# AnomalyPatternsO( A )
InstallMethod( AnomalyPatternsO, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, c4z, c4x, v1, v2, v3, v4, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupO();
        c4z := GeneratorsOfGroup(Gcry)[1];
        c4x := GeneratorsOfGroup(Gcry)[2];

        v1 := [1,1,1];
        v2 := [0,1,1];
        v3 := [0,0,1];
        v4 := RotationMatrix(4,3,[1,2]) * [1, 1, 1];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..16],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local e1, e2, point, point1, point2, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    e1 := [1, 0, 0];
                    e2 := [0, 1/ER(2), -1/ER(2)];

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point1 := LinearCombination(FFSPTAPBasis(WH,frame), e1);
                    point2 := LinearCombination(FFSPTAPBasis(WH,frame), e2);
                    U := SubAlgebraModule(WH, [ point1, point2 ]);;
                    SetOrthogonalBasis(U, Basis(U, [ point1, point2 ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := v3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    U := SubAlgebraModule(WH, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local Ry, Rz, BasisMatrix, e1, e2, point, point1, point2, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    Ry := [
                    [ 1/ER(3),       0, -ER(2)/ER(3) ],
                    [ 0,             1,  0           ],
                    [ ER(2)/ER(3),   0,  1/ER(3)     ]
                    ];
                    Rz := RotationMatrix(-8, 3, [1, 2]);
                    BasisMatrix := Ry * Rz;
                    e1 := BasisMatrix[1];
                    e2 := BasisMatrix[2];

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point1 := LinearCombination(FFSPTAPBasis(WH,frame), e1);
                    point2 := LinearCombination(FFSPTAPBasis(WH,frame), e2);
                    U := SubAlgebraModule(WH, [ point1, point2 ]);;
                    SetOrthogonalBasis(U, Basis(U, [ point1, point2 ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 6 then
                # X6
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 7 then
                # X7
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 8 then
                # X8
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 16 then
                # X16
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        rel := [
            [set[2], set[1]],   # X1 covers X0
            [set[3], set[2]],   # X2 covers X1
            [set[4], set[2]],   # X3 covers X1
            [set[5], set[2]],   # X4 covers X1
            [set[6], set[2]],   # X5 covers X1
            [set[7], set[2]],   # X6 covers X1
            [set[8], set[2]],   # X7 covers X1
            [set[9], set[2]],   # X8 covers X1
            [set[10], set[2]],  # X9 covers X1
            [set[11], set[2]],  # X10 covers X1
            [set[12], set[2]],  # X11 covers X1
            [set[13], set[2]],  # X12 covers X1
            [set[14], set[2]],  # X13 covers X1
            [set[16], set[2]],  # X15 covers X1
            [set[17], set[2]],  # X16 covers X1
            
            [set[6], set[3]],   # X5 covers X2
            [set[7], set[3]],   # X6 covers X2
            [set[10], set[3]],  # X9 covers X2
            [set[11], set[3]],  # X10 covers X2
            [set[12], set[3]],  # X11 covers X2
            [set[13], set[3]],  # X12 covers X2
            [set[14], set[3]],  # X13 covers X2
            [set[15], set[3]],  # X14 covers X2
            [set[16], set[3]],  # X15 covers X2
            [set[17], set[3]],  # X16 covers X2

            [set[6], set[4]],   # X5 covers X3
            [set[8], set[4]],   # X7 covers X3
            [set[10], set[4]],  # X9 covers X3
            [set[11], set[4]],  # X10 covers X3
            [set[12], set[4]],  # X11 covers X3
            [set[13], set[4]],  # X12 covers X3
            [set[14], set[4]],  # X13 covers X3
            [set[15], set[4]],  # X14 covers X3
            [set[16], set[4]],  # X15 covers X3
            [set[17], set[4]],  # X16 covers X3

            [set[6], set[5]],   # X5 covers X4
            [set[9], set[5]],   # X8 covers X4
            [set[10], set[5]],  # X9 covers X4
            [set[11], set[5]],  # X10 covers X4
            [set[12], set[5]],  # X11 covers X4
            [set[13], set[5]],  # X12 covers X4
            [set[14], set[5]],  # X13 covers X4
            [set[15], set[5]],  # X14 covers X4
            [set[16], set[5]],  # X15 covers X4
            [set[17], set[5]],  # X16 covers X4

            [set[10], set[6]],  # X9 covers X5
            [set[11], set[6]],  # X10 covers X5
            [set[12], set[6]],  # X11 covers X5
            [set[13], set[6]],  # X12 covers X5
            [set[14], set[6]],  # X13 covers X5
            [set[15], set[6]],  # X14 covers X5
            [set[16], set[6]],  # X15 covers X5
            [set[17], set[6]],  # X16 covers X5

            [set[10], set[7]],  # X9 covers X6
            [set[13], set[7]],  # X12 covers X6
            [set[14], set[7]],  # X13 covers X6
            [set[16], set[7]],  # X15 covers X6
            [set[17], set[7]],  # X16 covers X6

            [set[11], set[8]],  # X10 covers X7
            [set[13], set[8]],  # X12 covers X7
            [set[15], set[8]],  # X14 covers X7
            [set[16], set[8]],  # X15 covers X7
            [set[17], set[8]],  # X16 covers X7

            [set[12], set[9]],  # X11 covers X8
            [set[14], set[9]],  # X13 covers X8
            [set[15], set[9]],  # X14 covers X8
            [set[16], set[9]],  # X15 covers X8
            [set[17], set[9]],  # X16 covers X8

            [set[13], set[10]], # X12 covers X9
            [set[14], set[10]], # X13 covers X9
            [set[16], set[10]], # X15 covers X9
            [set[17], set[10]], # X16 covers X9

            [set[13], set[11]], # X12 covers X10
            [set[15], set[11]], # X14 covers X10
            [set[16], set[11]], # X15 covers X10
            [set[17], set[11]], # X16 covers X10

            [set[14], set[12]], # X13 covers X11
            [set[15], set[12]], # X14 covers X11
            [set[16], set[12]], # X15 covers X11
            [set[17], set[12]], # X16 covers X11

            [set[16], set[13]], # X15 covers X12
            [set[17], set[13]], # X16 covers X12

            [set[16], set[14]], # X15 covers X13
            [set[17], set[14]], # X16 covers X13

            [set[16], set[15]], # X15 covers X14
            [set[17], set[15]], # X16 covers X14

            [set[17], set[16]]  # X16 covers X15
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_6
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_16
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X16"));
            if IsNiceInternalSymmetry(A) then
                # X_5
                kgrp_calc := GetAnomalyPatternByName(rst, "X5");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X4"))
                    ));
                fi;
                # X_9
                kgrp_calc := GetAnomalyPatternByName(rst, "X9");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X6"))
                    ));
                fi;
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X8"))
                    ));
                fi;
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X10"))
                    ));
                fi;
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X11"))
                    ));
                fi;
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X7")),
                        KGroup(GetAnomalyPatternByName(rst, "X11"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"O",0,frame);

        return rst;
    end 
);

# AnomalyPatternsOh( A )
InstallMethod( AnomalyPatternsOh, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, c4z, c4x, mz, v1, v2, v3, l1, l2, l3, G, W, basisW, frame, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupOh();
        c4z := GeneratorsOfGroup(Gcry)[1];
        c4x := GeneratorsOfGroup(Gcry)[2];
        mz := GeneratorsOfGroup(Gcry)[3];

        v1 := [0,0,1];
        v2 := [1,1,1];
        v3 := [0,1,1];
        l1 := [1,1,1+1/10];
        l2 := [0,1,1+1/10];
        l3 := [1,2,2];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        frame := FFSPTAPFrame(W);
        basisW := FFSPTAPBasis(W,frame);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..29],
            function(i)
            local get_KGroup, rst;

            if i = 0 then
                # X0
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := Classification(A);

                    return SubFGAb(cls, GeneratorsOfAdditiveGroup(cls));
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 1 then
                # X1
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    # This is a generic point with trivial spatial stibilizer group.
                    point := [1, 1/10, 1/11];
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 2 then
                # X2
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := l1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 3 then
                # X3
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := l2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 4 then
                # X4
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := l3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 5 then
                # X5
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 6 then
                # X6
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 7 then
                # X7
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, cls;

                    point := v3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    cls := ClassificationOfSubgroup(A, H);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 8 then
                # X8
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local point, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    point := v1;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    U := SubAlgebraModule(WH, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ FFSPTAPBasis(WH,frame)[1], FFSPTAPBasis(WH,frame)[2] ]) );;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 9 then
                # X9
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local Ry, Rz, BasisMatrix, e1, e2, point, point1, point2, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    Ry := [
                    [ 1/ER(3),       0, -ER(2)/ER(3) ],
                    [ 0,             1,  0           ],
                    [ ER(2)/ER(3),   0,  1/ER(3)     ]
                    ];
                    Rz := RotationMatrix(-8, 3, [1, 2]);
                    BasisMatrix := Ry * Rz;
                    e1 := BasisMatrix[1];
                    e2 := BasisMatrix[2];

                    point := v2;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point1 := LinearCombination(FFSPTAPBasis(WH,frame), e1);
                    point2 := LinearCombination(FFSPTAPBasis(WH,frame), e2);
                    U := SubAlgebraModule(WH, [ point1, point2 ]);;
                    SetOrthogonalBasis(U, Basis(U, [ point1, point2 ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 10 then
                # X10
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local e1, e2, point, point1, point2, H, clsHinfo, clsH, B, WH, U, clsMS, f, cls;

                    e1 := [1, 0, 0];
                    e2 := [0, 1/ER(2), -1/ER(2)];

                    point := v3;
                    point := LinearCombination(basisW, point);
                    H := StabilizerOfVector(W, point);
                    clsHinfo := ClassificationOfSubgroupInfo(A, H);
                    clsH := clsHinfo.kernel;
                    # B is the algebra with H.
                    B := clsHinfo.B;
                    # WH is the real space rep of H.
                    WH := RealSpaceModule(B);
                    # U is the representation of H
                    point1 := LinearCombination(FFSPTAPBasis(WH,frame), e1);
                    point2 := LinearCombination(FFSPTAPBasis(WH,frame), e2);
                    U := SubAlgebraModule(WH, [ point1, point2 ]);;
                    SetOrthogonalBasis(U, Basis(U, [ point1, point2 ]));;
                    SetSignatureOfMetric(U, [0, Dimension(U)]);;
                    clsMS := ClassificationOfMoreSphere(B, U);
                    # f: clA -> clB
                    f := clsHinfo.mapping;
                    cls := PreImages(f, clsMS);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i = 29 then
                # X29
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
                get_KGroup := function()
                    local cls;

                    cls := ClassificationOfMoreSphere(A, W);

                    return cls;
                end;
                SetGetKGroup(rst, get_KGroup);
            elif i in [22, 23, 24] then
                # Mixed three-vertex graphs: one complete mirror edge and
                # interior connections. X22/X23/X24 retain the L/R/B edge.
                # No direct mass solver is installed; use order bounds only.
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            else
                rst := AnomalyPattern(fam, Concatenation("X", String(i)));
            fi;

            return rst;
            end 
        );
        # Manuscript generating arrows; caption equivalences are not imposed.
        # set[i+1] is X_i, and [upper, lower] represents lower -> upper.
        rel := [
            [set[2], set[1]], # X0 -> X1
            [set[3], set[2]], # X1 -> X2
            [set[4], set[2]], # X1 -> X3
            [set[5], set[2]], # X1 -> X4
            [set[9], set[3]], # X2 -> X8
            [set[10], set[3]], # X2 -> X9
            [set[9], set[4]], # X3 -> X8
            [set[11], set[4]], # X3 -> X10
            [set[10], set[5]], # X4 -> X9
            [set[11], set[5]], # X4 -> X10
            [set[14], set[6]], # X5 -> X13
            [set[13], set[7]], # X6 -> X12
            [set[12], set[8]], # X7 -> X11
            [set[6], set[9]], # X8 -> X5
            [set[21], set[9]], # X8 -> X20
            [set[7], set[10]], # X9 -> X6
            [set[21], set[10]], # X9 -> X20
            [set[8], set[11]], # X10 -> X7
            [set[21], set[11]], # X10 -> X20
            [set[16], set[12]], # X11 -> X15
            [set[17], set[12]], # X11 -> X16
            [set[15], set[13]], # X12 -> X14
            [set[17], set[13]], # X12 -> X16
            [set[15], set[14]], # X13 -> X14
            [set[16], set[14]], # X13 -> X15
            [set[18], set[15]], # X14 -> X17
            [set[22], set[15]], # X14 -> X21
            [set[19], set[16]], # X15 -> X18
            [set[22], set[16]], # X15 -> X21
            [set[20], set[17]], # X16 -> X19
            [set[22], set[17]], # X16 -> X21
            [set[23], set[18]], # X17 -> X22
            [set[24], set[19]], # X18 -> X23
            [set[25], set[20]], # X19 -> X24
            [set[12], set[21]], # X20 -> X11
            [set[13], set[21]], # X20 -> X12
            [set[14], set[21]], # X20 -> X13
            [set[23], set[22]], # X21 -> X22
            [set[24], set[22]], # X21 -> X23
            [set[25], set[22]], # X21 -> X24
            [set[26], set[23]], # X22 -> X25
            [set[27], set[23]], # X22 -> X26
            [set[26], set[24]], # X23 -> X25
            [set[28], set[24]], # X23 -> X27
            [set[27], set[25]], # X24 -> X26
            [set[28], set[25]], # X24 -> X27
            [set[29], set[26]], # X25 -> X28
            [set[29], set[27]], # X26 -> X28
            [set[29], set[28]], # X27 -> X28
            [set[30], set[29]] # X28 -> X29
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_6
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_9
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X9"));
            # X_10
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X10"));
            # X_29
            ClosureOfAnomalyPatterns(rst);
            KGroup(GetAnomalyPatternByName(rst, "X29"));
            if IsNiceInternalSymmetry(A) then
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X7")),
                        KGroup(GetAnomalyPatternByName(rst, "X9"))
                    ));
                fi;
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X10"))
                    ));
                fi;
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X9"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X6"))
                    ));
                fi;
                # X_15
                kgrp_calc := GetAnomalyPatternByName(rst, "X15");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_16
                kgrp_calc := GetAnomalyPatternByName(rst, "X16");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
                # X_20
                kgrp_calc := GetAnomalyPatternByName(rst, "X20");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X2")),
                        KGroup(GetAnomalyPatternByName(rst, "X3")),
                        KGroup(GetAnomalyPatternByName(rst, "X4"))
                    ));
                fi;
                # X_21
                kgrp_calc := GetAnomalyPatternByName(rst, "X21");
                if not HasKGroup(kgrp_calc) then
                    SetKGroup(kgrp_calc, Intersection(
                        KGroup(GetAnomalyPatternByName(rst, "X5")),
                        KGroup(GetAnomalyPatternByName(rst, "X6")),
                        KGroup(GetAnomalyPatternByName(rst, "X7"))
                    ));
                fi;
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);
        FFSPTAPRegister(rst,A,"Oh",0,frame);

        return rst;
    end 
);

# IsNiceSymmetry( A, point )
# It returns true, if the stabilizer group over point is a normal subgroup of G, and the classification of boundary states on that point only contains 0 and Z2.
InstallMethod( IsNiceSymmetry, "for a TwistedGroupCliffordAlgebra and a LeftAlgebraModuleElement", [ IsTwistedGroupCliffordAlgebra, IsLeftAlgebraModuleElement ], 
    function(A, point)
        local G, W, Gint, B, sc, nicepath;

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        Gint := StabilizerOfVector(W, point);

        B := SubalgebraBySubgroup(A, Gint);
        sc := ClassificationSymmetryClass(B);
        nicepath := ForAll(sc, 
            function(x)
                if x[1] = "real" then
                    if x[2] = 3 or x[2] = 7 then
                        return false;
                    else
                        return true;
                    fi;
                elif x[1] = "complex" then
                    if x[2] = 1 then
                        return false;
                    else
                        return true;
                    fi;
                fi;
            end 
        );

        if not IsNormal(G, Gint) or not nicepath then return false; fi;
        # Normality alone permits permutation of internal WA factors.
        # Only use the componentwise shortcut when nontrivial branch labels
        # are individually fixed by every physical group generator.
        if Length(sc)>1 then return FFSPTAPNiceFactorAction(A,Gint); fi;
        return true;
    end 
);

# IsVeryNiceSymmetry( A, point )
# It returns true, if the stabilizer group over point is a normal subgroup of G, and the classification of boundary states on that point only contains 0 and Z2.
InstallMethod( IsVeryNiceSymmetry, "for a TwistedGroupCliffordAlgebra and a LeftAlgebraModuleElement", [ IsTwistedGroupCliffordAlgebra, IsLeftAlgebraModuleElement ], 
    function(A, point)
        local G, W, Gint, B, sc, nicepath;

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        Gint := StabilizerOfVector(W, point);

        B := SubalgebraBySubgroup(A, Gint);
        sc := ClassificationSymmetryClass(B);
        nicepath := ForAll(sc, 
            function(x)
                if x[1] = "real" then
                    if x[2] = 0 or x[2] = 1 or x[2] = 3 or x[2] = 7 then
                        return false;
                    else
                        return true;
                    fi;
                elif x[1] = "complex" then
                    if x[2] = 1 then
                        return false;
                    else
                        return true;
                    fi;
                fi;
            end 
        );

        return IsNormal(G, Gint) and nicepath;
    end 
);

# It returns true, if the internal symmetry Gint is a normal subgroup of G, and the classification of boundary states under Gint only contains 0 and Z2.
InstallMethod( IsNiceInternalSymmetry, "TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local W, point;

        W := RealSpaceModule(A);
        point := FFSPTAPGenericPoint(W);
        
        return IsNiceSymmetry(A, point);
    end 
);

# It returns true, if the internal symmetry Gint is a normal subgroup of G, and the classification of boundary states under Gint only contains 0.
InstallMethod( IsVeryNiceInternalSymmetry, "TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local W, point;

        W := RealSpaceModule(A);
        point := FFSPTAPGenericPoint(W);
        
        return IsVeryNiceSymmetry(A, point);
    end 
);
