# AnomalyPatternsCn( A, n )
InstallMethod( AnomalyPatternsCn, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, G, W, basisW, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupCn(n);
        cn := GeneratorsOfGroup(Gcry)[1];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);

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
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsSn( A, n )
InstallMethod( AnomalyPatternsSn, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, sn, G, W, basisW, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupSn(n);
        sn := GeneratorsOfGroup(Gcry)[1];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);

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
            elif i = 5 then
                # X5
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
            [set[5], set[3]],   # X4 covers X2
            [set[4], set[2]],   # X3 covers X1
            [set[5], set[4]],   # X4 covers X3
            [set[6], set[5]]    # X5 covers X4
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_5
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            if IsNiceInternalSymmetry(A) then
                # X_4
                kgrp_calc := GetAnomalyPatternByName(rst, "X4");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X3")))
                );
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsCnv( A, n )
InstallMethod( AnomalyPatternsCnv, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, my, G, W, basisW, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupCnv(n);
        cn := GeneratorsOfGroup(Gcry)[1];
        my := GeneratorsOfGroup(Gcry)[2];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);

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
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            KGroup(GetAnomalyPatternByName(rst, "X5"));

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsCnh( A, n )
InstallMethod( AnomalyPatternsCnh, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, mz, G, W, basisW, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupCnh(n);
        cn := GeneratorsOfGroup(Gcry)[1];
        mz := GeneratorsOfGroup(Gcry)[2];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);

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
                    U := SubAlgebraModule(WH, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]) );;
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
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_9
            KGroup(GetAnomalyPatternByName(rst, "X9"));
            if IsNiceInternalSymmetry(A) then
                # X_6
                kgrp_calc := GetAnomalyPatternByName(rst, "X6");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X3"))
                ));
                # X_7
                kgrp_calc := GetAnomalyPatternByName(rst, "X7");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X6"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsDn( A, n )
InstallMethod( AnomalyPatternsDn, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, c2, G, W, basisW, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupDn(n);
        cn := GeneratorsOfGroup(Gcry)[1];
        c2 := GeneratorsOfGroup(Gcry)[2];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);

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
                    point := LinearCombination(OrthogonalBasis(WH), point);
                    U := SubAlgebraModule(WH, [ point, OrthogonalBasis(WH)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, OrthogonalBasis(WH)[3] ]) );;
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
                    point := LinearCombination(OrthogonalBasis(WH), point);
                    U := SubAlgebraModule(WH, [ point, OrthogonalBasis(WH)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, OrthogonalBasis(WH)[3] ]) );;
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
                    U := SubAlgebraModule(WH, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]) );;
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
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_6
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_12
            KGroup(GetAnomalyPatternByName(rst, "X12"));
            # X_16
            KGroup(GetAnomalyPatternByName(rst, "X16"));
            if IsNiceInternalSymmetry(A) then
                # X_5
                kgrp_calc := GetAnomalyPatternByName(rst, "X5");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X4"))
                ));
                # X_9
                kgrp_calc := GetAnomalyPatternByName(rst, "X9");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X6"))
                ));
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X8"))
                ));
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X11"))
                ));
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X7")),
                    KGroup(GetAnomalyPatternByName(rst, "X11"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsDnh( A, n )
InstallMethod( AnomalyPatternsDnh, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, cn, c2, mz, G, W, basisW, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupDnh(n);
        cn := GeneratorsOfGroup(Gcry)[1];
        c2 := GeneratorsOfGroup(Gcry)[2];
        mz := GeneratorsOfGroup(Gcry)[3];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..26],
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
                    U := SubAlgebraModule(WH, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]) );;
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
                    point := LinearCombination(OrthogonalBasis(WH), point);
                    U := SubAlgebraModule(WH, [ point, OrthogonalBasis(WH)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, OrthogonalBasis(WH)[3] ]) );;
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
                    point := LinearCombination(OrthogonalBasis(WH), point);
                    U := SubAlgebraModule(WH, [ point, OrthogonalBasis(WH)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, OrthogonalBasis(WH)[3] ]) );;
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
            elif i = 26 then
                # X26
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
            # X0
            [set[2], set[1]],   # X1 covers X0

            # X1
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
            [set[15], set[2]],  # X14 covers X1
            [set[16], set[2]],  # X15 covers X1
            [set[17], set[2]],  # X16 covers X1
            [set[18], set[2]],  # X17 covers X1
            [set[19], set[2]],  # X18 covers X1
            [set[20], set[2]],  # X19 covers X1
            [set[21], set[2]],  # X20 covers X1
            [set[22], set[2]],  # X21 covers X1
            [set[23], set[2]],  # X22 covers X1
            [set[24], set[2]],  # X23 covers X1
            [set[25], set[2]],  # X24 covers X1
            [set[26], set[2]],  # X25 covers X1
            [set[27], set[2]],  # X26 covers X1

            # X2
            [set[6], set[3]],   # X5 covers X2
            [set[7], set[3]],   # X6 covers X2
            [set[9], set[3]],   # X8 covers X2
            [set[10], set[3]],  # X9 covers X2
            [set[12], set[3]],  # X11 covers X2
            [set[13], set[3]],  # X12 covers X2
            [set[14], set[3]],  # X13 covers X2
            [set[15], set[3]],  # X14 covers X2
            [set[16], set[3]],  # X15 covers X2
            [set[17], set[3]],  # X16 covers X2
            [set[18], set[3]],  # X17 covers X2
            [set[19], set[3]],  # X18 covers X2
            [set[20], set[3]],  # X19 covers X2
            [set[21], set[3]],  # X20 covers X2
            [set[22], set[3]],  # X21 covers X2
            [set[23], set[3]],  # X22 covers X2
            [set[24], set[3]],  # X23 covers X2
            [set[25], set[3]],  # X24 covers X2
            [set[26], set[3]],  # X25 covers X2
            [set[27], set[3]],  # X26 covers X2

            # X3
            [set[6], set[4]],   # X5 covers X3
            [set[8], set[4]],   # X7 covers X3
            [set[9], set[4]],   # X8 covers X3
            [set[11], set[4]],  # X10 covers X3
            [set[12], set[4]],  # X11 covers X3
            [set[13], set[4]],  # X12 covers X3
            [set[14], set[4]],  # X13 covers X3
            [set[15], set[4]],  # X14 covers X3
            [set[16], set[4]],  # X15 covers X3
            [set[17], set[4]],  # X16 covers X3
            [set[18], set[4]],  # X17 covers X3
            [set[19], set[4]],  # X18 covers X3
            [set[20], set[4]],  # X19 covers X3
            [set[21], set[4]],  # X20 covers X3
            [set[22], set[4]],  # X21 covers X3
            [set[23], set[4]],  # X22 covers X3
            [set[24], set[4]],  # X23 covers X3
            [set[25], set[4]],  # X24 covers X3
            [set[26], set[4]],  # X25 covers X3
            [set[27], set[4]],  # X26 covers X3

            # X4
            [set[7], set[5]],   # X6 covers X4
            [set[8], set[5]],   # X7 covers X4
            [set[10], set[5]],  # X9 covers X4
            [set[11], set[5]],  # X10 covers X4
            [set[12], set[5]],  # X11 covers X4
            [set[13], set[5]],  # X12 covers X4
            [set[14], set[5]],  # X13 covers X4
            [set[15], set[5]],  # X14 covers X4
            [set[16], set[5]],  # X15 covers X4
            [set[17], set[5]],  # X16 covers X4
            [set[18], set[5]],  # X17 covers X4
            [set[19], set[5]],  # X18 covers X4
            [set[20], set[5]],  # X19 covers X4
            [set[21], set[5]],  # X20 covers X4
            [set[22], set[5]],  # X21 covers X4
            [set[23], set[5]],  # X22 covers X4
            [set[24], set[5]],  # X23 covers X4
            [set[25], set[5]],  # X24 covers X4
            [set[26], set[5]],  # X25 covers X4
            [set[27], set[5]],  # X26 covers X4

            # X5
            [set[14], set[6]],  # X13 covers X5
            [set[15], set[6]],  # X14 covers X5
            [set[16], set[6]],  # X15 covers X5
            [set[18], set[6]],  # X17 covers X5
            [set[19], set[6]],  # X18 covers X5
            [set[22], set[6]],  # X21 covers X5
            [set[23], set[6]],  # X22 covers X5
            [set[24], set[6]],  # X23 covers X5
            [set[25], set[6]],  # X24 covers X5
            [set[26], set[6]],  # X25 covers X5
            [set[27], set[6]],  # X26 covers X5

            # X6
            [set[13], set[7]],  # X12 covers X6
            [set[15], set[7]],  # X14 covers X6
            [set[17], set[7]],  # X16 covers X6
            [set[18], set[7]],  # X17 covers X6
            [set[20], set[7]],  # X19 covers X6
            [set[22], set[7]],  # X21 covers X6
            [set[23], set[7]],  # X22 covers X6
            [set[24], set[7]],  # X23 covers X6
            [set[25], set[7]],  # X24 covers X6
            [set[26], set[7]],  # X25 covers X6
            [set[27], set[7]],  # X26 covers X6

            # X7
            [set[12], set[8]],  # X11 covers X7
            [set[16], set[8]],  # X15 covers X7
            [set[17], set[8]],  # X16 covers X7
            [set[19], set[8]],  # X18 covers X7
            [set[20], set[8]],  # X19 covers X7
            [set[22], set[8]],  # X21 covers X7
            [set[23], set[8]],  # X22 covers X7
            [set[24], set[8]],  # X23 covers X7
            [set[25], set[8]],  # X24 covers X7
            [set[26], set[8]],  # X25 covers X7
            [set[27], set[8]],  # X26 covers X7

            # X8
            [set[12], set[9]],  # X11 covers X8
            [set[13], set[9]],  # X12 covers X8
            [set[15], set[9]],  # X14 covers X8
            [set[16], set[9]],  # X15 covers X8
            [set[17], set[9]],  # X16 covers X8
            [set[18], set[9]],  # X17 covers X8
            [set[19], set[9]],  # X18 covers X8
            [set[20], set[9]],  # X19 covers X8
            [set[21], set[9]],  # X20 covers X8
            [set[22], set[9]],  # X21 covers X8
            [set[23], set[9]],  # X22 covers X8
            [set[24], set[9]],  # X23 covers X8
            [set[25], set[9]],  # X24 covers X8
            [set[26], set[9]],  # X25 covers X8
            [set[27], set[9]],  # X26 covers X8

            # X9
            [set[12], set[10]], # X11 covers X9
            [set[14], set[10]], # X13 covers X9
            [set[15], set[10]], # X14 covers X9
            [set[16], set[10]], # X15 covers X9
            [set[17], set[10]], # X16 covers X9
            [set[18], set[10]], # X17 covers X9
            [set[19], set[10]], # X18 covers X9
            [set[20], set[10]], # X19 covers X9
            [set[21], set[10]], # X20 covers X9
            [set[22], set[10]], # X21 covers X9
            [set[23], set[10]], # X22 covers X9
            [set[24], set[10]], # X23 covers X9
            [set[25], set[10]], # X24 covers X9
            [set[26], set[10]], # X25 covers X9
            [set[27], set[10]], # X26 covers X9

            # X10
            [set[13], set[11]], # X12 covers X10
            [set[14], set[11]], # X13 covers X10
            [set[15], set[11]], # X14 covers X10
            [set[16], set[11]], # X15 covers X10
            [set[17], set[11]], # X16 covers X10
            [set[18], set[11]], # X17 covers X10
            [set[19], set[11]], # X18 covers X10
            [set[20], set[11]], # X19 covers X10
            [set[21], set[11]], # X20 covers X10
            [set[22], set[11]], # X21 covers X10
            [set[23], set[11]], # X22 covers X10
            [set[24], set[11]], # X23 covers X10
            [set[25], set[11]], # X24 covers X10
            [set[26], set[11]], # X25 covers X10
            [set[27], set[11]], # X26 covers X10

            # X11
            [set[16], set[12]], # X15 covers X11
            [set[17], set[12]], # X16 covers X11
            [set[19], set[12]], # X18 covers X11
            [set[20], set[12]], # X19 covers X11
            [set[22], set[12]], # X21 covers X11
            [set[23], set[12]], # X22 covers X11
            [set[24], set[12]], # X23 covers X11
            [set[25], set[12]], # X24 covers X11
            [set[26], set[12]], # X25 covers X11
            [set[27], set[12]], # X26 covers X11

            # X12
            [set[15], set[13]], # X14 covers X12
            [set[17], set[13]], # X16 covers X12
            [set[18], set[13]], # X17 covers X12
            [set[20], set[13]], # X19 covers X12
            [set[22], set[13]], # X21 covers X12
            [set[23], set[13]], # X22 covers X12
            [set[24], set[13]], # X23 covers X12
            [set[25], set[13]], # X24 covers X12
            [set[26], set[13]], # X25 covers X12
            [set[27], set[13]], # X26 covers X12

            # X13
            [set[15], set[14]], # X14 covers X13
            [set[16], set[14]], # X15 covers X13
            [set[18], set[14]], # X17 covers X13
            [set[19], set[14]], # X18 covers X13
            [set[22], set[14]], # X21 covers X13
            [set[23], set[14]], # X22 covers X13
            [set[24], set[14]], # X23 covers X13
            [set[25], set[14]], # X24 covers X13
            [set[26], set[14]], # X25 covers X13
            [set[27], set[14]], # X26 covers X13

            # X14
            [set[18], set[15]], # X17 covers X14
            [set[22], set[15]], # X21 covers X14
            [set[23], set[15]], # X22 covers X14
            [set[24], set[15]], # X23 covers X14
            [set[25], set[15]], # X24 covers X14
            [set[26], set[15]], # X25 covers X14
            [set[27], set[15]], # X26 covers X14

            # X15
            [set[19], set[16]], # X18 covers X15
            [set[22], set[16]], # X21 covers X15
            [set[23], set[16]], # X22 covers X15
            [set[24], set[16]], # X23 covers X15
            [set[25], set[16]], # X24 covers X15
            [set[26], set[16]], # X25 covers X15
            [set[27], set[16]], # X26 covers X15

            # X16
            [set[20], set[17]], # X19 covers X16
            [set[22], set[17]], # X21 covers X16
            [set[23], set[17]], # X22 covers X16
            [set[24], set[17]], # X23 covers X16
            [set[25], set[17]], # X24 covers X16
            [set[26], set[17]], # X25 covers X16
            [set[27], set[17]], # X26 covers X16

            # X17
            [set[23], set[18]], # X22 covers X17
            [set[24], set[18]], # X23 covers X17
            [set[26], set[18]], # X25 covers X17
            [set[27], set[18]], # X26 covers X17

            # X18
            [set[23], set[19]], # X22 covers X18
            [set[25], set[19]], # X24 covers X18
            [set[26], set[19]], # X25 covers X18
            [set[27], set[19]], # X26 covers X18

            # X19
            [set[24], set[20]], # X23 covers X19
            [set[25], set[20]], # X24 covers X19
            [set[26], set[20]], # X25 covers X19
            [set[27], set[20]], # X26 covers X19

            # X20
            [set[12], set[21]], # X11 covers X20
            [set[13], set[21]], # X12 covers X20
            [set[14], set[21]], # X13 covers X20
            [set[15], set[21]], # X14 covers X20
            [set[16], set[21]], # X15 covers X20
            [set[17], set[21]], # X16 covers X20
            [set[18], set[21]], # X17 covers X20
            [set[19], set[21]], # X18 covers X20
            [set[20], set[21]], # X19 covers X20
            [set[22], set[21]], # X21 covers X20
            [set[23], set[21]], # X22 covers X20
            [set[24], set[21]], # X23 covers X20
            [set[25], set[21]], # X24 covers X20
            [set[26], set[21]], # X25 covers X20
            [set[27], set[21]], # X26 covers X20

            # X21
            [set[23], set[22]], # X22 covers X21
            [set[24], set[22]], # X23 covers X21
            [set[25], set[22]], # X24 covers X21
            [set[26], set[22]], # X25 covers X21
            [set[27], set[22]], # X26 covers X21

            # X22
            [set[26], set[23]], # X25 covers X22
            [set[27], set[23]], # X26 covers X22

            # X23
            [set[26], set[24]], # X25 covers X23
            [set[27], set[24]], # X26 covers X23

            # X24
            [set[26], set[25]], # X25 covers X24
            [set[27], set[25]],  # X26 covers X24
            
            # X25
            [set[27], set[26]]  # X26 covers X25
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_6
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_9
            KGroup(GetAnomalyPatternByName(rst, "X9"));
            # X_10
            KGroup(GetAnomalyPatternByName(rst, "X10"));
            # X_19
            KGroup(GetAnomalyPatternByName(rst, "X19"));
            # X_26
            KGroup(GetAnomalyPatternByName(rst, "X26"));
            if IsNiceInternalSymmetry(A) then
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X7")),
                    KGroup(GetAnomalyPatternByName(rst, "X9"))
                ));
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X10"))
                ));
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X9"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X6"))
                ));
                # X_15
                kgrp_calc := GetAnomalyPatternByName(rst, "X15");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_16
                kgrp_calc := GetAnomalyPatternByName(rst, "X16");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_20
                kgrp_calc := GetAnomalyPatternByName(rst, "X20");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X4"))
                ));
                # X_21
                kgrp_calc := GetAnomalyPatternByName(rst, "X21");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsDnd( A, n )
InstallMethod( AnomalyPatternsDnd, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra, IsInt ], 
    function(A, n)
        local Gcry, s2n, my, G, W, basisW, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupDnd(n);
        s2n := GeneratorsOfGroup(Gcry)[1];
        my := GeneratorsOfGroup(Gcry)[2];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);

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
                    point := LinearCombination(OrthogonalBasis(WH), point);
                    U := SubAlgebraModule(WH, [ point, OrthogonalBasis(WH)[3] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ point, OrthogonalBasis(WH)[3] ]) );;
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
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_10
            KGroup(GetAnomalyPatternByName(rst, "X10"));
            # X_13
            KGroup(GetAnomalyPatternByName(rst, "X13"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            if IsNiceInternalSymmetry(A) then
                # X_7
                kgrp_calc := GetAnomalyPatternByName(rst, "X7");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X3"))
                ));
                # X_8
                kgrp_calc := GetAnomalyPatternByName(rst, "X8");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X5"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X4")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X4")),
                    KGroup(GetAnomalyPatternByName(rst, "X5"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsT( A )
InstallMethod( AnomalyPatternsT, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, c2, c3, v1, v2, v3, v4, G, W, basisW, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupT();
        c2 := GeneratorsOfGroup(Gcry)[1];
        c3 := GeneratorsOfGroup(Gcry)[2];

        v1 := [0,0,1];
        v2 := [1,1,1];
        v3 := RotationMatrix(4,3,[1,2]) * [1, 1, 1];
        v4 := [0,1,0];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);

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
                    point1 := LinearCombination(OrthogonalBasis(WH), e1);
                    point2 := LinearCombination(OrthogonalBasis(WH), e2);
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
                    point1 := LinearCombination(OrthogonalBasis(WH), e1);
                    point2 := LinearCombination(OrthogonalBasis(WH), e2);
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
                    U := SubAlgebraModule(WH, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]) );;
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
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_6
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_16
            KGroup(GetAnomalyPatternByName(rst, "X16"));
            if IsNiceInternalSymmetry(A) then
                # X_5
                kgrp_calc := GetAnomalyPatternByName(rst, "X5");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X4"))
                ));
                # X_9
                kgrp_calc := GetAnomalyPatternByName(rst, "X9");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X6"))
                ));
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X8"))
                ));
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X10"))
                ));
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X11"))
                ));
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X7")),
                    KGroup(GetAnomalyPatternByName(rst, "X11"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsTh( A )
InstallMethod( AnomalyPatternsTh, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, c2, c3, mz, v1, v2, v3, v4, G, W, basisW, fam, set, rel, calc, rst;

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
        basisW := OrthogonalBasis(W);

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
                    point1 := LinearCombination(OrthogonalBasis(WH), e1);
                    point2 := LinearCombination(OrthogonalBasis(WH), e2);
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
                    U := SubAlgebraModule(WH, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]) );;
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
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_6
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_16
            KGroup(GetAnomalyPatternByName(rst, "X13"));

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_7
                kgrp_calc := GetAnomalyPatternByName(rst, "X7");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X6"))
                ));
                # X_8
                kgrp_calc := GetAnomalyPatternByName(rst, "X8");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X4"))
                ));
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X5"))
                ));
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X8"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsTd( A )
InstallMethod( AnomalyPatternsTd, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, s4, c3, v1, v2, v3, l1, l2, l3, G, W, basisW, fam, set, rel, calc, rst;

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
        basisW := OrthogonalBasis(W);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..26],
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
                    U := SubAlgebraModule(WH, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]) );;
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
                    point1 := LinearCombination(OrthogonalBasis(WH), e1);
                    point2 := LinearCombination(OrthogonalBasis(WH), e2);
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
                    point1 := LinearCombination(OrthogonalBasis(WH), e1);
                    point2 := LinearCombination(OrthogonalBasis(WH), e2);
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
            elif i = 26 then
                # X26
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
            # X0
            [set[2], set[1]],   # X1 covers X0

            # X1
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
            [set[15], set[2]],  # X14 covers X1
            [set[16], set[2]],  # X15 covers X1
            [set[17], set[2]],  # X16 covers X1
            [set[18], set[2]],  # X17 covers X1
            [set[19], set[2]],  # X18 covers X1
            [set[20], set[2]],  # X19 covers X1
            [set[21], set[2]],  # X20 covers X1
            [set[22], set[2]],  # X21 covers X1
            [set[23], set[2]],  # X22 covers X1
            [set[24], set[2]],  # X23 covers X1
            [set[25], set[2]],  # X24 covers X1
            [set[26], set[2]],  # X25 covers X1
            [set[27], set[2]],  # X26 covers X1

            # X2
            [set[6], set[3]],   # X5 covers X2
            [set[7], set[3]],   # X6 covers X2
            [set[9], set[3]],   # X8 covers X2
            [set[10], set[3]],  # X9 covers X2
            [set[12], set[3]],  # X11 covers X2
            [set[13], set[3]],  # X12 covers X2
            [set[14], set[3]],  # X13 covers X2
            [set[15], set[3]],  # X14 covers X2
            [set[16], set[3]],  # X15 covers X2
            [set[17], set[3]],  # X16 covers X2
            [set[18], set[3]],  # X17 covers X2
            [set[19], set[3]],  # X18 covers X2
            [set[20], set[3]],  # X19 covers X2
            [set[21], set[3]],  # X20 covers X2
            [set[22], set[3]],  # X21 covers X2
            [set[23], set[3]],  # X22 covers X2
            [set[24], set[3]],  # X23 covers X2
            [set[25], set[3]],  # X24 covers X2
            [set[26], set[3]],  # X25 covers X2
            [set[27], set[3]],  # X26 covers X2

            # X3
            [set[6], set[4]],   # X5 covers X3
            [set[8], set[4]],   # X7 covers X3
            [set[9], set[4]],   # X8 covers X3
            [set[11], set[4]],  # X10 covers X3
            [set[12], set[4]],  # X11 covers X3
            [set[13], set[4]],  # X12 covers X3
            [set[14], set[4]],  # X13 covers X3
            [set[15], set[4]],  # X14 covers X3
            [set[16], set[4]],  # X15 covers X3
            [set[17], set[4]],  # X16 covers X3
            [set[18], set[4]],  # X17 covers X3
            [set[19], set[4]],  # X18 covers X3
            [set[20], set[4]],  # X19 covers X3
            [set[21], set[4]],  # X20 covers X3
            [set[22], set[4]],  # X21 covers X3
            [set[23], set[4]],  # X22 covers X3
            [set[24], set[4]],  # X23 covers X3
            [set[25], set[4]],  # X24 covers X3
            [set[26], set[4]],  # X25 covers X3
            [set[27], set[4]],  # X26 covers X3

            # X4
            [set[7], set[5]],   # X6 covers X4
            [set[8], set[5]],   # X7 covers X4
            [set[10], set[5]],  # X9 covers X4
            [set[11], set[5]],  # X10 covers X4
            [set[12], set[5]],  # X11 covers X4
            [set[13], set[5]],  # X12 covers X4
            [set[14], set[5]],  # X13 covers X4
            [set[15], set[5]],  # X14 covers X4
            [set[16], set[5]],  # X15 covers X4
            [set[17], set[5]],  # X16 covers X4
            [set[18], set[5]],  # X17 covers X4
            [set[19], set[5]],  # X18 covers X4
            [set[20], set[5]],  # X19 covers X4
            [set[21], set[5]],  # X20 covers X4
            [set[22], set[5]],  # X21 covers X4
            [set[23], set[5]],  # X22 covers X4
            [set[24], set[5]],  # X23 covers X4
            [set[25], set[5]],  # X24 covers X4
            [set[26], set[5]],  # X25 covers X4
            [set[27], set[5]],  # X26 covers X4

            # X5
            [set[14], set[6]],  # X13 covers X5
            [set[15], set[6]],  # X14 covers X5
            [set[16], set[6]],  # X15 covers X5
            [set[18], set[6]],  # X17 covers X5
            [set[19], set[6]],  # X18 covers X5
            [set[22], set[6]],  # X21 covers X5
            [set[23], set[6]],  # X22 covers X5
            [set[24], set[6]],  # X23 covers X5
            [set[25], set[6]],  # X24 covers X5
            [set[26], set[6]],  # X25 covers X5
            [set[27], set[6]],  # X26 covers X5

            # X6
            [set[13], set[7]],  # X12 covers X6
            [set[15], set[7]],  # X14 covers X6
            [set[17], set[7]],  # X16 covers X6
            [set[18], set[7]],  # X17 covers X6
            [set[20], set[7]],  # X19 covers X6
            [set[22], set[7]],  # X21 covers X6
            [set[23], set[7]],  # X22 covers X6
            [set[24], set[7]],  # X23 covers X6
            [set[25], set[7]],  # X24 covers X6
            [set[26], set[7]],  # X25 covers X6
            [set[27], set[7]],  # X26 covers X6

            # X7
            [set[12], set[8]],  # X11 covers X7
            [set[16], set[8]],  # X15 covers X7
            [set[17], set[8]],  # X16 covers X7
            [set[19], set[8]],  # X18 covers X7
            [set[20], set[8]],  # X19 covers X7
            [set[22], set[8]],  # X21 covers X7
            [set[23], set[8]],  # X22 covers X7
            [set[24], set[8]],  # X23 covers X7
            [set[25], set[8]],  # X24 covers X7
            [set[26], set[8]],  # X25 covers X7
            [set[27], set[8]],  # X26 covers X7

            # X8
            [set[12], set[9]],  # X11 covers X8
            [set[13], set[9]],  # X12 covers X8
            [set[15], set[9]],  # X14 covers X8
            [set[16], set[9]],  # X15 covers X8
            [set[17], set[9]],  # X16 covers X8
            [set[18], set[9]],  # X17 covers X8
            [set[19], set[9]],  # X18 covers X8
            [set[20], set[9]],  # X19 covers X8
            [set[21], set[9]],  # X20 covers X8
            [set[22], set[9]],  # X21 covers X8
            [set[23], set[9]],  # X22 covers X8
            [set[24], set[9]],  # X23 covers X8
            [set[25], set[9]],  # X24 covers X8
            [set[26], set[9]],  # X25 covers X8
            [set[27], set[9]],  # X26 covers X8

            # X9
            [set[12], set[10]], # X11 covers X9
            [set[14], set[10]], # X13 covers X9
            [set[15], set[10]], # X14 covers X9
            [set[16], set[10]], # X15 covers X9
            [set[17], set[10]], # X16 covers X9
            [set[18], set[10]], # X17 covers X9
            [set[19], set[10]], # X18 covers X9
            [set[20], set[10]], # X19 covers X9
            [set[21], set[10]], # X20 covers X9
            [set[22], set[10]], # X21 covers X9
            [set[23], set[10]], # X22 covers X9
            [set[24], set[10]], # X23 covers X9
            [set[25], set[10]], # X24 covers X9
            [set[26], set[10]], # X25 covers X9
            [set[27], set[10]], # X26 covers X9

            # X10
            [set[13], set[11]], # X12 covers X10
            [set[14], set[11]], # X13 covers X10
            [set[15], set[11]], # X14 covers X10
            [set[16], set[11]], # X15 covers X10
            [set[17], set[11]], # X16 covers X10
            [set[18], set[11]], # X17 covers X10
            [set[19], set[11]], # X18 covers X10
            [set[20], set[11]], # X19 covers X10
            [set[21], set[11]], # X20 covers X10
            [set[22], set[11]], # X21 covers X10
            [set[23], set[11]], # X22 covers X10
            [set[24], set[11]], # X23 covers X10
            [set[25], set[11]], # X24 covers X10
            [set[26], set[11]], # X25 covers X10
            [set[27], set[11]], # X26 covers X10

            # X11
            [set[16], set[12]], # X15 covers X11
            [set[17], set[12]], # X16 covers X11
            [set[19], set[12]], # X18 covers X11
            [set[20], set[12]], # X19 covers X11
            [set[22], set[12]], # X21 covers X11
            [set[23], set[12]], # X22 covers X11
            [set[24], set[12]], # X23 covers X11
            [set[25], set[12]], # X24 covers X11
            [set[26], set[12]], # X25 covers X11
            [set[27], set[12]], # X26 covers X11

            # X12
            [set[15], set[13]], # X14 covers X12
            [set[17], set[13]], # X16 covers X12
            [set[18], set[13]], # X17 covers X12
            [set[20], set[13]], # X19 covers X12
            [set[22], set[13]], # X21 covers X12
            [set[23], set[13]], # X22 covers X12
            [set[24], set[13]], # X23 covers X12
            [set[25], set[13]], # X24 covers X12
            [set[26], set[13]], # X25 covers X12
            [set[27], set[13]], # X26 covers X12

            # X13
            [set[15], set[14]], # X14 covers X13
            [set[16], set[14]], # X15 covers X13
            [set[18], set[14]], # X17 covers X13
            [set[19], set[14]], # X18 covers X13
            [set[22], set[14]], # X21 covers X13
            [set[23], set[14]], # X22 covers X13
            [set[24], set[14]], # X23 covers X13
            [set[25], set[14]], # X24 covers X13
            [set[26], set[14]], # X25 covers X13
            [set[27], set[14]], # X26 covers X13

            # X14
            [set[18], set[15]], # X17 covers X14
            [set[22], set[15]], # X21 covers X14
            [set[23], set[15]], # X22 covers X14
            [set[24], set[15]], # X23 covers X14
            [set[25], set[15]], # X24 covers X14
            [set[26], set[15]], # X25 covers X14
            [set[27], set[15]], # X26 covers X14

            # X15
            [set[19], set[16]], # X18 covers X15
            [set[22], set[16]], # X21 covers X15
            [set[23], set[16]], # X22 covers X15
            [set[24], set[16]], # X23 covers X15
            [set[25], set[16]], # X24 covers X15
            [set[26], set[16]], # X25 covers X15
            [set[27], set[16]], # X26 covers X15

            # X16
            [set[20], set[17]], # X19 covers X16
            [set[22], set[17]], # X21 covers X16
            [set[23], set[17]], # X22 covers X16
            [set[24], set[17]], # X23 covers X16
            [set[25], set[17]], # X24 covers X16
            [set[26], set[17]], # X25 covers X16
            [set[27], set[17]], # X26 covers X16

            # X17
            [set[23], set[18]], # X22 covers X17
            [set[24], set[18]], # X23 covers X17
            [set[26], set[18]], # X25 covers X17
            [set[27], set[18]], # X26 covers X17

            # X18
            [set[23], set[19]], # X22 covers X18
            [set[25], set[19]], # X24 covers X18
            [set[26], set[19]], # X25 covers X18
            [set[27], set[19]], # X26 covers X18

            # X19
            [set[24], set[20]], # X23 covers X19
            [set[25], set[20]], # X24 covers X19
            [set[26], set[20]], # X25 covers X19
            [set[27], set[20]], # X26 covers X19

            # X20
            [set[12], set[21]], # X11 covers X20
            [set[13], set[21]], # X12 covers X20
            [set[14], set[21]], # X13 covers X20
            [set[15], set[21]], # X14 covers X20
            [set[16], set[21]], # X15 covers X20
            [set[17], set[21]], # X16 covers X20
            [set[18], set[21]], # X17 covers X20
            [set[19], set[21]], # X18 covers X20
            [set[20], set[21]], # X19 covers X20
            [set[22], set[21]], # X21 covers X20
            [set[23], set[21]], # X22 covers X20
            [set[24], set[21]], # X23 covers X20
            [set[25], set[21]], # X24 covers X20
            [set[26], set[21]], # X25 covers X20
            [set[27], set[21]], # X26 covers X20

            # X21
            [set[23], set[22]], # X22 covers X21
            [set[24], set[22]], # X23 covers X21
            [set[25], set[22]], # X24 covers X21
            [set[26], set[22]], # X25 covers X21
            [set[27], set[22]], # X26 covers X21

            # X22
            [set[26], set[23]], # X25 covers X22
            [set[27], set[23]], # X26 covers X22

            # X23
            [set[26], set[24]], # X25 covers X23
            [set[27], set[24]], # X26 covers X23

            # X24
            [set[26], set[25]], # X25 covers X24
            [set[27], set[25]],  # X26 covers X24
            
            # X25
            [set[27], set[26]]  # X26 covers X25
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_6
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_9
            KGroup(GetAnomalyPatternByName(rst, "X9"));
            # X_10
            KGroup(GetAnomalyPatternByName(rst, "X10"));
            # X_26
            KGroup(GetAnomalyPatternByName(rst, "X26"));
            if IsNiceInternalSymmetry(A) then
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X7")),
                    KGroup(GetAnomalyPatternByName(rst, "X9"))
                ));
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X10"))
                ));
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X9"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X6"))
                ));
                # X_15
                kgrp_calc := GetAnomalyPatternByName(rst, "X15");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_16
                kgrp_calc := GetAnomalyPatternByName(rst, "X16");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_20
                kgrp_calc := GetAnomalyPatternByName(rst, "X20");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X4"))
                ));
                # X_21
                kgrp_calc := GetAnomalyPatternByName(rst, "X21");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsO( A )
InstallMethod( AnomalyPatternsO, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, c4z, c4x, v1, v2, v3, v4, G, W, basisW, fam, set, rel, calc, rst;

        Gcry := CrystallinePointGroupO();
        c4z := GeneratorsOfGroup(Gcry)[1];
        c4x := GeneratorsOfGroup(Gcry)[2];

        v1 := [1,1,1];
        v2 := [0,1,1];
        v3 := [0,0,1];
        v4 := RotationMatrix(4,3,[1,2]) * [1, 1, 1];

        G := UnderlyingGroup(A);
        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);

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
                    point1 := LinearCombination(OrthogonalBasis(WH), e1);
                    point2 := LinearCombination(OrthogonalBasis(WH), e2);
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
                    U := SubAlgebraModule(WH, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]) );;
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
                    point1 := LinearCombination(OrthogonalBasis(WH), e1);
                    point2 := LinearCombination(OrthogonalBasis(WH), e2);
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
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_6
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_16
            KGroup(GetAnomalyPatternByName(rst, "X16"));
            if IsNiceInternalSymmetry(A) then
                # X_5
                kgrp_calc := GetAnomalyPatternByName(rst, "X5");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X4"))
                ));
                # X_9
                kgrp_calc := GetAnomalyPatternByName(rst, "X9");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X6"))
                ));
                # X_10
                kgrp_calc := GetAnomalyPatternByName(rst, "X10");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X8"))
                ));
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X10"))
                ));
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X11"))
                ));
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X7")),
                    KGroup(GetAnomalyPatternByName(rst, "X11"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

        return rst;
    end 
);

# AnomalyPatternsOh( A )
InstallMethod( AnomalyPatternsOh, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Gcry, c4z, c4x, mz, v1, v2, v3, l1, l2, l3, G, W, basisW, fam, set, rel, calc, rst;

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
        basisW := OrthogonalBasis(W);

        fam := NewFamily("AnomalyPatternsFam", IsAnomalyPattern);
        set := List([0..26],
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
                    U := SubAlgebraModule(WH, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]);;
                    SetOrthogonalBasis( U, Basis(U, [ OrthogonalBasis(WH)[1], OrthogonalBasis(WH)[2] ]) );;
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
                    point1 := LinearCombination(OrthogonalBasis(WH), e1);
                    point2 := LinearCombination(OrthogonalBasis(WH), e2);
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
                    point1 := LinearCombination(OrthogonalBasis(WH), e1);
                    point2 := LinearCombination(OrthogonalBasis(WH), e2);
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
            elif i = 26 then
                # X26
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
            # X0
            [set[2], set[1]],   # X1 covers X0

            # X1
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
            [set[15], set[2]],  # X14 covers X1
            [set[16], set[2]],  # X15 covers X1
            [set[17], set[2]],  # X16 covers X1
            [set[18], set[2]],  # X17 covers X1
            [set[19], set[2]],  # X18 covers X1
            [set[20], set[2]],  # X19 covers X1
            [set[21], set[2]],  # X20 covers X1
            [set[22], set[2]],  # X21 covers X1
            [set[23], set[2]],  # X22 covers X1
            [set[24], set[2]],  # X23 covers X1
            [set[25], set[2]],  # X24 covers X1
            [set[26], set[2]],  # X25 covers X1
            [set[27], set[2]],  # X26 covers X1

            # X2
            [set[6], set[3]],   # X5 covers X2
            [set[7], set[3]],   # X6 covers X2
            [set[9], set[3]],   # X8 covers X2
            [set[10], set[3]],  # X9 covers X2
            [set[12], set[3]],  # X11 covers X2
            [set[13], set[3]],  # X12 covers X2
            [set[14], set[3]],  # X13 covers X2
            [set[15], set[3]],  # X14 covers X2
            [set[16], set[3]],  # X15 covers X2
            [set[17], set[3]],  # X16 covers X2
            [set[18], set[3]],  # X17 covers X2
            [set[19], set[3]],  # X18 covers X2
            [set[20], set[3]],  # X19 covers X2
            [set[21], set[3]],  # X20 covers X2
            [set[22], set[3]],  # X21 covers X2
            [set[23], set[3]],  # X22 covers X2
            [set[24], set[3]],  # X23 covers X2
            [set[25], set[3]],  # X24 covers X2
            [set[26], set[3]],  # X25 covers X2
            [set[27], set[3]],  # X26 covers X2

            # X3
            [set[6], set[4]],   # X5 covers X3
            [set[8], set[4]],   # X7 covers X3
            [set[9], set[4]],   # X8 covers X3
            [set[11], set[4]],  # X10 covers X3
            [set[12], set[4]],  # X11 covers X3
            [set[13], set[4]],  # X12 covers X3
            [set[14], set[4]],  # X13 covers X3
            [set[15], set[4]],  # X14 covers X3
            [set[16], set[4]],  # X15 covers X3
            [set[17], set[4]],  # X16 covers X3
            [set[18], set[4]],  # X17 covers X3
            [set[19], set[4]],  # X18 covers X3
            [set[20], set[4]],  # X19 covers X3
            [set[21], set[4]],  # X20 covers X3
            [set[22], set[4]],  # X21 covers X3
            [set[23], set[4]],  # X22 covers X3
            [set[24], set[4]],  # X23 covers X3
            [set[25], set[4]],  # X24 covers X3
            [set[26], set[4]],  # X25 covers X3
            [set[27], set[4]],  # X26 covers X3

            # X4
            [set[7], set[5]],   # X6 covers X4
            [set[8], set[5]],   # X7 covers X4
            [set[10], set[5]],  # X9 covers X4
            [set[11], set[5]],  # X10 covers X4
            [set[12], set[5]],  # X11 covers X4
            [set[13], set[5]],  # X12 covers X4
            [set[14], set[5]],  # X13 covers X4
            [set[15], set[5]],  # X14 covers X4
            [set[16], set[5]],  # X15 covers X4
            [set[17], set[5]],  # X16 covers X4
            [set[18], set[5]],  # X17 covers X4
            [set[19], set[5]],  # X18 covers X4
            [set[20], set[5]],  # X19 covers X4
            [set[21], set[5]],  # X20 covers X4
            [set[22], set[5]],  # X21 covers X4
            [set[23], set[5]],  # X22 covers X4
            [set[24], set[5]],  # X23 covers X4
            [set[25], set[5]],  # X24 covers X4
            [set[26], set[5]],  # X25 covers X4
            [set[27], set[5]],  # X26 covers X4

            # X5
            [set[14], set[6]],  # X13 covers X5
            [set[15], set[6]],  # X14 covers X5
            [set[16], set[6]],  # X15 covers X5
            [set[18], set[6]],  # X17 covers X5
            [set[19], set[6]],  # X18 covers X5
            [set[22], set[6]],  # X21 covers X5
            [set[23], set[6]],  # X22 covers X5
            [set[24], set[6]],  # X23 covers X5
            [set[25], set[6]],  # X24 covers X5
            [set[26], set[6]],  # X25 covers X5
            [set[27], set[6]],  # X26 covers X5

            # X6
            [set[13], set[7]],  # X12 covers X6
            [set[15], set[7]],  # X14 covers X6
            [set[17], set[7]],  # X16 covers X6
            [set[18], set[7]],  # X17 covers X6
            [set[20], set[7]],  # X19 covers X6
            [set[22], set[7]],  # X21 covers X6
            [set[23], set[7]],  # X22 covers X6
            [set[24], set[7]],  # X23 covers X6
            [set[25], set[7]],  # X24 covers X6
            [set[26], set[7]],  # X25 covers X6
            [set[27], set[7]],  # X26 covers X6

            # X7
            [set[12], set[8]],  # X11 covers X7
            [set[16], set[8]],  # X15 covers X7
            [set[17], set[8]],  # X16 covers X7
            [set[19], set[8]],  # X18 covers X7
            [set[20], set[8]],  # X19 covers X7
            [set[22], set[8]],  # X21 covers X7
            [set[23], set[8]],  # X22 covers X7
            [set[24], set[8]],  # X23 covers X7
            [set[25], set[8]],  # X24 covers X7
            [set[26], set[8]],  # X25 covers X7
            [set[27], set[8]],  # X26 covers X7

            # X8
            [set[12], set[9]],  # X11 covers X8
            [set[13], set[9]],  # X12 covers X8
            [set[15], set[9]],  # X14 covers X8
            [set[16], set[9]],  # X15 covers X8
            [set[17], set[9]],  # X16 covers X8
            [set[18], set[9]],  # X17 covers X8
            [set[19], set[9]],  # X18 covers X8
            [set[20], set[9]],  # X19 covers X8
            [set[21], set[9]],  # X20 covers X8
            [set[22], set[9]],  # X21 covers X8
            [set[23], set[9]],  # X22 covers X8
            [set[24], set[9]],  # X23 covers X8
            [set[25], set[9]],  # X24 covers X8
            [set[26], set[9]],  # X25 covers X8
            [set[27], set[9]],  # X26 covers X8

            # X9
            [set[12], set[10]], # X11 covers X9
            [set[14], set[10]], # X13 covers X9
            [set[15], set[10]], # X14 covers X9
            [set[16], set[10]], # X15 covers X9
            [set[17], set[10]], # X16 covers X9
            [set[18], set[10]], # X17 covers X9
            [set[19], set[10]], # X18 covers X9
            [set[20], set[10]], # X19 covers X9
            [set[21], set[10]], # X20 covers X9
            [set[22], set[10]], # X21 covers X9
            [set[23], set[10]], # X22 covers X9
            [set[24], set[10]], # X23 covers X9
            [set[25], set[10]], # X24 covers X9
            [set[26], set[10]], # X25 covers X9
            [set[27], set[10]], # X26 covers X9

            # X10
            [set[13], set[11]], # X12 covers X10
            [set[14], set[11]], # X13 covers X10
            [set[15], set[11]], # X14 covers X10
            [set[16], set[11]], # X15 covers X10
            [set[17], set[11]], # X16 covers X10
            [set[18], set[11]], # X17 covers X10
            [set[19], set[11]], # X18 covers X10
            [set[20], set[11]], # X19 covers X10
            [set[21], set[11]], # X20 covers X10
            [set[22], set[11]], # X21 covers X10
            [set[23], set[11]], # X22 covers X10
            [set[24], set[11]], # X23 covers X10
            [set[25], set[11]], # X24 covers X10
            [set[26], set[11]], # X25 covers X10
            [set[27], set[11]], # X26 covers X10

            # X11
            [set[16], set[12]], # X15 covers X11
            [set[17], set[12]], # X16 covers X11
            [set[19], set[12]], # X18 covers X11
            [set[20], set[12]], # X19 covers X11
            [set[22], set[12]], # X21 covers X11
            [set[23], set[12]], # X22 covers X11
            [set[24], set[12]], # X23 covers X11
            [set[25], set[12]], # X24 covers X11
            [set[26], set[12]], # X25 covers X11
            [set[27], set[12]], # X26 covers X11

            # X12
            [set[15], set[13]], # X14 covers X12
            [set[17], set[13]], # X16 covers X12
            [set[18], set[13]], # X17 covers X12
            [set[20], set[13]], # X19 covers X12
            [set[22], set[13]], # X21 covers X12
            [set[23], set[13]], # X22 covers X12
            [set[24], set[13]], # X23 covers X12
            [set[25], set[13]], # X24 covers X12
            [set[26], set[13]], # X25 covers X12
            [set[27], set[13]], # X26 covers X12

            # X13
            [set[15], set[14]], # X14 covers X13
            [set[16], set[14]], # X15 covers X13
            [set[18], set[14]], # X17 covers X13
            [set[19], set[14]], # X18 covers X13
            [set[22], set[14]], # X21 covers X13
            [set[23], set[14]], # X22 covers X13
            [set[24], set[14]], # X23 covers X13
            [set[25], set[14]], # X24 covers X13
            [set[26], set[14]], # X25 covers X13
            [set[27], set[14]], # X26 covers X13

            # X14
            [set[18], set[15]], # X17 covers X14
            [set[22], set[15]], # X21 covers X14
            [set[23], set[15]], # X22 covers X14
            [set[24], set[15]], # X23 covers X14
            [set[25], set[15]], # X24 covers X14
            [set[26], set[15]], # X25 covers X14
            [set[27], set[15]], # X26 covers X14

            # X15
            [set[19], set[16]], # X18 covers X15
            [set[22], set[16]], # X21 covers X15
            [set[23], set[16]], # X22 covers X15
            [set[24], set[16]], # X23 covers X15
            [set[25], set[16]], # X24 covers X15
            [set[26], set[16]], # X25 covers X15
            [set[27], set[16]], # X26 covers X15

            # X16
            [set[20], set[17]], # X19 covers X16
            [set[22], set[17]], # X21 covers X16
            [set[23], set[17]], # X22 covers X16
            [set[24], set[17]], # X23 covers X16
            [set[25], set[17]], # X24 covers X16
            [set[26], set[17]], # X25 covers X16
            [set[27], set[17]], # X26 covers X16

            # X17
            [set[23], set[18]], # X22 covers X17
            [set[24], set[18]], # X23 covers X17
            [set[26], set[18]], # X25 covers X17
            [set[27], set[18]], # X26 covers X17

            # X18
            [set[23], set[19]], # X22 covers X18
            [set[25], set[19]], # X24 covers X18
            [set[26], set[19]], # X25 covers X18
            [set[27], set[19]], # X26 covers X18

            # X19
            [set[24], set[20]], # X23 covers X19
            [set[25], set[20]], # X24 covers X19
            [set[26], set[20]], # X25 covers X19
            [set[27], set[20]], # X26 covers X19

            # X20
            [set[12], set[21]], # X11 covers X20
            [set[13], set[21]], # X12 covers X20
            [set[14], set[21]], # X13 covers X20
            [set[15], set[21]], # X14 covers X20
            [set[16], set[21]], # X15 covers X20
            [set[17], set[21]], # X16 covers X20
            [set[18], set[21]], # X17 covers X20
            [set[19], set[21]], # X18 covers X20
            [set[20], set[21]], # X19 covers X20
            [set[22], set[21]], # X21 covers X20
            [set[23], set[21]], # X22 covers X20
            [set[24], set[21]], # X23 covers X20
            [set[25], set[21]], # X24 covers X20
            [set[26], set[21]], # X25 covers X20
            [set[27], set[21]], # X26 covers X20

            # X21
            [set[23], set[22]], # X22 covers X21
            [set[24], set[22]], # X23 covers X21
            [set[25], set[22]], # X24 covers X21
            [set[26], set[22]], # X25 covers X21
            [set[27], set[22]], # X26 covers X21

            # X22
            [set[26], set[23]], # X25 covers X22
            [set[27], set[23]], # X26 covers X22

            # X23
            [set[26], set[24]], # X25 covers X23
            [set[27], set[24]], # X26 covers X23

            # X24
            [set[26], set[25]], # X25 covers X24
            [set[27], set[25]],  # X26 covers X24
            
            # X25
            [set[27], set[26]]  # X26 covers X25
        ];

        rst := AnomalyPatterns(set, rel);

        calc := function()
            local kgrp_calc;

            # X_0
            KGroup(GetAnomalyPatternByName(rst, "X0"));
            # X_1
            KGroup(GetAnomalyPatternByName(rst, "X1"));
            # X_2
            KGroup(GetAnomalyPatternByName(rst, "X2"));
            # X_3
            KGroup(GetAnomalyPatternByName(rst, "X3"));
            # X_4
            KGroup(GetAnomalyPatternByName(rst, "X4"));
            # X_5
            KGroup(GetAnomalyPatternByName(rst, "X5"));
            # X_6
            KGroup(GetAnomalyPatternByName(rst, "X6"));
            # X_7
            KGroup(GetAnomalyPatternByName(rst, "X7"));
            # X_8
            KGroup(GetAnomalyPatternByName(rst, "X8"));
            # X_9
            KGroup(GetAnomalyPatternByName(rst, "X9"));
            # X_10
            KGroup(GetAnomalyPatternByName(rst, "X10"));
            # X_26
            KGroup(GetAnomalyPatternByName(rst, "X26"));
            if IsNiceInternalSymmetry(A) then
                # X_11
                kgrp_calc := GetAnomalyPatternByName(rst, "X11");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X7")),
                    KGroup(GetAnomalyPatternByName(rst, "X9"))
                ));
                # X_12
                kgrp_calc := GetAnomalyPatternByName(rst, "X12");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X10"))
                ));
                # X_13
                kgrp_calc := GetAnomalyPatternByName(rst, "X13");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X9"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);

            if IsNiceInternalSymmetry(A) then
                # X_14
                kgrp_calc := GetAnomalyPatternByName(rst, "X14");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X6"))
                ));
                # X_15
                kgrp_calc := GetAnomalyPatternByName(rst, "X15");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_16
                kgrp_calc := GetAnomalyPatternByName(rst, "X16");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
                # X_20
                kgrp_calc := GetAnomalyPatternByName(rst, "X20");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X2")),
                    KGroup(GetAnomalyPatternByName(rst, "X3")),
                    KGroup(GetAnomalyPatternByName(rst, "X4"))
                ));
                # X_21
                kgrp_calc := GetAnomalyPatternByName(rst, "X21");
                SetKGroup(kgrp_calc, Intersection(
                    KGroup(GetAnomalyPatternByName(rst, "X5")),
                    KGroup(GetAnomalyPatternByName(rst, "X6")),
                    KGroup(GetAnomalyPatternByName(rst, "X7"))
                ));
            fi;

            ClosureOfAnomalyPatterns(rst);
        end;
        SetCalculationProcessOfAnomalyPatterns(rst, calc);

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

        return IsNormal(G, Gint) and nicepath;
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
        local W, basisW, point;

        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);
        # This is a generic point with trivial spatial stibilizer group.
        point := [1, 1/10, 1/11];
        point := LinearCombination(basisW, point);
        
        return IsNiceSymmetry(A, point);
    end 
);

# It returns true, if the internal symmetry Gint is a normal subgroup of G, and the classification of boundary states under Gint only contains 0.
InstallMethod( IsVeryNiceInternalSymmetry, "TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local W, basisW, point;

        W := RealSpaceModule(A);
        basisW := OrthogonalBasis(W);
        # This is a generic point with trivial spatial stibilizer group.
        point := [1, 1/10, 1/11];
        point := LinearCombination(basisW, point);
        
        return IsVeryNiceSymmetry(A, point);
    end 
);