###############################################################
# for Classification

# It returns a list [a1, a2,...]. When ai = 0, it corresponds Z. When ai = n, it corresponds to Z/nZ. We left all Z/1Z here, but it is actually 0.
InstallMethod( ClassificationInfo, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local bott, bottcomplex, V, cliffordinfo, WAinfo, rst, info, D, Dinfo, n, a, bottnum;

        bott := [0, 2, 2, 1, 0, 1, 1, 1];
        bottcomplex := [0, 1];
        V := SymmetryInfo(A).V;
        cliffordinfo := SignatureOfMetric(V)[2] - SignatureOfMetric(V)[1];

        WAinfo := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);
        rst := [];
        for info in WAinfo do
            D := info.D;
            Dinfo := WhichRealZ2NGradedDivisionAlgebra(D);
            n := Dinfo[1];
            a := Dinfo[2];

            if n = 1 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo;
                elif a[1] = 1 then
                    bottnum := cliffordinfo + 1;
                elif a[1] = -1 then
                    bottnum := cliffordinfo - 1;
                else
                    Error("Classification: a[1] must be 1, -1 or unbound when n = 1.");
                fi;
                Add(rst, bott[bottnum mod 8 + 1]);
            elif n = 2 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo;
                    Add(rst, bottcomplex[bottnum mod 2 + 1]);
                elif a[1] = 0 then
                    bottnum := cliffordinfo + 1;
                    Add(rst, bottcomplex[bottnum mod 2 + 1]);
                elif a[1] = 1 then
                    bottnum := cliffordinfo + 2;
                    Add(rst, bott[bottnum mod 8 + 1]);
                elif a[1] = -1 then
                    bottnum := cliffordinfo - 2;
                    Add(rst, bott[bottnum mod 8 + 1]);
                else
                    Error("Classification: a[1] must be 1, 0, -1 or unbound when n = 2.");
                fi;
            elif n = 3 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo + 4;
                elif a[1] = 1 then
                    bottnum := cliffordinfo - 3;
                elif a[1] = -1 then
                    bottnum := cliffordinfo + 3;
                else
                    Error("Classification: a[1] must be 1, -1 or unbound when n = 3.");
                fi;
                Add(rst, bott[bottnum mod 8 + 1]);
            else 
                Error("Classification: n must be 1, 2 or 3.");
            fi;
        od;      

        return rst;  
    end 
);

# It returns the classification abelian group.
InstallMethod( Classification, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        return FGAb(ClassificationInfo(A));
    end 
);

# It returns a list of number
InstallMethod( ClassificationSymmetryClass, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local bott, bottcomplex, V, cliffordinfo, WAinfo, rst, info, D, Dinfo, n, a, bottnum;

        bott := List([0..7], n -> ["real", n]);
        bottcomplex := List([0..7], n -> ["complex", n]);
        V := SymmetryInfo(A).V;
        cliffordinfo := SignatureOfMetric(V)[2] - SignatureOfMetric(V)[1];

        WAinfo := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);
        rst := [];
        for info in WAinfo do
            D := info.D;
            Dinfo := WhichRealZ2NGradedDivisionAlgebra(D);
            n := Dinfo[1];
            a := Dinfo[2];

            if n = 1 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo;
                elif a[1] = 1 then
                    bottnum := cliffordinfo + 1;
                elif a[1] = -1 then
                    bottnum := cliffordinfo - 1;
                else
                    Error("ClassificationSymmetryClass: a[1] must be 1, -1 or unbound when n = 1.");
                fi;
                Add(rst, bott[bottnum mod 8 + 1]);
            elif n = 2 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo;
                    Add(rst, bottcomplex[bottnum mod 2 + 1]);
                elif a[1] = 0 then
                    bottnum := cliffordinfo + 1;
                    Add(rst, bottcomplex[bottnum mod 2 + 1]);
                elif a[1] = 1 then
                    bottnum := cliffordinfo + 2;
                    Add(rst, bott[bottnum mod 8 + 1]);
                elif a[1] = -1 then
                    bottnum := cliffordinfo - 2;
                    Add(rst, bott[bottnum mod 8 + 1]);
                else
                    Error("ClassificationSymmetryClass: a[1] must be 1, 0, -1 or unbound when n = 2.");
                fi;
            elif n = 3 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo + 4;
                elif a[1] = 1 then
                    bottnum := cliffordinfo - 3;
                elif a[1] = -1 then
                    bottnum := cliffordinfo + 3;
                else
                    Error("ClassificationSymmetryClass: a[1] must be 1, -1 or unbound when n = 3.");
                fi;
                Add(rst, bott[bottnum mod 8 + 1]);
            else 
                Error("ClassificationSymmetryClass: n must be 1, 2 or 3.");
            fi;
        od;      

        return rst;  
    end 
);

# Z2WADecompOfCliffordAlgebraInfo( list )
# For Clifford algebras
# If list has length 1, then the Clifford algebra is over C, otherwise, over R.
InstallMethod( Z2WADecompOfCliffordAlgebraInfo, "for a list", [ IsList ], 
    function(list)
        local dim, p, q, min, D, a, Z2, matrixgrading;

        if Length(list) = 1 then
            q := list[1] mod 2;
            dim := 2^QuoInt(list[1], 2);
            if q = 0 then
                D := RealZ2NDivisionAlgebra(2, [], []);
            elif q = 1 then
                D := RealZ2NDivisionAlgebra(2, [0], []);
            fi;
        elif Length(list) = 2 then
            p := list[1];
            q := list[2];
            min := Minimum(p, q);
            dim := 2^min;
            p := p - min;
            q := q - min;
            if p = 0 then
                dim := dim * 16^(QuoInt(q, 8));
                q := q mod 8;
                if q = 0 then
                    D := RealZ2NDivisionAlgebra(1, [], []);
                elif q = 1 then
                    D := RealZ2NDivisionAlgebra(1, [1], []);
                elif q = 2 then
                    D := RealZ2NDivisionAlgebra(2, [1], []);
                elif q = 3 then
                    D := RealZ2NDivisionAlgebra(3, [-1], []);
                elif q = 4 then
                    D := RealZ2NDivisionAlgebra(3, [], []);
                    dim := dim * 2;
                elif q = 5 then
                    D := RealZ2NDivisionAlgebra(3, [1], []);
                    dim := dim * 2;
                elif q = 6 then
                    D := RealZ2NDivisionAlgebra(2, [-1], []);
                    dim := dim * 4;
                elif q = 7 then
                    D := RealZ2NDivisionAlgebra(1, [-1], []);
                    dim := dim * 8;
                fi;
            elif q = 0 then
                dim := dim * 16^(QuoInt(p, 8));
                p := p mod 8;
                if p = 0 then
                    D := RealZ2NDivisionAlgebra(1, [], []);
                elif p = 1 then
                    D := RealZ2NDivisionAlgebra(1, [-1], []);
                elif p = 2 then
                    D := RealZ2NDivisionAlgebra(2, [-1], []);
                elif p = 3 then
                    D := RealZ2NDivisionAlgebra(3, [1], []);
                elif p = 4 then
                    D := RealZ2NDivisionAlgebra(3, [], []);
                    dim := dim * 2;
                elif p = 5 then
                    D := RealZ2NDivisionAlgebra(3, [-1], []);
                    dim := dim * 2;
                elif p = 6 then
                    D := RealZ2NDivisionAlgebra(2, [1], []);
                    dim := dim * 4;
                elif p = 7 then
                    D := RealZ2NDivisionAlgebra(1, [1], []);
                    dim := dim * 8; 
                fi;
            fi;   
        fi;
        a := WhichRealZ2NGradedDivisionAlgebra(D)[2];
        Z2 := GroupOfZ2N(1);
        if Length(a) = 0 and dim > 1 then
            matrixgrading := Concatenation(List(Elements(Z2), x -> List([1..dim/2], y -> x)));
        else
            matrixgrading := List([1..dim], x -> One(Z2));
        fi;

        return rec( D := D, dim := dim, matrixgrading := matrixgrading );
    end 
);

InstallMethod(PhiInverse, "for a algebra homomorphism and a matrix", [ IsAlgebraHomomorphism, IsMatrix ],
    function(rho, f)
        local CG, matalg, G, omega, D, rst, g, a, a_inv, iunit;

        CG := Source(rho);
        matalg := Range(rho);
        G := UnderlyingGroup(CG);
        omega := SymmetryInfo(CG).omega;
        D := ActingAlgebraOfFreeModule(matalg);
        iunit := ImaginaryUnit(CG);

        rst := Zero(CG);
        for g in G do
            a := TwistedGroupAlgebraElement(CG, g);
            a_inv := TwistedGroupAlgebraElement(CG, g^(-1));
            rst := rst + AsCyclotomic(-omega(g^(-1), g)) * ( CoefficientOfOne(D, TraceMat(rho(a_inv) * f)) * a - CoefficientOfOne(D, TraceMat(rho(iunit * a_inv) * f)) * iunit * a );
        od;
        rst := DimensionsMat(rho(One(CG)))[1] * Dimension(D)/(2 * Size(G)) * rst;
        
        return rst;
    end 
);

InstallMethod( ClassificationOfSubgroupInfo, "for a twisted group Clifford algebra and a subgroup", [ IsTwistedGroupCliffordAlgebra, IsGroup ],
    function(A, H)
        local B, Z2WAinfo_A, Z2WAinfo_B, cl, cl_which, gradingelement, compute_m_Z2, compute_m_Z, i, j, m, rho_A, rho_B, clsA, clsB, induced_mapping;

        cl_which := WhichCliffordAlgebra(A);
        cl := Z2WADecompOfCliffordAlgebraInfo(cl_which);
        B := SubalgebraBySubgroup(A, H);

        Z2WAinfo_A := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);
        Z2WAinfo_B := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(B);

        gradingelement := function(arg)
            local rho, matrixgrading, sign, matalg, D, n, a, one, rst, i;

            rho := arg[1];
            matrixgrading := arg[2];
            if Length(arg) = 3 then
                sign := arg[3];
            fi;

            matalg := Range(rho);
            D := ActingAlgebraOfFreeModule(matalg);
            n := WhichRealZ2NGradedDivisionAlgebra(D)[1];
            a := WhichRealZ2NGradedDivisionAlgebra(D)[2];

            one := One(matalg);
            rst := DiagonalMat( List( [1..DimensionsMat(one)[1]], x -> One(D) ) );
            if Length(a) = 0 then
                for i in [1..Length(matrixgrading)] do
                    if matrixgrading[i] <> One(matrixgrading[i]) then
                        rst[i, i] := - rst[i, i];
                    fi;
                od;
            else
                rst := GradingElement(D) * rst;
            fi;
            # For classification Z, Cl^{p,q} \hat{\otimes} D must be a graded matrix algebra over R C H. The grading elements of graded matrix algebras over R and H are unique up to a real scalar. In our case, we know the grading element we constructed has square 1 or -1 (For R and H, it must be 1). Therefore, for R and H, the grading element is determined up to a sign, which is not important.
            # But for C, square to -1 is not acceptable. Note that, in this case, D must be C or \mathbb{C}l^1, so we can add a imaginary unit.
            if ( sign <> One(sign) and rst^2 = One(rst) ) or ( sign = One(sign) and rst^2 <> One(rst) ) then
                if n <> 2 then
                    Error("gradingelement: Only C could have square to -1. Something must go wrong.");
                fi;
                rst := GeneratorsOfD0(D)[1] * rst;
            fi;

            return rst;
        end;

        # I use an algorithm that only involves the Z2WAdecomp of CG for Cl \otimes CG.
        compute_m_Z2 := function(rho_A, rho_B, infoA_i, infoB_j, cl)
            local epsilon2_B, epsilon2, tr, stensor, dim_prime, dim_A_prime, dim_B, dimclalg, dimD;
            
            # epsilon2_B is the idempotent corresponding to the simple module j of CH. And then I map it to CG.
            epsilon2_B := ObjByExtRep(FamilyObj(Representative(Source(rho_A))), ExtRepOfObj(PhiInverse( rho_B, One(Range(rho_B)) )));
            # epsilon2 should be a projection onto the subspaces of i corresponding to j.
            epsilon2 := rho_A(epsilon2_B);
            tr := ExtRepOfObj(TraceMat(epsilon2))[2];
            # Find the coefficient.
            # The dimension of matrix algebra component of A.
            stensor := SuperTensorProductInfo(cl.D, infoA_i.D)[1];
            dim_prime := cl.dim * infoA_i.dim * stensor.dim;
            # The dimension of matrix algebra of CG
            dim_A_prime := infoA_i.dim;
            # The dimension of simple module of B
            stensor := SuperTensorProductInfo(cl.D, infoB_j.D)[1];
            dim_B := cl.dim * infoB_j.dim * stensor.dim * Dimension(stensor.D);
            # The dimension of Clifford algebra
            dimclalg := cl.dim^2 * Dimension(cl.D);
            # dim(D) of CG
            dimD := Dimension(infoA_i.D);

            return 1/dim_prime * dim_A_prime/dim_B * dimclalg * dimD * tr;
        end;

        compute_m_Z := function(rho_A, rho_B, infoA_i, infoB_j, cl, cl_which)
            local matrixgrading_A, matrixgrading_B, sign, clalg, epsilon1, epsilon2_B, epsilon2, tr, stensor, dim_prime, dim_A_prime, dim_B, dimclalg, dimD;

            matrixgrading_A := infoA_i.matrixgrading;
            matrixgrading_B := infoB_j.matrixgrading;
            # Since two tensor product components of the grading element must be both even or both odd, the exchange sign can be determined by the Clifford algebra part.
            sign := (-1)^(Sum(cl_which) mod 2);
            clalg := CliffordAlgebra(RealCyclotomics, cl_which[1], cl_which[2]);
            epsilon1 := GradingElement(clalg);
            sign := sign * epsilon1^2;
            sign := ExtRepOfObj(sign)[2];
            epsilon2_B := gradingelement(rho_B, matrixgrading_B, sign);
            # epsilon2_B is the grading corresponding to the simple module j of CH. And then I map it to CG.
            epsilon2_B := ObjByExtRep( FamilyObj(Representative(Source(rho_A))), ExtRepOfObj(PhiInverse(rho_B, epsilon2_B)) );
            # epsilon2 should be the grading onto the subspaces of i corresponding to j.
            epsilon2 := sign * gradingelement(rho_A, matrixgrading_A, sign) * rho_A(epsilon2_B);
            tr := ExtRepOfObj(TraceMat(epsilon2))[2];
            # Find the coefficient.
            # The dimension of matrix algebra of A.
            stensor := SuperTensorProductInfo(cl.D, infoA_i.D)[1];
            dim_prime := cl.dim * infoA_i.dim * stensor.dim;
            # The dimension of matrix algebra of CG
            dim_A_prime := infoA_i.dim;
            # The dimension of simple module of B
            stensor := SuperTensorProductInfo(cl.D, infoB_j.D)[1];
            dim_B := cl.dim * infoB_j.dim * stensor.dim * Dimension(stensor.D);
            # The dimension of Clifford algebra
            dimclalg := cl.dim^2 * Dimension(cl.D);
            # dim(D) of CG
            dimD := Dimension(infoA_i.D);

            return 1/dim_prime * dim_A_prime/dim_B * dimclalg * dimD * tr;
        end;

        m := List([1..Length(Z2WAinfo_B)], x -> List([1..Length(Z2WAinfo_A)], y -> 0));
        for i in [1..Length(Z2WAinfo_A)] do
            for j in [1..Length(Z2WAinfo_B)] do
                if ClassificationInfo(B)[j] = 1 or ClassificationInfo(A)[i] = 1 then
                    m[j, i] := 0;
                elif ClassificationInfo(B)[j] = 2 then
                    rho_A := Z2WADecompOfUnderlyingTwistedGroupAlgebra(A)[i];
                    rho_B := Z2WADecompOfUnderlyingTwistedGroupAlgebra(B)[j];
                    m[j, i] := compute_m_Z2(rho_A, rho_B, Z2WAinfo_A[i], Z2WAinfo_B[j], cl) mod 2;
                elif ClassificationInfo(B)[j] = 0 and ClassificationInfo(A)[i] = 2 then
                    m[j, i] := 0;
                elif ClassificationInfo(B)[j] = 0 and ClassificationInfo(A)[i] = 0 then
                    rho_A := Z2WADecompOfUnderlyingTwistedGroupAlgebra(A)[i];
                    rho_B := Z2WADecompOfUnderlyingTwistedGroupAlgebra(B)[j];
                    m[j, i] := compute_m_Z(rho_A, rho_B, Z2WAinfo_A[i], Z2WAinfo_B[j], cl, cl_which);
                fi;
            od;
        od;

        clsA := Classification(A);
        clsB := Classification(B);
        induced_mapping := FGAbHomomorphism(clsA, clsB, m);
        
        return rec(matrix := m, B := B, mapping := induced_mapping, kernel := Kernel(induced_mapping));
    end 
);

InstallMethod( ClassificationOfSubgroup, "for a twisted group Clifford algebra and a subgroup", [ IsTwistedGroupCliffordAlgebra, IsGroup ],
    function(A, H)
        return ClassificationOfSubgroupInfo(A, H).kernel;
    end 
);

InstallMethod( InducedMappingOnClassification, "for a twisted group Clifford algebra and a subgroup", [ IsTwistedGroupCliffordAlgebra, IsGroup ],
    function(A, H)
        return ClassificationOfSubgroupInfo(A, H).mapping;
    end 
);

# Don't use this!!!!!
# This has some bugs when the faithful grading of CG and CH are different.
InstallMethod( ClassificationOfSubgroupInfo, "for a twisted group Clifford algebra and a subgroup", [ IsTwistedGroupCliffordAlgebra, IsGroup ], -1,
    function(A, H)
        local B, CG0, CH0, H0, Z2WAinfo_A, Z2WAinfo_B, Z2Z2WAinfo_A, Z2Z2WAinfo_B, chi0_CG0, chi0_CH0, cl, cl_which, clalg, dim1, dim2, dimD, dim_A_prime, dim_B, dim_prime, dimclalg, elm, epsilon1, epsilon2, epsilon2_B, gradingelement, grp_y, i, j, list_diag, listpos, m, m1, m_A, m_B, matrixgrading_A, matrixgrading_B, pos, rho_A, rho_B, sign, stensor, tr, twistedcharacter_CH0, v, rst;

        cl_which := WhichCliffordAlgebra(A);
        cl := Z2WADecompOfCliffordAlgebraInfo(cl_which);
        B := SubalgebraBySubgroup(A, H);

        Z2Z2WAinfo_A := Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A).WAinfo;
        Z2Z2WAinfo_B := Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(B).WAinfo;
        Z2WAinfo_A := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);
        Z2WAinfo_B := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(B);
        CG0 := Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A).CG0;
        CH0 := Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(B).CG0;
        H0 := UnderlyingGroup(CH0);

        twistedcharacter_CH0 := Toolkits(CH0, Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(B).a_prime).TwistedCharacter;

        # We first get the matrix on the level of CG0 and CH0.
        m := List([1..Length(Irr(CH0))], x -> List([1..Length(Irr(CG0))], y -> 0));
        for i in [1..Length(Irr(CG0))] do
            chi0_CG0 := Irr(CG0)[i];
            for j in [1..Length(Irr(CH0))] do
                chi0_CH0 := Irr(CH0)[j];
                m[j, i] := InnerProduct(chi0_CG0, chi0_CH0, H0);
            od;
        od;
        # We get the matrix between L of CG and CH.
        # L is the free abelian group generated by Z2xZ2-graded WA components.
        m1 := List([1..Length(Z2Z2WAinfo_B)], x -> List([1..Length(Z2Z2WAinfo_A)], y -> 0));
        for i in [1..Length(Z2Z2WAinfo_A)] do
            pos := Position(Irr(CG0), Z2Z2WAinfo_A[i].chi0);
            for j in [1..Length(Z2Z2WAinfo_B)] do
                v := List([1..Length(Irr(CG0))], x -> 0);
                v[pos] := 1;
                v := m * v;
                pos := Position(Irr(CH0), Z2Z2WAinfo_B[j].chi0);
                # find all characters corresponding to Z2Z2WAinfo_B[j].chi0
                if Length(Z2Z2WAinfo_B[j].y) = 0 then
                    grp_y := Group([()]);
                else
                    grp_y := Group(Z2Z2WAinfo_B[j].y);
                fi;
                listpos := [];
                for elm in Elements(grp_y) do
                    Add(listpos, 
                        PositionProperty( Irr(CH0), x -> InnerProduct( x, twistedcharacter_CH0(Z2Z2WAinfo_B[j].chi0, elm), H0 ) = 1 )
                    );
                od;
                m1[j, i] := Sum(listpos, x -> v[x]);
            od;
        od;
        # We get the diagonal matrices from Z2xZ2-graded L to Z2-graded L for CG and CH.
        list_diag := [];
        for i in [1..Length(Z2Z2WAinfo_A)] do
            Add(list_diag, ( Z2Z2WAinfo_A[i].dim * Dimension(Z2Z2WAinfo_A[i].D) )/( Z2WAinfo_A[i].dim * Dimension(Z2WAinfo_A[i].D) ));
        od;
        m_A := DiagonalMat(list_diag);
        list_diag := [];
        for i in [1..Length(Z2Z2WAinfo_B)] do
            Add(list_diag, ( Z2Z2WAinfo_B[i].dim * Dimension(Z2Z2WAinfo_B[i].D) )/( Z2WAinfo_B[i].dim * Dimension(Z2WAinfo_B[i].D) ));
        od;
        m_B := DiagonalMat(list_diag);
        # We get the matrix between Z2-graded L of CG and CH.
        m1 := m_B * m1 * Inverse(m_A);
        # We get the diagonal matrices from Z2-graded L of CG and CH to Z2-graded L of cl tensor CG and cl tensor CH.
        list_diag := [];
        for i in [1..Length(Z2WAinfo_A)] do
            stensor := SuperTensorProductInfo(cl.D, Z2WAinfo_A[i].D)[1];
            dim1 := cl.dim * Z2WAinfo_A[i].dim * stensor.dim * Dimension(stensor.D);
            dim2 := Z2WAinfo_A[i].dim * Dimension(Z2WAinfo_A[i].D);
            Add(list_diag, dim1/dim2);
        od;
        m_A := DiagonalMat(list_diag);
        list_diag := [];
        for i in [1..Length(Z2WAinfo_B)] do
            stensor := SuperTensorProductInfo(cl.D, Z2WAinfo_B[i].D)[1];
            dim1 := cl.dim * Z2WAinfo_B[i].dim * stensor.dim * Dimension(stensor.D);
            dim2 := Z2WAinfo_B[i].dim * Dimension(Z2WAinfo_B[i].D);
            Add(list_diag, dim1/dim2);
        od;
        m_B := DiagonalMat(list_diag);
        # We get the matrix between Z2-graded L of cl tensor CG and cl tensor CH.
        m1 := Inverse(m_B) * m1 * m_A;

        gradingelement := function(rho, matrixgrading)
            local CG, matalg, D, n, a, rst, i;

            CG := Source(rho);
            matalg := Range(rho);
            D := ActingAlgebraOfFreeModule(matalg);
            n := WhichRealZ2NGradedDivisionAlgebra(D)[1];
            a := WhichRealZ2NGradedDivisionAlgebra(D)[2];

            rst := One(matalg);
            if Length(a) = 0 then
                for i in [1..Length(matrixgrading)] do
                    if matrixgrading[i] <> One(matrixgrading[i]) then
                        rst[i, i] := - rst[i, i];
                    fi;
                od;
            elif n = 1 or n = 3 then
                rst := GeneratorsOfGrading(D)[1] * rst;
            elif n = 2 and a[1] = 0 then
                rst := GeneratorsOfGrading(D)[1] * rst;
            elif n = 2 and ( a[1] = 1 or a[1] = -1 ) then
                rst := GeneratorsOfD0(D)[1] * rst;
            fi;
            
            return rst;
        end;

        for i in [1..Length(Z2WAinfo_A)] do
            for j in [1..Length(Z2WAinfo_B)] do
                if ClassificationInfo(B)[j] = 1 or ClassificationInfo(A)[i] = 1 then
                    m1[j, i] := 0;
                elif ClassificationInfo(B)[j] = 2 then
                    m1[j, i] := m1[j, i] mod 2;
                elif ClassificationInfo(B)[j] = 0 and ClassificationInfo(A)[i] = 2 then
                    m1[j, i] := 0;
                elif ClassificationInfo(B)[j] = 0 and ClassificationInfo(A)[i] = 0 then
                    if cl_which[1] + cl_which[2] = 0 then
                        sign := 1;
                    else
                        sign := -1;
                    fi;
                    clalg := CliffordAlgebra(RealCyclotomics, cl_which[1], cl_which[2]);
                    epsilon1 := GradingElement(clalg);
                    sign := sign * epsilon1^2;
                    sign := ExtRepOfObj(sign)[2];

                    # The total grading on CG.
                    rho_A := Z2WADecompOfUnderlyingTwistedGroupAlgebra(A)[i];
                    matrixgrading_A := Z2WAinfo_A[i].matrixgrading;
                    rho_B := Z2WADecompOfUnderlyingTwistedGroupAlgebra(B)[j];
                    matrixgrading_B := Z2WAinfo_B[j].matrixgrading;
                    epsilon2_B := ObjByExtRep(FamilyObj(Representative(Source(rho_A))), ExtRepOfObj(PhiInverse(rho_B, gradingelement(rho_B, matrixgrading_B))));
                    epsilon2 := sign * gradingelement(rho_A, matrixgrading_A) * rho_A(epsilon2_B);
                    tr := ExtRepOfObj(TraceMat(epsilon2))[2];
                    # Find the coefficient.
                    stensor := SuperTensorProductInfo(cl.D, Z2WAinfo_A[i].D)[1];
                    dim_prime := cl.dim * Z2WAinfo_A[i].dim * stensor.dim;
                    dim_A_prime := Z2WAinfo_A[i].dim;
                    dim_B := Z2WAinfo_B[j].dim * Dimension(Z2WAinfo_B[j].D);
                    dimclalg := cl.dim^2 * Dimension(cl.D);
                    # dim(D/D0)
                    dimD := Dimension(Z2WAinfo_A[i].D);

                    m1[j, i] := 1/dim_prime * dim_A_prime/dim_B * dimclalg * dimD * tr;
                fi;
            od;
        od;

        return m1;
    end 
);

InstallMethod( ClassificationOfMoreSphereInfo, "for a TwistedGroupCliffordAlgebra and a LeftTwistedGroupAlgebraModule", [ IsTwistedGroupCliffordAlgebra, IsLeftTwistedGroupAlgebraModule ], 
    function(A, W)
        local V, B, G, alg_W, fam_alg_W, one_alg_W, CG_B, fam_CG_B, one_CG_B, 
            clV, clV_which, clV_info, clW, clW_which, clW_info, clVW_which, clVW_info, Z2WAinfo_A, Z2WAinfo_B, gradingelement, 
            compute_m_Z2, compute_m_Z, m, i, j, rho_A, rho_B, clsA, clsB, induced_mapping;

        V := SymmetryInfo(A).V;
        B := TwistedGroupCliffordAlgebra(SymmetryInfo(A), [V, W]);
        G := UnderlyingGroup(Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A).CG);
        # The group algebra acting on V and W.
        alg_W := ActingAlgebra(W);
        fam_alg_W := FamilyObj(Representative(alg_W));
        one_alg_W := fam_alg_W!.oneCoefficient;
        CG_B := Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(B).CG;
        fam_CG_B := FamilyObj(Representative(CG_B));
        one_CG_B := fam_CG_B!.oneCoefficient;
        clV := CliffordAlgebraFromGroupAlgebraModule(V);
        clV_which := SignatureOfMetric(V);
        clV_info := Z2WADecompOfCliffordAlgebraInfo(clV_which);
        clW := CliffordAlgebraFromGroupAlgebraModule(W);
        clW_which := SignatureOfMetric(W);
        clW_info := Z2WADecompOfCliffordAlgebraInfo(clW_which);
        clVW_which := SignatureOfMetric(V) + SignatureOfMetric(W);
        clVW_info := Z2WADecompOfCliffordAlgebraInfo(clVW_which);

        Z2WAinfo_A := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);
        Z2WAinfo_B := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(B);

        gradingelement := function(arg)
            local rho, matrixgrading, sign, matalg, D, n, a, one, rst, i;

            rho := arg[1];
            matrixgrading := arg[2];
            if Length(arg) = 3 then
                sign := arg[3];
            fi;

            matalg := Range(rho);
            D := ActingAlgebraOfFreeModule(matalg);
            n := WhichRealZ2NGradedDivisionAlgebra(D)[1];
            a := WhichRealZ2NGradedDivisionAlgebra(D)[2];

            one := One(matalg);
            rst := DiagonalMat( List( [1..DimensionsMat(one)[1]], x -> One(D) ) );
            if Length(a) = 0 then
                for i in [1..Length(matrixgrading)] do
                    if matrixgrading[i] <> One(matrixgrading[i]) then
                        rst[i, i] := - rst[i, i];
                    fi;
                od;
            else
                rst := GradingElement(D) * rst;
            fi;
            # For classification Z, Cl^{p,q} \hat{\otimes} D must be a graded matrix algebra over R C H. The grading elements of graded matrix algebras over R and H are unique up to a real scalar. In our case, we know the grading element we constructed has square 1 or -1 (For R and H, it must be 1). Therefore, for R and H, the grading element is determined up to a sign, which is not important.
            # But for C, square to -1 is not acceptable. Note that, in this case, D must be C or \mathbb{C}l^1, so we can add a imaginary unit.
            if ( sign <> One(sign) and rst^2 = One(rst) ) or ( sign = One(sign) and rst^2 <> One(rst) ) then
                if n <> 2 then
                    Error("gradingelement: Only C could have square to -1. Something must go wrong.");
                fi;
                rst := GeneratorsOfD0(D)[1] * rst;
            fi;

            return rst;
        end;

        compute_m_Z2 := function(rho_A, rho_B, infoA_j, infoB_i)
            local ext_epsilon, coeffs, grpelms, list_clW, stensor, dim_V2, dim_prime,
                  dim_clV, dim_clW, dim_CG_B_prime, dim_D, val;
            
            ext_epsilon := ExtRepOfObj(PhiInverse(rho_A, One(Range(rho_A))));
            # As elements in the CG of B
            coeffs := List( [2,4..Length(ext_epsilon)], x -> ObjByExtRepNC( fam_CG_B, [[], ext_epsilon[x]] ) );
            # As group elements in the group algebra acting on W
            grpelms := List([1,3..Length(ext_epsilon)-1], x -> ObjByExtRepNC(fam_alg_W, [ext_epsilon[x], one_alg_W]));
            list_clW := List( [1..Length(coeffs)],
                k -> LiftGroupElementToCliffordAlgebra(W, grpelms[k])[1]
            );
            # As group elements in the CG of B
            grpelms := List([1,3..Length(ext_epsilon)-1], x -> ObjByExtRepNC(fam_CG_B, [ext_epsilon[x], one_CG_B]));

            # The dimension of the simple module V2 of A
            stensor := SuperTensorProductInfo(clV_info.D, infoA_j.D)[1];
            dim_V2 := clV_info.dim * infoA_j.dim * stensor.dim * Dimension(stensor.D);
            # The dimension of matrix algebra of B
            stensor := SuperTensorProductInfo(clVW_info.D, infoB_i.D)[1];
            dim_prime := clVW_info.dim * infoB_i.dim * stensor.dim;
            # The dimension of ClV
            dim_clV := clV_info.dim^2 * Dimension(clV_info.D);
            # The dimension of ClW
            dim_clW := clW_info.dim^2 * Dimension(clW_info.D);
            # The dimension of matrix algebra of CG of B
            dim_CG_B_prime := infoB_i.dim;
            # dim(D) of CG of B
            dim_D := Dimension(infoB_i.D);

            val := Sum( [1..Length(grpelms)], k -> CoefficientOfOne(clW, list_clW[k]) * TraceMat(rho_B(coeffs[k] * grpelms[k])) );
            val := 1/dim_V2 * 1/dim_prime * dim_clV * dim_clW * dim_CG_B_prime * dim_D * val;
            val := ExtRepOfObj(val)[2];
            return val;
        end;

        compute_m_Z := function(rho_A, rho_B, infoA_j, infoB_i)
            local matrixgrading_A, matrixgrading_B, epsilon_V, epsilon_W, grading_epsilon_V, grading_epsilon_W, sign_B, sign_A,
                  epsilon1, grading_epsilon1, ext_epsilon, coeffs, grpelms, list_clW, stensor, dim_V2, dim_prime,
                  dim_CG_B_prime, dim_D, sign, o_W, f, g, val;
            
            matrixgrading_A := infoA_j.matrixgrading;
            matrixgrading_B := infoB_i.matrixgrading;

            epsilon_V := GradingElement(clV);
            epsilon_W := GradingElement(clW);
            grading_epsilon_V := Sum(clV_which) mod 2;
            grading_epsilon_W := Sum(clW_which) mod 2;
            grading_epsilon1 := ( grading_epsilon_V + grading_epsilon_W ) mod 2;
            # Grading element of CG of B
            sign_B := (-1)^(grading_epsilon1);
            sign_B := sign_B * (GradingElement(clV)*GradingElement(clW))^2;
            sign_B := ExtRepOfObj(sign_B)[2];
            epsilon1 := PhiInverse(rho_B, gradingelement(rho_B, matrixgrading_B, sign_B));
            # Grading element of CG of A in B
            sign_A := (-1)^(grading_epsilon_V);
            sign_A := sign_A * GradingElement(clV)^2;
            sign_A := ExtRepOfObj(sign_A)[2];
            ext_epsilon := ExtRepOfObj( PhiInverse( rho_A, gradingelement(rho_A, matrixgrading_A, sign_A) ) );
            # As elements in the CG of B
            coeffs := List( [2,4..Length(ext_epsilon)], x -> ObjByExtRepNC( fam_CG_B, [[], ext_epsilon[x]] ) );
            # As group elements in the group algebra acting on W
            grpelms := List([1,3..Length(ext_epsilon)-1], x -> ObjByExtRepNC(fam_alg_W, [ext_epsilon[x], one_alg_W]));
            list_clW := List( [1..Length(coeffs)],
                k -> LiftGroupElementToCliffordAlgebra(W, grpelms[k])[1]
            );
            # As group elements in the CG of B
            grpelms := List([1,3..Length(ext_epsilon)-1], x -> ObjByExtRepNC(fam_CG_B, [ext_epsilon[x], one_CG_B]));

            # The dimension of the simple module V2 of A
            stensor := SuperTensorProductInfo(clV_info.D, infoA_j.D)[1];
            dim_V2 := clV_info.dim * infoA_j.dim * stensor.dim * Dimension(stensor.D);
            # The dimension of matrix algebra of B
            stensor := SuperTensorProductInfo(clVW_info.D, infoB_i.D)[1];
            dim_prime := clVW_info.dim * infoB_i.dim * stensor.dim;
            # The dimension of matrix algebra of CG of B
            dim_CG_B_prime := infoB_i.dim;
            # dim(D) of CG of B
            dim_D := Dimension(infoB_i.D);

            # o_W
            o_W := function(a)
                local g, f;
                if ExtRepOfObj(a)[1] = [] then
                    g := One(G);
                else
                    g := ExtRepOfObj(a)[1][1];
                fi;
                f := Determinant(W);
                if f(g) = One(Range(f)) then
                    return 0;
                else
                    return 1;
                fi;
            end;

            val := Sum( [1..Length(grpelms)], k -> 
                (-1)^(grading_epsilon1 * o_W(grpelms[k])) * TraceOfCliffordAlgebra(clW, epsilon_W * list_clW[k]) * TraceMat(rho_B( epsilon1 * coeffs[k] * grpelms[k])) 
            );
            val := 1/dim_V2 * 1/dim_prime * (-1)^(grading_epsilon_V * grading_epsilon_W + grading_epsilon_V * grading_epsilon1) * TraceOfCliffordAlgebra(clV, epsilon_V^2) * dim_CG_B_prime * dim_D * val;
            val := ExtRepOfObj(val)[2];
            return val;
        end;

        m := List([1..Length(Z2WAinfo_A)], x -> List([1..Length(Z2WAinfo_B)], y -> 0));
        for i in [1..Length(Z2WAinfo_B)] do
            for j in [1..Length(Z2WAinfo_A)] do
                if ClassificationInfo(A)[j] = 1 or ClassificationInfo(B)[i] = 1 then
                    m[j, i] := 0;
                elif ClassificationInfo(A)[j] = 2 then
                    rho_A := Z2WADecompOfUnderlyingTwistedGroupAlgebra(A)[j];
                    rho_B := Z2WADecompOfUnderlyingTwistedGroupAlgebra(B)[i];
                    m[j, i] := compute_m_Z2(rho_A, rho_B, Z2WAinfo_A[j], Z2WAinfo_B[i]) mod 2;
                elif ClassificationInfo(A)[j] = 0 and ClassificationInfo(B)[i] = 2 then
                    m[j, i] := 0;
                elif ClassificationInfo(A)[j] = 0 and ClassificationInfo(B)[i] = 0 then
                    rho_A := Z2WADecompOfUnderlyingTwistedGroupAlgebra(A)[j];
                    rho_B := Z2WADecompOfUnderlyingTwistedGroupAlgebra(B)[i];
                    m[j, i] := compute_m_Z(rho_A, rho_B, Z2WAinfo_A[j], Z2WAinfo_B[i]);
                fi;
            od;
        od;

        clsA := Classification(A);
        clsB := Classification(B);
        induced_mapping := FGAbHomomorphism(clsB, clsA, m);

        return rec(matrix := m, B := B, mapping := induced_mapping, images := Images(induced_mapping));
    end 
);

InstallMethod( ClassificationOfMoreSphere, "for a TwistedGroupCliffordAlgebra and a LeftTwistedGroupAlgebraModule", [ IsTwistedGroupCliffordAlgebra, IsLeftTwistedGroupAlgebraModule ], 
    function(A, W)
        return ClassificationOfMoreSphereInfo(A, W).images;
    end 
);