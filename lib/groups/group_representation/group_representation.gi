# There is a bug in gap, so I add this.
InstallMethod( MyRestrictedMapping, "standard restriction",
  CollFamSourceEqFamElms, [IsGroupHomomorphism, IsGroup], 0,
function(hom, U)
    local rest, gens, imgs;

    gens := GeneratorsOfGroup(U);
    imgs := List(gens, i -> ImageElm(hom, i));
    
    # Use the original mapping range as the range of the restricted mapping.
    # This is valid whenever every image in imgs belongs to Range(hom).
    rest := GroupHomomorphismByImagesNC(U, Range(hom), gens, imgs);

    if HasIsInjective(hom) and IsInjective(hom) then
      SetIsInjective(rest, true);
    fi;
    # IsTotal concerns the domain, which is U for rest.
    # GroupHomomorphismByImagesNC already creates a mapping total on its domain.
    # Setting this property is unnecessary, but setting it to true is also valid.
    SetIsTotal(rest, true);

    return rest;
end);

################################################################
# Extension of group by 2-cocycle

# ExtentionOfGroupByCocycle( G, omega )
# G is a group, omega is a 2-cocycle.
# Zn is determined by the coefficient group of omega.
InstallMethod( ExtentionOfGroupByCocycle, "for a group, a IsStandardGCochain", [ IsGroup, IsStandardGCochain ],
    function(G, omega)
        local n, Zn, alpha, GMod, func;

        n := Size(Coefficient(omega));
        Zn := CyclicGroup(n);
        alpha := function(g, a)
            return a;
        end;
        # We use existed functions in HAP.
        GMod := GModuleAsGOuterGroup(G, Zn, alpha);
        func := function(g1, g2)
            local num;
            
            num := n * ExtRepOfObj( QmodZObj(omega(g1, g2)) );

            return GeneratorsOfGroup(Zn)[1]^num;
        end;
        
        return CcGroup(GMod, StandardNCocycle(GMod, func, 2));
    end 
);

# ExtendedGroup( A )
# A is a twisted group algebra. It returns an extension of the group by 2-cocyle omege.
InstallMethod( ExtendedGroup, "for a TwistedGroupAlgebra", [ IsTwistedGroupAlgebra ],
    function(A)
        local G, omega, Gext;

        G := UnderlyingGroup(A);
        omega := SymmetryInfo(A).omega;
        Gext := ExtentionOfGroupByCocycle(G, omega);

        return Gext;
    end 
);

# LiftingMapping( A )
# The lifting map from G to the extended group.
InstallMethod( LiftingMapping, "for a TwistedGroupAlgebra", [ IsTwistedGroupAlgebra ],
    function(A)
        local lift_func, G, Gext, fiber;
        
        G := UnderlyingGroup(A);
        Gext := ExtendedGroup(A);
        fiber := Fibre(Gext);
        lift_func := function(g)
            return CcElement( FamilyObj(Representative(Gext)), One(fiber), g, Gext );
        end;

        return MappingByFunction(G, Gext, lift_func);
    end 
);

# HAP don't have  and ViewObj for CcElement.
InstallMethod( PrintObj, "for a cc element", [ IsCcElement and HasName ], SUM_FLAGS,
    function(g)
        local base, fiber;
        
        base := BaseElement(g);
        fiber := FibreElement(g);

        Print("(", fiber, base, ")");
    end 
);

InstallMethod( ViewObj, "for a cc element", [ IsCcElement and HasName ], SUM_FLAGS,
    function(g)
        local base, fiber;
        
        base := BaseElement(g);
        fiber := FibreElement(g);

        Print("(", fiber, ", ", base, ")");
    end 
);

################################################################
# CharacterMapping

# Irr( A )
# It returns a list of mappings of characters.
InstallMethod( Irr, "for a IsTwistedGroupAlgebra", [ IsTwistedGroupAlgebra ],
    function(A)
        local G, Gext, base, fiber, a, chi, lift_func, rst_func, rst, i, map;

        G := UnderlyingGroup(A);
        Gext := ExtendedGroup(A);
        base := Base(Gext);
        fiber := Fibre(Gext);
        a := GeneratorsOfGroup(fiber)[1];
        # a is the generator of the fiber of Gext.
        a := CcElement(FamilyObj(Representative(Gext)), a, One(base), Gext);

        chi := Irr(Gext);
        lift_func := LiftingMapping(A);
        # This is for solving the classic closure problem. It avoids i stopping at the end of chi.
        rst_func := i -> (g -> lift_func(g)^i);
        rst := [];
        for i in chi do
            if a^i = One(Gext)^i * E(Size(fiber)) then
                map := MappingByFunction(G, Cyclotomics, rst_func(i));
                SetFilterObj(map, IsCharacterMapping);
                SetOriginalIrr(map, i);
                Add( rst, map );
            fi;
        od;

        return rst;
    end 
);

# InnerProduct( chi1, chi2 )
InstallMethod( InnerProduct, "for a CharacterMapping and a CharacterMapping", [IsCharacterMapping, IsCharacterMapping],
    function(chi1, chi2)
        local G, rst, g;

        G := Source(chi1);
        rst := 0;
        for g in Elements(G) do
            rst := rst + ComplexConjugate(chi1(g)) * chi2(g); 
        od;

        return 1/Size(G) * rst;
    end 
);

# InnerProduct( chi1, chi2, G )
# InnerProduct as a character of group G
InstallMethod( InnerProduct, "for a CharacterMapping, a CharacterMapping and a group", [IsCharacterMapping, IsCharacterMapping, IsGroup],
    function(chi1, chi2, G)
        local rst, g;

        rst := 0;
        for g in Elements(G) do
            rst := rst + ComplexConjugate(chi1(g)) * chi2(g); 
        od;

        return 1/Size(G) * rst;
    end 
);

###########################################################
# TwistedGroupAlgebraRepresentation

InstallMethod( Dimension, "for a TwistedGroupAlgebraRepresentation", [ IsTwistedGroupAlgebraRepMapping ], 
    function(rho)
        local A;

        A := Source(rho);
        
        return DimensionsMat(rho(Representative(A)))[1];
    end 
);

# Isomorphism( rho1, rho2 )
# For two TwistedGroupAlgebraIrrep, it returns a matrix or fail.
InstallMethod( Isomorphism, "for a TwistedGroupAlgebraIrrep and a TwistedGroupAlgebraIrrep", [ IsTwistedGroupAlgebraIrrepMapping, IsTwistedGroupAlgebraIrrepMapping ], 
    function(rho1, rho2)
        local A, omega, D, G, d, func, r, idmat, r_img, rst, i, f;

        if InnerProduct(Irr(rho1), Irr(rho2)) = 0 then
            return fail;
        fi;
        A := Source(rho1);
        omega := SymmetryInfo(A).omega;
        D := FieldInfo(A).D;
        G := UnderlyingGroup(A);
        d := Dimension(rho1);

        func := function(f)
            local rst, g, a, ainv;

            rst := List([1..d], y -> List([1..d], x -> Zero(D)));;
            for g in G do
                a := TwistedGroupAlgebraElement(A, g);
                ainv := TwistedGroupAlgebraElement(A, Inverse(g));
                rst := rst + AsCyclotomic(-omega(g, Inverse(g))) * TraceMat(rho1(ainv) * f) * rho2(a);
            od;

            return d/Size(G) * rst;
        end;

        r := List([1..d], y -> List([1..d], x -> Zero(D)));
        r[1, 1] := One(D);
        idmat := DiagonalMat( List([1..d], x -> One(D)) );
        r_img := TriangulizedNullspaceMat( TransposedMat(func(r) - idmat) )[1];
        rst := [r_img];
        for i in [2..d] do
            f := DiagonalMat( List([1..d], x -> Zero(D)) );
            f[i, 1] := One(D);
            Add(rst, func(f) * r_img);
        od;
        rst := TransposedMat(rst);

        return rst;
    end 
);

#############################################################
# WedderburnDecomposition

############################################################
# for twisted group algebra

# WedderburnDecomposition( A, chi )
# A is a TwistedGroupAlgebra, chi is a character mapping.
InstallMethod( WedderburnDecomposition, "for a twisted group algebra and a chracter mapping", [ IsTwistedGroupAlgebra, IsCharacterMapping ],
    function(A, chi)
        local repGext, rep, dims, F, lift, Wedd_dcomp, gens, imgs, B;

        repGext := FFSPTDeterministicDixon(OriginalIrr(chi));
        lift := LiftingMapping(A);
        rep := CompositionMapping(repGext, lift);
        dims := DimensionsMat(Representative(Range(repGext)));
        F := FieldInfo(A)!.D;
        B := AsAlgebraOverGroundField( F^dims );
        gens := ShallowCopy(GeneratorsOfGroup(A));
        imgs := List(gens, a -> AsRealDivsionAlgebraElement( rep(ExtRepOfObj(a)[1,1]) ) );
        Add(gens, ImaginaryUnit(A));
        Add(imgs, ImaginaryUnit(F) * One(B));
        Wedd_dcomp := AlgebraWithOneHomomorphismByImagesNC(A, B, gens, imgs );
        SetFilterObj(Wedd_dcomp, IsTwistedGroupAlgebraIrrepMapping);

        # Set character mapping for the rep.
        SetIrr(Wedd_dcomp, chi);

        return Wedd_dcomp;
    end 
);

# WedderburnDecomposition( A )
# It returns a list of irreps.
InstallMethod( WedderburnDecomposition, "for a twisted group algebra", [ IsTwistedGroupAlgebra ],
    function(A)
        local i, lstrep;

        lstrep := [];
        # Irr(A) is the character mapping of the twisted group algebra A.
        for i in Irr(A) do
            Add(lstrep, WedderburnDecomposition(A, i));
        od;

        return lstrep;
    end 
);

# SimpleModules( A )
# A is a TwistedGroupAlgebra. It returns a list of simple modules.
InstallMethod( SimpleModules, "for a twisted group algebra", [ IsTwistedGroupAlgebra ],
    function(A)
        local rho, rst, i, func;  

        rho := WedderburnDecomposition(A);;
        rst := [];
        for i in [1..Length(rho)] do   
            func := function(i)
                local d, V, op;
                
                d := Dimension(rho);
                V := AsVectorSpaceOverGroundField(FieldInfo(A).D^d);
                op := function(a, v)
                    return rho[i](a) * v;
                end;

                return LeftTwistedGroupAlgebraModule(A, op, V);
            end;
            Add(rst, func(i));
        od;

        return rst;
    end 
);

################################################################
# for graded underlying graded twisted group algebra

InstallMethod( Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local symmetryinfo, G, omega, s, h, V, 
          CG, o, ho, Gr, a, 
          G0, CG0syminfo, CG0, omega_prime, chi0, 
          Gr_prime, a_prime, toolkit, twistedcharacter, indicator,
          reqchi0, chi, val, c, chi1, 
          s_Gr_prime, f, WAinfo, i, 
          Delm, Dgrading, DgradingToZ2, z1, z, w, 
          calc_basis_complement, y, D, dim, E_complement, matrixgrading;

        symmetryinfo := SymmetryInfo(A);;
        G := symmetryinfo.G;;
        omega := symmetryinfo.omega;;
        s := symmetryinfo.s;;
        h := symmetryinfo.h;;
        V := symmetryinfo.V;;

        # C[G,\omega',s]
        CG := UnderlyingTwistedGroupAlgebra(Range(SeperationOfVariable(A)));;
        # o:G -> Z2 as the group homomorphism of elements that reverses the orientation.
        o := Determinant(V);;
        # h+o:G -> Z2
        ho := GroupHomomorphismByFunction(Source(h), Range(h), x -> h(x) * o(x));;
        # a = (s, h+o):G -> Z_2 \times Z_2 is the Z2 \times Z2-grading
        Gr := GroupOfZ2N(2);;
        a := GroupHomomorphismByFunction(Source(s), GroupOfZ2N(2), x -> Embedding(Gr, 1)(s(x)) * Embedding(Gr, 2)(ho(x)));;
        G0 := Kernel(a);;
        # a': G -> Gr' = Im(a)
        Gr_prime := Images(a);;
        a_prime := GroupHomomorphismByFunction(G, Gr_prime, g -> a(g));;
        AddGroupGrading(CG, a_prime);
        # C[G_0,\omega'], where G_0 is the kernel of a. CG0 is the twisted group algebra C[G_0,\omega'].
        CG0 := Grading0Subalgebra(CG);
        # \omega'
        omega_prime := SymmetryInfo(CG).omega;;
        # the list of irreps of C[G_0,\omega']
        chi0 := Irr(CG0);;
        
        # Toolkits(CG, a) is a record with some useful predefined functions.
        toolkit := Toolkits(CG, a_prime);;
        # TwistedCharacter(chi, c) is the character mapping twisted by g_c.
        twistedcharacter := toolkit.TwistedCharacter;;
        # Indicator(chi, c) is the Frobenius-Schur indicator but with summation in G_c.
        indicator := toolkit.Indicator;;

        # the list of character mappings of C[G_0,\omega'] that one to one correspond to the graded irreps of C[G,\omega',s]
        reqchi0 := [];;
        Add(reqchi0, chi0[1]);;
        for chi in chi0{[2..Length(chi0)]} do
            val := true;
            for c in Gr_prime do
                if c <> One(Gr_prime) then   
                    for chi1 in reqchi0 do
                        if InnerProduct(chi1, twistedcharacter(chi, c)) <> 0 then
                            val := false;
                        fi;
                        # When ever val is false, we stop the loop.
                        if not val then
                            break;
                        fi;
                    od;
                fi;
                # When ever val is false, we stop the loop.
                if not val then
                    break;
                fi;
            od;
            if val then
                Add(reqchi0, chi);
            fi;
        od;;
        # for calculate y
        # If kerf is contained in E, then \bar{c} is arbitrary. If not, kerf is contained in Gr/E, where Gr \cong Gr \oplus Gr/E is the decomposition determined by \bar{c}
        # AI-generated
        calc_basis_complement := function(f, E)
            local G, ker, rst, S, g, kGen;

            G := Source(f);
            ker := Kernel(f);
            rst := [];

            if IsSubset(E, ker) then
                # Case 1: Kernel(f) is inside E.
                # Just find elements to complete the basis of E to generate G.
                S := E;
                for g in G do
                    if not g in S then
                        Add(rst, g);
                        S := ClosureGroup(S, g);
                        if Size(S) = Size(G) then break; fi;
                    fi;
                od;
            else
                # Case 2: Kernel(f) is NOT inside E.
                # Requirement: Kernel(f) must be in the subspace generated by rst.
                
                # 1. Add generators of Kernel to rst first.
                for kGen in MinimalGeneratingSet(ker) do
                    if kGen <> One(G) then Add(rst, kGen); fi;
                od;

                # 2. If E and current rst don't span G, add more elements to rst.
                S := ClosureGroup(E, rst);
                for g in G do
                    if not g in S then
                        Add(rst, g);
                        S := ClosureGroup(S, g);
                        if Size(S) = Size(G) then break; fi;
                    fi;
                od;
            fi;

            return rst;
        end;;
        s_Gr_prime := MyRestrictedMapping(Projection(Gr, 1), Gr_prime);;
        f := MyRestrictedMapping(Projection(Gr, 2), Gr_prime);;
        WAinfo := [];
        for i in [1..Length(reqchi0)] do
            # The grading group of D
            Delm := [];;
            for c in Gr_prime do
                if c <> One(Gr_prime) and InnerProduct(reqchi0[i], twistedcharacter(reqchi0[i], c)) <> 0 then  
                    Add(Delm, c);
                fi;
            od;;
            Dgrading := Subgroup(Gr_prime, Delm);;
            # The grading group element z_i that corresponds to \theta_i. If the grading group of D has elements that corresponds to antilinear elements, then we choose z_1 to be the only grading group element that corresponds to antilinear elements.
            DgradingToZ2 := MyRestrictedMapping(Projection(Gr, 1), Dgrading);;
            if IsSurjective(DgradingToZ2) then
                z1 := Elements(PreImages(DgradingToZ2, (1,2)))[1];
                z := Concatenation([ z1 ], IndependentGeneratorsOfAbelianGroup(Kernel(DgradingToZ2)));
            else
                z := IndependentGeneratorsOfAbelianGroup(Kernel(DgradingToZ2));
            fi;;
            # We should treat Z2N as vector space, but here we don't. Hopefully it will not go wrong.
            if 2^Length(z) <> Size(Dgrading) then
                Error("The number of theta is wrong.");
            fi;;
            # The indicators that can be used to determine D.
            w := List([1..Length(z)], function(x)
                    if s_Gr_prime(z[1]) = One(Range(s)) then
                        # z1 is not antilinear grading, so z = (3,4), D is just \mathbb{C}l^{1}.
                        return 0;
                    else
                        # z1 is antilinear grading.
                        if x = 1 then
                            return indicator(reqchi0[i], z[1]);
                        else
                            return indicator(reqchi0[i], z[1] * z[x]);
                        fi;
                    fi;
                end 
            );;
            # y is basis of Gr_prime that corresponds to \bar{c}.
            y := calc_basis_complement(f, Dgrading);;
            # D is the graded division algebra
            if Size(Dgrading) = 1 then
                D := RealZ2NDivisionAlgebra(2,[],[]);
            elif Size(Dgrading) = 2 then
                D := RealZ2NDivisionAlgebra(2, [w[1]], []);
            elif Size(Dgrading) = 4 then
                if w[2] = 1 then
                    D := RealZ2NDivisionAlgebra(2, [w[1], 0], []);
                elif w[2] = -1 then
                    D := RealZ2NDivisionAlgebra(2, [w[1], 0], [[1, 2]]);
                fi;
            fi;;
            # The dimension of M_d(D)
            dim := 2 * Size(Gr_prime) * reqchi0[i](One(G0)) / Dimension(D);
            # The grading of M_d(D).
            # In ToDmatirx, the grading is determined by the order of the elements in Elements(Group(y)).
            if y = [] then
                E_complement := Group([()]);
            else
                E_complement := Group(y);
            fi;
            matrixgrading := Concatenation(List( Elements(E_complement), 
                function(x)
                    return List( [1..dim/Size(E_complement)], y -> x );
                end 
            ));

            Add(WAinfo, rec(
                chi0 := reqchi0[i],
                Dgrading := Dgrading,
                z := z,
                y := y,
                w := w,
                D := D,
                dim := dim,
                matrixgrading := matrixgrading
            ));
        od;

        return rec(WAinfo := WAinfo, a_prime := a_prime, a := a, CG := CG, CG0 := CG0);
    end 
);

InstallMethod( Z2Z2WADecompOfUnderlyingTwistedGroupAlgebra, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local info, WAinfo, symmetryinfo, G, omega, s, h, V, 
            CG, CG0, G0, omega_prime, a_prime, Gr_prime, Gr, 
            toolkit, gc, phasefactor, twistedrep, thetacomponent, 
            rhocomponent, toDmatrix, listrhobyrho0, i, 
            numToGr, GrTonum, s_Gr_prime, rst, 
            get_WAcomponent, WAcomponent;

        info := Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);;
        WAinfo := info.WAinfo;;

        symmetryinfo := SymmetryInfo(A);;
        G := symmetryinfo.G;;
        omega := symmetryinfo.omega;;
        s := symmetryinfo.s;;
        h := symmetryinfo.h;;
        V := symmetryinfo.V;;

        # C[G,\omega',s]
        CG := UnderlyingTwistedGroupAlgebra(Range(SeperationOfVariable(A)));;

        # C[G_0,\omega'], where G_0 is the kernel of a. CG0 is the twisted group algebra C[G_0,\omega'].
        CG0 := Grading0Subalgebra(CG);;
        G0 := UnderlyingGroup(CG0);
        # \omega'
        omega_prime := SymmetryInfo(CG).omega;;

        # a': G -> Gr' = Im(a)
        a_prime := GroupGrading(CG);;
        Gr_prime := Range(a_prime);;
        Gr := Parent(Gr_prime);
        
        # Toolkits(CG, a) is a record with some useful predefined functions.
        toolkit := Toolkits(CG, a_prime);;
        # Lifting(c) is a lift of Gr' to G
        gc := toolkit.Lifting;;
        # PhaseFactor(g, c, d) is the phase factor in front of (g_c)^{-1} * g * g_d.
        phasefactor := toolkit.PhaseFactor;;
        # TwistedRep(rho, c) is the rep twisted by g_c.
        twistedrep := toolkit.TwistedRep;;
        # ThetaComponent(rho1, z, c, d) is (\theta_i)_{cd} where z = z_i.
        thetacomponent := toolkit.ThetaComponent;;
        # RhoComponent is used to construct (\rho(g))_{cd}.
        # It returns a list [rst, 0 or 1]. rst is a matrix, 1 for antilinear map. If it is 1, then (\rho(g))_{cd} = rst * K.
        rhocomponent := toolkit.RhoComponent;;
        toDmatrix := toolkit.ToDMatrix;;

        # the list of representations of C[G_0,\omega'] that one to one correspond to the graded irreps of C[G,\omega',s]
        listrhobyrho0 := [];;
        for i in [1..Length(WAinfo)] do
            Add(listrhobyrho0, WedderburnDecomposition(CG0, WAinfo[i].chi0));
        od;;
        # The order of the grading of the block matrices are given by Elements(Gr_prime).
        numToGr := function(n)
            local elms;

            elms := Elements(Gr_prime);

            return elms[n];
        end;;
        GrTonum := function(g)
            return Position(Elements(Gr_prime), g);
        end;;
        # The list of the info of the graded WA components.
        # It is a record with Dgrading, z, indicator, ThetaBlock and D0ImaginaryUnit, where Dgrading is a subgroup of Gr_prime, i.e. the group E of the grading of D. z are the grading group elements that corresponding to \theta_i. indicator is a list of indicators that can be used to determine D.
        s_Gr_prime := MyRestrictedMapping(Projection(Gr, 1), Gr_prime);;
        rst := [];;
        for i in [1..Length(listrhobyrho0)] do
            # get the function of WAcomponent
            get_WAcomponent := function(i)
                local Dgrading, z, w, y, D, matrixgrading, dim_matalg,
                    i_func, i_block, 
                    theta_func,
                    matalg, gensD, gensmatalg, alghomo, Dmatrix_func,
                    diag_i, i_img, 
                    cache, grp_img_func,
                    WAcomponent_func, Dmatalg, WAcomponent;

                # The grading group of D
                Dgrading := WAinfo[i].Dgrading;;
                # The grading group element z_i that corresponds to \theta_i. If the grading group of D has elements that corresponds to antilinear elements, then we choose z_1 to be the only grading group element that corresponds to antilinear elements.
                z := WAinfo[i].z;;
                # The indicators that can be used to determine D.
                w := WAinfo[i].w;;
                # y is basis of Gr_prime that corresponds to \bar{c}.
                y := WAinfo[i].y;;
                # D is the graded division algebra
                D := WAinfo[i].D;;
                # matrixgrading
                matrixgrading := WAinfo[i].matrixgrading;;
                # The dimension of matalg
                dim_matalg := Dimension(listrhobyrho0[i]) * Size(Gr_prime);

                # get the block matrix of imaginary unit            
                i_func := function()
                    local listdiagi, listiblocks, rst;

                    # The block matrix of the imaginary unit in D0.
                    listdiagi := DiagonalMat( List([1..Dimension(listrhobyrho0[i])], x -> ImaginaryUnit(RealDivisionAlgebra(2))) );;
                    listiblocks := List([1..Size(Gr_prime)],
                        function(x)
                            if s_Gr_prime(numToGr(x)) = One(Range(s)) then
                                return [x, x, listdiagi];
                            else
                                return [x, x, - listdiagi];
                            fi;
                        end 
                    );;
                    rst := BlockMatrix(listiblocks, Size(Gr_prime), Size(Gr_prime));;

                    return rst;
                end;
                i_block := i_func();

                # get the n-th generators \theta_n of D
                theta_func := function(n)
                    local zi, listblocks, iso, num_c, num_d, theta, scal1, scal;

                    # The grading of \theta_n
                    zi := z[n];
                    # The block matrices of \theta_n
                    listblocks := [];;
                    iso := Isomorphism(listrhobyrho0[i], twistedrep(listrhobyrho0[i], zi));;
                    for num_c in [1..Size(Gr_prime)] do
                        for num_d in [1..Size(Gr_prime)] do
                            Add(listblocks, [num_c, num_d, thetacomponent(listrhobyrho0[i], iso, zi, numToGr(num_c), numToGr(num_d))]);;
                        od;
                    od;
                    theta := BlockMatrix(listblocks, Size(Gr_prime), Size(Gr_prime));;
                    scal1 := (theta * theta)[1, 1];;
                    if s_Gr_prime(zi) = One(Range(s)) then
                        scal := Sqrt(scal1);;
                    else
                        if AsCyclotomic(scal1) < 0 then
                            scal1 := - scal1;;
                        fi;
                        scal := NormEquation(scal1);;
                    fi;
                    scal := scal^(-1);
                    # The square of \theta_i is 1 under the original complex structure, so we need to transform it to this complex structure.
                    scal := 1/2 * (scal + ComplexConjugate(scal)) * DiagonalMat( List([1..DimensionsMat(i_block)[1]], x -> One(scal)) ) + 1/(2 * ImaginaryUnit(RealDivisionAlgebra(2))) * (scal - ComplexConjugate(scal)) * i_block;;
                    theta := scal * theta;;

                    return theta;
                end;

                # the algebra homomorphism from D to the matrix algebra.
                # I think this is pretty fast since D is at most 16 dimension, so I don't need to use AlgebraWithOneHomomorphismByFunction.
                matalg := AsAlgebraOverGroundField(RealDivisionAlgebra(2)^[dim_matalg, dim_matalg]);;
                gensD := Concatenation(GeneratorsOfD0(D), GeneratorsOfGrading(D));;
                gensmatalg := Concatenation( 
                    [MatrixByBlockMatrix(i_block)], 
                    List([1..Length(z)], 
                        n -> MatrixByBlockMatrix(theta_func(n))
                    ) 
                );;
                alghomo := AlgebraWithOneHomomorphismByImagesNC(D, matalg, gensD, gensmatalg);;
                # This is used to get the matrix over D.
                # x is a list [m, flag], m is a matrix, flag is the flag of antilinear.
                Dmatrix_func := x -> Opposite(toDmatrix(x, alghomo, y));

                # get the image of imaginary unit
                diag_i := DiagonalMat(List([1..DimensionsMat(i_block)[1]], x -> ImaginaryUnit(RealDivisionAlgebra(2))));;
                i_img := Dmatrix_func([diag_i, 0]);
                # get the images of group elements
                # We add a cache here.
                cache := [];
                grp_img_func := function(g)
                    local pos, listblocks, flag, num_c, num_d, rhocomponent_rst, rho, rst;

                    pos := Position(Elements(G), g);
                    if IsBound(cache[pos]) then
                        return cache[pos];
                    fi;
                    # The block matrices of rho(g)
                    listblocks := [];;
                    flag := 0;
                    for num_c in [1..Size(Gr_prime)] do
                        for num_d in [1..Size(Gr_prime)] do
                            rhocomponent_rst := rhocomponent(listrhobyrho0[i], g, numToGr(num_c), numToGr(num_d));
                            Add(listblocks, [num_c, num_d, rhocomponent_rst[1]]);;
                            if rhocomponent_rst[2] = 1 then
                                flag := 1;
                            fi;
                        od;
                    od;
                    rho := BlockMatrix(listblocks, Size(Gr_prime), Size(Gr_prime));;
                    rst := Dmatrix_func([rho, flag]);
                    cache[pos] := rst;

                    return rst;
                end;

                Dmatalg := AsAlgebraOverGroundField(D^DimensionsMat(i_img));;
                SetMatrixGrading(Dmatalg, matrixgrading);
                WAcomponent_func := function(x)
                    local ex, list_imgs, i, mono, coeff, img_coeff, img;
                    
                    ex := ExtRepOfObj(x);
                    list_imgs := [];
                    for i in [1,3..Length(ex) - 1] do
                        mono := ex[i];
                        coeff := AsCyclotomic(ex[i+1]);
                        img_coeff :=  RealPart(coeff) * One(Dmatalg) + ImaginaryPart(coeff) * i_img;
                        if Length(mono) = 0 then
                            img := img_coeff;
                        else
                            img := img_coeff * grp_img_func(mono[1]);
                        fi;

                        Add(list_imgs, img);
                    od;

                    return Sum(list_imgs);
                end;
                WAcomponent := AlgebraWithOneHomomorphismByFunction(CG, Dmatalg, WAcomponent_func);;

                return WAcomponent;
            end;

            Add(rst, get_WAcomponent(i));;
        od;;

        return rst;
    end 
);

# It returns rec(D := D, dim := dim, matrixgrading := matrixgrading, isomorphism := isomorphism).
# D is a Z2-graded division algebra, dim is the dimension of the WA component, matrixgrading is a list of grading elements with length equal to dim, isomorphism is the isomorphism from the Z2xZ2-graded division algebra to a simple Z2-graded algebra.
InstallMethod( Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local Z2Z2info, a, Gr, a_prime, Gr_prime, s_Gr_prime, f, Z2WAinfo, info, z, w, D, dim, matrixgrading, isomorphism, gens1, gens2;

        Z2Z2info := Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);

        a := Z2Z2info.a;;
        Gr := Range(a);;
        a_prime := Z2Z2info.a_prime;;
        Gr_prime := Range(a_prime);;
        s_Gr_prime := MyRestrictedMapping(Projection(Gr, 1), Gr_prime);;
        f := MyRestrictedMapping(Projection(Gr, 2), Gr_prime);;

        Z2WAinfo := [];;
        for info in Z2Z2info.WAinfo do
            z := info.z;
            w := info.w;
            if Size(Kernel(f)) = 1 then
                # If ker(f) is trivial, then there is nothing to forget.
                D := info.D;
                dim := info.dim;
                matrixgrading := List(info.matrixgrading, x -> f(x));
                isomorphism := IdentityMapping(D);
            elif z = [] then
                # if z is empty
                D := info.D;
                dim := info.dim;
                matrixgrading := List(info.matrixgrading, x -> f(x));
                isomorphism := IdentityMapping(D);
            elif s_Gr_prime(z[1]) = One(Range(s_Gr_prime)) then
                # if z1 is not antilinear
                # In this case, D must be \mathbb{C}l^{1} with grading z = (3,4), since other grading are all antilinear.
                D := info.D;
                dim := info.dim;
                matrixgrading := List(info.matrixgrading, x -> f(x));
                isomorphism := IdentityMapping(D);
            else
                # if z1 is antilinear
                if IsSubset(info.Dgrading, Kernel(f)) then
                    # If ker(f) is contained in E, we need to forget the grading on D.
                    # (1,2) is in E, so the only choices of z are [(1,2)] and [(1,2), (3,4)].
                    if z = [(1,2)] then
                        if w[1] = 1 then
                            # the old D = Cl^{0,2} = M_2(R)
                            D := RealZ2NDivisionAlgebra(1, [], []);
                            dim := info.dim * 2;
                            matrixgrading := Concatenation(List(info.matrixgrading, x -> [f(x), f(x)]));
                            gens1 := Concatenation([GeneratorsOfD0(info.D), GeneratorsOfGrading(info.D)]);
                            gens2 := [[[Zero(D), One(D)], [-One(D), Zero(D)]], [[One(D), Zero(D)], [Zero(D), -One(D)]]];
                            isomorphism := AlgebraWithOneHomomorphismByImages(info.D, AsAlgebraOverGroundField(D^[2,2]), gens1, gens2);
                        elif w[1] = -1 then
                            # D = Cl^{2,0} = H
                            D := RealZ2NDivisionAlgebra(3, [], []);
                            dim := info.dim;
                            matrixgrading := List(info.matrixgrading, x -> f(x));
                            gens1 := Concatenation([GeneratorsOfD0(info.D), GeneratorsOfGrading(info.D)]);
                            gens2 := GeneratorsOfD0(D);
                            isomorphism := AlgebraWithOneHomomorphismByImages(info.D, D, gens1, gens2);
                        else
                            Error("w[1] must be 1 or -1.");
                        fi;
                    else
                        # z generates Z2 \times Z2. D has a faithful Z2xZ2-grading.
                        # We need to forget the first generator \theta_1.
                        if w[1] = 1 then
                            # \theta_1^2 = 1
                            if [1,2] in CommutationRule(info.D) then
                                # If \theta_1 anticommutes with \theta_2
                                # i and \theta_1 form a M_2(R), i\theta_2 forms a Cl^{1,0}.
                                # the old D = M_2(Cl^{1,0})
                                D := RealZ2NDivisionAlgebra(1, [-1], []);
                                dim := info.dim * 2;
                                matrixgrading := Concatenation(List(info.matrixgrading, x -> [f(x), f(x)]));
                                gens1 := Concatenation([GeneratorsOfD0(info.D), GeneratorsOfGrading(info.D)]);
                                gens1[3] := gens1[1] * gens1[3];
                                gens2 := [[[Zero(D), One(D)], [-One(D), Zero(D)]], [[One(D), Zero(D)], [Zero(D), -One(D)]], [[GeneratorsOfGrading(D)[1], Zero(D)], [Zero(D), GeneratorsOfGrading(D)[1]]]];
                                isomorphism := AlgebraWithOneHomomorphismByImages(info.D, AsAlgebraOverGroundField(D^[2,2]), gens1, gens2);
                            else
                                # If \theta_1 commutes with \theta_2
                                # i and \theta_1 form a M_2(R), \theta_2 forms a Cl^{0,1}.
                                # the old D = M_2(Cl^{0,1})
                                D := RealZ2NDivisionAlgebra(1, [1], []);
                                dim := info.dim * 2;
                                matrixgrading := Concatenation(List(info.matrixgrading, x -> [f(x), f(x)]));
                                gens1 := Concatenation([GeneratorsOfD0(info.D), GeneratorsOfGrading(info.D)]);
                                gens2 := [[[Zero(D), One(D)], [-One(D), Zero(D)]], [[One(D), Zero(D)], [Zero(D), -One(D)]], [[GeneratorsOfGrading(D)[1], Zero(D)], [Zero(D), GeneratorsOfGrading(D)[1]]]];
                                isomorphism := AlgebraWithOneHomomorphismByImages(info.D, AsAlgebraOverGroundField(D^[2,2]), gens1, gens2);
                            fi;
                        elif w[1] = -1 then
                            # \theta_1^2 = -1
                            if [1,2] in CommutationRule(info.D) then
                                # If \theta_1 anticommutes with \theta_2
                                # i and \theta_1 form a H. i, \theta_1 and i\theta_2 form a Cl^{0,3}.
                                # D = Cl^{0,3}
                                D := RealZ2NDivisionAlgebra(3, [-1], []);
                                dim := info.dim;
                                matrixgrading := List(info.matrixgrading, x -> f(x) );
                                gens1 := Concatenation([GeneratorsOfD0(info.D), GeneratorsOfGrading(info.D)]);
                                gens1[3] := gens1[1] * gens1[3];
                                gens2 := Concatenation([GeneratorsOfD0(D), GeneratorsOfGrading(D)]);
                                isomorphism := AlgebraWithOneHomomorphismByImages(info.D, D, gens1, gens2);
                            else
                                # If \theta_1 commutes with \theta_2
                                # i and \theta_1 form a H. i, \theta_1 and \theta_2 form a Cl^{3,0}.
                                # D = Cl^{3,0}
                                D := RealZ2NDivisionAlgebra(3, [1], []);
                                dim := info.dim;
                                matrixgrading := List(info.matrixgrading, x -> f(x) );
                                gens1 := Concatenation([GeneratorsOfD0(info.D), GeneratorsOfGrading(info.D)]);
                                gens2 := Concatenation([GeneratorsOfD0(D), GeneratorsOfGrading(D)]);
                                isomorphism := AlgebraWithOneHomomorphismByImages(info.D, D, gens1, gens2);
                            fi;
                        else
                            Error("w[1] must be 1 or -1.");
                        fi;
                    fi;
                else
                    # If ker(f) is not contained in E, then we only need to deal with the matrix algebra part.
                    D := info.D;
                    dim := info.dim;
                    matrixgrading := List(info.matrixgrading, x -> f(x));
                    isomorphism := IdentityMapping(D);
                fi;
            fi;

            Add(Z2WAinfo, rec(D := D, dim := dim, matrixgrading := matrixgrading, isomorphism := isomorphism));
        od;;

        return Z2WAinfo;
    end 
);

InstallMethod( Z2WADecompOfUnderlyingTwistedGroupAlgebra, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local WAdecomp, Z2Z2info, Z2info, rst, i, iso, matalg1, matalg2, matrixgrading, trans, MakeBlockMapFunc, MakeSimpleMapFunc, map_func;

        # Factory function: Creates a mapping function for block matrices.
        # This safely captures the 'current_iso' for the current loop iteration.
        MakeBlockMapFunc := function(current_iso)
            return function(m)
                local blocks, nr, nc, r, c, blk, bm;
                blocks := [];
                nr := Length(m);    # Number of rows
                nc := Length(m[1]); # Number of columns
                for r in [1..nr] do
                    for c in [1..nc] do
                        # Apply the isomorphism to each entry of matrix m
                        blk := Image(current_iso, m[r][c]);
                        Add(blocks, [r, c, blk]);
                    od;
                od;
                # Construct the block matrix and return as a standard matrix
                bm := BlockMatrix(blocks, nr, nc);
                return MatrixByBlockMatrix(bm);
            end;
        end;

        # Factory function: Creates a mapping function for simple matrices.
        MakeSimpleMapFunc := function(current_iso)
            return function(m)
                # Directly apply current_iso to each matrix entry using nested Lists
                return List(m, row -> List(row, entry -> Image(current_iso, entry)));
            end;
        end;

        WAdecomp := Z2Z2WADecompOfUnderlyingTwistedGroupAlgebra(A);
        Z2Z2info := Z2Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A).WAinfo;
        Z2info := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);
        rst := [];

        for i in [1..Length(WAdecomp)] do
            iso := Z2info[i].isomorphism;
            matalg1 := Range(WAdecomp[i]);
            matalg2 := AsAlgebraOverGroundField((Z2info[i].D)^[Z2info[i].dim, Z2info[i].dim]);
            matrixgrading := Z2info[i].matrixgrading;
            SetMatrixGrading(matalg2, matrixgrading);
            
            if Z2info[i].dim <> Z2Z2info[i].dim then
                # If the codomain of iso is a matrix algebra
                map_func := MakeBlockMapFunc(iso);
            else
                # If the codomain of iso is not a matrix algebra
                map_func := MakeSimpleMapFunc(iso);
            fi;

            # Construct the homomorphism by generic function mapping
            trans := AlgebraWithOneHomomorphismByFunction(matalg1, matalg2, map_func);
            Add(rst, CompositionMapping(trans, WAdecomp[i]));
        od;

        return rst;
    end 
);

# Toolkits( A, a )
# A = C[G, omega, s] is a twisted group algebra, a surjective map a:G -> Gr is a grading group.
# It returns a record with Lifting, PhaseFactor, ThetaComponent, TwistedCharacter, TwistedRep and Indicator. 
# Lifting(c) is a representative of Gc for c in Gr. 
# PhaseFactor(g, c, d) is the phase factor in front of (g_c)^{-1} * g * g_d. 
# TwistedCharacter(chi, c) is the character mapping twisted by g_c. 
# TwistedRep(rho, c) is the representation twisted by g_c. 
# Indicator(chi, c) is the Frobenius-Schur indicator but with summation in G_c. 
# ThetaComponent(rho1, z, c, d) is (\theta_i)_{cd} where z = z_i.
# RhoComponent(rho0, g, c, d) is used to construct (\rho(g))_{cd}.
# It returns a list [rst, 0 or 1]. rst is a matrix, 1 for antilinear map. If it is 1, then (\rho(g))_{cd} = rst * K.
# ToDMatrix(op, map, y) transform a matrix over F to a matrix over D.
# op is a list [M, 0 or 1]. M is matrix over F := RealDivisionAlgebra(2), 1 means antilinear. map is an alg homo from D to the matrix algebra. y is the grading of the pure matrix algebra.
InstallMethod( Toolkits, "for a TwistedGroupAlgebra and a group homomorphism", [ IsTwistedGroupAlgebra, IsGroupHomomorphism ],
    function(A, a)
        local G, omega, s, D, Gr, lifting_func, Lifting, PhaseFactor, TwistedCharacter, TwistedRep, Indicator, ThetaComponent, RhoComponent, numToGr, GrTonum, ToDMatrix;

        if not IsSurjective(a) then
            Error("Toolkits(A, a): a must be surjective.");
        fi;

        G := UnderlyingGroup(A);
        omega := SymmetryInfo(A).omega;
        s := SymmetryInfo(A).s;
        D := FieldInfo(A).D;
        Gr := Range(a);

        lifting_func := function(c)
            # There is a bug in PreImages. So we add this if.
            if c in Gr then
                return Representative(PreImages(a, c));
            else
                return fail;;
            fi;
        end;;
        Lifting := MappingByFunction(Gr, G, lifting_func);

        # The phase factor in front of (g_c)^{-1} * g * g_d
        PhaseFactor := function(g, c, d)
            if not ( ( g in G ) and ( c in Gr ) and ( d in Gr ) ) then
                Error("PhaseFactor: the input is not in the required source.");
            fi;

            if s(Lifting(c)) = One(Range(s)) then
                return AsCyclotomic(
                            - omega(Lifting(c), Inverse(Lifting(c))) + omega(g, Lifting(d)) + omega(Inverse(Lifting(c)), g * Lifting(d))
                        );
            else
                return AsCyclotomic( omega(Lifting(c), Inverse(Lifting(c))) - omega(g, Lifting(d)) + omega(Inverse(Lifting(c)), g * Lifting(d)) );
            fi;
        end;;

        # the character twisted by g_c
        TwistedCharacter := function(chi, c)
            # The outer ComplexConjugate comes from the fact that the complex structure on the twisted rep is changed.
            local map, func;

            if not ( IsCharacterMapping(chi) and (c in Gr) ) then
                Error("TwistedCharacter: the input is not in the required source.");
            fi;

            if s(Lifting(c)) = One(Range(s)) then
                func := g -> PhaseFactor(g, c, c) * chi(Inverse(Lifting(c)) * g * Lifting(c));
                map := MappingByFunction(Source(chi), Cyclotomics, func);
                SetFilterObj(map, IsCharacterMapping);

                return map;
            else
                func := g -> ComplexConjugate(PhaseFactor(g, c, c) * chi(Inverse(Lifting(c)) * g * Lifting(c)));
                map := MappingByFunction(Source(chi), Cyclotomics, func);
                SetFilterObj(map, IsCharacterMapping);

                return map;
            fi;
        end;;

        # The rep twisted by g_c. If g_c is antilinear, the complex structure uses the original one, so we have to add a complex conjugate.
        TwistedRep := function(rho, c)
            local A, gens, imgs, map;

            A := Source(rho);
            gens := GeneratorsOfGroup(A);
            gens := ShallowCopy(gens);
            imgs := List(gens, function(a)
                local g, h, b;

                g := ExtRepOfObj(a)[1, 1];
                h := Inverse(Lifting(c)) * g * Lifting(c);
                b := TwistedGroupAlgebraElement(A, h);
                if s(Lifting(c)) = One(Range(s)) then
                    return PhaseFactor(g, c, c) * rho(b);
                else
                    return ComplexConjugate( PhaseFactor(g, c, c) * rho(b) );
                fi;
            end );
            Add(gens, ImaginaryUnit(A));
            Add(imgs, rho(ImaginaryUnit(A)));

            map := AlgebraWithOneHomomorphismByImagesNC(A, Range(rho), gens, imgs);
            SetFilterObj(map, IsTwistedGroupAlgebraIrrepMapping);
            SetIrr(map, TwistedCharacter(Irr(rho), c));

            return map;
        end;
        # Indicator(chi, c) is the Frobenius-Schur indicator but with summation in G_c.
        Indicator := function(chi, c)
            local rst, g;

            if not IsCharacterMapping(chi) then
                Error("Indicator: the input is not in the required source.");
            fi;

            rst := 0;
            for g in PreImages(a, c) do
                rst := rst + AsCyclotomic(omega(g, g)) * chi(g^2);
            od;

            return Size(Gr)/Size(G) * rst;
        end;
        # ThetaComponent is (\theta_i)_{cd} where z = z_i.
        # iso is the isomorphism from rho1 to twisted rho1.
        ThetaComponent := function(rho1, iso, z, c, d)
            local A, dim, zeromat, rst;

            A := Source(rho1);
            dim := Dimension(rho1);
            zeromat := List([1..dim], x -> List([1..dim], y -> Zero(D)));
            if not (c = z * d) then
                return zeromat;
            fi;
            if iso = fail then
                return zeromat;
            fi;

            rst := PhaseFactor(Lifting(d), c, z) * rho1(TwistedGroupAlgebraElement(A, Lifting(c)^(-1) * Lifting(d) * Lifting(z)));
            if not ( s(Lifting(z)) = One(Range(s)) ) then
                rst := ComplexConjugate(rst);
            fi;
            rst := rst * iso;
            if not ( s(Lifting(d)) = One(Range(s)) ) then
                rst := ComplexConjugate(rst);
            fi;
            
            return rst;
        end;
        # RhoComponent is used to construct (\rho(g))_{cd}.
        # It returns a list [rst, 0 or 1]. rst is a matrix, 1 for antilinear map. If it is 1, then (\rho(g))_{cd} = rst * K.
        RhoComponent := function(rho0, g, c, d)
            local A, dim, z, zeromat, rst, rho2, iso;

            A := Source(rho0);
            dim := Dimension(rho0);
            z := a(g);
            zeromat := List([1..dim], x -> List([1..dim], y -> Zero(D)));
            if not (c = z * d) then
                return [zeromat, 0];
            fi;

            rst := PhaseFactor(g, c, d) * rho0(TwistedGroupAlgebraElement(A, Lifting(c)^(-1) * g * Lifting(d)));
            if not ( s(Lifting(c)) = One(Range(s)) ) then
                rst := ComplexConjugate(rst);
            fi;
            if not ( s(Lifting(z)) = One(Range(s)) ) then
                return [rst, 1];
            else
                return [rst, 0];
            fi;
        end;
        # The order of the grading of the block matrices are given by Elements(Gr_prime).
        numToGr := function(n)
            local elms;

            elms := Elements(Gr);

            return elms[n];
        end;;
        GrTonum := function(g)
            return Position(Elements(Gr), g);
        end;;
        # ToDMatrix(op, map, y) transform a matrix over F to a matrix over D.
        # op is a list [M, 0 or 1]. M is matrix over F := RealDivisionAlgebra(2), 1 means antilinear. map is an alg homo from D to the matrix algebra. y is the grading of the pure matrix algebra.
        ToDMatrix := function(op, map, y)
            local M, flag, D, F, E_complement, listnum, dimV, dimV0asD, basisVasD, i, j, zerovec, 
                basisD, dimD, basisVasRealList, V_real, basisVasReal, 
                cols, vec, image_vec, coeffs, col_entries, k, chunk, d_elem;
            
            M := op[1];
            flag := op[2];
            D := Source(map);
            F := RealDivisionAlgebra(2);
            if y = [] then
                E_complement := Group([()]);
            else
                E_complement := Group(y);
            fi;
            listnum := List(Elements(E_complement), g -> GrTonum(g));
            dimV := DimensionsMat(M)[1];
            dimV0asD := 2 * DimensionsMat(M)[1]/Dimension(D)/Size(E_complement);
            
            # basisVasD is the basis as D-module in V.
            basisVasD := [];
            for i in listnum do
                for j in [1..dimV0asD] do
                    zerovec := List([1..dimV], x -> Zero(F));
                    zerovec[(i-1)*dimV0asD + j] := One(F);
                    Add(basisVasD, zerovec);
                od;
            od;
            
            # Get basis of D. 
            # Usually this is a basis over the ground field (Reals in this context).
            basisD := BasisVectors(Basis(D));
            dimD := Length(basisD);
            
            # AI-generated
            # --- Start of completion ---

            # 1. Construct the basis of V as a Real vector space (basisVasReal).
            # We expand the D-module basis (basisVasD) by applying all basis elements of D.
            # The resulting list spans V as a vector space over RealCyclotomics.
            basisVasRealList := [];
            for vec in basisVasD do
                for i in [1..dimD] do
                    # Apply the i-th basis element of D (via map) to the vector vec.
                    # D acts on the left: Matrix * Vector.
                    # This generates the vector d_i * v_k.
                    Add(basisVasRealList, Image(map, basisD[i]) * vec);
                od;
            od;
            
            # Create the VectorSpace over RealCyclotomics generated by these vectors
            # and define the Basis object explicitly. 
            # This ensures 'Coefficients' computes coordinates over the Reals.
            V_real := AsVectorSpaceOverGroundField(F^dimV);
            basisVasReal := Basis(V_real, basisVasRealList);

            # 2. Compute the matrix entries over D.
            # We define the matrix columns by the images of the D-basis vectors (basisVasD).
            cols := [];
            
            for vec in basisVasD do
                # Apply M to the D-basis vector (Left action).
                if flag = 0 then
                    image_vec := M * vec;
                elif flag = 1 then
                    image_vec := M * ComplexConjugate(vec);
                fi;
                
                # Calculate coefficients in the Real field relative to basisVasReal.
                # This returns a list of real numbers [c_1, c_2, ...].
                coeffs := Coefficients(basisVasReal, image_vec);
                
                if coeffs = fail then
                    Error("Image vector does not lie in the span of the constructed real basis.");
                fi;

                # 3. Reconstruct the elements of D.
                # basisVasReal is ordered structurally: blocks of size dimD for each v in basisVasD.
                # We chunk the coefficients to reconstruct the D-element acting on each v.
                col_entries := [];
                for k in [1..Length(basisVasD)] do
                    # Extract the k-th chunk of real coefficients.
                    # Indices: (k-1)*dimD + 1  to  k*dimD
                    chunk := coeffs{[(k-1)*dimD + 1 .. k*dimD]};
                    
                    # Reconstruct the element d_elem in D.
                    # d_elem = sum( c_r * basisD[r] )
                    # LinearCombination works for Algebra basis and scalar coefficients.
                    d_elem := LinearCombination(Basis(D), chunk);
                    
                    Add(col_entries, d_elem);
                od;
                
                # Store the computed column for the result matrix.
                Add(cols, col_entries);
            od;

            # The result is constructed as a list of columns, so we transpose it
            # to return the standard row-major matrix format.
            return TransposedMat(cols);
        end;

        return rec(Lifting := Lifting, PhaseFactor := PhaseFactor, TwistedCharacter := TwistedCharacter, TwistedRep:= TwistedRep, Indicator := Indicator, ThetaComponent := ThetaComponent, RhoComponent := RhoComponent, ToDMatrix := ToDMatrix);
    end 
);

############################################################
# for A_sym^V

# Z2WedderburnDecomposition( A )
InstallMethod( Z2WedderburnDecomposition, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local i, Z2, B, CG, Cl, p, q, sov, CG_decomp, get_decomp_over_Cl, decomp_over_Cl, 
            get_Z2WAdecomp, Z2WAdecomp, get_rst, rst, tensor_list, n_new_list;

        Z2 := GroupOfZ2N(1);

        sov := SeperationOfVariable(A);
        B := Range(sov);
        CG := UnderlyingTwistedGroupAlgebra(B);
        Cl := UnderlyingCliffordAlgebra(B);
        p := WhichCliffordAlgebra(Cl)[1];
        q := WhichCliffordAlgebra(Cl)[2];
        # This tensor product is over R; CG already contains the complex
        # structure. Reusing B's complex FieldInfo here doubles real factors.
        Cl := CliffordAlgebra(RealCyclotomics, p, q);

        # We first get the decomp of B = Cl \hat{\otimes} CG over R C H or a Clifford algebra from rho: CG -> M_n(D), matalg_rho = M_n(D) has a matrix grading, i.e. we want to get B -> Cl \hat{\otimes} M_n(D) ->(this is isomorphism) M_n(tensor), tensor = Cl \hat{\otimes} D is R C H or a Clifford algebra.

        # SuperTensorProductInfo(cl, D) gives the tensor.
        # Temperarily, it returns a record rec(imgsCl, imgsD, alg).
        # For genscl, it gives imgsCl.
        # for gensD = Concatenation(gensD0, [\theta]), it gives imgsD.
        # alg is R C H or CliffordAlgebra.
        # The possible input of cl.
        # CliffordAlgebra(RealCyclotomics, p, q) is Cl^{p,q} 
        # CliffordAlgebra(p, q) is \mathbb{C}l^{p,q} 
        # GeneratorsOfCliffordAlgebra is the list [e1,...,ep,f1,...,fq]
        # ei^2 = -1 fi^2 = 1 and they anticommutes with each other.
        # The possible input of D.
        # R is RealZ2NDivisionAlgebra( 1, [], [] )
        # C is RealZ2NDivisionAlgebra( 2, [], [] )
        # H is RealZ2NDivisionAlgebra( 3, [], [] )
        # Cl^{1,0} is RealZ2NDivisionAlgebra( 1, [-1], [] )
        # Cl^{2,0} is RealZ2NDivisionAlgebra( 2, [-1], [] )
        # Cl^{3,0} is RealZ2NDivisionAlgebra( 3, [1], [] )
        # Cl^{0,1} is RealZ2NDivisionAlgebra( 1, [1], [] )
        # Cl^{0,2} is RealZ2NDivisionAlgebra( 2, [1], [] )
        # Cl^{0,3} is RealZ2NDivisionAlgebra( 3, [-1], [] )
        # \mathbb{C}l^{0,1} is RealZ2NDivisionAlgebra( 2, [0], [] )
        # D is RealZ2NDivisionAlgebra( n, a, [] ) with n = 1, 2, 3, Length(a) <= 1.
        # RealZ2NDivisionAlgebra( n, a, listij )
        # It returns an algebra D.
        # We use [n, a] to denote a Z2-graded algebra. n = 1, 2 and 3 correspond to R, C and H. For R and H, a = 1 or -1, which means the grading generator \theta^2 = a. For C, if a = 1 or -1, \theta is antilinear with \theta^2 = a. And if a = 0, \theta is linear with \theta^2 = 1.
        # a = [a1, a2,..., aN] is a list of the integer such that [n, a_i] are the data used to construct a Z2-graded division algebra. listij is a list of [i,j] that (\theta_i theta_j)^2 = -1 (not the commutation rule).
        # When n = 2, if there are antilinear elements, we assume that there is only one antilinear signed algebra generator, and it must be the first generator, i.e. a1 = 1 or -1. Other ai must be 0.
        # GeneratorsOfD0(D) returns [1] for D0 = R, [i] for C, [I, J] for H.
        # GeneratorsOfGrading(D) returns [] for D0 = RCH, [\theta] elsewise.

        # Matrix algebra is obtained by AsAlgebraOverGroundField(A^[dim,dim]), this algebra is an algebra over RealCyclotomics, to get A, we use:
        # ActingAlgebraOfFreeModule(matalg) gives A, LeftActingDomain(matalg) gives RealCyclotomics
        # Here matrix algebra has a concept of matrix grading using MatrixGrading(A), which gives a list of elements in Z2. Z2 is a group Z2, its nontrivial element is Elements(Z2)[2].
        # MatrixGraing has the same length as the dimension of matalg_rho.
        # Graded matrix algebra has a "grading twisting", its matrix entries are twisted by elements in MatrixGrading.
        # In the super tensor product \hat{\otimes}, the anticommutativity also happens for matrix algebra.
        # rmatalg_rho = M_n(D) has a nontrivial matrix grading only when D itself is R C H, the matrix grading is always first half of the dimension trivial, the second half of the dimension nontrivial.
        # The special case is n = 1, then there is no grading on it.

        # When D is R C H, rmatalg_rho = M_n(D) has a nontrivial matrix grading (for n = 1, the result is just M_1(tensor) with trivial MatrixGrading), but D itself has no grading. We can use M_n(D) \cong Cl^{1,1} \otimes M_{n/2}(D) where M_{n/2}(D) has trivial grading. And then Cl^{1,1} is absorbed to Cl^{p,q} to be Cl^{p+1,q+1}.
        # Use SetMatrixGrading(A, matrixgradingofA) to set the matrix grading.
        # When D is the remaing 7 cases, rmatalg_rho = M_n(D) has no nontrivial grading. The result is simply M_n(tensor). Don't forget to set the matrix grading although it is trivial.

        # BlockMatrix( blocks, nrb, ncb[, rpb, cpb, zero] )
        # BlockMatrix returns an immutable matrix in the sparse representation IsBlockMatrixRep. The nonzero blocks are described by the list blocks of triples [i,j,M(i,j)] each consisting of a matrix M(i,j) and its block coordinates in the block matrix to be constructed. All matrices M(i,j) must have the same dimensions. As usual the first coordinate specifies the row and the second one the column. The resulting matrix has nrb row blocks and ncb column blocks.
        # If blocks is empty (i.e., if the matrix is a zero matrix) then the dimensions of the blocks must be entered as rpb and cpb, and the zero element as zero.
        # Note that all blocks must be ordinary matrices (see IsOrdinaryMatrix (24.2-2)), and also the block matrix is an ordinary matrix.
        # MatrixByBlockMatrix( blockmat )
        # You should use this, after constructs the block matrix.

        CG_decomp := Z2WADecompOfUnderlyingTwistedGroupAlgebra(A);
        
        # Parallel lists to cache info for get_Z2WAdecomp calls
        tensor_list := [];
        n_new_list := [];

        get_decomp_over_Cl := function(idx)
            local rho, matalg_rho, matrixgrading_matalg_rho, func, matalg_tensor, 
                  rst_hom, D, n, is_nontrivial_grading, new_Cl, new_p, new_q, n_new, 
                  info, tensor, gensD, homD, set_grad;

            rho := CG_decomp[idx];
            matalg_rho := Range(rho);
            matrixgrading_matalg_rho := MatrixGrading(matalg_rho);
            D := ActingAlgebraOfFreeModule(matalg_rho); 
            
            n := Length(rho(One(CG)));
            is_nontrivial_grading := false;
            
            if Length(Set(matrixgrading_matalg_rho)) > 1 then
                is_nontrivial_grading := true;
            fi;

            # If D is R, C, H, absorb Cl^{1,1} into Cl^{p,q} to compute M_{n/2}(new_Cl \hat{\otimes} D)
            if is_nontrivial_grading then
                new_Cl := CliffordAlgebra(RealCyclotomics, p+1, q+1);
                new_p := p+1;
                new_q := q+1;
                n_new := n / 2;
                info := SuperTensorProductInfo(new_Cl, D);
            else
                new_Cl := Cl;
                new_p := p;
                new_q := q;
                n_new := n;
                info := SuperTensorProductInfo(Cl, D);
            fi;

            tensor := info.alg;
            tensor_list[idx] := tensor;
            n_new_list[idx] := n_new;

            matalg_tensor := AsAlgebraOverGroundField(tensor^[n_new, n_new]);
            set_grad := List([1..n_new], x -> One(Z2));
            SetMatrixGrading(matalg_tensor, set_grad);

            gensD := Concatenation(GeneratorsOfD0(D), GeneratorsOfGrading(D));
            # A trivial grading may be represented by [One(D)].  The Clifford
            # tensor constructor omits that redundant identity from imgsD.
            if Length(gensD) <> Length(info.imgsD)
               and ForAll(GeneratorsOfGrading(D), IsOne) then
                gensD := GeneratorsOfD0(D);
            fi;
            homD := AlgebraHomomorphismByImages(D, tensor, gensD, info.imgsD);

            func := function(b)
                # eb is [mono1, coeff1, mono2, coeff2,...]. It represents something like "coeff1 * mono1 + coeff2 * mono2 +..."
                # mono is a list of numbers and a group element.
                # The number is from 1 to p+q represents Clifford generators.
                # [] represents unit.
                # coeff_in_CG := ExtRepOfObj(fam_CG, [[], coeff]) is the element in CG.
                # use rho(coeff_in_CG) acting on above element to get an element in M_n(D), and then get the element in M_n(tensor)
                # group element g is similar ExtRepOfObj(fam_CG, [[g], oneCoeff_CG]).
                # Clifford algebra generators is ExtRepOfObj(fam_CG, [[i], oneCoeff_CG]) i is a number from 1 to p+q.
                local fam_CG_alg, eb, k, mono, coeff, cl_val, g, c_in_CG, rho_g, 
                      j, r, c, mat_term, total_mat, valA, valB, valC, valD, entry,
                      e_p1, f_q1, one_t;

                fam_CG_alg := FamilyObj(One(CG));
                eb := ExtRepOfObj(b);
                total_mat := List([1..n_new], 
                    x -> List([1..n_new], y -> Zero(tensor))
                );

                for k in [1, 3 .. Length(eb) - 1] do
                    mono := eb[k];
                    coeff := eb[k+1];

                    cl_val := One(tensor);
                    g := fail;

                    for j in [1..Length(mono)] do
                        if IsInt(mono[j]) then
                            if is_nontrivial_grading then
                                if mono[j] <= p then
                                    cl_val := cl_val * info.imgsCl[mono[j]];
                                else
                                    cl_val := cl_val * info.imgsCl[new_p + mono[j] - p];
                                fi;
                            else
                                cl_val := cl_val * info.imgsCl[mono[j]];
                            fi;
                        else
                            g := mono[j];
                        fi;
                    od;

                    if g <> fail then
                        c_in_CG := ObjByExtRep(fam_CG_alg, [[g], coeff]);
                    else
                        c_in_CG := ObjByExtRep(fam_CG_alg, [[], coeff]);
                    fi;

                    rho_g := Image(rho, c_in_CG);
                    mat_term := List([1..n_new], 
                        x -> List([1..n_new], y -> Zero(tensor))
                    );

                    if is_nontrivial_grading then
                        e_p1 := info.imgsCl[p+1];
                        f_q1 := info.imgsCl[new_p + q + 1];
                        one_t := One(tensor);

                        for r in [1..n_new] do
                            for c in [1..n_new] do
                                valA := rho_g[r][c];
                                valB := rho_g[r][c + n_new];
                                valC := rho_g[r + n_new][c];
                                valD := rho_g[r + n_new][c + n_new];

                                entry := Zero(tensor);
                                if not IsZero(valA) then entry := entry + Image(homD, valA) * (one_t - e_p1*f_q1)/2; fi;
                                if not IsZero(valD) then entry := entry + Image(homD, valD) * (one_t + e_p1*f_q1)/2; fi;
                                if not IsZero(valB) then entry := entry + Image(homD, valB) * (f_q1 - e_p1)/2; fi;
                                if not IsZero(valC) then entry := entry + Image(homD, valC) * (f_q1 + e_p1)/2; fi;

                                mat_term[r][c] := cl_val * entry;
                            od;
                        od;
                    else
                        for r in [1..n_new] do
                            for c in [1..n_new] do
                                if not IsZero(rho_g[r][c]) then
                                    mat_term[r][c] := cl_val * Image(homD, rho_g[r][c]);
                                fi;
                            od;
                        od;
                    fi;

                    total_mat := total_mat + mat_term;
                od;

                return total_mat;
            end;

            rst_hom := AlgebraWithOneHomomorphismByFunction(B, matalg_tensor, func);
            return rst_hom;
        end;

        decomp_over_Cl := [];
        for i in [1..Length(CG_decomp)] do
            Add(decomp_over_Cl, get_decomp_over_Cl(i));
        od;
        # Replace Cl by Z2WAdecomp
        # Z2WedderburnDecomposition(tensor)[1] can be used to get the map from Clifford algebra to a new matrix algebra M_n'(D'). We need to get B -> M_n(tensor) -> M_n(M_n'(D')) = M_{n*n'}(D').
        # This amounts to do the replacement of Clifford algebra elements to elements in M_n'(D').
        # If tensor is already R C H, then we don't need to do anything.
        # Again, you need to SetMatrixGrading.
        # Although M_n(tensor) doesn't have matrix grading (for tensor is not R C H), M_n'(D') may have matrix grading. If the matrix grading is nontrivial, you need to reorganize the matrix such that the first half dimension is trivial, and the last half is nontrivial.
        get_Z2WAdecomp := function(idx)
            local hom1, tensor, n_new, hom2, M_np_Dp, Dp, n_p, n_final, matalg_final,
                  grading_p, is_nontrivial, final_grading, p_list, sorted_grading,
                  func, rst_hom, r, z_Dp;

            hom1 := decomp_over_Cl[idx];
            tensor := tensor_list[idx];
            n_new := n_new_list[idx];

            if not HasWhichCliffordAlgebra(tensor) then
                return hom1;
            fi;

            hom2 := Z2WedderburnDecomposition(tensor)[1];
            M_np_Dp := Range(hom2);
            grading_p := MatrixGrading(M_np_Dp);
            n_p := Length(grading_p);
            
            Dp := ActingAlgebraOfFreeModule(M_np_Dp);
            z_Dp := Zero(Dp);

            n_final := n_new * n_p;
            matalg_final := AsAlgebraOverGroundField(Dp^[n_final, n_final]);

            is_nontrivial := false;
            if grading_p <> fail and Length(Set(grading_p)) > 1 then
                is_nontrivial := true;
            fi;

            final_grading := [];
            for r in [1..n_new] do
                Append(final_grading, grading_p);
            od;

            p_list := [];
            for r in [1..n_final] do
                if final_grading[r] = Elements(Z2)[1] then
                    Add(p_list, r);
                fi;
            od;
            for r in [1..n_final] do
                if final_grading[r] = Elements(Z2)[2] then
                    Add(p_list, r);
                fi;
            od;

            if is_nontrivial then
                sorted_grading := List(p_list, x -> final_grading[x]);
                SetMatrixGrading(matalg_final, sorted_grading);
            else
                SetMatrixGrading(matalg_final, final_grading);
                p_list := [1..n_final];
            fi;

            func := function(b)
                local m_t, blocks, r, c, blk, blockmat, flat_mat, final_m, row, col;
                
                m_t := Image(hom1, b);
                blocks := [];
                for r in [1..n_new] do
                    for c in [1..n_new] do
                        blk := Image(hom2, m_t[r][c]);
                        if not IsZero(blk) then
                            Add(blocks, [r, c, blk]);
                        fi;
                    od;
                od;
                
                blockmat := BlockMatrix(blocks, n_new, n_new, n_p, n_p, z_Dp);
                flat_mat := MatrixByBlockMatrix(blockmat);
                
                if is_nontrivial then
                    final_m := List([1..n_final], 
                        x -> List([1..n_final], y -> Zero(Dp))
                    );
                    for row in [1..n_final] do
                        for col in [1..n_final] do
                            final_m[row][col] := flat_mat[p_list[row]][p_list[col]];
                        od;
                    od;
                    return final_m;
                else
                    return flat_mat;
                fi;
            end;

            rst_hom := AlgebraWithOneHomomorphismByFunction(B, matalg_final, func);
            return rst_hom;
        end;

        Z2WAdecomp := [];
        for i in [1..Length(decomp_over_Cl)] do
            Add(Z2WAdecomp, get_Z2WAdecomp(i));
        od;
        # Keep the factored map for grading calibration in the separated
        # algebra. Pulling a volume element back through physical group words
        # would expand large, unnecessary Cartesian products of Clifford terms.
        # Cache domains are B=Range(sov), in exactly the order used by rst below.
        # Consumers must compute Z2WedderburnDecomposition(A) before reading it.
        SetFFSPTSeparatedWedderburnDecomposition(A,Z2WAdecomp);
        # compose with A -> B -> M_{n*n'}(D'), the first map is sov.
        # Use CompositionMapping(Z2WAdecomp[i], iso)
        get_rst := function(idx)
            local rst_hom;
            rst_hom := CompositionMapping(Z2WAdecomp[idx], sov);
            return rst_hom;
        end;

        rst := [];
        for i in [1..Length(Z2WAdecomp)] do
            Add(rst, get_rst(i));
        od;

        return rst;
    end 
);

InstallMethod( SimpleModules, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ],
    function(A)
        local WAdecomp, get_op, i, f, D, dim, V, op, M, rst;

        WAdecomp := Z2WedderburnDecomposition(A);
        rst := [];
        get_op := function(i)
            local f, op;

            f := WAdecomp[i];
            op := function(a, v)
                return f(a) * v;
            end;

            return op;
        end;
        for i in [1..Length(WAdecomp)] do
            f := WAdecomp[i];
            D := ActingAlgebraOfFreeModule(Range(f));
            dim := DimensionsMat(Representative(Range(f)))[1];
            V := AsVectorSpaceOverGroundField( D^dim );
            SetVectorGrading(V, MatrixGrading(Range(f)));
            BasisVectors(Basis(V));
            op := get_op(i);
            M := LeftAlgebraModule(A, op, V);
            SetVectorGrading(M, MatrixGrading(Range(f)));
            Add(rst, M);
        od;
    
        return rst;
    end 
);

# rec(gensCl, gensG, M)
# gensCl is the Clifford generators. gensG is the group generators. M is the mass term.
# gensG[i] can be antilinear, so it is a list [mat, flag]. flag = 1 means it is antilinear, 0 means linear. The element should represent mat * K, where K is the complex conjugate operator.
InstallMethod( Hamiltonians, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], -1,
    function(A)
        # A has GeneratorsOfCliffordAlgebra(A), GeneratorsOfGroup(A) and ImaginaryUnit(A) as generators.
        # SimpleModules(A) gives a list of Z2-graded simple modules of A.
        # Let V be a Z2-graded simple module.
        # The action of a\in A on v\in V is given by a^v.
        # MatrixOfAction(Basis(V), a) gives the matrix of the action of A.

        # M is the matrix of grading, it is +1 on the grading 0 diagonal, -1 one the grading 1 diagonal, 0 on other entries.
        # To get M, we need to check whether each element in Basis(V) is grading 0 or grading 1.
        # W := UnderlyingLeftModule(V) has the form of D^dim. D is Z2-graded algebra.
        # We use ActingAlgebraOfFreeModule(W) to get D.
        
        # The possible D:
        # R is RealZ2NDivisionAlgebra( 1, [], [] )
        # C is RealZ2NDivisionAlgebra( 2, [], [] )
        # H is RealZ2NDivisionAlgebra( 3, [], [] )
        # Cl^{1,0} is RealZ2NDivisionAlgebra( 1, [-1], [] )
        # Cl^{2,0} is RealZ2NDivisionAlgebra( 2, [-1], [] )
        # Cl^{3,0} is RealZ2NDivisionAlgebra( 3, [1], [] )
        # Cl^{0,1} is RealZ2NDivisionAlgebra( 1, [1], [] )
        # Cl^{0,2} is RealZ2NDivisionAlgebra( 2, [1], [] )
        # Cl^{0,3} is RealZ2NDivisionAlgebra( 3, [-1], [] )
        # \mathbb{C}l^{0,1} is RealZ2NDivisionAlgebra( 2, [0], [] )
        # D is RealZ2NDivisionAlgebra( n, a, [] ) with n = 1, 2, 3, Length(a) <= 1.
        # RealZ2NDivisionAlgebra( n, a, listij )
        # It returns an algebra D.
        # We use [n, a] to denote a Z2-graded algebra. n = 1, 2 and 3 correspond to R, C and H. For R and H, a = 1 or -1, which means the grading generator \theta^2 = a. For C, if a = 1 or -1, \theta is antilinear with \theta^2 = a. And if a = 0, \theta is linear with \theta^2 = 1.
        # a = [a1, a2,..., aN] is a list of the integer such that [n, a_i] are the data used to construct a Z2-graded division algebra. listij is a list of [i,j] that (\theta_i theta_j)^2 = -1 (not the commutation rule).
        # When n = 2, if there are antilinear elements, we assume that there is only one antilinear signed algebra generator, and it must be the first generator, i.e. a1 = 1 or -1. Other ai must be 0.
        # GeneratorsOfD0(D) returns [1] for D0 = R, [i] for C, [I, J] for H.
        # GeneratorsOfGrading(D) returns [] for D0 = RCH, [\theta] elsewise.
        # \theta has grading 1, and D0 has grading 0.
        
        # W itself has a grading by VectorGrading(W).
        # VectorGrading(W) is list with Length to be dim.
        # When VectorGrading(W)[i] = One(Z2), the grading is 0.
        # When VectorGrading(W)[i] = Elements(Z2)[1], the grading is 1.
        # Z2 := GroupOfZ2N(1). This is just the group Z2.

        # I need to get a record rec(gensCl, gensG, M)
        # ImaginaryUnit(A) defines a complex structure on V.
        # I need to get gensCl, gensG, M as the matrices over Cyclotomics defined by the complex structure. The original gensCl, gensG, M are all over RealCyclotomics.
        # Use MatrixOfAction to get original gensCl and gensG.
        # gensCl[i] and M are always linear.
        # gensG[i] can be antilinear, so it is a list [mat, flag]. flag = 1 means it is antilinear, 0 means linear.The element should represent mat * K, where K is the complex conjugate operator.
        # for an element a of GeneratorsOfGroup(D), ExtRepOfObj(a) will gives [[group element], coeff], we can get the group element. When the first list is []. This means the unit of the group.
        # s := SymmetryInfo(A).s will give G -> Z2. If s(g) = One(Range(s)) then it is linear, elsewise, it is antilinear.

        # We first get all MatrixOfAction(Basis(V), a) we need.
        # In the following we working in the row space U over RealCyclotomics defined by Basis(V) with dimension Dimension(D) * dim.
        # We need to get a list of vectors in U as the complex vector space basis.
        # We first take the [1,0,0,...] in U. Then we use the matrix of imaginary unit acting on it.
        # The matrix action is from the left M*v.
        # I believe in my implemention, any such vectors with only one entry to be nonzero will be mapped to another vector with only one entry to be nonzero.
        # We take [1,0,0,...] as the first basis vector.
        # Then we take the next vector with only one entry to be 1. The nonzero position of this vector must not be equal to the nonzero position of existing basis vectors or the nonzero position of imaginary unit acting on the existing basis vectors.
        # You should first try above method.
        # If above method fails, i.e the action of imaginary unit makes the vector not to be nonzero only on one entry, you need to use linear algebra to solve this problem.
        # Then this new complex space basis can be used to obtain the matrices for the linear case. We use the matrix acting on each complex space basis to get vectors over Cyclotomics. 
        # For anilinear case, we can get the canonical antilinear matricx K from the complex space basis. Since we want to get M of the M * K, we can multiply K on the original matrix, then acting on each complex space basis. 

        # ComplexConjugate(z) is the complex conjugation of z.
        # SolutionMat( mat, vec )
        # returns a row vector x that is a solution of the equation x * mat = vec. It returns fail if no such vector exists.
        # You should be cautious for using this, any matrix in my code is acting from left.
        local V_list, res, V, W, D, dim_W, gens0, list0, th_list, th, B_new, M_B_new, half,
              gensCl, gensG, IU, B_V, d, Z2, matIU, clMats, gMats, s, gIsAnti, 
              C_basis, R_basis, i, v, is_indep, v_iu, c_dim, ConvertLinearOp,
              M_diag, b, d_elem, idx, k, coeff_d, sol, grade_d, j, grade_W, grade, M_real,
              clMats_C, gMats_C, M_C, b_list;
              
        V_list := SimpleModules(A);
        res := [];
        
        gensCl := GeneratorsOfCliffordAlgebra(A);
        gensG := GeneratorsOfGroup(A);
        IU := ImaginaryUnit(A);
        s := SymmetryInfo(A).s;
        Z2 := GroupOfZ2N(1);
        
        for V in V_list do
            W := UnderlyingLeftModule(V);
            D := ActingAlgebraOfFreeModule(W);
            
            # 1. Deduce a structured basis (B_new) for D with straightforward Z2-grading
            gens0 := GeneratorsOfD0(D);
            list0 := [ One(D) ];
            if Length(gens0) = 1 then
                if not (gens0[1] = One(D) or gens0[1] = 1) then
                    Add(list0, gens0[1]);
                fi;
            elif Length(gens0) = 2 then
                if not (gens0[1] in list0) then Add(list0, gens0[1]); fi;
                if not (gens0[2] in list0) then Add(list0, gens0[2]); fi;
                if not (gens0[1]*gens0[2] in list0) then Add(list0, gens0[1]*gens0[2]); fi;
            fi;
            
            th_list := GeneratorsOfGrading(D);
            if Length(th_list) = 0 then
                B_new := list0;
            else
                th := th_list[1];
                B_new := Concatenation( list0, List(list0, x -> x * th) );
            fi;
            
            half := Length(list0);
            # Matrix mapping from B_new to the canonical Basis(D)
            M_B_new := List( B_new, x -> Coefficients( Basis(D), x ) );
            
            # 2. Setup Vector space V calculations
            B_V := Basis(V);
            d := Length(B_V);
            
            matIU := MatrixOfAction( B_V, IU );
            clMats := List( gensCl, g -> MatrixOfAction( B_V, g ) );
            gMats := List( gensG, g -> MatrixOfAction( B_V, g ) );
            
            # Fetch flags determining if g in gensG actions are antilinear
            gIsAnti := List( gensG, function(g)
                local rep, grp_elem, s_val;
                rep := ExtRepOfObj(g);
                # When the first list is [], it is the unit
                if Length(rep[1]) = 0 then
                    return 0;
                else
                    grp_elem := rep[1][1];
                    s_val := Image( s, grp_elem );
                    if s_val = fail then s_val := s(grp_elem); fi;
                    
                    if s_val = One(Range(s)) then 
                        return 0; 
                    else 
                        return 1; 
                    fi;
                fi;
            end );
            
            # 3. Create a reliable complex formulation for U using linear algebra.
            R_basis := []; # Holds the vectors as mapping row constraints
            C_basis := []; 
            for i in [1..d] do
                v := List([1..d], x -> 0);
                v[i] := 1;
                
                is_indep := true;
                if Length(R_basis) > 0 then
                    if SolutionMat(R_basis, v) <> fail then
                        is_indep := false;
                    fi;
                fi;
                
                if is_indep then
                    v_iu := matIU * v; # Get column interaction from action space layout 
                    Add(C_basis, v);
                    Add(R_basis, v);
                    Add(R_basis, v_iu);
                fi;
            od;
            
            # 4. Helper function to find Complex matrices.
            # Due to representations of canonical conjugations, this directly handles both linearly and complexly modified (antilinear) actions.
            c_dim := d / 2;
            ConvertLinearOp := function(mat)
                local Op_C, jj, w, sol_R, kk;
                Op_C := NullMat( c_dim, c_dim, Cyclotomics );
                for jj in [1..c_dim] do
                    w := mat * C_basis[jj];
                    sol_R := SolutionMat( R_basis, w );
                    
                    for kk in [1..c_dim] do
                        Op_C[kk][jj] := sol_R[2*kk-1] + E(4) * sol_R[2*kk];
                    od;
                od;
                return Op_C;
            end;
            
            # 5. Extract the grading diagonal entries via properties of Underling Modules W and their Base Elements
            dim_W := Dimension(W);
            M_diag := [];
            for i in [1..d] do
                b := B_V[i];
                d_elem := fail;
                idx := 1;
                
                # Retrieve structure representing b internally
                b_list := b;
                if not IsList(b_list) then
                    b_list := ExtRepOfObj(b);
                fi;
                
                for k in [1..dim_W] do
                    if b_list[k] <> Zero(D) then
                        d_elem := b_list[k];
                        idx := k;
                        break;
                    fi;
                od;
                
                coeff_d := Coefficients( Basis(D), d_elem );
                sol := SolutionMat( M_B_new, coeff_d );
                
                grade_d := 0;
                for j in [half+1 .. Length(B_new)] do
                    if sol[j] <> 0 then
                        grade_d := 1;
                        break;
                    fi;
                od;
                
                if VectorGrading(W)[idx] = One(Z2) then
                    grade_W := 0;
                else
                    grade_W := 1;
                fi;
                
                grade := (grade_d + grade_W) mod 2;  # Modulo algebra to conform it back to grading [0 or 1] 
                if grade = 0 then
                    Add(M_diag, 1);
                else
                    Add(M_diag, -1);
                fi;
            od;
            
            # Construct Diagonal and extract structural records acting over standard cyclic units
            M_real := DiagonalMat(M_diag);
            
            clMats_C := List( clMats, ConvertLinearOp );
            gMats_C := [];
            for i in [1..Length(gMats)] do
                Add( gMats_C, [ ConvertLinearOp(gMats[i]), gIsAnti[i] ] );
            od;
            M_C := ConvertLinearOp( M_real );
            
            Add( res, rec( gensCl := clMats_C, gensG := gMats_C, M := M_C ) );
        od;
        
        return res; # Array List holding grading elements dicts per representation 
    end 
);
