#####################################################################
# ungraded algebra

#M  AlgebraGeneralMappingByImages( <S>, <R>, <gens>, <imgs> )
# I add this since the original one uses IsSubset to check whether gens and imgs are in S and R respectively, which causes it running slowly.
InstallMethod( AlgebraGeneralMappingByImages,
    "for two FLMLORs and two homogeneous lists",
    [ IsFLMLOR and IsTwistedGroupCliffordAlgebra, IsFLMLOR, IsHomogeneousList, IsHomogeneousList ],
    function( S, R, gens, imgs )

    local map,        # general mapping from <S> to <R>, result
          filter,
          i,basic;

    # Handle the case that `gens' is a basis or empty.
    # We can form a left module general mapping directly.
    if IsBasis( gens ) or IsEmpty( gens ) then

      map:= LeftModuleGeneralMappingByImages( S, R, gens, imgs );
      SetIsAlgebraGeneralMapping( map, true );
      return map;

    fi;

    # Check the arguments.
    #if   Length( gens ) <> Length( imgs )  then
    #  Error( "<gens> and <imgs> must have the same length" );
    #elif not IsSubset( S, gens ) then
    #  Error( "<gens> must lie in <S>" );
    #elif not IsSubset( R, imgs ) then
    #  Error( "<imgs> must lie in <R>" );
    #elif LeftActingDomain( S ) <> LeftActingDomain( R ) then
    #  Error( "<S> and <R> must have same left acting domain" );
    #fi;

    # type setting
    filter:=IsSPGeneralMapping
            and IsAlgebraGeneralMapping
            and IsAlgebraGeneralMappingByImagesDefaultRep;

    #special case: test whether polynomial ring is mapped via 1 and free
    #generators
    if IsPolynomialRing(S) then
      basic:=ForAll(imgs,x->ForAll(imgs,y->x*y=y*x));
      for i in [1..Length(gens)] do
        if IsOne(gens[i]) then
          if not IsOne(imgs[i]) then basic:=false;fi;
        elif not gens[i] in IndeterminatesOfPolynomialRing(S) then
          basic:=false;
        fi;
      od;
      if basic=true then
        filter:=filter and IsPolynomialRingDefaultGeneratorMapping;
      fi;
    fi;

    # Make the general mapping.
    map:= Objectify( TypeOfDefaultGeneralMapping( S, R,filter),
                     rec(
#                          generators := gens,
#                          genimages  := imgs
                         ) );

    SetMappingGeneratorsImages(map,[Immutable(gens),Immutable(imgs)]);
    # return the general mapping
    return map;
    end );

#####################################################################
# TwistedGroupCliffordAlgebra

#####################################################################
# Element

# ConvertToNormalFormMonomialElement( u )
InstallMethod( ConvertToNormalFormMonomialElement,
        "for a twisted group Clifford algebra element",
        true, [ IsTwistedGroupCliffordAlgebraElement ], 0,
    function( u )

        local eu, fam, zero, one, info, G, omega, V, p, q, res,
            basisV, basis, coeffs, vecs, grp_elms, i, j, perm, func, current_mon, current_grp_elm, fam_V_alg_elm;

        if u![2] then return u; fi;

        eu:= ExtRepOfObj( u );
        fam:= FamilyObj( u );
        zero := fam!.zeroCoefficient;
        one := fam!.oneCoefficient;
        info := fam!.symmetryInfo;
        G := info.G;
        omega := info.omega;
        V := info.V;
        fam_V_alg_elm := FamilyObj(Representative(ActingAlgebra(V)));
        p := fam!.whichCliffordAlgebra[1];
        q := fam!.whichCliffordAlgebra[2];

        basisV := OrthogonalBasis(V);
        # We make four lists. basis are the monoimial terms of u. 
        # coeffs are the coefficients after moving all g to the right.
        # vecs are the vectors in V if we move all g to the right.
        # grp_elms are the results of multiplication of all g in a monomial term.
        basis := List([1,3..Length(eu)-1], x -> eu[x]);
        coeffs := List([1,3..Length(eu)-1], x -> eu[x+1]);
        vecs := [];
        grp_elms := [];
        for i in [1..Length(basis)] do
            Add(vecs, []);
            Add(grp_elms, One(G));
            for j in [1..Length(basis[i])] do                
                if IsInt( basis[i][j] ) then
                    # We should make g to be an element of acting algebra of V.
                    Add(vecs[i], TwistedGroupAlgebraElement(ActingAlgebra(V), grp_elms[i]) ^ basisV[basis[i][j]]);
                    if not IsOne(info.h(grp_elms[i])) then
                        coeffs[i] := -coeffs[i];
                    fi;
                else
                    coeffs[i] := coeffs[i] * AsCyclotomic(omega(grp_elms[i], basis[i][j]));
                    grp_elms[i] := grp_elms[i] * basis[i][j];
                fi;
            od;
        od;
        # Sort lists according to the order of group elements.
        perm := Sortex(grp_elms);
        vecs := Permuted(vecs, perm);
        coeffs := Permuted(coeffs, perm);
        # A function transform a list of vectors back to the monomial representaion.
        func := function(vec, coeff)
            local list_coeffs, nums, All_nums, pos, res, i, coeff_temp;

            list_coeffs := List([1..Length(vec)], x -> Coefficients(basisV, vec[x]));
            All_nums := List([1..Length(vec)], x -> [1..Dimension(V)]);
            All_nums := Cartesian(All_nums);
            res := [];
            for nums in All_nums do
                # If all coefficients are not zero, we add it to res.
                if ForAll( [1..Length(vec)], x -> not (list_coeffs[x][nums[x]] = 0) ) then
                    Add(res, nums);
                    coeff_temp := coeff;
                    for i in [1..Length(vec)] do
                        coeff_temp := coeff_temp * list_coeffs[i][nums[i]];
                    od;
                    Add(res, coeff_temp);
                fi;
            od;
            
            return res;
        end;
        # For vecs and coeffs with the same grp_elms, we group them together and make it into normal form. Finally, we add grp_elms back to them.
        res := [];
        current_mon := [];
        for i in [1..Length(grp_elms)] do
            # When i = 1 or the last grp_elms is the same the current one, we add it to current, else we make it to normal form and add to res.
            # A small trick, when the first arg is true, gap will not run the second, so grp_elms[i-1] is okay even for i = 1.
            if not ( i = 1 or ( grp_elms[i] = grp_elms[i-1] ) ) then
                # Get the normal form
                current_mon := NormalFormOfCliffordAlgebraEachTerm(current_mon, p, q);
                # Add group elements back
                if not IsOne(current_grp_elm) then
                    for j in [1,3..Length(current_mon)-1] do
                        Add(current_mon[j], current_grp_elm);
                    od;
                fi;
                res := Concatenation(res, current_mon);
                current_mon := [];
            fi;
            current_mon := Concatenation(current_mon, func(vecs[i], coeffs[i]));
            current_grp_elm := grp_elms[i];
        od;
        # The last case of the loop.
        # Get the normal form
        current_mon := NormalFormOfCliffordAlgebraEachTerm(current_mon, p, q);
        # Add group elements back
        if not IsOne(current_grp_elm) then
            for j in [1,3..Length(current_mon)-1] do
                Add(current_mon[j], current_grp_elm);
            od;
        fi;
        res := Concatenation(res, current_mon);

        res := CombineLikeTerms(res, zero, [\<, \+]);

        res:= ObjByExtRep( fam, res );
        res![2]:= true;
        
        return res;
    end 
);

InstallMethod( \*, "for twisted group Clifford algebra elements", [ IsTwistedGroupCliffordAlgebraElement and IsMonomialElementRep, IsTwistedGroupCliffordAlgebraElement and IsMonomialElementRep ],
    function(u, v)
        local fam, G, s, star_action, eu, ev, i, j, k, res, prod;

        u := ConvertToNormalFormMonomialElement(u);
        v := ConvertToNormalFormMonomialElement(v);

        fam := FamilyObj(u);
        G := fam!.symmetryInfo.G;
        s := fam!.symmetryInfo.s;
        star_action := fam!.fieldInfo.starAction;
        eu := u![1];
        ev := v![1];

        res := [];
        for i in [1,3..Length(eu)-1] do
            for j in [1,3..Length(ev)-1] do
                Add(res, Concatenation(eu[i], ev[j]));
                # Antilinear
                prod := s(One(G));
                for k in [1..Length(eu[i])] do
                    if not IsInt(eu[i][k]) then
                        prod := prod * s(eu[i][k]);
                    fi;
                od;
                if IsOne(prod) then
                    Add(res, eu[i+1]*ev[j+1]);
                else
                    Add(res, eu[i+1]*star_action(ev[j+1]));
                fi;
            od;
        od;
        
        res := ObjByExtRep( fam, res );
        res := ConvertToNormalFormMonomialElement(res);
        
        return res;
    end 
);

InstallMethod( PrintObj, "for twisted group Clifford algebra elements", [ IsTwistedGroupCliffordAlgebraElement and IsMonomialElementRep ],
    function( u )
        local fam, eu, k, negname, posname, p, q, G, i, func;

        u := ConvertToNormalFormMonomialElement(u);

        fam := FamilyObj(u);
        negname := fam!.negname;
        posname := fam!.posname;
        p := fam!.whichCliffordAlgebra[1];
        q := fam!.whichCliffordAlgebra[2];
        G := fam!.symmetryInfo.G;

        eu := u![1];

        # The list of indexes of monomials that have a suitable order. 
        func := function()
            local mon, elms, ind, g;

            mon := List([1,3..Length(eu)-1], x -> eu[x]);
            elms := ShallowCopy(Elements(G));
            Sort(elms);
            
            ind := [];
            for g in elms do
                ind := Concatenation(ind, PositionsProperty(mon, x -> g in x));
            od;
            ind := Concatenation(PositionsProperty([1..Length(mon)], x -> not (x in ind)), ind);

            ind := List(ind, x -> 2*x-1);

            return ind;
        end;
   
        if eu = [] then
            Print("(0)");
        else
            for k in func() do
                # Coeff*(
                Print("(", eu[k+1], ")");
                if Length(eu[k]) > 0 then
                    Print("*");
                    for i in [1..Length(eu[k])] do
                        if IsInt(eu[k][i]) and eu[k][i] <= p then
                            Print(negname, eu[k][i]);
                        elif IsInt(eu[k][i]) then
                            Print(posname, eu[k][i] - p);
                        else
                            Print(eu[k][i]);
                        fi;
                    od;
                fi;
                if k+1 <> Length( eu ) then
                    Print(" + ");
                fi;
            od;
        fi;

    end 
);

# TwistedGroupAlgebraElement( A, g )
InstallMethod( TwistedGroupAlgebraElement, "for a twisted group Clifford algebra and a group element", [IsTwistedGroupCliffordAlgebra, IsMultiplicativeElementWithInverse and IsMultiplicativeElementWithOne ],
    function(A, g)
        local fam, rst;

        fam := FamilyObj(Representative(A));

        if g = One(SymmetryInfo(A).G) then
            rst := ObjByExtRep(fam, [[], fam!.oneCoefficient]);
            rst![2] := true;
            
            return rst;
        else
            rst := ObjByExtRep(fam, [[g], fam!.oneCoefficient]);
            rst![2] := true;

            return rst;
        fi;
    end 
);

#####################################################################
# Algebra

# OriginalFreeModule( A )
# This is for NiceBasis.
InstallMethod( OriginalFreeModule, "for a IsTwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ],
    function(A)
        local fam, FG, basisFG, basisCl, basis, i, rst;

        fam := FamilyObj(Representative(A));

        FG := TwistedGroupAlgebraOp(FieldInfo(A), SymmetryInfo(A));
        FG := OriginalFreeModule(FG);
        basisFG := Basis(FG);
        basisFG := List([1..Length(basisFG)], x -> ExtRepOfObj(basisFG[x]));
        basisFG := List([1..Length(basisFG)], x -> ObjByExtRepNC(fam, basisFG[x]));

        basisCl := Basis(CliffordAlgebra(FieldInfo(A).D, fam!.whichCliffordAlgebra[1], fam!.whichCliffordAlgebra[2]));
        basisCl := List([1..Length(basisCl)], x -> ExtRepOfObj(basisCl[x]));
        basisCl := List([1..Length(basisCl)], x -> ObjByExtRepNC(fam, basisCl[x]));
        basis := List( Cartesian(basisCl, basisFG), x -> x[1] * x[2] );

        rst := VectorSpace(FieldInfo(A).D, basis);
        SetBasis(rst, BasisNC(rst, basis));

        return rst;
    end 
);

# This is for NiceBasis. The default method is too slow.
# Copied from NiceFreeLeftModule "for free module that is handled by a nice basis" in basis.gi.
InstallMethod( NiceFreeLeftModule, "for a IsTwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra and IsHandledByNiceBasis ],
    function(V)
        local gens;

        gens:= BasisVectors(Basis( V ));
        if IsEmpty( gens ) or ForAll( gens, IsZero ) then
        return LeftModuleByGenerators( LeftActingDomain( V ), [],
                            NiceVector( V, Zero( V ) ) );
        else
        return LeftModuleByGenerators( LeftActingDomain( V ),
                            List( gens, v -> NiceVector( V, v ) ) );
        fi;
    end 
);

# MakeTwistedGroupCliffordAlgebra(A, fieldinfo, symmetryinfo);
# This is used to construct TwistedGroupCliffordAlgebra.
# I add this because we need to used to construct subalgebra.
InstallMethod( MakeTwistedGroupCliffordAlgebra, "for a TwistedGroupCliffordAlgebra and two records", [ IsAlgebraWithOne, IsRecord, IsRecord ],
    function(A, fieldinfo, symmetryinfo)
        local fam, F, G, p, q, one, gensCl, triple;

        fam := FamilyObj(Representative(A));
        F := fieldinfo.D;
        G := symmetryinfo.G;
        p := SignatureOfMetric(symmetryinfo.V)[1];
        q := SignatureOfMetric(symmetryinfo.V)[2];

        SetFilterObj(A, IsTwistedGroupCliffordAlgebra);

        one := ObjByExtRepNC(fam, [[], One(F)]);
        SetOne(A, one);

        SetNumberFieldOfTwistedGroupAlgebra(A, F);
        SetUnderlyingGroup(A, G);
        SetSymmetryInfo(A, symmetryinfo);
        SetFieldInfo(A, fieldinfo);
        
        SetWhichCliffordAlgebra(A, [p, q]);
        gensCl := GeneratorsOfCliffordAlgebra(A);

        SetIsFiniteDimensional(A, true);

        if not ( fieldinfo.starAction = IdFunc ) then 
            SetActingAlgebraOfFreeModule(A, fieldinfo.D);
            # This a routine to reset all filters corresponding to the nice basis. In the creation of a vector space, nice basis has been checked.
            for triple in NiceBasisFiltersInfo do
                ResetFilterObj(A, triple[1]);
            od;
            # We set the correct filter. But we can also use 
            # ResetFilterObj(V, IsHandledByNiceBasis);
            # CheckForHandlingByNiceBasis( F, GeneratorsOfVectorSpace(V), V, false );
            # to check it again.
            SetFilterObj(A, IsSpaceOfAlgebraElements);
        fi;
        # Get the basis, this can be used to avoid some bugs.
        # Basis(A);

        return A;
    end 
);

# TwistedGroupCliffordAlgebraOp( fieldinfo, symmetryinfo )
# It returns a twisted group Clifford algebra.
# symmetryinfo has G, omega, s, h, V to be group, 2-cocyle, group homomorphism G -> Z2 for antilinear elements, G -> Z2 for Z2-grading, orthogonal representation (under the attribute OrthogonalBasis(V) is orthogonal) and it should has the attribute SignatureOfMetric that is p and q for Cl^{p,q}.
# fieldinfo has D, F, starAction, if it has antilinear elements, D is RealDivisionAlgebra(2), F is RealCyclotomics, starAction is ComplexConjugate. If there is no antilinear elements, we let D = F and starAction to be IdFunc which is the inner-built identity function.
InstallMethod( TwistedGroupCliffordAlgebraOp, "for a record and a record", [ IsRecord, IsRecord ],
    function(fieldinfo, symmetryinfo)
        local F, G, p, q, fam, type, Cl, FG, gens, gensCl, gensFG, temp, i, A, triple, one;

        if not IsBound(symmetryinfo.G) then
            symmetryinfo.G := Group(());
        fi;
        if not IsBound(symmetryinfo.s) then
            symmetryinfo.s := GroupHomomorphismByFunction( symmetryinfo.G, GroupOfZ2N(1), x -> One(GroupOfZ2N(1)) );
        fi;
        if not IsBound(symmetryinfo.omega) then
            symmetryinfo.omega := StandardGCochain( symmetryinfo.G, symmetryinfo.s, function(arg) return Zero(ZmodnZ(1)); end, 2, ZmodnZ(1) );
        fi;
        if not IsBound(symmetryinfo.h) then
            symmetryinfo.h := GroupHomomorphismByFunction( symmetryinfo.G, GroupOfZ2N(1), x -> One(GroupOfZ2N(1)) );
        fi;
        if not IsBound(symmetryinfo.V) then
            symmetryinfo.V := LeftTrivialGroupAlgebraModule( 
                    TwistedGroupAlgebra( RealCyclotomics, rec( G := symmetryinfo.G ) ),
                    3
                );
            SetOrthogonalBasis(symmetryinfo.V ,Basis(symmetryinfo.V));
            SetSignatureOfMetric(symmetryinfo.V, [0,Dimension(symmetryinfo.V)]);
        fi;

        F := fieldinfo.D;
        G := symmetryinfo.G;
        p := SignatureOfMetric(symmetryinfo.V)[1];
        q := SignatureOfMetric(symmetryinfo.V)[2];

        fam := NewFamily( "TwistedGroupCliffordAlgebraElementsFam", IsTwistedGroupCliffordAlgebraElement );
        type := NewType( fam, IsTwistedGroupCliffordAlgebraElement and IsMonomialElementRep );
        fam!.monomialElementDefaultType := type;
        fam!.zeroCoefficient := Zero( F );
        fam!.oneCoefficient := One(F);
        fam!.symmetryInfo := symmetryinfo;
        fam!.fieldInfo := fieldinfo;
        fam!.whichCliffordAlgebra := [p, q];
        fam!.negname := "e";
        fam!.posname := "f";
        
        Cl := CliffordAlgebra(F, p, q);
        gensCl := GeneratorsOfCliffordAlgebra(Cl);
        gensCl := List([1..Length(gensCl)], x -> ExtRepOfObj(gensCl[x]));
        gensCl := List([1..Length(gensCl)], x -> ObjByExtRepNC(fam, gensCl[x]));

        FG := TwistedGroupAlgebraOp(fieldinfo, symmetryinfo);
        gensFG := GeneratorsOfAlgebraWithOne(FG);
        gensFG := List([1..Length(gensFG)], x -> ExtRepOfObj(gensFG[x]));
        gensFG := List([1..Length(gensFG)], x -> ObjByExtRepNC(fam, gensFG[x]));

        gens := Concatenation(gensCl, gensFG);

        A := AlgebraWithOne(fieldinfo.F, gens);
        A := MakeTwistedGroupCliffordAlgebra(A, fieldinfo, symmetryinfo);

        return A;
    end 
);

# TwistedGroupCliffordAlgebra( symmetryinfo )
# It uses the default base field, which is the RealDivisionAlgebra C (complex number) with complex conjugation.
InstallMethod( TwistedGroupCliffordAlgebra, "for a record", [ IsRecord ],
    function(symmetryinfo)
        local StandardStarFieldInfo;

        StandardStarFieldInfo := rec(    
            D := RealDivisionAlgebra(2),
            F := RealCyclotomics,
            starAction := ComplexConjugate
        );

        return TwistedGroupCliffordAlgebraOp(StandardStarFieldInfo, symmetryinfo);
    end 
);

# TwistedGroupCliffordAlgebra( symmetryinfo, listV )
# It uses the default base field, which is the RealDivisionAlgebra C (complex number) with complex conjugation.
# listV is the direct sum components of V.
InstallMethod( TwistedGroupCliffordAlgebra, "for a record and a list", [ IsRecord, IsList ],
    function(symmetryinfo, listV)
        local StandardStarFieldInfo, V, W, pq, new_symmetryinfo, A;

        StandardStarFieldInfo := rec(    
            D := RealDivisionAlgebra(2),
            F := RealCyclotomics,
            starAction := ComplexConjugate
        );

        V := DirectSumOfAlgebraModules(listV);
        SetFilterObj(V, IsLeftTwistedGroupAlgebraModule);
        pq := [0, 0];
        for W in listV do
            pq := pq + SignatureOfMetric(W);
        od;
        SetOrthogonalBasis(V, Basis(V));;
        SetSignatureOfMetric(V, pq);;
        new_symmetryinfo := ShallowCopy(symmetryinfo);
        new_symmetryinfo.V := V; 

        A := TwistedGroupCliffordAlgebraOp(StandardStarFieldInfo, new_symmetryinfo);
        SetDirectSumComponents(A, listV);

        return A;
    end 
);

# SUM_FLAGS is a very large number, it is copied from Basis in algrep.gi of "for a space of monomial elements".
InstallMethod( Basis, "for twisted group Clifford algebras", true, [ IsTwistedGroupCliffordAlgebra and IsAssociative and IsFreeLeftModule and IsAlgebraMonomialElementCollection ], SUM_FLAGS,
    function(A)
        local D, fam, basis, basis_i, rst;

        D := FieldInfo(A).D;
        fam := FamilyObj(Representative(A));
        basis := ShallowCopy(BasisVectors(Basis(OriginalFreeModule(A))));
     
        if FieldInfo(A).starAction = IdFunc then
            # See TriangulizeMonomialElementList
            Sort(basis);
            rst := BasisOfMonomialSpace( A, basis );
            rst!.echelonBasis:= basis;
            rst!.heads:= List( basis, x -> ExtRepOfObj(x)[1] );
            rst!.baseChange:= List( [ 1..Length(basis)], x -> [ [ x, fam!.oneCoefficient ] ] );
            rst!.zeroCoefficient:= fam!.zeroCoefficient;
        else
            # Add generators with i
            basis_i := List( basis, function(x) 
                local b, i, rst;
                
                b := ShallowCopy(ExtRepOfObj(x));
                for i in [2,4..Length(b)] do
                    b[i] := ImaginaryUnit(D) * b[i];
                od;
                rst := ObjByExtRepNC(fam, b);

                return rst;
            end );
            basis := Concatenation(basis, basis_i);
            # See Basis "for free module that is handled by a nice basis, and hom. list"
            rst := Objectify( NewType( FamilyObj( A ),
                                IsFiniteBasisDefault
                            and IsBasisByNiceBasis
                            and IsAttributeStoringRep ),
                            rec() );
            SetUnderlyingLeftModule( rst, A );
            SetBasisVectors( rst, basis );
            # UseBasis calls SetGeneratorsOfLeftModule and SetDimension
            UseBasis( A, basis );
        fi;

        return rst;
    end 
);

# SeperationOfVariableInfo( A )
# It returns the SymmetryInfo used to construct SeperationOfVariable.
InstallMethod( SeperationOfVariableInfo, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ],
    function( A )
        local SymmetryInfo_B, G, s, V, V_B, h, h_B, func_h, cochain_h, o, func_o, cochain_o, omega, omega_B, omega_Q;

        G := SymmetryInfo(A).G;
        s := SymmetryInfo(A).s;
        V := SymmetryInfo(A).V;
        h := SymmetryInfo(A).h;
        omega := SymmetryInfo(A).omega;

        # We get the cochain form of h over the coefficient Z2.
        func_h := function(arg)
            local Z2, image;

            Z2 := Range(h);
            image := CallFuncList(h, arg);
            
            if image = One(Z2) then
                return ZmodnZObj(0, 2);
            else
                return ZmodnZObj(1, 2);
            fi;
        end;
        cochain_h := StandardGCochain( G, s, func_h, 1, ZmodnZ(2) );

        # We get the cochain form of o over the coefficient Z2.
        o := Determinant(V);
        func_o := function(arg)
            local Z2, image;

            Z2 := Range(o);
            image := CallFuncList(o, arg);
            
            if image = One(Z2) then
                return ZmodnZObj(0, 2);
            else
                return ZmodnZObj(1, 2);
            fi;
        end;
        cochain_o := StandardGCochain( G, s, func_o, 1, ZmodnZ(2) );

        # h_B
        h_B := GroupHomomorphismByFunction( G, Range(s), g -> h(g) * o(g) );

        # omega_B
        omega_Q := Fermionic2CocycleCached(V);
        if IsOddInt( Size(Coefficient(omega)) ) then
            omega_B := ZmodnZObj( omega, 2 * Size(Coefficient(omega)) ) + ZmodnZObj( omega_Q + CupProduct(cochain_h + cochain_o, cochain_o), 2 * Size(Coefficient(omega)) );
        else
            omega_B := omega + ZmodnZObj( omega_Q + CupProduct(cochain_h + cochain_o, cochain_o), Size(Coefficient(omega)) );
        fi;

        # V_B
        V_B := LeftTrivialGroupAlgebraModule(LeftActingAlgebra(V), Dimension(V));

        SymmetryInfo_B := ShallowCopy(SymmetryInfo(A));
        SymmetryInfo_B.h := h_B;
        SymmetryInfo_B.omega := StandardGCochainCached(omega_B);
        SymmetryInfo_B.V := V_B;

        return SymmetryInfo_B;
    end 
);

# SeperationOfVariableInfo( A )
# It returns the SymmetryInfo used to construct SeperationOfVariable.
# This is for HasDirectSumComponents.
# Warning: This method doesn't increase the efficiency.
InstallMethod( SeperationOfVariableInfo, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra and HasDirectSumComponents ],
    function( A )
        local SymmetryInfo_B, G, s, V, listV, V_B, h, h_B, func_h, cochain_h, o, func_o, cochain_o, list_cochian_o, get_cochain_o, omega, omega_B, omega_Q, i, j;

        G := SymmetryInfo(A).G;
        s := SymmetryInfo(A).s;
        V := SymmetryInfo(A).V;
        listV := DirectSumComponents(A);
        h := SymmetryInfo(A).h;
        omega := SymmetryInfo(A).omega;

        # We get the cochain form of h over the coefficient Z2.
        func_h := function(arg)
            local Z2, image;

            Z2 := Range(h);
            image := CallFuncList(h, arg);
            
            if image = One(Z2) then
                return ZmodnZObj(0, 2);
            else
                return ZmodnZObj(1, 2);
            fi;
        end;
        cochain_h := StandardGCochain( G, s, func_h, 1, ZmodnZ(2) );

        # We get the cochain form of o over the coefficient Z2.
        get_cochain_o := function(o)
            local func_o;

            func_o := function(arg)
                local Z2, image;

                Z2 := Range(o);
                image := CallFuncList(o, arg);
                
                if image = One(Z2) then
                    return ZmodnZObj(0, 2);
                else
                    return ZmodnZObj(1, 2);
                fi;
            end;

            return StandardGCochain( G, s, func_o, 1, ZmodnZ(2) );
        end;
        list_cochian_o := [];
        for i in [1..Length(listV)] do
            o := Determinant(listV[i]);
            Add(list_cochian_o, get_cochain_o(o));
        od;
        cochain_o := Sum(list_cochian_o);
        # h_B
        h_B := GroupHomomorphismByFunction( G, Range(s), g -> h(g) * o(g) );

        # omega_B
        omega_Q := Sum(listV, x -> Fermionic2CocycleCached(x));
        # The anticommutativity cocycles between each Vi.    
        for i in [2..Length(listV)] do
            for j in [1..i-1] do
                omega_Q := omega_Q + CupProduct(list_cochian_o[j], list_cochian_o[i]);
            od;
        od;
        if IsOddInt( Size(Coefficient(omega)) ) then
            omega_B := ZmodnZObj( omega, 2 * Size(Coefficient(omega)) ) + ZmodnZObj( omega_Q + CupProduct(cochain_h + cochain_o, cochain_o), 2 * Size(Coefficient(omega)) );
        else
            omega_B := omega + ZmodnZObj( omega_Q + CupProduct(cochain_h + cochain_o, cochain_o), Size(Coefficient(omega)) );
        fi;

        # V_B
        V_B := LeftTrivialGroupAlgebraModule(LeftActingAlgebra(V), Dimension(V));

        SymmetryInfo_B := ShallowCopy(SymmetryInfo(A));
        SymmetryInfo_B.h := h_B;
        SymmetryInfo_B.omega := StandardGCochainCached(omega_B);
        SymmetryInfo_B.V := V_B;

        return SymmetryInfo_B;
    end 
);

# SeperationOfVariable( A )
# It returns the isomorphism from A to the seperation of Variable algebra B.
# You can use InverseGeneralMapping to get the inverse.
InstallMethod( SeperationOfVariable, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function( A )
        local B, SymmetryInfo_B, V, isomorphism, grp_img_func, iso_func, grp_img_inv_func, iso_inv_func, isomorphism_inv;

        SymmetryInfo_B := SeperationOfVariableInfo(A);
        B := TwistedGroupCliffordAlgebraOp( FieldInfo(A), SymmetryInfo_B );
        
        # Next we define an isomorphism from A to B.
        V := SymmetryInfo(A).V;
        # The images of G.
        grp_img_func := function(g)
            local lift_g, fam_B, lift_g_in_B, g_in_B;
            
            lift_g := LiftGroupElementToCliffordAlgebra(V, g)[1];
            fam_B := FamilyObj(Representative(B));
            lift_g_in_B := ObjByExtRep(fam_B, ExtRepOfObj(lift_g));
            g_in_B := TwistedGroupAlgebraElement(B, g);

            return lift_g_in_B * g_in_B;
        end;
        iso_func := function(a)
            local fam_B, ea, i, mon, coeff, list_imgs, cl_elm, g, grp_elm,img;
            
            fam_B := FamilyObj(Representative(B));
            ea := ExtRepOfObj(a);
            list_imgs := [];
            for i in [1,3..Length(ea) - 1] do
                mon := ea[i];
                coeff := ea[i+1];
                if Length(mon) = 0 then
                    # a is a pure coefficient.
                    Add(list_imgs, ObjByExtRepNC(fam_B, [mon, coeff]));
                elif IsInt(mon[Length(mon)]) then
                    # There is no group element in this term.
                    Add(list_imgs, ObjByExtRepNC(fam_B, [mon, coeff]));
                else
                    # The last term is a group element.
                    cl_elm := ObjByExtRepNC(fam_B, [mon{[1..Length(mon)-1]}, coeff]);
                    g := mon[Length(mon)];
                    grp_elm := grp_img_func(g);
                    Add(list_imgs, cl_elm * grp_elm);
                fi;
            od;
            img := Sum(list_imgs);

            return img;
        end;
        isomorphism := AlgebraWithOneHomomorphismByFunction(A, B, iso_func);
        # The inverse
        grp_img_inv_func := function(g)
            local lift_g, fam_A, lift_g_in_A, g_in_A;
            
            lift_g := LiftGroupElementToCliffordAlgebra(V, g)[2];
            fam_A := FamilyObj(Representative(A));
            lift_g_in_A := ObjByExtRep(fam_A, ExtRepOfObj(lift_g));
            g_in_A := TwistedGroupAlgebraElement(A, g);

            return lift_g_in_A * g_in_A;
        end;
        iso_inv_func := function(b)
            local fam_A, eb, i, mon, coeff, list_imgs, cl_elm, g, grp_elm,img;
            
            fam_A := FamilyObj(Representative(A));
            eb := ExtRepOfObj(b);
            list_imgs := [];
            for i in [1,3..Length(eb) - 1] do
                mon := eb[i];
                coeff := eb[i+1];
                if Length(mon) = 0 then
                    # a is a pure coefficient.
                    Add(list_imgs, ObjByExtRepNC(fam_A, [mon, coeff]));
                elif IsInt(mon[Length(mon)]) then
                    # There is no group element in this term.
                    Add(list_imgs, ObjByExtRepNC(fam_A, [mon, coeff]));
                else
                    # The last term is a group element.
                    cl_elm := ObjByExtRepNC(fam_A, [mon{[1..Length(mon)-1]}, coeff]);
                    g := mon[Length(mon)];
                    grp_elm := grp_img_func(g);
                    Add(list_imgs, cl_elm * grp_elm);
                fi;
            od;
            img := Sum(list_imgs);

            return img;
        end;
        isomorphism_inv := AlgebraWithOneHomomorphismByFunction(A, B, iso_inv_func);
        SetInverseGeneralMapping(isomorphism, isomorphism_inv);

        return isomorphism;
    end 
);

# Not used.
# This is implemented by gens and imgs, but this is too slow to be used.
# SeperationOfVariable( A )
# It returns the isomorphism from A to the seperation of Variable algebra B.
InstallMethod( SeperationOfVariable, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], -1,
    function( A )
        local B, SymmetryInfo_B, V, isomorphism, gens, imgs, grp_imgs;

        SymmetryInfo_B := SeperationOfVariableInfo(A);
        B := TwistedGroupCliffordAlgebraOp( FieldInfo(A), SymmetryInfo_B );
        
        # Next we define an isomorphism from A to B.
        V := SymmetryInfo(A).V;
        gens := Concatenation( [ GeneratorsOfCliffordAlgebra(A), GeneratorsOfGroup(A), [ImaginaryUnit(A)] ] );

        # The images of G.
        grp_imgs := List(GeneratorsOfGroup(UnderlyingGroup(A)), 
            function(g)
                local lift_g, fam_B, lift_g_in_B, g_in_B;
             
                lift_g := LiftGroupElementToCliffordAlgebra(V, g)[1];
                fam_B := FamilyObj(Representative(B));
                lift_g_in_B := ObjByExtRep(fam_B, ExtRepOfObj(lift_g));
                g_in_B := TwistedGroupAlgebraElement(B, g);

                return lift_g_in_B * g_in_B;
            end 
        );

        imgs := Concatenation( [ GeneratorsOfCliffordAlgebra(B), grp_imgs, [ImaginaryUnit(B)] ] );

        isomorphism := AlgebraWithOneHomomorphismByImagesNC(A, B, gens, imgs);

        return isomorphism;
    end 
);

InstallMethod( ImaginaryUnit, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ],
    function( A )
        local fam, iunit;

        fam := FamilyObj(Representative(A));
        iunit := ImaginaryUnit(FieldInfo(A).D);

        return ObjByExtRepNC(fam, [[], iunit]);
    end 
);

InstallMethod( GeneratorsOfGroup, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ],
    function(A)
        local fam, G, gens;

        fam := FamilyObj(Representative(A));
        G := UnderlyingGroup(A);
        gens := GeneratorsOfGroup(G);

        gens := List(gens,
            function(g)
                if g = One(G) then
                    return ObjByExtRepNC(fam, [[], fam!.oneCoefficient]);
                else
                    return ObjByExtRepNC(fam, [[g], fam!.oneCoefficient]);
                fi;
            end 
        );

        return gens;
    end 
);

InstallMethod( GeneratorsOfCliffordAlgebra, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ],
    function(A)
        local F, fam, p, q, gens;

        F := FieldInfo(A).D;
        fam := FamilyObj(Representative(A));
        p := WhichCliffordAlgebra(A)[1];
        q := WhichCliffordAlgebra(A)[2];

        gens := List( [1..p+q], x -> [x] );
        gens := List( [1..p+q], x -> [gens[x], One(F)] );
        gens := List( [1..p+q], x -> ObjByExtRepNC(fam, gens[x]) );

        return gens;
    end 
);

# SubalgebraBySubgroup( A, H )
# H is a subgroup of the underlying group of A.
# It returns the algebra that only contains group elements in H.
# Caution: We only restrict s to H. omega is the same as A.
# Imaginary unit is in it.
InstallMethod( SubalgebraBySubgroup, "for a TwistedGroupAlgebra and a group", [ IsTwistedGroupAlgebra, IsGroup ], 
    function(A, H)
        local B, symminfo, fam_A, gens;

        if not IsSubgroup(UnderlyingGroup(A), H) then
            Error("SubalgebraBySubgroup: H is not a subgroup of the underlying group of A");
        fi;

        symminfo := ShallowCopy(SymmetryInfo(A));
        symminfo.G := H;
        symminfo.s := MyRestrictedMapping(SymmetryInfo(A).s, H);

        B := TwistedGroupAlgebraOp(FieldInfo(A), symminfo);
        # Make B to be a subalgebra of A
        fam_A := FamilyObj(Representative(A));
        gens := GeneratorsOfGroup(B);
        gens := List(gens, x -> ObjByExtRepNC(fam_A, ExtRepOfObj(x)));
        # Add imaginary unit i
        if not ( FieldInfo(A).starAction = IdFunc ) then
            Add(gens, ImaginaryUnit(A));
        fi;
        B := SubalgebraWithOneNC(A, gens);
        B := MakeTwistedGroupAlgebra(B, FieldInfo(A), symminfo);

        return B;
    end 
);

# SubalgebraBySubgroup( A, H )
# H is a subgroup of the underlying group of A.
# It returns the algebra that only contains group elements in H.
# Caution: We only restrict s, h and V to H. omega is the same as A.
# Imaginary unit is in it.
InstallMethod( SubalgebraBySubgroup, "for a TwistedGroupCliffordAlgebra and a group", [ IsTwistedGroupCliffordAlgebra, IsGroup ], 
    function(A, H)
        local B, symminfo, V_old, V, fam_A, gens;

        if not IsSubgroup(UnderlyingGroup(A), H) then
            Error("SubalgebraBySubgroup: H is not a subgroup of the underlying group of A");
        fi;

        symminfo := ShallowCopy(SymmetryInfo(A));
        symminfo.G := H;
        symminfo.s := MyRestrictedMapping(SymmetryInfo(A).s, H);
        symminfo.h := MyRestrictedMapping(SymmetryInfo(A).h, H);

        V_old := SymmetryInfo(A).V;
        V := SubalgebraBySubgroup(V_old, H);
        SetOrthogonalBasis(V, Basis(V));;
        SetSignatureOfMetric(V, [0, Dimension(V)]);;
        symminfo.V := V;

        B := TwistedGroupCliffordAlgebra(symminfo);
        # Make B to be a subalgebra of A
        fam_A := FamilyObj(Representative(A));
        gens := GeneratorsOfGroup(B);
        gens := List(gens, x -> ObjByExtRepNC(fam_A, ExtRepOfObj(x)));
        # Add imaginary unit i
        if not ( FieldInfo(A).starAction = IdFunc ) then
            Add(gens, ImaginaryUnit(A));
        fi;
        B := SubalgebraWithOneNC(A, gens);
        B := MakeTwistedGroupAlgebra(B, FieldInfo(A), symminfo);

        return B;
    end 
);

# Not used.
# SubalgebraBySubgroup( A, H )
# H is a subgroup of the underlying group of A.
# It returns the algebra that only contains group elements in H.
# Caution: We only restrict s, h and V to H. omega is the same as A.
InstallMethod( SubalgebraBySubgroup, "for a TwistedGroupCliffordAlgebra and a group", [ IsTwistedGroupCliffordAlgebra, IsGroup ], -1, 
    function(A, H)
        local B, symminfo, V_old, V, gens, imgs;

        if not IsSubgroup(UnderlyingGroup(A), H) then
            Error("SubalgebraBySubgroup: H is not a subgroup of the underlying group of A");
        fi;

        symminfo := ShallowCopy(SymmetryInfo(A));
        symminfo.G := H;
        symminfo.s := MyRestrictedMapping(SymmetryInfo(A).s, H);
        symminfo.h := MyRestrictedMapping(SymmetryInfo(A).h, H);
        V_old := SymmetryInfo(A).V;
        gens := GeneratorsOfGroup(H);
        imgs := List(gens, x -> 
            MatrixOfAction( OrthogonalBasis(V_old), TwistedGroupAlgebraElement(ActingAlgebra(V_old), x) )
        );
        V := LeftGroupAlgebraModuleNC( RealCyclotomics, H, gens, imgs );;
        SetOrthogonalBasis(V, Basis(V));;
        SetSignatureOfMetric(V, [0, Dimension(V)]);;
        symminfo.V := V;
        B := TwistedGroupCliffordAlgebra(symminfo);

        return B;
    end 
);

# UnderlyingTwistedGroupAlgebra( A )
# It returns the underlying twisted group algebra as a subalgebra.
# Imaginary unit is in it.
InstallMethod( UnderlyingTwistedGroupAlgebra, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ],
    function(A)
        local gens, B;

        gens := ShallowCopy(GeneratorsOfGroup(A));
        # Add imaginary unit i
        if not ( FieldInfo(A).starAction = IdFunc ) then
            Add(gens, ImaginaryUnit(A));
        fi;
        B := SubalgebraWithOneNC(A, gens);
        B := MakeTwistedGroupAlgebra(B, FieldInfo(A), SymmetryInfo(A));

        return B;
    end 
);

# UnderlyingCliffordAlgebra( A )
# It returns the underlying Clifford algebra as a subalgebra.
# Imaginary unit is not in it.
InstallMethod( UnderlyingCliffordAlgebra, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ],
    function(A)
        local gens, B;

        gens := GeneratorsOfCliffordAlgebra(A);
        if Length(gens) = 0 then
            gens := [One(A)];
        fi;
        B := SubalgebraWithOneNC(A, gens);
        B := MakeCliffordAlgebra(B, FieldInfo(A), WhichCliffordAlgebra(A)[1], WhichCliffordAlgebra(A)[2]);

        return B;
    end 
);

#####################################################################
# TwistedGroupAlgebra

#####################################################################
# Element

# ConvertToNormalFormMonomialElement( u )
InstallMethod( ConvertToNormalFormMonomialElement,
        "for a twisted group algebra element",
        true, [ IsTwistedGroupAlgebraElement ], 0,
    function( u )

        local eu, fam, zero, one, info, res;

        if u![2] then return u; fi;

        eu:= ExtRepOfObj( u );
        fam:= FamilyObj( u );
        zero := fam!.zeroCoefficient;
        one := fam!.oneCoefficient;
        info := fam!.symmetryInfo;

        res := NormalFormOfTwistedGroupAlgebraEachTerm( eu, One(info.G), info.omega, one );
        res := CombineLikeTerms(res, zero, [\<, \+]);

        res:= ObjByExtRep( fam, res );
        res![2]:= true;
        
        return res;
    end 
);

# NormalFormOfTwistedGroupAlgebraEachTerm( z, oneG, omega, oneF )
# z is the external representation of a twisted group algebra element. It returns an external representation that each monomial term are converted to [[g], coeffs], when for g = 1, [g] should be [].
InstallMethod( NormalFormOfTwistedGroupAlgebraEachTerm, "for a Clifford algebra element external representation", [ IsList, IsObject, IsObject, IsObject ],
    function( z, oneG, omega, oneF )
        local res, basis, coeff, i, j;

        res := [];
        for i in [1,3..Length(z)-1] do
            basis := oneG;
            coeff := z[i+1];
            for j in [1..Length(z[i])] do
                # The multilicaition of a cyclotomic number and an element in RealDivisionAlgebra[2] is compatible.
                coeff := coeff * AsCyclotomic(omega(basis, z[i][j]));
                basis := basis * z[i][j];
            od;
            if basis = oneG then
                Add(res, []);
            else
                Add(res, [basis]);
            fi;
            Add(res, coeff);
        od;
           
        return res;
    end 
);

InstallMethod( \*, "for twisted group algebra elements", [ IsTwistedGroupAlgebraElement and IsMonomialElementRep, IsTwistedGroupAlgebraElement and IsMonomialElementRep ],
    function(u, v)
        local fam, G, s, star_action, eu, ev, i, j, k, res, prod;

        u := ConvertToNormalFormMonomialElement(u);
        v := ConvertToNormalFormMonomialElement(v);

        fam := FamilyObj(u);
        G := fam!.symmetryInfo.G;
        s := fam!.symmetryInfo.s;
        star_action := fam!.fieldInfo.starAction;
        eu := u![1];
        ev := v![1];

        res := [];
        for i in [1,3..Length(eu)-1] do
            for j in [1,3..Length(ev)-1] do
                Add(res, Concatenation(eu[i], ev[j]));
                # Antilinear
                prod := s(One(G));
                for k in [1..Length(eu[i])] do
                    prod := prod * s(eu[i][k]);
                od;
                if IsOne(prod) then
                    Add(res, eu[i+1]*ev[j+1]);
                else
                    Add(res, eu[i+1]*star_action(ev[j+1]));
                fi;
            od;
        od;
        
        res := ObjByExtRep( fam, res );
        res := ConvertToNormalFormMonomialElement(res);
        
        return res;
    end 
);

InstallMethod( PrintObj, "for twisted group algebra elements", [ IsTwistedGroupAlgebraElement and IsMonomialElementRep ],
    function( u )
        local fam, G, eu, k, i;

        fam := FamilyObj(u);
        G := fam!.symmetryInfo.G;

        eu := u![1];
        if eu = [] then
            Print("(0)");
        else
            for k in [1,3..Length(eu)-1] do
                # Coeff*(
                Print("(", eu[k+1], ")");
                if Length(eu[k]) > 0 then
                    Print("*");
                    for i in [1..Length(eu[k])] do
                        Print(eu[k][i]);
                    od;
                fi;
                if k+1 <> Length( eu ) then
                    Print(" + ");
                fi;
            od;
        fi;

    end 
);

#####################################################################
# Algebra

# OriginalFreeModule( A )
# This is for NiceBasis.
InstallMethod( OriginalFreeModule, "for a IsTwistedGroupAlgebra", [ IsTwistedGroupAlgebra ],
    function(A)
        local F, elms, basis, basis1, fam, G, i, rst;

        F := NumberFieldOfTwistedGroupAlgebra(A);
        fam := FamilyObj(Representative(A));
        G := SymmetryInfo(A).G;

        # The order of output lists of Combinations will not be changed. And with the same input, the output of Combinations is always the same.
        elms := Elements(G);
        basis := List( [1..Length(elms)], 
            function(x) 
                if elms[x] = One(G) then
                    return [[], One(F)];
                else
                    return [[elms[x]], One(F)] ;
                fi;
            end 
        );
        basis := List( [1..Length(basis)], x -> ObjByExtRepNC(fam, basis[x]) );

        rst := VectorSpace(F, basis);
        SetBasis(rst, BasisNC(rst, basis));

        return rst;
    end 
);

# MakeTwistedGroupAlgebra(A, fieldinfo, symmetryinfo);
# This is used to construct TwistedGroupAlgebra.
# I add this because we need to used to construct subalgebra.
InstallMethod( MakeTwistedGroupAlgebra, "for a TwistedGroupAlgebra and two records", [ IsAlgebraWithOne, IsRecord, IsRecord ],
    function(A, fieldinfo, symmetryinfo)
        local fam, F, G, one, triple;

        fam := FamilyObj(Representative(A));
        F := fieldinfo.D;
        G := symmetryinfo.G;

        SetFilterObj(A, IsTwistedGroupAlgebra);

        one := ObjByExtRep(fam, [[], One(F)]);
        SetOne(A, one);

        SetNumberFieldOfTwistedGroupAlgebra(A, F);
        SetUnderlyingGroup(A, G);

        SetIsFiniteDimensional(A, true);

        SetSymmetryInfo(A, symmetryinfo);
        SetFieldInfo(A, fieldinfo);

        if not ( fieldinfo.starAction = IdFunc ) then
            SetActingAlgebraOfFreeModule(A, fieldinfo.D);
            # This a routine to reset all filters corresponding to the nice basis. In the creation of a vector space, nice basis has been checked.
            for triple in NiceBasisFiltersInfo do
                ResetFilterObj(A, triple[1]);
            od;
            # We set the correct filter. But we can also use 
            # ResetFilterObj(V, IsHandledByNiceBasis);
            # CheckForHandlingByNiceBasis( F, GeneratorsOfVectorSpace(V), V, false );
            # to check it again.
            SetFilterObj(A, IsSpaceOfAlgebraElements);
        fi;
        # Get the basis, this can be used to avoid some bugs.
        # Basis(A);

        return A;
    end 
);

# TwistedGroupAlgebraOp( fieldinfo, symmetryinfo )
# It returns a group algebra with twisting and antilinear elements.
# symmetryinfo has G, omega, s to be group, 2-cocyle and 1-cocycle.
# fieldinfo has D, F, starAction, if it has antilinear elements, D is RealDivisionAlgebra(2), F is RealCyclotomics, starAction is ComplexConjugate. If there is no antilinear elements, we let D = F and starAction to be IdFunc which is the system identity function.
InstallMethod( TwistedGroupAlgebraOp, "for a record and a record", [ IsRecord, IsRecord ],
    function(fieldinfo, symmetryinfo)
        local F, G, fam, type, gens, i, A, triple, one;

        if not IsBound(symmetryinfo.G) then
            symmetryinfo.G := Group(());
        fi;
        if not IsBound(symmetryinfo.s) then
            symmetryinfo.s := GroupHomomorphismByFunction( symmetryinfo.G, GroupOfZ2N(1), x -> One(GroupOfZ2N(1)) );
        fi;
        if not IsBound(symmetryinfo.omega) then
            symmetryinfo.omega := StandardGCochain( symmetryinfo.G, symmetryinfo.s, function(arg) return ZmodnZObj(0,1); end, 2, 1 );
        fi;

        F := fieldinfo.D;
        G := symmetryinfo.G;

        fam := NewFamily( "TwistedGroupAlgebraElementsFam", IsTwistedGroupAlgebraElement );
        type := NewType( fam, IsTwistedGroupAlgebraElement and IsMonomialElementRep );
        fam!.monomialElementDefaultType := type;
        fam!.zeroCoefficient := Zero( F );
        fam!.oneCoefficient := One(F);
        fam!.symmetryInfo := symmetryinfo;
        fam!.fieldInfo := fieldinfo;
        
        gens := GeneratorsOfGroup(G);
        gens := ShallowCopy(gens);
        if Length(gens) = 0 then
            gens := [One(G)];
        fi;
        gens := List([1..Length(gens)], 
            function(x)
                if gens[x] = One(G) then
                    return [[], One(F)];
                else
                    return [[gens[x]], One(F)];
                fi;
            end 
        );
        # Add imaginary unit i
        if not ( fieldinfo.starAction = IdFunc ) then
            Add(gens, [[], ImaginaryUnit(F)]);
        fi;
        gens := List([1..Length(gens)], x -> ObjByExtRepNC(fam, gens[x]));

        A := AlgebraWithOne(fieldinfo.F, gens);
        A := MakeTwistedGroupAlgebra(A, fieldinfo, symmetryinfo);

        return A;
    end 
);

# TwistedGroupAlgebra( symmetryinfo )
# It returns a group algebra with twisting and antilinear elements.
# symmetryinfo has G, omega, s to be group, 2-cocyle and 1-cocycle.
InstallMethod( TwistedGroupAlgebra, "for a record", [ IsRecord ],
    function(symmetryinfo)
        local StandardStarFieldInfo;

        StandardStarFieldInfo := rec(    
            D := RealDivisionAlgebra(2),
            F := RealCyclotomics,
            starAction := ComplexConjugate
        );
    
        return TwistedGroupAlgebraOp(StandardStarFieldInfo, symmetryinfo);
    end 
);

# TwistedGroupAlgebra( F, symmetryinfo )
# It returns a group algebra with twisting and antilinear elements.
# symmetryinfo has G, omega, s to be group, 2-cocyle and 1-cocycle. s is not used.
InstallMethod( TwistedGroupAlgebra, "for a field and a record", [ IsField, IsRecord ],
    function(F, symmetryinfo)
        local TrivialStarFieldInfo;

        TrivialStarFieldInfo := rec(    
            D := F,
            F := F,
            starAction := IdFunc
        );
        # Anitlinear not allowed
        Unbind(symmetryinfo.s);
    
        return TwistedGroupAlgebraOp(TrivialStarFieldInfo, symmetryinfo);
    end 
);

# GroupAlgebra( F, G )
# It returns a group algebra.
InstallMethod( GroupAlgebra, "for a field and a group", [ IsField, IsGroup ],
    function(F, G);
        return TwistedGroupAlgebra(F, rec(G := G));
    end 
);

# SUM_FLAGS is a very large number, it is copied from Basis in algrep.gi of "for a space of monomial elements".
InstallMethod( Basis, "for twisted group algebras", true, [ IsTwistedGroupAlgebra and IsAssociative and IsFreeLeftModule and IsAlgebraMonomialElementCollection ], SUM_FLAGS,
    function(A)
        local F, elms, basis, basis1, fam, G, i, rst;

        F := NumberFieldOfTwistedGroupAlgebra(A);
        fam := FamilyObj(Representative(A));
        G := SymmetryInfo(A).G;

        elms := Elements(G);
        basis := ShallowCopy(BasisVectors(Basis(OriginalFreeModule(A))));
        basis := List( basis, x -> ExtRepOfObj(x) );
        # Add the generators with i
        if not ( FieldInfo(A).starAction = IdFunc ) then
            basis1 := List( [1..Length(elms)], 
                function(x) 
                    if elms[x] = One(G) then
                        return [[], ImaginaryUnit(F)];
                    else
                        return [[elms[x]], ImaginaryUnit(F)] ;
                    fi;
                end 
            );
            basis := Concatenation(basis, basis1);
        fi;
        basis := List( [1..Length(basis)], x -> ObjByExtRepNC(fam, basis[x]) );

        if FieldInfo(A).starAction = IdFunc then
            # See TriangulizeMonomialElementList
            Sort(basis);
            rst := BasisOfMonomialSpace( A, basis );
            rst!.echelonBasis:= basis;
            rst!.heads:= List( basis, x -> ExtRepOfObj(x)[1] );
            rst!.baseChange:= List( [ 1..Length(basis)], x -> [ [ x, fam!.oneCoefficient ] ] );
            rst!.zeroCoefficient:= fam!.zeroCoefficient;
        else
            # See Basis "for free module that is handled by a nice basis, and hom. list"
            rst := Objectify( NewType( FamilyObj( A ),
                                IsFiniteBasisDefault
                            and IsBasisByNiceBasis
                            and IsAttributeStoringRep ),
                            rec() );
            SetUnderlyingLeftModule( rst, A );
            SetBasisVectors( rst, basis );
            # UseBasis calls SetGeneratorsOfLeftModule and SetDimension
            UseBasis( A, basis );
        fi;

        return rst;
    end 
);

# GroupGrading( A )
# It returns the grading of the TwistedGroupAlgebra.
InstallMethod( GroupGrading, "for a TwistedGroupAlgebra", [ IsTwistedGroupAlgebra and HasGroupGradingInfo ],
    function(A)
        local len;

        len := Length(GroupGradingInfo(A));

        return GroupGradingInfo(A)[len].groupgrading;
    end 
);

# GroupGrading( A )
# It returns the grading of the TwistedGroupAlgebra.
InstallMethod( AddGroupGrading, "for a TwistedGroupAlgebra", [ IsTwistedGroupAlgebra, IsGroupHomomorphism ],
    function(A, gr)
        if not HasGroupGradingInfo(A) then
            SetGroupGradingInfo(A, []);
        fi;
        Add(GroupGradingInfo(A), rec(groupgrading := gr));
    end 
);

# Grading0Subalgebra( A )
# It returns grading 0 subalgebra induced by GroupGrading.
InstallMethod( Grading0Subalgebra, "for a TwistedGroupAlgebra with GroupGrading", [ IsTwistedGroupAlgebra and HasGroupGradingInfo ],
    function(A)
        local len, gr, G0, rst;

        len := Length(GroupGradingInfo(A));
        if IsBound(GroupGradingInfo(A)[len].grading0subalgebra) then
            return GroupGradingInfo(A)[len].grading0subalgebra;
        fi;

        gr := GroupGrading(A);
        G0 := Kernel(gr);
        rst := SubalgebraBySubgroup(A, G0);
        GroupGradingInfo(A)[len].grading0subalgebra := rst;

        return rst;
    end 
);

#####################################################################
# Clifford algebra

####################################################################
# Element

# ConvertToNormalFormMonomialElement( u )
InstallMethod( ConvertToNormalFormMonomialElement,
        "for a Clifford algebra element",
        true, [ IsCliffordAlgebraElement ], 0,
    function( u )

        local eu, fam, zero, p, q, res;

        if u![2] then return u; fi;

        eu:= ExtRepOfObj( u );
        fam:= FamilyObj( u );
        zero := fam!.zeroCoefficient;
        p := fam!.whichCliffordAlgebra[1];
        q := fam!.whichCliffordAlgebra[2];

        res := NormalFormOfCliffordAlgebraEachTerm( eu, p, q );
        res := CombineLikeTerms(res, zero, [\<, \+]);

        res:= ObjByExtRep( fam, res );
        res![2]:= true;
        
        return res;
    end 
);

# NormalFormOfCliffordAlgebraEachTerm( z, p, q )
# z is the external representation of a Clifford algebra element. It returns an external representation that each monomial term are converted to the normal form, i.e [n1, n2,...] with n1 < n2 <...
InstallMethod( NormalFormOfCliffordAlgebraEachTerm, "for a Clifford algebra element external representation", [ IsList, IsInt, IsInt ],
    function( z, p, q )
        local func, res, i, j, perm, mult_data;

        # list is a sorted list of numbers. It returns a list without duplicated numbers and the times of duplication of them.
        func := function(list)
            local unique_list, count_list, count, i;

            if IsEmpty(list) then
                return [[],[]];
            fi;

            unique_list := [];
            count_list := [];
            Add(unique_list, list[1]);
            count := 1;

            for i in [2..Length(list)] do
                if list[i] = list[i-1] then
                    count := count + 1;
                else
                    Add(count_list, count);
                    Add(unique_list, list[i]);
                    count := 1;
                fi;
            od;
            Add(count_list, count);

            return [unique_list, count_list];
        end;

        res := [];
        # In this loop, we get res such that res[1,3,..] are sorted without duplicated elements.
        for i in [1,3..Length(z)-1] do
            # Sort the list and return the permutation of the sort.
            res[i] := ShallowCopy(z[i]);
            res[i+1] := ShallowCopy(z[i+1]);
            perm := Sortex(res[i]);
            if SignPerm(perm) = -1 then
                res[i+1] := -res[i+1];
            fi;
            # Multiply duplicated nearby elements.
            mult_data := func(res[i]);
            res[i] := ShallowCopy(mult_data[1]);
            for j in [1..Length(mult_data[2])] do
                if mult_data[1][j] <= p then
                    if IsOddInt(mult_data[2][j]) then
                        if IsOddInt( (mult_data[2][j]-1)/2 ) then
                            res[i+1] := -res[i+1];
                        fi;
                    else
                        if IsOddInt( mult_data[2][j]/2 ) then
                            res[i+1] := -res[i+1];
                        fi;
                        RemoveSet(res[i], mult_data[1][j]);
                    fi;
                else
                    if IsEvenInt(mult_data[2][j]) then
                        RemoveSet(res[i], mult_data[1][j]);
                    fi;                
                fi;
            od;
        od;

        return res;
    end 
);

InstallMethod( PrintObj, "for Clifford algebra elements", [ IsCliffordAlgebraElement and IsMonomialElementRep ],
    function( u )
        local fam, eu, k, negname, posname, p, q, i;

        fam := FamilyObj(u);
        negname := fam!.negname;
        posname := fam!.posname;
        p := fam!.whichCliffordAlgebra[1];
        q := fam!.whichCliffordAlgebra[2];

        eu := u![1];
        if eu = [] then
            Print("(0)");
        else
            for k in [1,3..Length(eu)-1] do
                # Coeff*(
                Print("(", eu[k+1], ")");
                if Length(eu[k]) > 0 then
                    Print("*");
                    for i in [1..Length(eu[k])] do
                        if eu[k][i] <= p then
                            Print(negname, eu[k][i]);
                        else
                            Print(posname, eu[k][i] - p);
                        fi;
                    od;
                fi;
                if k+1 <> Length( eu ) then
                    Print(" + ");
                fi;
            od;
        fi;

    end 
);

###################################################################
# Algebra

# OriginalFreeModule( A )
# This is for NiceBasis.
InstallMethod( OriginalFreeModule, "for a IsCliffordAlgebra", [ IsCliffordAlgebra ],
    function(A)
        local basis, p, q, F, fam, rst;

        F := FieldInfo(A).D;
        fam := FamilyObj(Representative(A));
        p := fam!.whichCliffordAlgebra[1];
        q := fam!.whichCliffordAlgebra[2];

        # The order of output lists of Combinations will not be changed. And with the same input, the output of Combinations is always the same.
        basis := Combinations([1..p+q]);
        basis := List( [1..Length(basis)], x -> [basis[x], One(F)] );
        basis := List( [1..Length(basis)], x -> ObjByExtRepNC(fam, basis[x]) );

        rst := VectorSpace(F, basis);
        SetBasis(rst, BasisNC(rst, basis));

        return rst;
    end 
);

# MakeCliffordAlgebra(A, IsInt, IsInt);
# This is used to construct CliffordAlgebra.
# I add this because we need to used to construct subalgebra.
InstallMethod( MakeCliffordAlgebra, "for a CliffordAlgebra, a record and two Int", [ IsAlgebraWithOne, IsRecord, IsInt, IsInt ],
    function(A, fieldinfo, p, q)
        local fam, F, gens, one, triple;
        
        fam := FamilyObj(Representative(A));
        F := fieldinfo.D;

        SetFilterObj(A, IsCliffordAlgebra);
        SetFieldInfo(A, fieldinfo);
        SetWhichCliffordAlgebra(A, [p, q]);
        gens := GeneratorsOfCliffordAlgebra(A);

        one := ObjByExtRep(fam, [[], One(F)]);
        SetOne(A, one);

        SetIsFiniteDimensional(A, true);

        if not ( fieldinfo.starAction = IdFunc ) then
            SetActingAlgebraOfFreeModule(A, fieldinfo.D);
            # This a routine to reset all filters corresponding to the nice basis. In the creation of a vector space, nice basis has been checked.
            for triple in NiceBasisFiltersInfo do
                ResetFilterObj(A, triple[1]);
            od;
            # We set the correct filter. But we can also use 
            # ResetFilterObj(V, IsHandledByNiceBasis);
            # CheckForHandlingByNiceBasis( F, GeneratorsOfVectorSpace(V), V, false );
            # to check it again.
            SetFilterObj(A, IsSpaceOfAlgebraElements);
        fi;

        return A;
    end 
);

# CliffordAlgebra( F[, p], q[, negname, posname] )
# This is a GAP function to create Clifford algebras Cl^{p,q} by defining a new kind of elements.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
InstallMethod( CliffordAlgebraOp, "for CliffordAlgebra( F, p, q, negname, posname )", [ IsRecord, IsInt, IsInt, IsString, IsString ],
    function(fieldinfo, p, q, negname, posname)
        local F, fam, type, gens, A, one, i, triple;

        if p < 0 or q < 0 then
            Error("CliffordAlgebra( F[, p], q[, negname, posname] ): p and q must >= 0.");
        fi;

        F := fieldinfo.D;

        fam := NewFamily( "CliffordAlgebraElementsFam", IsCliffordAlgebraElement );
        type:= NewType( fam, IsCliffordAlgebraElement and IsMonomialElementRep );
        fam!.monomialElementDefaultType:= type;
        fam!.zeroCoefficient:= Zero( F );
        fam!.oneCoefficient:= One( F );
        fam!.whichCliffordAlgebra := [p, q];
        fam!.negname := negname;
        fam!.posname := posname;
        fam!.fieldInfo := fieldinfo;
        
        gens := List( [1..p+q], x -> [x] );
        gens := List( [1..p+q], x -> [gens[x], One(F)] );
        if gens = [] then
            gens := [ [[], One(F)] ];
        fi;
        # Add imaginary unit i
        if not ( fieldinfo.starAction = IdFunc ) then
            Add(gens, [[], ImaginaryUnit(F)]);
        fi;
        gens := List( gens, x -> ObjByExtRep(fam, x) );
        for i in [1..p+q] do
            gens[i]![2] := true;
        od;

        A := AlgebraWithOne(fieldinfo.F, gens);
        A := MakeCliffordAlgebra(A, fieldinfo, p, q);

        return A;
    end 
);

InstallMethod( CliffordAlgebra, "for an integer", [ IsInt ],
    function(q)
        local StandardStarFieldInfo;

        StandardStarFieldInfo := rec(    
            D := RealDivisionAlgebra(2),
            F := RealCyclotomics,
            starAction := ComplexConjugate
        );

        return CliffordAlgebraOp(StandardStarFieldInfo, 0, q, "e", "f");
    end 
);

InstallMethod( CliffordAlgebra, "for two integers", [ IsInt, IsInt ],
    function(p, q)
        local StandardStarFieldInfo;

        StandardStarFieldInfo := rec(    
            D := RealDivisionAlgebra(2),
            F := RealCyclotomics,
            starAction := ComplexConjugate
        );

        return CliffordAlgebraOp(StandardStarFieldInfo, p, q, "e", "f");
    end 
);

InstallMethod( CliffordAlgebra, "for CliffordAlgebra( F, p, q, negname, posname )", [ IsField, IsInt, IsInt, IsString, IsString ],
    function(F, p, q, negname, posname)
        local TrivialStarFieldInfo;

        TrivialStarFieldInfo := rec(    
            D := F,
            F := F,
            starAction := IdFunc
        );

        return CliffordAlgebraOp(TrivialStarFieldInfo, p, q, "e", "f");
    end 
);

InstallMethod( CliffordAlgebra, "for CliffordAlgebra( F, p, q )", [ IsField, IsInt, IsInt ],
    function(F, p, q)
        return CliffordAlgebra(F, p, q, "e", "f");
    end 
);

InstallMethod( CliffordAlgebra, "for CliffordAlgebra( F, q )", [ IsField, IsInt ],
    function(F, q)
        return CliffordAlgebra(F, 0, q);
    end 
);

# Operations

# SUM_FLAGS is a very large number, it is copied from Basis in algrep.gi of "for a space of monomial elements".
InstallMethod( Basis, "for Clifford algebras", true, [ IsCliffordAlgebra and IsAssociative and IsFreeLeftModule and IsAlgebraMonomialElementCollection ], SUM_FLAGS,
    function(A)
        local D, fam, basis, basis_i, rst;

        D := FieldInfo(A).D;
        fam := FamilyObj(Representative(A));
        basis := ShallowCopy(BasisVectors(Basis(OriginalFreeModule(A))));
     
        if FieldInfo(A).starAction = IdFunc then
            # See TriangulizeMonomialElementList
            Sort(basis);
            rst := BasisOfMonomialSpace( A, basis );
            rst!.echelonBasis:= basis;
            rst!.heads:= List( basis, x -> ExtRepOfObj(x)[1] );
            rst!.baseChange:= List( [ 1..Length(basis)], x -> [ [ x, fam!.oneCoefficient ] ] );
            rst!.zeroCoefficient:= fam!.zeroCoefficient;
        else
            # Add generators with i
            basis_i := List( basis, function(x) 
                local b, i, rst;
                
                b := ShallowCopy(ExtRepOfObj(x));
                for i in [2,4..Length(b)] do
                    b[i] := ImaginaryUnit(D) * b[i];
                od;
                rst := ObjByExtRepNC(fam, b);

                return rst;
            end );
            basis := Concatenation(basis, basis_i);
            # See Basis "for free module that is handled by a nice basis, and hom. list"
            rst := Objectify( NewType( FamilyObj( A ),
                                IsFiniteBasisDefault
                            and IsBasisByNiceBasis
                            and IsAttributeStoringRep ),
                            rec() );
            SetUnderlyingLeftModule( rst, A );
            SetBasisVectors( rst, basis );
            # UseBasis calls SetGeneratorsOfLeftModule and SetDimension
            UseBasis( A, basis );
        fi;

        return rst;
    end 
);

InstallMethod( Grading, "for a TwistedGroupCliffordAlgebra", [ IsCliffordAlgebra ], 
    function(A)
        local fam, basis, p, q, Gr, hom_components, poseven, posodd;

        fam := FamilyObj(Representative(A));
        p := fam!.whichCliffordAlgebra[1];
        q := fam!.whichCliffordAlgebra[2];

        basis := Combinations([1..p+q]);
        poseven := PositionsProperty(basis, x -> IsEvenInt(Length(x)));
        posodd := PositionsProperty(basis, x -> IsOddInt(Length(x)));
        # Grading in the sense of GAP algebra, later we will make it to be a grading of graded algebra.
        Gr := GroupOfZ2N(1);
        hom_components := function(g)
            local basis;
            
            basis := BasisVectors(Basis(A));

            if g = Identity(Gr) then
                return SubalgebraWithOne( A, List(poseven, x -> basis[x]) );
            else
                return Subspace( A, List(posodd, x -> basis[x]) );
            fi;
        end;

        return rec(source := Gr, hom_components := hom_components);
    end 
);

InstallMethod( ViewObj, "for a Clifford algebra", [ IsCliffordAlgebra ],
    function(A)
        local which;

        which := WhichCliffordAlgebra(A);

        Print("< Clifford algebra p = ", which[1], " q = ", which[2], " over ", FieldInfo(A).D," >");
    end 
); 

# GradingElement( A )
# It returns a grading 0 element that commutes with all grading 0 elements and anticommutes with all grading 1 elements, or returns a grading 1 central element.
# For a Clifford algebra, it returns the product of all Clifford generators.
InstallMethod( GradingElement, "for a Clifford algebra", [ IsCliffordAlgebra ],
    function(A)
        if Length(GeneratorsOfCliffordAlgebra(A)) > 0 then
            return Product(GeneratorsOfCliffordAlgebra(A));
        else
            return One(A);
        fi;
    end 
); 

# TraceOfCliffordAlgebra( A, a )
# The trace of the linear map a\cdot - on A.
InstallMethod( TraceOfCliffordAlgebra, "for a CliffordAlgebra and a CliffordAlgebraElement", [ IsCliffordAlgebra, IsCliffordAlgebraElement ], 
    function(A, a)
        return Dimension(A) * CoefficientOfOne(a);
    end 
);

# SuperTraceOfCliffordAlgebra( A, a )
# Adding an extra -1 on grading 1 subspace. For trivial Clifford algebra, it is just 1, for nontrivial Clifford algebra, it is 0.
InstallMethod( SuperTraceOfCliffordAlgebra, "for a CliffordAlgebra and a CliffordAlgebraElement", [ IsCliffordAlgebra, IsCliffordAlgebraElement ], 
    function(A, a)
        if WhichCliffordAlgebra(A) = [0, 0] then
            return ExtRepOfObj(a)[2];
        else
            return Zero(LeftActingDomain(A));
        fi;
    end 
);

####################################################################
# CliffordGradedAlgebra

# CliffordGradedAlgebra( F[, p], q[, negname, posname] )
# This is a GAP function to create Clifford graded algebras Cl^{p,q} by structure constant.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
InstallMethod( CliffordGradedAlgebra, "for CliffordGradedAlgebra( F, p, q, negname, posname )", [ IsField, IsInt, IsInt, IsString, IsString ],
    function(F, p, q, negname, posname)
        local A, grading, GrA;
        A := CliffordAlgebra(F, p, q, negname, posname);
        grading := Grading(A);

        GrA := GradedAlgebra(A, grading.source, grading.hom_components);

        SetIsCliffordGradedAlgebra(GrA, true);
        SetGeneratorsOfCliffordGradedAlgebra(GrA, GeneratorsOfCliffordAlgebra(UnderlyingAlgebra(GrA)));

        return GrA;
    end 
);

InstallMethod( CliffordGradedAlgebra, "for CliffordGradedAlgebra( F, p, q )", [ IsField, IsInt, IsInt ],
    function(F, p, q)
        return CliffordGradedAlgebra(F, p, q, "e", "f");
    end 
);

InstallMethod( CliffordGradedAlgebra, "for CliffordGradedAlgebra( F, q )", [ IsField, IsInt ],
    function(F, q)
        return CliffordGradedAlgebra(F, 0, q);
    end 
);

#################################################################
# not used

# CliffordAlgebraMatrix( F[, p], q )
# This is a GAP function to create Clifford algebras Cl^{p,q} by generators in matrix algebra.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
InstallGlobalFunction( CliffordAlgebraMatrix, 
function(arg)
    local 
        F,p,q,#arguments of the function
        o,#identity of the field
        id,x,iy,z,#Pauli matrix
        generators,stringOfGenerators,dimGen,#`generators` has the form of [[p generators], [q generators]], stringOfGenerators is the list of ["e1",...,"ep","f1",...,"fq"], dimGen is the identity with the same dimension]
        cl,#The generators of several known low dimensional Clifford algebras
        generatingProcess,#three types of generating process, no.1 is permutating pq then p+2, no.2 is permutating pq then q+2, no.3 is p+1 and q+1
        seq,#seq is a list [sequence of generating process , starting point of p , starting point of q]
        i,temp,#loop variable temporary variable
        A;#the resulting Clifford algebra

    # Assign the inputs arg to F, p, q
    if Length(arg)=2 and IsField(arg[1]) and Characteristic(arg[1])=0 then
        F:=arg[1];
        p:=0;
        q:=arg[2];
    elif Length(arg)=3 and IsField(arg[1]) and Characteristic(arg[1])=0 then
        F:=arg[1];
        p:=arg[2];
        q:=arg[3];
    else
        Error( "usage: CliffordAlgebraMatrix( <F>[, <p>, <q>] ) for a characteristic 0 field <F>" );
    fi;
    o:= One( F );
    if o = fail then
      Error( "<F> must have an identity element" );
    fi;

    # Define the Pauli matrices
    id:=[[1,0],[0,1]];
    x:=[[0,1],[1,0]];
    iy:=[[0,1],[-1,0]];
    z:=[[1,0],[0,-1]];

    generators:=[[],[]];
    dimGen:=0;

    # The string of generators ei^2=-1 and fi^2=1
    stringOfGenerators:=List([1..p],x->['e',String(x)[1]]);
    Append(stringOfGenerators,List([1..q],x->['f',String(x)[1]]));

    # The generators of several known low dimensional Clifford algebras
    cl:=
        function(p,q)
            if p=0 and q=0 then
                return [[],[]];
            elif p=1 and q=0 then
                return [[iy],[]];
            elif p=2 and q=0 then
                return [[KroneckerProduct(id,iy),KroneckerProduct(iy,x)],[]];
            elif p=0 and q=1 then
                return [[],[z]];
            elif p=0 and q=2 then
                return [[],[z,x]];
            elif p=1 and q=1 then
                return [[iy],[z]];
            fi;
        end;

    # Three types of generating process, no.1 is the permutation of pq then adding 2 to p, no.2 is the permutation of pq then adding 2 to q, no.3 is p+1 and q+1. Both are given by tensor product with low dimensional Clifford algebras.
    generatingProcess:=
        function(n,generators)
            local generators_perm_pPlus2,generators_perm_qPlus2,generators_pPlus1_qPlus1,
                idGen;

            if Size(generators[1])=0 and Size(generators[2])=0 then
                idGen:=IdentityMat(1);
            elif Size(generators[1])=0 and not( Size(generators[2])=0 ) then
                idGen:=IdentityMat(Size(generators[2,1]));
            elif not ( Size(generators[1])=0 ) then
                idGen:=IdentityMat(Size(generators[1,1]));
            fi;

            generators_perm_pPlus2:=function(generators)
                local g,a,idCl;

                g:=[];
                a:=cl(2,0)[1,1]*cl(2,0)[1,2];
                idCl:=IdentityMat(Size(a));
                
                g[1]:=List( [1..Size(generators[2])] , x -> KroneckerProduct(generators[2][x],a) );
                g[2]:=List( [1..Size(generators[1])] , x -> KroneckerProduct(generators[1][x],a) );
                Add( g[1] , KroneckerProduct(idGen,cl(2,0)[1,1]) );
                Add( g[1] , KroneckerProduct(idGen,cl(2,0)[1,2]) );

                return g;
            end;

            generators_perm_qPlus2:=function(generators)
                local g,a,idCl;

                g:=[];
                a:=cl(0,2)[2,1]*cl(0,2)[2,2];
                idCl:=IdentityMat(Size(a));
                
                g[1]:=List( [1..Size(generators[2])] , x -> KroneckerProduct(generators[2][x],a) );
                g[2]:=List( [1..Size(generators[1])] , x -> KroneckerProduct(generators[1][x],a) );
                Add( g[2] , KroneckerProduct(idGen,cl(0,2)[2,1]) );
                Add( g[2] , KroneckerProduct(idGen,cl(0,2)[2,2]) );

                return g;
            end;

            generators_pPlus1_qPlus1:=function(generators)
                local g,a,idCl;

                g:=[];
                a:=cl(1,1)[1,1]*cl(1,1)[2,1];
                idCl:=IdentityMat(Size(a));

                g[1]:=List( [1..Size(generators[1])] , x -> KroneckerProduct(generators[1][x],a) );
                g[2]:=List( [1..Size(generators[2])] , x -> KroneckerProduct(generators[2][x],a) );
                Add( g[1] , KroneckerProduct(idGen,cl(1,1)[1,1]) );
                Add( g[2] , KroneckerProduct(idGen,cl(1,1)[2,1]) );

                return g;
            end;

            if n=1 then
                return generators_perm_pPlus2(generators);
            elif n=2 then
                return generators_perm_qPlus2(generators);
            elif n=3 then
                return generators_pPlus1_qPlus1(generators);
            fi;
        end;

    # We use seq to record the path of generating the Clifford algebra from lower dimensional Clifford algebras, i.e which Clifford algebra to start with and which type of generatingProcess we should use.    
    seq:=
        function(p,q)
            local seq,temp;
            
            seq:=[];
            while not (p=0 or q=0) do
                Add(seq,3);
                p:=p-1;
                q:=q-1;
            od;
            while not ( (p=0 or p=1) and (q=0 or q=1) ) do
                if p=0 then
                    Add(seq,2);
                    temp:=p;
                    p:=q-2;
                    q:=temp;
                elif q=0 then
                    Add(seq,1);
                    temp:=q;
                    q:=p-2;
                    p:=temp;
                fi;
            od;
            
            seq:=seq{[Length(seq),Length(seq)-1..1]};
            return [seq,p,q];
        end;

    seq:=seq(p,q);
    if seq[2]=0 and seq[3]=0 then
        generators:=cl(0,0);
    elif seq[2]=0 and seq[3]=1 then
        generators:=cl(0,1);
    elif seq[2]=1 and seq[3]=0 then
        generators:=cl(1,0);
    fi;

    for i in seq[1] do
        generators:=generatingProcess(i,generators);
    od;

    # Construct the list of generators in temp.
    temp:=generators[1];
    Append(temp,generators[2]);

    if p = 0 and q = 0 then
        temp := [[[1]]];
    fi;

    # GeneratorsOfAlgebraWithOne of algebras constructed by AlgebraWithOne is the same as the input generators list.
    A:=AlgebraWithOne(F,temp);
    SetName(A, Concatenation(["The Clifford algebra Cl^{", String(p) ,",", String(q), "} over ", String(F), " in matrix algebra."]));

    SetFilterObj(A, IsCliffordAlgebra);
    SetGeneratorsOfCliffordAlgebra(A, GeneratorsOfAlgebraWithOne(A));

    return A;
end );

# CliffordAlgebraSCMatrix( F[, p], q[, negname, posname] )
# This is a GAP function to create Clifford algebras Cl^{p,q} by structure constant and matrix.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
InstallMethod( CliffordAlgebraSCMatrix, "for CliffordAlgebraSCMatrix( F, p, q, negname, posname )", [ IsField, IsInt, IsInt, IsString, IsString ],
    function(F, p, q, negname, posname)
        local cl, names, gens, name_with_gens, i, name_list, gen_list, basis, sc, onecoeffs, A, pos, poseven, posodd, genscl, Gr, hom_components;

        if p < 0 or q < 0 then
            Error("CliffordAlgebraSCMatrix( F[, p], q[, negname, posname] ): p and q must >= 0.");
        fi;

        cl := CliffordAlgebraMatrix(F, p, q);
        # Here we make a list name_with_gens that is [ [name, gen],...]
        names := [];
        for i in [1..p] do
            Add( names, Concatenation(negname, String(i)) );
        od;
        for i in [1..q] do
            Add( names, Concatenation(posname, String(i)) );
        od;
        gens := GeneratorsOfAlgebraWithOne(cl);
        name_with_gens := List( [1..p+q], x -> [names[x], gens[x]] );
        # Combinations is used to make a list to be e1, e2, e1e2,...
        name_with_gens := Combinations(name_with_gens);
        # Find the even and odd basis.
        poseven := PositionsProperty( name_with_gens, x -> IsEvenInt(Length(x)) );
        posodd := PositionsProperty( name_with_gens, x -> IsOddInt(Length(x)) );
        name_with_gens[1] := [[ 1, Identity(cl) ]];
        name_with_gens := List( name_with_gens, x -> TransposedMat(x) );
        name_with_gens := List( name_with_gens, x -> [ Concatenation(x[1]), Product(x[2]) ] );
        name_list := List(name_with_gens, x -> x[1]);
        gen_list := List(name_with_gens, x -> x[2]);
        basis := Basis(cl, gen_list);
        sc := StructureConstantsTable(basis);
        onecoeffs := List([1..Length(name_list)], x -> 0);
        onecoeffs[1] := 1;
        A := AlgebraWithOneByStructureConstants(F, sc, name_list, onecoeffs);

        SetFilterObj(A, IsCliffordAlgebra);
        # We require the generators of Clifford algebra to be [e1,e2,...], since the generator of algebra with one is fixed during the construction of A.
        pos := List( names, x -> Position(name_list, x) );
        genscl := List( pos, x -> GeneratorsOfAlgebraWithOne(A)[x] );
        if p = 0 and q = 0 then
            genscl := [One(A)];
        fi;
        SetGeneratorsOfCliffordAlgebra(A, genscl);
        # Grading in the sense of GAP algebra, later we will make it to be a grading of graded algebra.
        Gr := GroupOfZ2N(1);
        hom_components := function(g)
            local gens;
            
            gens := GeneratorsOfAlgebraWithOne(A);
            if g = Identity(Gr) then
                return SubalgebraWithOne( A, List(poseven, x -> gens[x]) );
            else
                return Subspace( A, List(posodd, x -> gens[x]) );
            fi;
        end;
        SetGrading( A, rec(source := Gr, hom_components := hom_components) );

        return A;
    end 
);

InstallMethod( CliffordAlgebraSCMatrix, "for CliffordAlgebraSCMatrix( F, p, q )", [ IsField, IsInt, IsInt ],
    function(F, p, q)
        return CliffordAlgebraSCMatrix(F, p, q, "e", "f");
    end 
);

InstallMethod( CliffordAlgebraSCMatrix, "for CliffordAlgebraSCMatrix( F, q )", [ IsField, IsInt ],
    function(F, q)
        return CliffordAlgebraSCMatrix(F, 0, q);
    end 
);

# CliffordAlgebraSCTensor( F[, p], q[, negname, posname] )
# This is a GAP function to create Clifford algebras Cl^{p,q} by structure constant and graded tensor product.
# It inputs F, p, q, where F is a field of characteristic 0, p and q are non-negative integers. And it outputs the Clifford algebra Cl^{p,q} over F. It has p generators ei square to -1 and q generators fi square to 1. When the length of arg is only 2, then it outputs Cl^{0,q} over F.
InstallMethod( CliffordAlgebraSCTensor, "for CliffordAlgebraSCTensor( F, p, q, negname, posname )", [ IsField, IsInt, IsInt, IsString, IsString ],
    function(F, p, q, negname, posname)
        local cl, names, gens, name_with_gens, i, name_list, gen_list, basis, sc, onecoeffs, A, pos, poseven, posodd, genscl, Gr, hom_components, listalg, cl10, cl01, gen_cl10, gen_cl01, agen, fam;

        if p < 0 or q < 0 then
            Error("CliffordAlgebraSCTensor( F[, p], q[, negname, posname] ): p and q must >= 0.");
        fi;

        cl10 := CliffordAlgebraSCMatrix(F, 1, 0);
        cl10 := GradedAlgebra(cl10, Grading(cl10).source, Grading(cl10).hom_components);
        cl01 := CliffordAlgebraSCMatrix(F, 0, 1);
        cl01 := GradedAlgebra(cl01, Grading(cl01).source, Grading(cl01).hom_components);

        listalg := Concatenation( List([1..p], x -> cl10), 
                    List([1..q], x -> cl01) );
        cl := GradedTensorProductOfGradedAlgebra(listalg, TwistingSuper(p+q));

        gen_cl10 := GeneratorsOfCliffordAlgebra(UnderlyingAlgebra(cl10))[1];
        gen_cl01 := GeneratorsOfCliffordAlgebra(UnderlyingAlgebra(cl01))[1];
        gens := [];
        for i in [1..p] do
            agen := Concatenation( List([1..p], x -> One(cl10)), List([1..q], x -> One(cl01)) );
            agen[i] := gen_cl10;
            Add(gens, agen);
        od;
        for i in [p+1..p+q] do
            agen := Concatenation( List([1..p], x -> One(cl10)), List([1..q], x -> One(cl01)) );
            agen[i] := gen_cl01;
            Add(gens, agen);
        od;
        fam := FamilyObj(Representative(cl));
        F := LeftActingDomain(cl);
        gens := List([1..p+q], x -> ObjByExtRep(fam, [gens[x], One(F)]) );
        # Here we make a list name_with_gens that is [ [name, gen],...]
        names := [];
        for i in [1..p] do
            Add( names, Concatenation(negname, String(i)) );
        od;
        for i in [1..q] do
            Add( names, Concatenation(posname, String(i)) );
        od;
        name_with_gens := List( [1..p+q], x -> [names[x], gens[x]] );
        # Combinations is used to make a list to be e1, e2, e1e2,...
        name_with_gens := Combinations(name_with_gens);
        # Find the even and odd basis.
        poseven := PositionsProperty( name_with_gens, x -> IsEvenInt(Length(x)) );
        posodd := PositionsProperty( name_with_gens, x -> IsOddInt(Length(x)) );
        name_with_gens[1] := [[ 1, Identity(cl) ]];
        name_with_gens := List( name_with_gens, x -> TransposedMat(x) );
        name_with_gens := List( name_with_gens, x -> [ Concatenation(x[1]), Product(x[2]) ] );
        name_list := List(name_with_gens, x -> x[1]);
        gen_list := List(name_with_gens, x -> x[2]);
        basis := Basis(cl, gen_list);
        sc := StructureConstantsTable(basis);
        onecoeffs := List([1..Length(name_list)], x -> 0);
        onecoeffs[1] := 1;
        A := AlgebraWithOneByStructureConstants(F, sc, name_list, onecoeffs);

        SetFilterObj(A, IsCliffordAlgebra);
        # We require the generators of Clifford algebra to be [e1,e2,...], since the generator of algebra with one is fixed during the construction of A.
        pos := List( names, x -> Position(name_list, x) );
        genscl := List( pos, x -> GeneratorsOfAlgebraWithOne(A)[x] );
        if p = 0 and q = 0 then
            genscl := [One(A)];
        fi;
        SetGeneratorsOfCliffordAlgebra(A, genscl);
        # Grading in the sense of GAP algebra, later we will make it to be a grading of graded algebra.
        Gr := GroupOfZ2N(1);
        hom_components := function(g)
            local gens;
            
            gens := GeneratorsOfAlgebraWithOne(A);
            if g = Identity(Gr) then
                return SubalgebraWithOne( A, List(poseven, x -> gens[x]) );
            else
                return Subspace( A, List(posodd, x -> gens[x]) );
            fi;
        end;
        SetGrading( A, rec(source := Gr, hom_components := hom_components) );

        return A;
    end 
);

InstallMethod( CliffordAlgebraSCTensor, "for CliffordAlgebraSCTensor( F, p, q )", [ IsField, IsInt, IsInt ],
    function(F, p, q)
        return CliffordAlgebraSCTensor(F, p, q, "e", "f");
    end 
);

InstallMethod( CliffordAlgebraSCTensor, "for CliffordAlgebraSCTensor( F, q )", [ IsField, IsInt ],
    function(F, q)
        return CliffordAlgebraSCTensor(F, 0, q);
    end 
);