#############################################################################
# RealCyclotomics

# This is copied from cyclotom.g.
BindGlobal( "RealCyclotomics", Objectify( NewType(
    CollectionsFamily( CyclotomicsFamily ),
    IsRealCyclotomics and IsAttributeStoringRep ),
    rec() ) );
SetName( RealCyclotomics, "RealCyclotomics" );
SetLeftActingDomain( RealCyclotomics, Rationals );
SetIsFiniteDimensional( RealCyclotomics, false );
SetIsFinite( RealCyclotomics, false );
# This is not ture.
SetIsWholeFamily( RealCyclotomics, false );
SetDegreeOverPrimeField( RealCyclotomics, infinity );
SetDimension( RealCyclotomics, infinity );
SetRepresentative(RealCyclotomics, 0);

InstallMethod( IsRealCyclotomic, [ IsCyclotomic ], x -> ComplexConjugate(x) = x );

# With this, we can also use IsSubset, so when construct a vectorspace, it will set the space to be IsGaussianRowSpace. Then we can use basis.
InstallMethod( \in,
    "for real cyclotomic and RealCyclotomics",
    [ IsCyclotomic, IsRealCyclotomics ],
    function( x, F ) return IsRealCyclotomic(x); end );

######################################################################
# RealDivisionAlgebra

####################################################################
# Element

InstallMethod( PrintObj, "for real divsion algebra elements", [ IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(u)
        local fam, eu, k, n, p, q, i;

        fam := FamilyObj(u);
        n := fam!.whichRealDivisionAlgebra;

        eu := u![1];
        if n = 1 then
            # for R
            if eu = [] then
                Print("(0)");
            else
                Print("(", eu[2], ")");
            fi;
        elif n = 2 then
            # for C
            if eu = [] then
                Print("(0)");
            else
                for k in [1,3..Length(eu)-1] do
                    # Coeff*(
                    Print("(", eu[k+1], ")");
                    if Length(eu[k]) > 0 then
                        Print("*");
                        if eu[k] = [1] then
                            Print("i");
                        fi;
                    fi;
                    
                    if k+1 <> Length( eu ) then
                        Print(" + ");
                    fi;
                od;
            fi;
        elif n = 3 then
            # for H
            if eu = [] then
                Print("(0)");
            else
                for k in [1,3..Length(eu)-1] do
                    # Coeff*(
                    Print("(", eu[k+1], ")");
                    if Length(eu[k]) > 0 then
                        Print("*");
                        if eu[k] = [1] then
                            Print("I");
                        elif eu[k] = [1, 2] then
                            Print("K");
                        elif eu[k] = [2] then
                            Print("J");
                        fi;
                    fi;
                    if k+1 <> Length( eu ) then
                        Print(" + ");
                    fi;
                od;
            fi;
        fi;
    end 
);

InstallMethod( InverseOp, "for real divsion algebra elements", [ IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(elm)
        local fam, num, deno;

        fam := FamilyObj(elm);
        num := ComplexConjugate(elm);
        deno := ComplexConjugate(elm) * elm;
        deno := ShallowCopy( ExtRepOfObj(deno) );
        deno[2] := 1/deno[2];
        deno := ObjByExtRep(fam, deno);

        return num * deno;
    end 
);

# RealDivisionAlgebra(2) is just Cyclotomics, so we add some compatibility.
InstallOtherMethod( \*, "for a cyclotomic and a real divsion algebra element", [ IsCyclotomic, IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(elm1, elm2)
        local fam;
        
        fam := FamilyObj(elm2);
        if ( not ( fam!.whichRealDivisionAlgebra = 2 ) ) then
            TryNextMethod();
        fi;

        return AsRealDivsionAlgebraElement(elm1, elm2) * elm2;
    end 
);

InstallOtherMethod( \*, "for a real divsion algebra element and a cyclotomic", [ IsRealDivisionAlgebraElement and IsMonomialElementRep, IsCyclotomic ],
    function(elm1, elm2)
        local fam;
        
        fam := FamilyObj(elm1);
        if ( not ( fam!.whichRealDivisionAlgebra = 2 ) ) then
            TryNextMethod();
        fi;

        return elm1 * AsRealDivsionAlgebraElement(elm2, elm1);
    end 
);

# AsRealDivsionAlgebraElement( cyc[, d] )
# For a cyclotomic number and an element in RealDivisionAlgebra(2), it returns an element in RealDivisionAlgebra(2).
InstallMethod( AsRealDivsionAlgebraElement, "for a cyclotomic number and a real division algebra element", [ IsCyclotomic, IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(cyc, d)
        local fam, res;

        fam := FamilyObj(d);
        if ( not ( fam!.whichRealDivisionAlgebra = 2 ) ) then
            Error("d must be RealDivisionAlgebra(2).");
        fi;
        res := ObjByExtRep(fam, [[], RealPart(cyc), [1], ImaginaryPart(cyc)]);
        
        return res;
    end 
);

InstallMethod( AsRealDivsionAlgebraElement, "for a cyclotomic number", [ IsCyclotomic ],
    function(cyc)
        local fam, res;

        fam := FamilyObj(Representative(RealDivisionAlgebra(2)));
        if ( not ( fam!.whichRealDivisionAlgebra = 2 ) ) then
            Error("d must be RealDivisionAlgebra(2).");
        fi;
        res := ObjByExtRep(fam, [[], RealPart(cyc), [1], ImaginaryPart(cyc)]);
        
        return res;
    end 
);

# AsRealDivsionAlgebraElement( v )
# For vectors
InstallMethod( AsRealDivsionAlgebraElement, "for a collection of cyclotomic number", [ IsCyclotomicCollection ],
    function(v)
        local res;

        res := List( [1..Length(v)], i -> AsRealDivsionAlgebraElement(v[i]) );
        
        return res;
    end 
);

# AsRealDivsionAlgebraElement( v )
# For matrices
InstallMethod( AsRealDivsionAlgebraElement, "for a collection of IsCyclotomicCollection", [ IsCyclotomicCollColl ],
    function(v)
        local res;

        res := List( [1..Length(v)], i -> AsRealDivsionAlgebraElement(v[i]) );
        
        return res;
    end 
);

# AsCyclotomic( d )
InstallMethod( AsCyclotomic, "for a cyclotomic number", [ IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(d)
        local fam, res, i;

        fam := FamilyObj(d);
        if ( not ( fam!.whichRealDivisionAlgebra = 2 ) ) then
            Error("d must be RealDivisionAlgebra(2).");
        fi;
        d := ExtRepOfObj(d);
        res := 0;
        for i in [1,3..Length(d)-1] do
            if d[i] = [] then
                res := res + d[i+1];
            else
                res := res + d[i+1] * E(4);
            fi;
        od;
        
        return res;
    end 
);

# AsCyclotomic( d )
# For vectors
InstallMethod( AsCyclotomic, "for a IsRealDivisionAlgebraElementCollection", [ IsRealDivisionAlgebraElementCollection ],
    function(v)
        local res;

        res := List( [1..Length(v)], i -> AsCyclotomic(v[i]) );
        
        return res;
    end 
);

# AsCyclotomic( d )
# For matrices
InstallMethod( AsCyclotomic, "for a IsRealDivisionAlgebraElementCollColl", [ IsRealDivisionAlgebraElementCollColl ],
    function(v)
        local res;

        res := List( [1..Length(v)], i -> AsCyclotomic(v[i]) );
        
        return res;
    end 
);


InstallMethod( \/, "for a integer and a real divsion algebra element", [ IsRealDivisionAlgebraElement and IsMonomialElementRep, IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(elm1, elm2)
        return elm1 * Inverse(elm2);
    end 
);

# I have to add this bacuase TriangulizeMonomialElementList uses 1/x.
InstallMethod( \/, "for real divsion algebra elements", [ IsInt, IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(scal, elm2)
        return scal * Inverse(elm2);
    end 
);

InstallOtherMethod( ComplexConjugate, "for real divsion algebra elements", [ IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(elm)
        local fam, n, i;

        fam := FamilyObj(elm);
        n := fam!.whichRealDivisionAlgebra;

        if not elm![2] then
            elm := ConvertToNormalFormMonomialElement(elm);
        fi;

        if n = 2 then
            elm := ShallowCopy(ExtRepOfObj(elm));
            for i in [1,3..Length(elm)-1] do
                if elm[i] = [1] then
                    elm[i+1] := -elm[i+1];
                fi;
            od;
        elif n = 3 then
            elm := ShallowCopy(ExtRepOfObj(elm));
            for i in [1,3..Length(elm)-1] do
                if elm[i] = [1] then
                    elm[i+1] := -elm[i+1];
                elif elm[i] = [2] then
                    elm[i+1] := -elm[i+1];
                elif elm[i] = [1,2] then
                    elm[i+1] := -elm[i+1];
                fi;
            od;
        fi;

        return ObjByExtRep(fam, elm);
    end 
);

InstallMethod( ImaginaryPart, "for a real divsion algebra element", [ IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(elm)
        local fam, n, i;

        fam := FamilyObj(elm);
        n := fam!.whichRealDivisionAlgebra;
        if n = 2 then
            return ImaginaryUnit(RealDivisionAlgebra(2)) * (ComplexConjugate(elm) - elm)/2;
        else
            Error("ImaginaryPart: The element is not in RealDivisionAlgebra(2).");
        fi;
    end 
);

InstallOtherMethod( IsRealCyclotomic, "for real divsion algebra elements", [ IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(elm)
        return IsRealCyclotomic(AsCyclotomic(elm));
    end 
);

InstallOtherMethod( Sqrt, "for real divsion algebra elements", [ IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(elm)
        return AsRealDivsionAlgebraElement( Sqrt(AsCyclotomic(elm)) );
    end 
);

InstallOtherMethod( PariNormEq, "for real divsion algebra elements", [ IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(elm)
        return AsRealDivsionAlgebraElement( PariNormEq(AsCyclotomic(elm)) );
    end 
);

InstallOtherMethod( AbsoluteValue, "for real divsion algebra elements", [ IsRealDivisionAlgebraElement and IsMonomialElementRep ],
    function(elm)
        return AsRealDivsionAlgebraElement( PariNormEq(AsCyclotomic(elm)) );
    end 
);

####################################################################
# Algebra

# RealDivisionAlgebra( n )
# n = 1 is R, 2 is C, 3 is H.
# The result is cached.
InstallMethod( RealDivisionAlgebra, "for a number, 1 is R, 2 is C, 3 is H.", [ IsInt ], 
    # We cache the RealDivisionAlgebra(n), so there is only a unique algebra for each n.
    MemoizePosIntFunction( function(n)
        local F, A, type, fieldinfo, p, q, fam, gens, gensCl, one, i;

        if n = 1 then
            p := 0;
            q := 0;
        elif n = 2 then
            p := 1;
            q := 0;
        elif n = 3 then
            p := 2;
            q := 0;
        else
            Error("usage: RealDivisionAlgebra( n ), n = 1 is R, 2 is C, 3 is H.");
        fi;

        A := CliffordAlgebra(RealCyclotomics, p, q);
        F := LeftActingDomain(A);
        fam := NewFamily( "RealDivisionAlgebraFam", IsRealDivisionAlgebraElement );
        type:= NewType( fam, IsRealDivisionAlgebraElement and IsMonomialElementRep );
        fieldinfo := FieldInfo(A);
        fam!.monomialElementDefaultType:= type;
        fam!.zeroCoefficient:= Zero( F );
        fam!.oneCoefficient:= One( F );
        fam!.whichCliffordAlgebra := [p, q];
        fam!.fieldInfo := fieldinfo;
        # This is new. negname and posname is not set.
        fam!.whichRealDivisionAlgebra := n;

        gens := GeneratorsOfAlgebraWithOne(A);
        gensCl := GeneratorsOfCliffordAlgebra(A);
        gens := List(gens, ExtRepOfObj);
        gens := List( gens, x -> ObjByExtRepNC(fam, x) );
        A := AlgebraWithOne(F, gens);
        SetFilterObj(A, IsRealDivisionAlgebra);
        gensCl := List(gensCl, ExtRepOfObj);
        gensCl := List( gensCl, x -> ObjByExtRepNC(fam, x) );
        SetGeneratorsOfCliffordAlgebra(A, gensCl);

        one := ObjByExtRep(fam, [[], One(F)]);
        SetOne(A, one);
        SetWhichRealDivisionAlgebra(A, n);
        SetFieldInfo(A, fieldinfo);
        SetCharacteristic(A, 0);
        SetIsFiniteDimensional(A, true);

        if n = 1 or n = 2 then
            SetIsField(A, true);
        fi;

        if n = 2 then
            SetImaginaryUnit(A, ObjByExtRep(fam, [[1], fam!.oneCoefficient]));
        fi;

        return A;
    end )
);

InstallMethod( PrintObj, "for real division algebra", [ IsRealDivisionAlgebra ],
    function(A)
        local n;

        n := WhichRealDivisionAlgebra(A);
        if n = 1 then
            Print("< real division algebra R >");
        elif n = 2 then
            Print("< real division algebra C >");
        else
            Print("< real division algebra H >");
        fi;
    end 
); 

InstallMethod( PrintObj, "for real division algebra", [ IsRealDivisionAlgebra and IsField ],
    function(A)
        local n;

        n := WhichRealDivisionAlgebra(A);
        if n = 1 then
            Print("< real division algebra R >");
        elif n = 2 then
            Print("< real division algebra C >");
        else
            Print("< real division algebra H >");
        fi;
    end 
); 

InstallMethod( ViewObj, "for real division algebra", [ IsRealDivisionAlgebra ],
    function(A)
        local n;

        n := WhichRealDivisionAlgebra(A);
        if n = 1 then
            Print("< real division algebra R >");
        elif n = 2 then
            Print("< real division algebra C >");
        else
            Print("< real division algebra H >");
        fi;
    end 
); 

InstallMethod( ViewObj, "for real division algebra", [ IsRealDivisionAlgebra and IsField ],
    function(A)
        local n;

        n := WhichRealDivisionAlgebra(A);
        if n = 1 then
            Print("< real division algebra R >");
        elif n = 2 then
            Print("< real division algebra C >");
        else
            Print("< real division algebra H >");
        fi;
    end 
); 

InstallMethod( String, "for real division algebra", [ IsRealDivisionAlgebra ],
    function(A)
        local n;

        n := WhichRealDivisionAlgebra(A);
        if n = 1 then
            return "< real division algebra R >";
        elif n = 2 then
            return "< real division algebra C >";
        else
            return "< real division algebra H >";
        fi;
    end 
); 

InstallMethod( String, "for real division algebra", [ IsRealDivisionAlgebra and IsField ],
    function(A)
        local n;

        n := WhichRealDivisionAlgebra(A);
        if n = 1 then
            return "< real division algebra R >";
        elif n = 2 then
            return "< real division algebra C >";
        else
            return "< real division algebra H >";
        fi;
    end 
); 

#####################################################################
# SignedAlgebra

####################################################################
# Element

# ConvertToNormalFormMonomialElement( u )
InstallMethod( ConvertToNormalFormMonomialElement,
        "for a SignedAlgebra element",
        true, [ IsSignedAlgebraElement ], 0,
    function( u )

        local eu, fam, zero, listi, rule, res;

        if u![2] then return u; fi;

        eu:= ExtRepOfObj( u );
        fam:= FamilyObj( u );
        zero := fam!.zeroCoefficient;
        listi := fam!.listi;
        rule := fam!.rule;

        res := NormalFormOfSignedAlgebraEachTerm( eu, listi, rule );
        res := CombineLikeTerms(res, zero, [\<, \+]);

        res:= ObjByExtRep( fam, res );
        res![2]:= true;
        
        return res;
    end 
);

# NormalFormOfSignedAlgebraEachTerm( z, listi, rule )
# z is the external representation of a SignedAlgebra element. It returns an external representation that each monomial term are converted to the normal form, i.e [n1, n2,...] with n1 < n2 <...
# AI generated
InstallMethod( NormalFormOfSignedAlgebraEachTerm, "for a SignedAlgebra element external representation", [ IsList, IsList, IsList ],
    function( z, listi, rule )
        local result, n, idx, coeff, 
            len, changed, i, val, k;

        # Initialize the result list
        result := [];

        for n in [1,3..Length(z)-1] do
            # Shallow copy indices to avoid modifying the original input
            idx := ShallowCopy(z[n]);
            # We do not copy coeff deeply, we just carry it over
            coeff := z[n+1]; 

            # -------------------------------------------------
            # Step 1: Sorting (Bubble Sort)
            # Reorder to non-decreasing order n1 <= n2 <= ...
            # -------------------------------------------------
            len := Length(idx);
            changed := true;
            while changed do
                changed := false;
                for i in [1..len-1] do
                    if idx[i] > idx[i+1] then
                        # Check the rule matrix.
                        # If rule value is -1, flip the sign of the coefficient.
                        # No arithmetic multiplication involving integers is performed.
                        if rule[idx[i]][idx[i+1]] = -1 then
                            coeff := -coeff;
                        fi;
                        
                        # Swap the indices
                        val := idx[i];
                        idx[i] := idx[i+1];
                        idx[i+1] := val;
                        changed := true;
                    fi;
                od;
            od;

            # -------------------------------------------------
            # Step 2: Contraction
            # If n_i = n_{i+1}, apply sign rule and remove both.
            # Repeat until strictly increasing n1 < n2 < ...
            # -------------------------------------------------
            i := 1;
            while i < Length(idx) do
                if idx[i] = idx[i+1] then
                    # Check listi.
                    # If value is -1, flip the sign of the coefficient.
                    if listi[idx[i]] = -1 then
                        coeff := -coeff;
                    fi;
                    
                    # Remove the duplicate pair
                    Remove(idx, i); 
                    Remove(idx, i); 
                    
                    # Step back to check if new neighbors form a pair
                    # (e.g. 1 2 2 1 -> 1 1 -> empty)
                    if i > 1 then 
                        i := i - 1; 
                    fi;
                else
                    i := i + 1;
                fi;
            od;

            # Add the processed term to the result list
            # The list 'result' will have exactly the same length as 'z'
            result := Concatenation(result, [idx, coeff]);
        od;

        return result;
    end 
);

InstallMethod( PrintObj, "for SignedAlgebra elements", [ IsSignedAlgebraElement and IsMonomialElementRep ],
    function( u )
        local fam, listname, eu, k, i;

        fam := FamilyObj(u);
        listname := fam!.listname;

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
                        Print(listname[ eu[k][i] ]);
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

# SignedAlgebra( F, listi, listij[, listname] )
# It inputs F, listi, listij, where F is a field of characteristic 0. listi is a list of 1 and -1 with xi^2 = 1 or -1. listij is a list of [i, j] that xi and xj are anticommutative. listname is a list of string that labels xi, or just a single string.
InstallMethod( SignedAlgebra, "for a field and three lists", [ IsField, IsList, IsList, IsList ],
    function(F, listi, listij, listname)
        local fam, type, num, pos, rule, gens, A, one, i;

        fam := NewFamily( "SignedAlgebraElementsFam", IsSignedAlgebraElement );
        type:= NewType( fam, IsSignedAlgebraElement and IsMonomialElementRep );
        fam!.monomialElementDefaultType:= type;
        fam!.zeroCoefficient:= Zero( F );
        fam!.oneCoefficient:= One( F );
        fam!.listi := listi;
        fam!.listij := listij;
        fam!.listname := listname;
        num := Length(listi);
        # We set a matrix `rule` that rule[i,j] = a means xixj = axjxi.
        rule := List( [1..num], x -> List([1..num], y -> One(F)) );
        for pos in listij do
            rule[pos[1], pos[2]] := - One(F);
            rule[pos[2], pos[1]] := - One(F);
        od;
        fam!.rule := rule;

        gens := List( [1..num], x -> [x] );
        gens := List( [1..num], x -> [gens[x], One(F)] );
        gens := List( [1..num], x -> ObjByExtRep(fam, gens[x]) );
        if gens = [] then
            gens := [ ObjByExtRep(fam, [[], One(F)]) ];
        fi;
        for i in [1..num] do
            gens[i]![2] := true;
        od;
        A := AlgebraWithOne(F, gens);
        SetFilterObj(A, IsSignedAlgebra);
        SetGeneratorsOfSignedAlgebra(A, gens);
        SetSignedAlgebraInfo(A, [listi, listij, rule]);

        one := ObjByExtRep(fam, [[], One(F)]);
        SetOne(A, one);
        SetIsFiniteDimensional(A, true);

        return A;
    end 
);

InstallMethod( SignedAlgebra, "for a field, two lists and a string", [ IsField, IsList, IsList, IsString ],
    function(F, listi, listij, listname)
        local names, i;

        names := [];
        for i in [1..Length(listi)] do
            Add(names, Concatenation(listname, String(i)));
        od;
        if names = [] then
            names := ["x"];
        fi;        

        return SignedAlgebra(F, listi, listij, names);
    end 
);

InstallMethod( SignedAlgebra, "for a field, two lists", [ IsField, IsList, IsList ],
    function(F, listi, listij)
        return SignedAlgebra(F, listi, listij, "x");
    end 
);

# Operations

# SUM_FLAGS is a very large number, it is copied from Basis in algrep.gi of "for a space of monomial elements".
InstallMethod( Basis, "for SignedAlgebra", true, [ IsSignedAlgebra and IsAssociative and IsFreeLeftModule and IsAlgebraMonomialElementCollection ], SUM_FLAGS,
    function(A)
        local basis, num, F, fam, i, rst;

        F := LeftActingDomain(A);
        fam := FamilyObj(Representative(A));
        num := Length(fam!.listi);

        # The order of output lists of Combinations will not be changed. And with the same input, the output of Combinations is always the same.
        basis := Combinations([1..num]);
        basis := List( [1..Length(basis)], x -> [basis[x], One(F)] );
        basis := List( [1..Length(basis)], x -> ObjByExtRep(fam, basis[x]) );
        for i in [1..Length(basis)] do
            basis[i]![2] := true;
        od;

        # See TriangulizeMonomialElementList
        Sort(basis);
        rst := BasisOfMonomialSpace( A, basis );
        rst!.echelonBasis:= basis;
        rst!.heads:= List( basis, x -> ExtRepOfObj(x)[1] );
        rst!.baseChange:= List( [ 1..Length(basis)], x -> [ [ x, fam!.oneCoefficient ] ] );
        rst!.zeroCoefficient:= fam!.zeroCoefficient;
        
        return rst;
    end 
);

####################################################################
# RealZ2NGradedDivsionAlgebra

#####################################################################
# Element

#####################################################################
# Algebra

# Not implemented
InstallValue( RealZ2NDivisionAlgebraCache, [] );

# RealZ2NDivisionAlgebra( n, a, listij )
# It returns an algebra D (not a graded algebra).
# We use [n, a] to denote a Z2-graded algebra. n = 1, 2 and 3 correspond to R, C and H. For R and H, a = 1 or -1, which means the grading generator \theta^2 = a. For C, if a = 1 or -1, \theta is antilinear with \theta^2 = a. And if a = 0, \theta is linear with \theta^2 = 1.
# a = [a1, a2,..., aN] is a list of the integer such that [n, a_i] are the data used to construct a Z2-graded division algebra. listij is a list of [i,j] that (\theta_i theta_j)^2 = -1 (not the commutation rule).
# When n = 2, if there are antilinear elements, we assume that there is only one antilinear signed algebra generator, and it must be the first generator, i.e. a1 = 1 or -1. Other ai must be 0.
InstallMethod( RealZ2NDivisionAlgebra, "for an integer and two lists", [ IsInt, IsList, IsList ],
    function(n, a, listij)
        local entry, Getbij, bij, N, A, a_sgn, bij_modified, i,
                    F, fam, type, listname, gens, one;

        # cache
        for entry in RealZ2NDivisionAlgebraCache do
            if entry[1] = n and entry[2] = a and entry[3] = listij then
                # If found, return the cached result A (the fourth entry).
                return entry[4];
            fi;
        od;

        # AI generated
        Getbij := function(a, listij)
            local n, result, i, j, ai, aj, aij, bij;

            # Determine the dimension based on the size of list a
            n := Length(a);
            
            # Initialize the output list
            result := [];

            # Iterate over all pairs [i, j] with 1 <= i < j <= n
            for i in [1 .. n] do
                for j in [i+1 .. n] do
                    
                    # --- Determine ai ---
                    # Rule: if a[i] is 0, ai = 1. If a[i] is 1 or -1, ai = a[i].
                    if a[i] = 0 then
                        ai := 1;
                    else
                        ai := a[i];
                    fi;

                    # --- Determine aj --- 
                    # Same rule applies for a[j]
                    if a[j] = 0 then
                        aj := 1;
                    else
                        aj := a[j];
                    fi;

                    # --- Determine aij ---
                    # Rule: if [i,j] or [j,i] is in listij, aij = -1, else aij = 1.
                    if ([i, j] in listij) or ([j, i] in listij) then
                        aij := -1;
                    else
                        aij := 1;
                    fi;

                    # --- Calculate bij ---
                    # Formula: bij = ai * aj * aij
                    bij := ai * aj * aij;

                    # Store the pair if bij is -1
                    if bij = -1 then
                        Add(result, [i, j]);
                    fi;

                od;
            od;

            return result;
        end;
        bij := Getbij(a, listij);

        N := Length(a);
        if n = 1 then
            if not ForAll(a, x -> x = 1 or x = -1) then
                Error("RealZ2NDivisionAlgebra: a must be 1 or -1 when n = 1.");
            fi;
            A := SignedAlgebra(RealCyclotomics, a, bij);
        elif n = 2 then
            if not ForAll(a{[2..Length(a)]}, x -> x = 0) then
                Error("RealZ2NDivisionAlgebra: When n = 2, only a1 can be nonzero.");
            fi;
            bij_modified := List(bij, x -> x + [1, 1]);
            a_sgn := ShallowCopy(a);
            for i in [1..Length(a)] do
                if a[i] = 1 or a[i] = -1 then
                    bij_modified := Concatenation([[1, i+1]], bij_modified);
                elif a[i] = 0 then
                    a_sgn[i] := 1;
                fi;
            od;
            A := SignedAlgebra(RealCyclotomics, Concatenation([-1], a_sgn), bij_modified);
        elif n = 3 then
            if not ForAll(a, x -> x = 1 or x = -1) then
                Error("RealZ2NDivisionAlgebra: a must be 1 or -1 when n = 3.");
            fi;
            bij_modified := List(bij, x -> x + [2, 2]);
            bij_modified := Concatenation([[1, 2]], bij_modified);
            A := SignedAlgebra(RealCyclotomics, Concatenation([-1, -1], a), bij_modified);
        else
            Error("RealZ2NDivisionAlgebra: n must be 1, 2 or 3.");
        fi;

        F := LeftActingDomain(A);
        fam := NewFamily( "RealZ2NDivisionAlgebraFam", IsRealZ2NGradedDivisionAlgebraElement );
        type:= NewType( fam, IsRealZ2NGradedDivisionAlgebraElement and IsMonomialElementRep);
        fam!.monomialElementDefaultType:= type;
        fam!.zeroCoefficient:= Zero( F );
        fam!.oneCoefficient:= One( F );
        fam!.listi := SignedAlgebraInfo(A)[1];
        fam!.listij := SignedAlgebraInfo(A)[2];
        fam!.rule := SignedAlgebraInfo(A)[3];
        listname := List([1..Length(a)], 
            function(j)
                if a[j] = 1 or a[j] = 0 then
                    return Concatenation("f", String(j));
                elif a[j] = -1 then
                    return Concatenation("e", String(j));
                fi;
            end 
        );
        if n = 1 then
            listname := listname;
        elif n = 2 then
            listname := Concatenation(["i"], listname);
        elif n = 3 then
            listname := Concatenation(["I", "J"], listname);
        fi;
        fam!.listname := listname;
        fam!.whichRealZ2NGradedDivisionAlgebra := [n, a, listij];
        gens := GeneratorsOfSignedAlgebra(A);
        gens := List(gens, ExtRepOfObj);
        gens := List( gens, x -> ObjByExtRep(fam, x) );  
        for i in [1..Length(SignedAlgebraInfo(A)[1])] do
            gens[i]![2] := true;
        od;
        A := AlgebraWithOne(F, gens);
        SetFilterObj(A, IsRealZ2NDivisionAlgebra);
        SetGeneratorsOfSignedAlgebra(A, gens);
        SetSignedAlgebraInfo(A, [fam!.listi, fam!.listij, fam!.rule]);

        one := ObjByExtRep(fam, [[], One(F)]);
        SetOne(A, one);
        SetWhichRealZ2NGradedDivisionAlgebra(A, [n, a, listij]);
        SetCharacteristic(A, 0);
        SetIsFiniteDimensional(A, true);

        if n = 1 then
            SetGeneratorsOfD0(A, [ObjByExtRep(fam, [[], fam!.oneCoefficient] ) ]);
            SetGeneratorsOfGrading(A, gens);
        elif n = 2 then
            SetGeneratorsOfD0(A, [gens[1]]);
            SetGeneratorsOfGrading(A, gens{[2..Length(gens)]});
            SetImaginaryUnit(A, gens[1]);
        elif n = 3 then
            SetGeneratorsOfD0(A, gens{[1,2]});
            SetGeneratorsOfGrading(A, gens{[3..Length(gens)]});
        fi;
        SetCommutationRule(A, bij);

        # for cache
        Add( RealZ2NDivisionAlgebraCache, [ n, a, listij, A ] );

        return A;
    end 
);

InstallMethod( ViewObj, "for a Z2N real division algebra", [ IsRealZ2NDivisionAlgebra ],
    function(A)
        local n, gensgrading, rule;

        n := WhichRealZ2NGradedDivisionAlgebra(A)[1];
        gensgrading := WhichRealZ2NGradedDivisionAlgebra(A)[2];
        rule := CommutationRule(A);
        
        if n = 1 then
            Print("< Z2N real division algebra with D0 = R, generators = ", gensgrading, ", commutation rule = ", rule,">");
        elif n = 2 then
            Print("< Z2N real division algebra with D0 = C, generators = ", gensgrading, ", commutation rule = ", rule,">");
        else
            Print("< Z2N real division algebra with D0 = H, generators = ", gensgrading, ", commutation rule = ", rule,">");
        fi;
    end 
); 

# GradingElement( A )
# It returns a grading 0 element that commutes with all grading 0 elements and anticommutes with all grading 1 elements, or returns a grading 1 central element. If it has trivial grading, then return one.
InstallMethod( GradingElement, "for a RealZ2NDivisionAlgebra", [ IsRealZ2NDivisionAlgebra ],
    function(A)
        local n, a, rst;

        n := WhichRealZ2NGradedDivisionAlgebra(A)[1];
        a := WhichRealZ2NGradedDivisionAlgebra(A)[2];
        if Length(a) > 1 then
            Error("GradingElement: A must be a Z2-graded division algebra.");
        fi;
        if Length(a) = 0 then
            rst := One(A);
        elif n = 1 or n = 3 then
            rst := GeneratorsOfGrading(A)[1];
        elif n = 2 and a[1] = 0 then
            rst := GeneratorsOfGrading(A)[1];
        elif n = 2 and ( a[1] = 1 or a[1] = -1 ) then
            rst := GeneratorsOfD0(A)[1];  
        fi;

        return rst;
    end 
);

######################################################################
# AlgebraModule

# BasisAsDivisionAlgebraModule( M )
# If A is a division algebra, then M is a free module. It returns the list of basis as an A-moudule.
InstallMethod( BasisAsDivisionAlgebraModule, "for divsion algebra modules", [ IsAlgebraModule ], 
    function(M)
        local F, A, basisM, basisA, dimM, dimA, rank, action, i, m, listm, result, j, semiEchelonData, zeroMat, basis_change;

        F := LeftActingDomain(M);
        A := ActingAlgebra(M);
        if not IsDivisionRing(A) then
            Error("BasisAsDivisionAlgebraModule( M ), M must be a division algebra module.");
        fi;

        # for both left/right module. IsLeftAlgebraModule doesn't work, so we use IsLeftAlgebraModuleElementCollection.
        if IsLeftAlgebraModuleElementCollection(M) then
            action := function(a, m)
                return a*m;
            end;
        elif IsRightAlgebraModuleElementCollection(M) then
            action := function(a, m)
                return m*a;
            end;
        else
            Error("usage: BasisAsDivisionAlgebraModule( M ), M must be left/right algebra module.");
        fi;

        dimM := Dimension(M);
        dimA := Dimension(A);
        rank := dimM/dimA;
        # We make all calcualtion in basis.
        basisM := List([1..dimM], x -> Coefficients(Basis(M), Basis(M)[x]));
        basisA := List([1..dimA], x -> MatrixOfAction(Basis(M), Basis(A)[x]));

        m := basisM[1];
        listm := [];
        result := [m];
        basis_change := IdentityMat(dimM);
        for i in [1..rank] do
            # The basis of Am
            for j in [1..dimA] do
                Add( listm, action(basisA[j], m) );
            od;
            # Find a vector in M that is linearly independent to Am.
            semiEchelonData := SemiEchelonMatTransformation(TransposedMat(listm));
            # The resulted semi echelon matrix.
            zeroMat := List( [1..DimensionsMat(listm)[2]-Length(semiEchelonData.vectors)], x -> List( [1..DimensionsMat(listm)[1]], y -> Zero(F) ));
            listm := TransposedMatMutable(Concatenation(semiEchelonData.vectors, zeroMat ));
            # Basis changing matrix of basis of M, [coeffs, relations]*m = vectors. 
            basis_change := Concatenation(semiEchelonData.coeffs, semiEchelonData.relations) * basis_change;
            # Take next m, relations is the list of vectors in the null space.
            if i < rank then
                m := List([1..dimM], x -> Zero(F));
                m[Length(semiEchelonData.vectors) + 1] := One(F);
                m := m * basis_change;
                Add(result, m);
            fi;
        od;
        
        # Get back to elements in algebra modules.
        result := List([1..Length(result)], x -> LinearCombination(Basis(M), result[x]));
        
        return result;
    end 
);

# IsomorphicFreeDivisionAlgebraModule(M)
# It returns an algebra module A^n isomorphic to M.
InstallMethod( IsomorphicFreeDivisionAlgebraModule, "for divsion algebra modules", [ IsAlgebraModule ], 
    function(M)
        local A, basis, rank, adjMod, result, hom, imags, zero, one;
        
        A := ActingAlgebra(M);
        if not IsDivisionRing(A) then
            Error("IsomorphicFreeDivisionAlgebraModule( M ), M must be a division algebra module.");
        fi;

        basis := BasisAsDivisionAlgebraModule(M);
        rank := Length(basis);

        if IsLeftAlgebraModuleElementCollection(M) then
            adjMod := AdjointLeftModule(A);
            result := DirectSumOfAlgebraModules( List([1..rank], x -> adjMod) );
        elif IsRightAlgebraModuleElementCollection(M) then
            adjMod := AdjointLeftModule(A);
            result := DirectSumOfAlgebraModules( List([1..rank], x -> adjMod) );
        fi;
        
        # AdjointLeftModule has One and Zero.
        zero := Zero(adjMod);
        one := One(adjMod);
        imags := List([1..rank], i -> List([1..rank],  
            function(j)
                if i = j then
                    return one;
                else
                    return zero;
                fi;
            end 
        ));
        # Make them into elements in a direct sum of algebra modules.
        imags := List([1..rank], x -> DirectSumElement(result, imags[x]));
        # Here LeftModule means the underlying vector space, so right algebra modules are also LeftModule.
        hom := LeftAlgebraModuleHomomorphismByImages(M, result, basis, imags);

        SetNaturalHomomorphismToIsomorphicFreeDivisionAlgebraModule(M, hom);

        return result;
    end 
);

InstallMethod( NaturalHomomorphismToIsomorphicFreeDivisionAlgebraModule, "for divsion algebra modules", [ IsAlgebraModule ], 
    function(M)
        # The homomorphism is calculated during the following function.
        IsomorphicFreeDivisionAlgebraModule(M);
        # The system getter.
        return NaturalHomomorphismToIsomorphicFreeDivisionAlgebraModule(M);
    end 
);

################################################################
# AlgebraModule

# AlgebraModuleElement(M, m)
# Construct an element in an algebra modules.
InstallMethod( AlgebraModuleElement, "for an algebra module and an algebra module element", [ IsAlgebraModule, IsObject ], 
    function(M, m)
        local typeAlgMod;

        typeAlgMod := TypeObj(Representative(M));

        return Objectify(typeAlgMod, [m]);
    end 
);

# AdjointLeftModule( A )
# The same as AdjointModule, but we set One and Zero for it.
InstallMethod( AdjointLeftModule, "for an algebra", true, [ IsAlgebra ], 0,
    function( A )
        local M;

        M := LeftAlgebraModule( A, function( a, b ) return a*b; end, A);
        SetOne(M, AlgebraModuleElement(M, One(A)));
        SetZero(M, AlgebraModuleElement(M, Zero(A)));
    
        return M;
    end 
);

# AdjointRightModule( A )
# Right version of AdjointModule, and we set One and Zero for it.
InstallMethod( AdjointRightModule, "for an algebra", true, [ IsAlgebra ], 0,
    function( A )
        local M;

        M := RightAlgebraModule( A, function( a, b ) return a*b; end, A);
        SetOne(M, AlgebraModuleElement(M, One(A)));
        SetZero(M, AlgebraModuleElement(M, Zero(A)));
    
        return M;
    end 
);

################################################################
# DirectSum

# DirectSumElement(M, list)
# Construct an element in the direct sum of algebra modules.
# Caution: The element returned is not in IsDirectSumElement, it is an element in IsAlgebraModuleElement.
InstallMethod(DirectSumElement, "for a direct sum of algebra modules and a list of elements.", [ IsAlgebraModule, IsList ],
    function(M, list)
        local typeAlgMod, famDirSum;
        # Elements in direct sum of modules are IsLeftAlgebraModuleElement, so we need to get out, and then we will get IsDirectSumElement.
        typeAlgMod := TypeObj(Representative(M));
        famDirSum := FamilyObj(Representative(M)![1]);
        
        return Objectify(typeAlgMod, [ObjByExtRep(famDirSum, list)]);
    end 
);