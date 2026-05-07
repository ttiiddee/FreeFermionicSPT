##################################################################
# AlgebraMonomialElement

InstallMethod( ObjByExtRepNC,
        "for a family of monomial elements and a list",
        true, [ IsMonomialElementFamily, IsList] , 0,
        function( fam, list )
    return Objectify( fam!.monomialElementDefaultType,
                   [ Immutable( list ), true ] );
end );

InstallMethod( OneOp, "for a AlgebraMonomialElement", [ IsAlgebraMonomialElement and IsMonomialElementRep ],
    function(elm)
        local fam, res;

        fam := FamilyObj(elm);
        res := ObjByExtRep(fam, [[], fam!.oneCoefficient]);

        return res;
    end 
);

# This operation make the monomial terms [[a1,a2,...,an], coeff,...] to [[an,an-1,...,a1], coeff].
InstallMethod( Opposite, "for IsAlgebraMonomialElement and IsMonomialElementRep", [ IsAlgebraMonomialElement and IsMonomialElementRep ], 
    function(a)
        local ea, i, term, erst, rst;

        ea := ExtRepOfObj(ConvertToNormalFormMonomialElement(a));
        erst := [];
        for i in [1,3..Length(ea) - 1] do
            term := Reversed(ea[i]);
            erst[i] := term; 
            erst[i+1] := ea[i+1]; 
        od;
        rst := ObjByExtRep(FamilyObj(a), erst);
        rst := ConvertToNormalFormMonomialElement(rst);

        return rst;
    end 
);

InstallMethod( Opposite, "for IsAlgebraMonomialElementCollection", [ IsAlgebraMonomialElementCollection ], 
    function(a)
        local rst;

        rst := List(a, x -> Opposite(x) );

        return rst;
    end 
);

InstallMethod( Opposite, "for IsAlgebraMonomialElementCollColl", [ IsAlgebraMonomialElementCollColl ], 
    function(a)
        local rst;

        rst := List(a, x -> Opposite(x) );

        return rst;
    end 
);

InstallMethod( \*, "for two AlgebraMonomialElement", IsIdenticalObj, 
    [ IsAlgebraMonomialElement and IsMonomialElementRep, IsAlgebraMonomialElement and IsMonomialElementRep ],
    function(u, v)
        local fam, eu, ev, i, j, res;

        fam := FamilyObj(u);
        eu := u![1];
        ev := v![1];

        res := [];
        for i in [1,3..Length(eu)-1] do
            for j in [1,3..Length(ev)-1] do
                Add(res, Concatenation(eu[i], ev[j]));
                Add(res, eu[i+1]*ev[j+1]);
            od;
        od;
        
        res := ObjByExtRep( fam, res );
        res := ConvertToNormalFormMonomialElement(res);
        
        return res;
    end 
);

# Here we have to tackle with some technical issues in the source code of GAP. The multiplication of a scalar with a monomial element is not restrictive enough. It uses IsRingElement for the scalar. It causes many unexpected usage of the method. For example, the multiplication of a monomial element and a matrix, the multiplication of a RealDivisionAlgebra and another algebra over RealDivisionAlgebra.
# We add a validation to the family of the inputs to solve the issues in the multiplication of a RealDivisionAlgebraElement with a monomial algebra.
# Unfortunately, this should be the case in the source, but I can't unintall it. Therefore, I have to add new methods for vectors and matrices. 
InstallMethod( \*,
        "for a monomial element and a scalar",
        # The family of monomial element should be same as the scalar.
        function(famu, famscal)
            return IsIdenticalObj(FamilyObj(famu!.zeroCoefficient), famscal);
        end,
        [ IsMonomialElement and IsMonomialElementRep, IsRingElement ], 0,
        function( u, scal )
    local lu,k,res;

    if IsZero(scal) then return Zero(u); fi;
    lu:= ShallowCopy( u![1] );
    for k in [2,4..Length(lu)] do
        lu[k]:= scal*lu[k];
    od;
    res:= ObjByExtRep( FamilyObj( u ), lu );
    if u![2] then res![2]:= true; fi;
    return res;

end );

InstallMethod( \*,
        "for a scalar and a monomial element",
        # The family of monomial element should be same as the scalar.
        function(famscal, famu)
            return IsIdenticalObj(FamilyObj(famu!.zeroCoefficient), famscal);
        end,
        [ IsRingElement, IsMonomialElement and IsMonomialElementRep ], 0,
        function( scal, u  )
    local lu,k,res;

    if IsZero(scal) then return Zero(u); fi;
    lu:= ShallowCopy( u![1] );
    for k in [2,4..Length(lu)] do
        lu[k]:= scal*lu[k];
    od;
    res:= ObjByExtRep( FamilyObj( u ), lu );
    if u![2] then res![2]:= true; fi;
    return res;

end );

InstallMethod( \*, "for an AlgebraMonomialElement and a vector", [ IsAlgebraMonomialElement, IsVector ],
    function(a, v)
        return List( v, x -> a * x );
    end 
);

InstallMethod( \*, "for a vector and an AlgebraMonomialElement", [ IsVector, IsAlgebraMonomialElement ],
    function(v, a)
        return List( v, x -> x * a );
    end 
);

InstallMethod( \*, "for an AlgebraMonomialElement and a matrix", [ IsAlgebraMonomialElement, IsMatrix ],
    function(a, m)
        return List( m, x -> a * x );
    end 
);

InstallMethod( \*, "for an AlgebraMonomialElement and a matrix", [ IsMatrix, IsAlgebraMonomialElement ],
    function(m, a)
        return List( m, x -> x * a );
    end 
);

# This copied from the method "for an associative FLMLOR-with-one" of Basis.
# This is the general method to get the basis of an algebra with AlgebraMonomialElement. We also implement other methods for specific algebras for the sake of efficiency.
# It is competed with the method "for a free module of sparse row space elements" of Basis. It uses SUM_FLAGS which is a very large global number, so I also have to use it here.
InstallMethod( Basis,
    "for an algebra of monomial elements", true,
    [ IsFreeLeftModule and IsFLMLOR and IsAlgebraMonomialElementCollection ],
    SUM_FLAGS,
    function( A )
        # If generators as left module are known
        # we do not need to multiply at all.
        if HasGeneratorsOfLeftModule( A ) then
        TryNextMethod();
        fi;

        return ImmutableBasis( MutableBasisOfNonassociativeAlgebra(
                LeftActingDomain( A ),
                GeneratorsOfLeftOperatorRing( A ),
                Zero( A ),
                infinity ), A );
    end 
);

InstallMethod( Basis,
    "for an associative algebra of monomial elements", true,
    [ IsFLMLOR and IsAssociative and IsFreeLeftModule and IsAlgebraMonomialElementCollection ],
    SUM_FLAGS,
    BasisLieAlgebraAndAssociativeFLMOR );

InstallMethod( Basis,
    "for an associative with one algebra of monomial elements", true,
    [ IsFLMLORWithOne and IsAssociative and IsFreeLeftModule and IsAlgebraMonomialElementCollection ],
    SUM_FLAGS,
    function( A )

    # If generators as left module are known
    # we do not need to multiply at all.
    if HasGeneratorsOfLeftModule( A ) then
      TryNextMethod();
    fi;

    return ImmutableBasis( MutableBasisOfClosureUnderAction(
             LeftActingDomain( A ),
             GeneratorsOfLeftOperatorRing( A ),
             "left",
             [ One( A ) ],
             \*,
             Zero( A ),
             infinity ), A );
    end );

# CombineLikeTerms( z, czero, funcs )
# This is an abstraction of part of the codes in ZippedProduct. 
# z is the external rep of a monomial element. czero is the zero coefficient, funcs is a list with [ monomial_less, coefficient_sum ]. For most cases funcs = [ \<, \+ ].
InstallMethod( CombineLikeTerms, "for a monomial element external representation", [ IsList, IsObject, IsList ],
    function( z, czero, funcs )
        local basis, coeffs, res, count, i;

        # We sort the list.
        basis := List([1,3..Length(z)-1], x -> z[x]);
        coeffs := List([2,4..Length(z)], x -> z[x]);
        SortParallel( basis, coeffs, funcs[1] );
        # Finally, we add terms with same basis. This copied from tensor element.
        res := [ ];
        count := 0;
        for i in [1..Length(basis)] do
            if count > 0 and basis[i] = res[count-1] then
                res[count] := res[count] + coeffs[i];
                if res[count] = czero then
                    Unbind( res[count-1] );
                    Unbind( res[count] );
                    count := count-2;
                fi;
            else
                if not ( coeffs[i] = czero ) then
                    Add( res, basis[i] );
                    Add( res, coeffs[i] );
                    count := count + 2;
                fi;
            fi;
        od;
        if res = [] then res:= [ [], czero ]; fi;

        return res;
    end 
);

# CoefficientOfOne(A, x)
# It returns the coefficient of one of x.
InstallMethod( CoefficientOfOne, "for an algebra with one and an object", [ IsAlgebraWithOne, IsObject ],
    function(A, x)
        local B, basis_vecs, one_A, pos, coeffs;

        one_A := One( A );

        B := Basis( A );
        basis_vecs := BasisVectors( B );

        pos := Position( basis_vecs, one_A );
        if pos = fail then
            TryNextMethod();
        fi;

        coeffs := Coefficients( B, x );

        return coeffs[pos];
    end 
);

# CoefficientOfOne( A, x )
# It returns the coefficient of one of x.
InstallMethod( CoefficientOfOne, "for an algebra with one and an object", [ IsAlgebraWithOne and IsAlgebraMonomialElementCollection, IsAlgebraMonomialElement ],
    function(A, x)
        return CoefficientOfOne(x);
    end 
);

# CoefficientOfOne( x )
# It returns the coefficient of one of x.
InstallMethod( CoefficientOfOne, "for an algebra with one and an object", [ IsAlgebraMonomialElement ],
    function(x)
        local fam, ex, pos;

        fam := FamilyObj(x);
        ex := ExtRepOfObj(x);
        pos := Position(ex, []);
        if pos = fail then
            return fam!.zeroCoefficient;
        fi;

        return ex[pos + 1];
    end 
);

####################################################################
# TensorProductAlgebra

# TensorProductOfAlgebraWithOne( A1, A2,... )
# TensorProductOfAlgebraWithOne( list )
InstallMethod( TensorProductOfAlgebraWithOneOp, "for algebra with one", [ IsList, IsAlgebraWithOne ],
    function(list, list1)
        local F, A, n, space, gens, TensorA, fam, type, listOne, one;

        A := list;
        n := Length(A);
        F := LeftActingDomain(list1);
        space := TensorProduct(A);
        gens := List(Basis(space));
        
        # Copied from TensorProduct of VectorSpace
        fam:= NewFamily( "AlgebraTensorElementsFam", IsAlgebraTensorElement );
        type:= NewType( fam, IsMonomialElementRep );
        fam!.monomialElementDefaultType:= type;
        fam!.zeroCoefficient:= Zero( F );
        fam!.oneCoefficient:= One( F );
        fam!.constituentBases:= List( list, Basis );
        # Make it to be in new family.
        gens := List(gens, x -> ExtRepOfObj(x));
        gens := List(gens, x -> ObjByExtRep(fam, x));
        # Record One
        listOne := List([1..n], x -> One(A[x]) );
        one := ObjByExtRep(fam, [listOne, One(F)] );
        one := ConvertToNormalFormMonomialElement(one);

        TensorA := AlgebraWithOne(F, gens);
        SetGeneratorsOfLeftModule(TensorA, gens);
        SetOne(TensorA, one);

        return TensorA;
    end 
);

InstallGlobalFunction(TensorProductOfAlgebraWithOne, function(arg)
    local d;
    if Length(arg) = 0 then
        Error("<arg> must be nonempty");
    elif Length(arg) = 1 and IsList(arg[1])  then
        if IsEmpty(arg[1])  then
            Error("<arg>[1] must be nonempty");
        fi;
        arg := arg[1];
    fi;
    d := TensorProductOfAlgebraWithOneOp(arg,arg[1]);
    if ForAll(arg, HasSize) then
        if ForAll(arg, IsFinite) then
            SetSize(d, Product( List(arg, Size)));
        else
            SetSize(d, infinity);
        fi;
    fi;
    return d;
end);

# AlgebraTensorElement( A, list )
InstallMethod( AlgebraTensorElement, "for a tensor product algebra and a list", [ IsAlgebraTensorElementCollection, IsList ],
    function(A, list)
        local fam, one;

        fam := FamilyObj(Representative(A));
        one := fam!.oneCoefficient;

        return ObjByExtRep(fam, [list, one]);
    end 
);

InstallOtherMethod( \*,
    "for tensor product elements",
    [ IsAlgebraTensorElement and IsMonomialElementRep, IsAlgebraTensorElement and IsMonomialElementRep ],
    function(x, y)
        local fam, datax, datay, dataxy, xlist, ylist, coeffx, coeffy, i ,j, xy;

        # The element of tensor product is constructed by ObjByExtRep. The external representation is [x, coeffs_x, y, coeffs_y, ...] where x = [x1, x2, ...].
        # This is learned from the GAP function TensorProduct.

        fam := FamilyObj(x);
        datax := ExtRepOfObj(x);
        datay := ExtRepOfObj(y);

        dataxy := [];
        for i in [ 1, 3.. Length(datax) - 1 ] do
            for j in [ 1, 3.. Length(datay) - 1 ] do
                # [..., [x1, x2, ...], coeffx,...]
                # coeffx * x1\otimes x2...
                xlist := datax[i];
                coeffx := datax[i + 1];
                # [..., [y1, y2, ...], coeffy,...]
                # coeffy * y1\otimes y2...
                ylist := datay[j];
                coeffy := datay[j + 1];
                # [..., [x1*y1, x2*y2, ...], coeffx*coeffy,...]
                # coeffx * coeffy * x1y1\otimes x2y2...
                Add( dataxy , List( [1..Length(xlist)], i -> xlist[i] * ylist[i] ) );
                Add( dataxy , coeffx * coeffy );
            od;
        od;
        xy := ObjByExtRep(fam, dataxy);
        # ConvertToNormalFormMonomialElement make the external representation of a TensorElement such as (e1+e2)\otimes e1 to e1\otimes e1 + e2\otimes e1.
        xy := ConvertToNormalFormMonomialElement(xy);

        return xy;
    end 
);

##################################################################
# GradedAlgebra( A, Gr[, func] )
# It returns a new object with grading.
# A is a algebra. 
# Gr is the grading group. 
# func is a function from Gr to subspaces of A. If omitted, A is equipped with trivial grading.
InstallGlobalFunction( GradedAlgebra, 
    function(arg)
        local A, Gr, func, GrA, type;

        if Length(arg) = 2 and IsAlgebra(arg[1]) and IsGroup(arg[2]) then
            A := arg[1];
            Gr := arg[2];
            # The trivial grading.
            func := function(g)
                if g = Identity(Gr) then
                    return AsSubspace(A,A);
                else
                    return TrivialSubspace(A);
                fi;
            end;
        elif Length(arg) = 3 and IsVectorSpace(arg[1]) and IsGroup(arg[2]) then
            A := arg[1];
            Gr := arg[2];
            func := arg[3];
        else
        Error( "usage: GradedAlgebra( A, Gr[, func] )");
        fi;

        type := NewType( FamilyObj(A), IsGradedAlgebra and IsGradedAlgebraRep );
        GrA := Objectify(type, rec());
        SetGrading( GrA, rec(source := Gr, hom_components := func) );
        SetUnderlyingAlgebra(GrA, A);
        
        return GrA;
    end 
);

# Operations inherited from the UnderlyingAlgebra
InstallMethod( One, "for graded algebra", [ IsGradedAlgebra ], V -> One(UnderlyingAlgebra(V)) );

InstallMethod( Zero, "for graded graded algebra", [ IsGradedAlgebra ], V -> Zero(UnderlyingAlgebra(V)) );

InstallMethod( GeneratorsOfAlgebra, "for graded algebra", [ IsGradedAlgebra ], V -> GeneratorsOfAlgebra(UnderlyingAlgebra(V)) );

InstallMethod( GeneratorsOfAlgebraWithOne, "for graded algebra", [ IsGradedAlgebra ], V -> GeneratorsOfAlgebraWithOne(UnderlyingAlgebra(V)) );

# Operations

# The Basis is compatible with the grading.
# I copied this from GradedVectorSpace, because if we don't install this for IsGradedAlgebra, then the method of Basis for AlgebraWithOne is prior to the method for GradedVectorSpace.
InstallMethod( Basis, "for graded algebra", [ IsGradedAlgebra ], 
    function(A)
        local Gr, HC, basis;

        Gr := GradingGroup(A);
        HC := HomComponents(A);

        basis := List(Gr, g -> List( Basis( HC(g) ) ) );
        basis := Concatenation(basis);
        basis := Basis(UnderlyingAlgebra(A), basis);

        return basis;
    end 
);

#############################################################################
##
#M  ViewObj( <A> )  . . . . . . . . . . . . . . . .  view an graded algebra
##
##  print left acting domain, if known also dimension or no. of generators
##
InstallMethod( ViewObj, "for an graded algebra", [ IsGradedAlgebra ],
function( A )
  if IsIdenticalObj(A,LeftActingDomain(A)) then
    Print( "<", Grading(A).source,">-<graded algebra over itself>" );
  else
    Print( "<", Grading(A).source,">-<graded algebra over ", LeftActingDomain( A ), ">" );
  fi;
end );

InstallMethod( ViewObj,
    "for an graded algebra with known dimension",
    [ IsGradedAlgebra and HasDimension ], 1,   # override method requ. gens.
    function( A )
    Print( "<", Grading(A).source,">-<graded algebra of dimension ", Dimension( A ),
           " over ", LeftActingDomain( A ), ">" );
    end );

InstallMethod( ViewObj,
    "for an graded algebra with known generators",
    [ IsGradedAlgebra and HasGeneratorsOfAlgebraWithOne ],
    function( A )
    Print( "<", Grading(A).source,">-<graded algebra over ", LeftActingDomain( A ), ", with ",
           Pluralize( Length( GeneratorsOfAlgebraWithOne( A ) ), "generator" ),
           ">" );
    end );

# GradedTensorProductOfGradedAlgebra( A, B[, b][, Internal] )
# b is the twisting of the tensor product which is a function from Gr\times Gr to the units of the base field. b is bilinear and symmetric.
# Here we require the grading group to be abelian, otherwise the monoidal category of graded vector space is not symmetric. We also assume the monoidal category to be symmetric, otherwise we have to consider the associator.
InstallMethod(GradedTensorProductOfGradedAlgebraOp, "for graded algebra", [ IsList, IsGradedAlgebra, IsList ],
    function(list, list1, b)
        local F, A, space, gens, AB, Gr, hom_components, hom_components_graded, fam, type, TensorA, Gr_int, hom_components_int, n, TensorA_int, listOne, one;

        if list[Length(list)] = "Internal" then
            A := list{[1..Length(list)-1]};
        else
            A := list;
        fi;

        F := LeftActingDomain(list1);
        # graded tensor product as graded vector space
        space := GradedTensorProduct(A);
        # The basis is compatible with the grading, so they are homogeneous.
        gens := List(Basis(space));
        Gr := GradingGroup(space);
        hom_components := HomComponents(space);
        n := Length(A);

        # The new family is defined to use the new \* defined below.
        fam:= NewFamily( "AlgebraGradedTensorElementsFam", IsAlgebraGradedTensorElement );
        type:= NewType( fam, IsMonomialElementRep );
        fam!.monomialElementDefaultType:= type;
        fam!.zeroCoefficient:= Zero( F );
        # Here the basis is also compatible with the grading.
        fam!.constituentBases:= List( A, Basis );
        fam!.GradingGroup := Gr;
        # This is the list of FindGrading of each components.
        fam!.FindGrading := List( [1..Length(A)], n -> function(v) return FindGrading(A[n], v); end );
        fam!.Twisting := b;
        fam!.NumberOfComponents := Length(A);
        fam!.BaseField := F;
        # Record One
        listOne := List([1..n], x -> One(A[x]) );
        one := ObjByExtRep(fam, [listOne, One(F)] );
        one := ConvertToNormalFormMonomialElement(one);
        fam!.One := one;

        gens := List( gens, x -> ExtRepOfObj(x) );
        gens := List( gens, x -> ObjByExtRep(fam, x) );

        TensorA := AlgebraWithOne(F, gens);
        SetGeneratorsOfLeftModule(TensorA, gens);
        # We need to transform the elements in hom_components to be in the new family we just defined.
        hom_components_graded := function(g)
            local gens, A;
            
            gens := GeneratorsOfVectorSpace(hom_components(g));
            gens := List( gens, x -> ExtRepOfObj(x) );
            gens := List( gens, x -> ObjByExtRep(fam, x) );

            if g = Identity(Gr) then
                A := SubalgebraWithOne( TensorA, gens );
                SetGeneratorsOfLeftModule(A, gens);

                return A;
            else
                return Subspace( TensorA, gens );
            fi;
        end;
        # If the tensor product remains to be Gr, but not Gr\times Gr...
        if list[Length(list)] = "Internal" then
            Gr_int := GradingGroup(list1);
            hom_components_int := function(g)
                local elms, components, i, j, gn, emb, gens, A;
                # We list all elements of (g1,g2,..,gn-1) and gn should be ...g2^{-1}g1^{-1}g, so g1g2...gn=g.
                Gr_int := GradingGroup(list1);
                elms := Elements(Gr_int);
                components := Cartesian( List([1..n-1], x -> elms ) );
                for i in [1..Length(components)] do
                    gn := g;
                    for j in [1..n-1] do
                        gn := Inverse(components[i][j]) * gn;
                    od;
                    Add(components[i], gn);
                od;
                # Given a list of group elements, map it into the product group.
                emb := function(list)
                    local i, listx, j, x;
                    
                    i := List( [1..n], x -> Embedding(Gr, x) );
                    listx := List( [1..n], x -> Image(i[x], list[x]) );
                    x := listx[1];
                    for j in [2..n] do
                        x := x * listx[j];
                    od;

                    return x;
                end;
                # Get the generators from hom_components_graded
                gens := [];
                for i in [1..Length(components)] do
                    Add( gens, GeneratorsOfVectorSpace(hom_components_graded(emb(components[i]))) );
                od;
                gens := Concatenation(gens);
                
                if g = Identity(Gr_int) then
                    A := SubalgebraWithOne( TensorA, gens );
                    SetGeneratorsOfLeftModule(A, gens);

                    return A;
                else
                    return Subspace( TensorA, gens );
                fi;
            end;
            
            TensorA_int := GradedVectorSpace(TensorA, Gr_int, hom_components_int);
            SetGeneratorsOfLeftModule(TensorA_int, gens);

            return TensorA_int;
        fi;

        TensorA := GradedAlgebra(TensorA, Gr, hom_components_graded);
        SetGeneratorsOfLeftModule(TensorA, gens);

        return TensorA;
    end 
);

InstallGlobalFunction(GradedTensorProductOfGradedAlgebra, function(arg)
    local d, b, n, Gr, F, A, int;

    # Some checks copied from TensorProduct
    if Length(arg) = 0 then
        Error("<arg> must be nonempty");
    elif Length(arg) = 1 and IsList(arg[1])  then
        if IsEmpty(arg[1])  then
            Error("<arg>[1] must be nonempty");
        fi;
        arg := arg[1];
    fi;

    # Input
    int := false;
    if IsList(arg[1]) then
        # arg = [ list[, b][, "Internal"] ]
        A := arg[1];
        F := LeftActingDomain(A[1]);
        if Length(arg) = 3 then
            # arg = [ list, b, "Internal" ]
            b := arg[2];
            int := true;
        elif Length(arg) = 2 and IsString(arg[2]) then
            # arg = [ list, "Internal" ]
            b := List( [1..n], j -> List([1..n], i -> function(g1, g2) return One(F); end ) ); 
            int := true;
        else
            # arg = [ list, b ]
            b := arg[2];
            int := false;
        fi;
    else
        # arg = [ A1, A2,...[, b][, "Internal"] ]
        F := LeftActingDomain(arg[1]);
        if IsString( arg[Length(arg)] ) then
            # arg = [ A1, A2,...[, b], "Internal" ]
            if IsList( arg[Length(arg) - 1] ) then
                # arg = [ A1, A2,..., b, "Internal" ]
                int := true;
                b := arg[Length(arg) - 1];
                A := arg{[1..Length(arg) - 2]};
            else
                # arg = [ A1, A2,..., "Internal" ]
                int := true;
                b := List( [1..n], j -> List([1..n], i -> function(g1, g2) return One(F); end ) ); 
                A := arg{[1..Length(arg) - 1]};
            fi;
        else
            # arg = [ A1, A2,...[, b] ]
            if IsList( arg[ Length(arg) ] ) then
                # arg = [ A1, A2,..., b ]
                int := false;
                b := arg[ Length(arg) ];
                A := arg{[1..Length(arg) - 1]};
            else
                # arg = [ A1, A2,... ]
                int := false;
                b := List( [1..n], j -> List([1..n], i -> function(g1, g2) return One(F); end ) ); 
                A := arg;
            fi;
        fi;
    fi;

    if int then
        Add(A, "Internal");
    fi;

    d := GradedTensorProductOfGradedAlgebraOp( A, A[1], b );
    # Some checks copied from TensorProduct
    if ForAll(A, HasSize) then
        if ForAll(A, IsFinite) then
            SetSize(d, Product( List(A, Size)));
        else
            SetSize(d, infinity);
        fi;
    fi;
    return d;
end);

InstallOtherMethod( \*,
    "for graded tensor product elements",
    [ IsAlgebraGradedTensorElement and IsMonomialElementRep, IsAlgebraGradedTensorElement and IsMonomialElementRep ],
    function(x, y)
        local fam, F, find_grading, b, n, datax, datay, dataxy, xlist, ylist, coeffx, coeffy, coeffb, i ,j, k, l, xy;

        # The element of tensor product is constructed by ObjByExtRep. The external representation is [x, coeffs_x, y, coeffs_y, ...] where x = [x1, x2, ...].
        # This is learned from the GAP function TensorProduct.

        fam := FamilyObj(x);
        n := fam!.NumberOfComponents;
        find_grading := fam!.FindGrading;
        F := fam!.BaseField;
        b := fam!.Twisting;
        # IsMonomialElementRep is a PositionalObjectRep that the first position is some kind of data, and the second position is if the element is in the normal form.
        if not x![2] then
            ConvertToNormalFormMonomialElement(x);
        fi;
        if not y![2] then
            ConvertToNormalFormMonomialElement(y);
        fi;
        # Now x and y are in the normal form, so xi's and yi's are homogeneous.
        datax := ExtRepOfObj(x);
        datay := ExtRepOfObj(y);

        dataxy := [];
        for i in [ 1, 3.. Length(datax) - 1 ] do
            for j in [ 1, 3.. Length(datay) - 1 ] do
                # [..., [x1, x2, ...], coeffx,...]
                # coeffx * x1\otimes x2...
                xlist := datax[i];
                coeffx := datax[i + 1];
                # [..., [y1, y2, ...], coeffy,...]
                # coeffy * y1\otimes y2...
                ylist := datay[j];
                coeffy := datay[j + 1];
                # [..., [x1*y1, x2*y2, ...], coeffx*coeffy,...]
                # coeffx * coeffy * x1y1\otimes x2y2...
                Add( dataxy , List( [1..Length(xlist)], i -> xlist[i] * ylist[i] ) );
                # Next we find the coefficient from twisting.
                coeffb := One(F);
                for l in [2..n] do
                    for k in [1..l-1] do
                        coeffb := coeffb * b[l, k]( find_grading[l](xlist[l]), find_grading[k](ylist[k]) );
                    od;
                od;
                Add( dataxy , coeffb * coeffx * coeffy );
            od;
        od;
        xy := ObjByExtRep(fam, dataxy);
        # ConvertToNormalFormMonomialElement make the external representation of a TensorElement such as (e1+e2)\otimes e1 to e1\otimes e1 + e2\otimes e1.
        xy := ConvertToNormalFormMonomialElement(xy);

        return xy;
    end 
);

####################################################################
# Convert a free A-algebra to a free F-algebra, where F = LeftActingDomain(A).

##############################################################
# for general algebras

# AsAlgebraOverGroundField( M )
# The input should be an algebra over A. It returns an algebra over the field F.
InstallMethod( AsAlgebraOverGroundField, "for an algebra", [ IsFLMLORWithOne ],
    function(M)
        local A, F, gensA, gens, rst, triple;

        A := LeftActingDomain(M);
        F := LeftActingDomain(A);
        gensA := GeneratorsOfAlgebraWithOne(A);
        gensA := List( gensA, x -> x * One(M) );
        gens := Concatenation(gensA, GeneratorsOfAlgebraWithOne(M));

        rst := AlgebraWithOne(F, gens);
        SetActingAlgebraOfFreeModule(rst, A);
        SetOriginalFreeModule(rst, M);
        SetGeneratorsOfVectorSpace( rst, GeneratorsOfVectorSpace(AsVectorSpaceOverGroundField(M)) );
        # This a routine to reset all filters corresponding to the nice basis. In the creation of a vector space, nice basis has been checked.
        for triple in NiceBasisFiltersInfo do
            ResetFilterObj(rst, triple[1]);
        od;
        # We set the correct filter. But we can also use 
        # ResetFilterObj(V, IsHandledByNiceBasis);
        # CheckForHandlingByNiceBasis( F, GeneratorsOfVectorSpace(V), V, false );
        # to check it again.
        SetFilterObj(rst, IsSpaceOfAlgebraElements);

        return rst;
    end 
);

##############################################################
# for matrix algebras

# AsAlgebraOverGroundField( M )
# The input should be an algebra with elements in a matrix algebra over an algebra A. It returns an algebra over the field F.
InstallMethod( AsAlgebraOverGroundField, "for a MatrixAlgebra", [ IsMatrixModule and IsFLMLORWithOne ],
    function(M)
        local A, F, gensA, gens, rst, triple;

        A := LeftActingDomain(M);
        F := LeftActingDomain(A);
        gensA := GeneratorsOfAlgebraWithOne(A);
        gensA := List( gensA, x -> x * One(M) );
        gens := Concatenation(gensA, GeneratorsOfAlgebraWithOne(M));

        rst := AlgebraWithOne(F, gens);
        SetActingAlgebraOfFreeModule(rst, A);
        SetGeneratorsOfVectorSpace( rst, GeneratorsOfVectorSpace(AsVectorSpaceOverGroundField(M)) );
        # This a routine to reset all filters corresponding to the nice basis. In the creation of a vector space, nice basis has been checked.
        for triple in NiceBasisFiltersInfo do
            ResetFilterObj(rst, triple[1]);
        od;
        # We set the correct filter. But we can also use 
        # ResetFilterObj(V, IsHandledByNiceBasis);
        # CheckForHandlingByNiceBasis( F, GeneratorsOfVectorSpace(V), V, false );
        # to check it again.
        SetFilterObj(rst, IsSpaceOfAlgebraElementsMatrixModule);

        # The default method for matrix module will return a zero matrix over LeftActingDomain.
        SetZero(rst, Zero(M));

        return rst;
    end 
);