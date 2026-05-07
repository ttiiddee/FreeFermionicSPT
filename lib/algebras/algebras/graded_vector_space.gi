# GradedVectorSpace( V, Gr[, func] )
# It returns a new object with grading.
# V is a vector space. 
# Gr is the grading group. 
# func is a function from Gr to subspaces of V. If omitted, V is equipped with trivial grading.
InstallGlobalFunction( GradedVectorSpace, 
    function(arg)
        local V, Gr, func, GrV, type;

        if Length(arg) = 2 and IsVectorSpace(arg[1]) and IsGroup(arg[2]) then
            V := arg[1];
            Gr := arg[2];
            # The trivial grading.
            func := function(g)
                if g = Identity(Gr) then
                    return AsSubspace(V,V);
                else
                    return TrivialSubspace(V);
                fi;
            end;
        elif Length(arg) = 3 and IsVectorSpace(arg[1]) and IsGroup(arg[2]) then
            V := arg[1];
            Gr := arg[2];
            func := arg[3];
        else
        Error( "usage: GradedVectorSpace( V, Gr[, func] )");
        fi;
        
        type := NewType( FamilyObj(V), IsGradedVectorSpace and IsGradedVectorSpaceRep );
        GrV := Objectify(type, rec());
        SetGrading( GrV, rec(source := Gr, hom_components := func) );
        SetUnderlyingVectorSpace(GrV, V);
        
        return GrV;
    end 
);

# GradingGroup(V) 
# Get the grading group.
InstallMethod( GradingGroup, "for graded vector space", [ IsGradedVectorSpace ],
    function(V)
        return Grading(V).source;
    end 
);

# HomComponents(V)
# Get the hom_components.
InstallMethod( HomComponents, "for graded vector space", [ IsGradedVectorSpace ],
    function(V)
        local Gr, HC, rst;

        Gr := Grading(V).source;
        HC := Grading(V).hom_components;
        rst := function(g)
            if g in Gr then
                return HC(g);
            else
                Error("HomComponents(V)(g): g must in the Grading Group.");
            fi;
        end;

        return Grading(V).hom_components;
    end 
);

# ChangeGrading( V, f )
# It returns a new object with grading changed by f.
# V is a graded vector space.
# f is a group homomorphism.
InstallMethod( ChangeGrading, "for graded vector space", [ IsGradedVectorSpace, IsGroupHomomorphism ],
    function(V, f)
        local G1, G2, Gr, hom_components, new_hom_components;
        
        G1 := Source(f);
        G2 := Range(f);
        Gr := GradingGroup(V);
        hom_components := HomComponents(V);

        if not G2 = Gr then
            Error("ChangeGrading(V, f): The domain of f must be equal to the grading group of V.");
        fi;

        new_hom_components := function(g)
            return hom_components(Image(f, g));
        end;

        return GradedVectorSpace( UnderlyingVectorSpace(V), G1, hom_components );
    end 
);

# Operations inherited from the UnderlyingVectorSpace

# IsAdditiveMagmaWithZero is added becauce the priority of it is high. 
InstallOtherMethod( Zero, "for graded vector space", [ IsGradedVectorSpace and IsAdditiveMagmaWithZero ], V -> Zero(UnderlyingVectorSpace(V)) );

InstallMethod( LeftActingDomain, "for graded vector space", [ IsGradedVectorSpace ], V -> LeftActingDomain(UnderlyingVectorSpace(V)) );

InstallMethod( Dimension, "for graded vector space", [ IsGradedVectorSpace ], V -> Dimension(UnderlyingVectorSpace(V)) );

InstallMethod( Representative, "for graded vector space", [ IsGradedVectorSpace ], V -> Representative(UnderlyingVectorSpace(V)) );

InstallOtherMethod( GeneratorsOfVectorSpace, "for graded vector space", [ IsGradedVectorSpace ], V -> GeneratorsOfVectorSpace(UnderlyingVectorSpace(V)) );

InstallMethod( \in, "for graded vector space", [ IsObject, IsGradedVectorSpace ], 
    function(e, V)
        return e in UnderlyingVectorSpace(V);
    end 
);

# Operations

# HomComponents(V)
# It returns a function f sucht f(g) is the basis of Vg
# IsHomogeneous( V, e )
# Check if e is homogeneous element.
InstallMethod( GradedBasis, "for graded vector space", [ IsGradedVectorSpace ],
    function(V)
        local Gr, hom_components, f;

        Gr := GradingGroup(V);
        hom_components := HomComponents(V);

        f := function(g)
            return Basis(hom_components(g));
        end; 
        
        return f;
    end 
);

# The Basis is compatible with the grading.
InstallMethod( Basis, "for graded vector space", [ IsGradedVectorSpace ], 
    function(V)
        local Gr, HC, basis;

        Gr := GradingGroup(V);
        HC := HomComponents(V);

        basis := List(Gr, g -> List( Basis( HC(g) ) ) );
        basis := Concatenation(basis);

        return basis;
    end 
);

# IsHomogeneous( V, e )
# Check if e is homogeneous element.
InstallMethod( IsHomogeneous, "for graded vector space", [ IsGradedVectorSpace, IsObject ],
    function(V, e)
        local Gr, hom_components, elm, list_e_in_Vg;

        if e = Zero(V) then
            return true;
        fi;

        Gr := GradingGroup(V);
        hom_components := HomComponents(V);

        elm := Elements(Gr);
        list_e_in_Vg := List( elm, g -> e in hom_components(g) );
        if Number(list_e_in_Vg, x -> x) = 1 then
            return true;
        else
            return false;
        fi;
    end 
);

# HomogeneousComponents( V, e )
# Return a function f that f(g) is the component of e with grading g.
InstallMethod( HomogeneousComponents, "for graded vector space", [ IsGradedVectorSpace, IsObject ],
    function(V, e)
        local HC, Gr, hom_components, graded_basis, elms, basislist, basis, coeffs, lens, ran, i;

        Gr := GradingGroup(V);
        hom_components := HomComponents(V);
        graded_basis := GradedBasis(V);
        elms := Elements(Gr);

        basislist := List(elms, g -> graded_basis(g));
        # ran records the range in the list of a group element.
        lens := List(basislist, x -> Length(x));
        ran := [ [ 1, lens[1] ] ];
        for i in [2..Length(lens)] do
            Add( ran, [ ran[i-1][2] + 1, ran[i-1][2] + lens[i] ] );
        od;
        basis := Concatenation(basislist);
        basis := Basis(V, basis);
        coeffs := Coefficients(basis, e);

        HC := function(g)
            local n;

            if g in Gr then
                n := Position(elms, g);
                return LinearCombination( basislist[n], coeffs{ [ ran[n][1]..ran[n][2] ] } );
            else
                Error("HomogeneousComponents: g must in the grading group.");
            fi;
        end;

        return HC;
    end 
);

# FindGrading( V, e )
# If e is homogeneous in V, then return the grading of e.
InstallMethod(FindGrading, "for graded vector space", [ IsGradedVectorSpace, IsObject ],
    function(V, e)
        local Gr, HC, elms, pos, g;

        if not IsHomogeneous(V, e) then
            Error("FindGrading( V, e ): e must be homogeneous in V.");
        fi;

        Gr := GradingGroup(V);
        HC := HomComponents(V);

        if e = Zero(V) then
            return Identity(V);
        fi;

        elms := Elements(Gr);
        pos := PositionProperty( elms, g -> e in HC(g) );
        g := elms[pos];

        return g;
    end 
);

# GradedTensorProduct( V1, V2,...[, "Internal"] )
# GradedTensorProduct( list[, "Internal"] )
# Vi are graded vector spaces. "Internal" means the tensor product of Gr-graded vector spaces remains in Gr-graded.
InstallMethod( GradedTensorProductOp, "for graded vector spaces", [ IsList, IsGradedVectorSpace ], 
    function(list, list1)
        local V, n, space, Gr, hom_components, hom_components_int, Gr_int;
        
        if list[Length(list)] = "Internal" then
            V := list{[1..Length(list)-1]};
        else
            V := list;
        fi;

        n := Length(V);

        space := TensorProduct( List(V, x -> UnderlyingVectorSpace(x)) );
        Gr := DirectProduct( List(V, x -> GradingGroup(x)) );
        hom_components := function(g)
            local p, glist, HC, subspace;

            p := List( [1..n], x -> Projection(Gr, x) );
            glist := List( [1..n], x -> Image(p[x], g) );
            HC := List( [1..n], x -> HomComponents(V[x])(glist[x]) );

            subspace := SubspaceOfTensorProduct(space, HC);

            return subspace;
        end;
        # If the tensor product remains to be Gr, but not Gr\times Gr...
        if list[Length(list)] = "Internal" then
            Gr_int := GradingGroup(list1);
            hom_components_int := function(g)
                local elms, components, i, j, gn, emb, gens;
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
                gens := [];
                for i in [1..Length(components)] do
                    Add( gens, GeneratorsOfVectorSpace(hom_components(emb(components[i]))) );
                od;
                gens := Concatenation(gens);

                return Subspace(space, gens);
            end;
            return GradedVectorSpace(space, Gr_int, hom_components_int);
        fi;

        return GradedVectorSpace(space, Gr, hom_components);
    end 
);

InstallGlobalFunction(GradedTensorProduct, function(arg)
    local d;
    # Some checks copied from TensorProduct
    if Length(arg) = 0 then
        Error("<arg> must be nonempty");
    elif Length(arg) = 1 and IsList(arg[1])  then
        if IsEmpty(arg[1])  then
            Error("<arg>[1] must be nonempty");
        fi;
        arg := arg[1];
    fi;
    d := GradedTensorProductOp(arg,arg[1]);
    # Some checks copied from TensorProduct
    if ForAll(arg, HasSize) then
        if ForAll(arg, IsFinite) then
            SetSize(d, Product( List(arg, Size)));
        else
            SetSize(d, infinity);
        fi;
    fi;
    return d;
end);

#############################################################################
##
#M  ViewObj( <V> )  . . . . . . . . . . . . . . . . . . . view a graded vector space
##
##  print left acting domain, if known also dimension or no. of generators
##
InstallMethod( ViewObj,
    "for graded vector space with known generators",
    [ IsGradedVectorSpace and HasGeneratorsOfLeftModule ],
    function( V )
    Print( "<", Grading(V).source,"-graded vector space over ", LeftActingDomain( V ), ", with ",
           Pluralize( Length( GeneratorsOfLeftModule( V ) ), "generator" ),
           ">" );
    end );

InstallMethod( ViewObj,
    "for graded vector space with known dimension",
    [ IsGradedVectorSpace and HasDimension ],
    1, # override method for known generators
    function( V )
    Print( "<", Grading(V).source,"-graded vector space over ", Dimension( V ),
           " over ", LeftActingDomain( V ), ">" );
    end );

InstallMethod( ViewObj,
    "for graded vector space",
    [ IsGradedVectorSpace ],
    function( V )
    Print( "<", Grading(V).source,"-graded vector space over ", LeftActingDomain( V ), ">" );
    end );

# Some extra tools

# SubspaceOfTensorProduct( TensorV, listU )
# TensorV is a tensor product fo Vi, listU is a list of subspaces Ui of Vi, it returns a subspace of TensorV. Unfortuantely, if we want to check if they are subspaces, we need to get Vi from TensorV, but it needs some revision on the source code of GAP.
InstallMethod( SubspaceOfTensorProduct, "for a list of subspaces", [ IsVectorSpace, IsList ],
    function(TensorV, listU)
        local U, W1, F, basisTensorV, gensU, gensTensorU, fam;
        
        U := listU;

        F := LeftActingDomain(TensorV);
        basisTensorV := Basis(TensorV);
        gensU := List(U, x -> GeneratorsOfVectorSpace(x) );

        if IsEmpty(basisTensorV) then
            return TensorV;
        fi;
        fam := FamilyObj(basisTensorV[1]);
        # List of gensU1 \times gensU2...
        gensTensorU := Cartesian(gensU);
        # The element of tensor product is constructed by ObjByExtRep. The external representation is [x, coeffs_x, y, coeffs_y, ...] where x = [x1, x2, ...].
        # This is learned from the GAP function TensorProduct.
        gensTensorU := List( gensTensorU, x -> ObjByExtRep( fam, [ x, One(F) ] ) );

        return Subspace(TensorV, gensTensorU);
    end 
);

#######################################################################
# direct sum element
# The souce code use String in the ViewObj, but many objects in my codes don't have string.

InstallMethod( PrintObj, "for a IsDirectProductElement", [ IsDirectProductElement ], 1,
    function(dpelm)
        local i;

        Print( "IsDirectProductElement( [ " );
        if Length( dpelm ) > 0 then
            Print( dpelm[1] );
        fi;
        for i in [ 2 .. Length( dpelm ) ] do
            Print( ", " );
            Print( dpelm[i] );
        od;
        Print( " ] )" );
    end 
);

InstallMethod( ViewObj, "for a IsDirectProductElement", [ IsDirectProductElement ], 1,
    function(dpelm)
        local i;

        Print( "IsDirectProductElement( [ " );
        if Length( dpelm ) > 0 then
            Print( dpelm[1] );
        fi;
        for i in [ 2 .. Length( dpelm ) ] do
            Print( ", " );
            Print( dpelm[i] );
        od;
        Print( " ] )" );
    end 
);

######################################################################
# Convert a free A-module to a F-vector space, where F is the underlying field of the algebra A.
# The A-module is not an algebra module, it's just the module with action given by \*.

# There is a problem that it's hard to recogonize A from a F-moudule generated by elements in a A-module. So the check of whether we should use this nice basis is hard to realize.

# This is copied from the source code basis.gi. The basis for monomial elements uses SUM_FLAGS. So I have to add this.
InstallMethod( Basis,
    "for free module that is handled by a nice basis", true, 
    [ IsFreeLeftModule and IsHandledByNiceBasis and IsMonomialElementCollection ], SUM_FLAGS,
    BasisForFreeModuleByNiceBasis );

InstallMethod( Basis,
    "for free module that is handled by a nice basis, and hom. list",
    IsIdenticalObj,
    [ IsFreeLeftModule and IsHandledByNiceBasis and IsMonomialElementCollection, IsMonomialElementCollection and IsHomogeneousList ], SUM_FLAGS,
    function( V, vectors )
    local B;

    # Create the basis object.
    B:= Objectify( NewType( FamilyObj( V ),
                                IsFiniteBasisDefault
                            and IsBasisByNiceBasis
                            and IsAttributeStoringRep ),
                   rec() );
    SetUnderlyingLeftModule( B, V );
    SetBasisVectors( B, vectors );

    # Check whether the vectors in fact form a basis.
    if NiceBasis( B ) = fail then
      return fail;
    fi;

    # Use the basis information.
    UseBasis( V, vectors );

    # Return the result.
    return B;
    end );

InstallMethod( BasisNC,
    "for free module that is handled by a nice basis, and hom. list",
    IsIdenticalObj,
    [ IsFreeLeftModule and IsHandledByNiceBasis and IsMonomialElementCollection, IsMonomialElementCollection and IsHomogeneousList ], SUM_FLAGS,
    function( V, vectors )
    local B;

    # Create the basis object.
    B:= Objectify( NewType( FamilyObj( V ),
                                IsFiniteBasisDefault
                            and IsBasisByNiceBasis
                            and IsAttributeStoringRep ),
                   rec() );
    SetUnderlyingLeftModule( B, V );
    SetBasisVectors( B, vectors );

    # Use the basis information.
    UseBasis( V, vectors );

    # Return the result.
    return B;
    end );

# This is copied from vspcrow.gi
# The default method will return a zero over LeftActingDomain.
InstallOtherMethod( Zero,
    "for a row space",
    [ IsRowSpace and HasActingAlgebraOfFreeModule ],
function(V)
local d,z;
  d:=ActingAlgebraOfFreeModule(V);
  z:=Zero( d ) * [ 1 .. DimensionOfVectors( V ) ];
  if IsField(d) and IsFinite(d) and Size(d)<=256 then
    z := ImmutableVector( d, z );
  fi;
  return z;
end);

# This is copied from vspcmat.gi
# The default method will return a zero over LeftActingDomain.
InstallOtherMethod( Zero,
    "for a matrix space",
    [ IsMatrixSpace and HasActingAlgebraOfFreeModule ],
    function( V )
    local zero, A;
    A := ActingAlgebraOfFreeModule(V);
    zero:= DimensionOfVectors( V );
    zero:= NullMat( zero[1], zero[2], A );
    if IsLieObjectCollection( V ) then
      zero:= LieObject( zero );
    fi;
    return zero;
    end );

##################################################################
# For general A-module.
# As mentioned above, for the case without any restriction, we have to record A by hand. This is not well functioned. Sometimes, a sublist of the generators will be used to construct a new space, and we don't have a general way to determine whether we should use the nice basis.
# For TwistedGroupCliffordAlgebraElement, we read A from its fam!.fieldInfo.

InstallMethod( OriginalFreeModule, "for a FreeLeftModule with GeneratorsOfLeftModule", [ IsFreeLeftModule and HasGeneratorsOfLeftModule ], 
    function(V)
        local A;

        A := ActingAlgebraOfFreeModule(V);

        return FreeLeftModule(A, GeneratorsOfLeftModule(V));
    end 
);

# This nice basis works for a space over an algebra A.
InstallHandlingByNiceBasis( "IsSpaceOfAlgebraElements", rec( 
    detect := function( R, gens, V, zero )
        local fam, A;

        if IsTwistedGroupAlgebraElementCollection(gens) or IsTwistedGroupCliffordAlgebraElementCollection(gens) then
            if IsBound(gens[1]) then
                fam := FamilyObj(gens[1]);
                if IsBound(fam!.fieldInfo) and not ( fam!.fieldInfo.starAction = IdFunc ) and not ( R =  fam!.fieldInfo.D) and R = LeftActingDomain(fam!.fieldInfo.D)  then
                    A := fam!.fieldInfo.D;
                    SetActingAlgebraOfFreeModule(V, A);

                    return true;
                fi;
            fi;
        fi;

        return false;
    end,
    NiceFreeLeftModuleInfo := function(V)
        return rec( );
    end,
    NiceVector := function(V, x)
        local A, dimA, basisA, basisV, basisV_A, x_V, nicevec;

        A := ActingAlgebraOfFreeModule(V);
        dimA := Dimension(A);
        basisA := Basis(A);
        basisV := Basis(OriginalFreeModule(V));
        x_V := Coefficients(basisV, x);
        if x_V = fail then
            return fail;
        fi;
        nicevec := Concatenation( List(x_V, v -> Coefficients(basisA, v)) );

        return nicevec;
    end,
    UglyVector := function(V, x)
        local A, dimA, basisA, uglyvec_V, uglyvec;

        A := ActingAlgebraOfFreeModule(V);
        dimA := Dimension(A);
        basisA := Basis(A);
        uglyvec_V := List( [1..Length(x)/dimA], i -> LinearCombination( basisA, x{[ (i-1)*dimA + 1 .. i*dimA ]} ) );
        uglyvec := LinearCombination(Basis(OriginalFreeModule(V)), uglyvec_V);

        return uglyvec;
    end)
);

# AsVectorSpaceOverGroundField( M )
# The input should be a space over an algebra A. It returns a vector space over the field F.
InstallMethod( AsVectorSpaceOverGroundField, "for a IsRowModule", [ IsFreeLeftModule ],
    function(M)
        local A, F, dimA, basisA, basisV, V, triple;

        A := LeftActingDomain(M);
        F := LeftActingDomain(A);
        dimA := Dimension(A);
        basisA := BasisVectors(Basis(A));
        basisV := Concatenation(List(Basis(M), function(x)
                local v, list, b;

                list := [];
                for v in basisA do
                    Add(list, v * x);
                od;

                return list;            
            end 
        ));

        V := VectorSpace(F, basisV);
        SetActingAlgebraOfFreeModule(V, A);
        SetOriginalFreeModule(V, M);
        # This a routine to reset all filters corresponding to the nice basis. In the creation of a vector space, nice basis has been checked.
        for triple in NiceBasisFiltersInfo do
            ResetFilterObj(V, triple[1]);
        od;
        # We set the correct filter. But we can also use 
        # ResetFilterObj(V, IsHandledByNiceBasis);
        # CheckForHandlingByNiceBasis( F, GeneratorsOfVectorSpace(V), V, false );
        # to check it again.
        SetFilterObj(V, IsSpaceOfAlgebraElementsRowModule);

        return V;
    end 
);

######################################################################
# for RowSpace and MatrixSpace
# In this case, when A is the RealDivisionAlgebra, we can detect it from its elements by fam!.whichRealDivisionAlgebra.

# This nice basis works for RowModule over an algebra A.
InstallHandlingByNiceBasis( "IsSpaceOfAlgebraElementsRowModule", rec( 
    detect := function( R, gens, V, zero )
        local fam, D;

        if IsRealDivisionAlgebraElementCollColl(gens) then
            if IsBound(gens[1][1]) then
                fam := FamilyObj(gens[1, 1]);
                if IsBound(fam!.whichRealDivisionAlgebra) then
                    D := RealDivisionAlgebra(fam!.whichRealDivisionAlgebra);
                    if ForAll(gens, x -> ForAll(x, y -> y in D)) and LeftActingDomain(D) = R then
                        SetActingAlgebraOfFreeModule(V, D);
                        return true;
                    fi;
                fi;
            fi;
        fi;

        if IsRealZ2NGradedDivisionAlgebraElementCollColl(gens) then
            if IsBound(gens[1][1]) then
                fam := FamilyObj(gens[1, 1]);
                if IsBound(fam!.whichRealZ2NGradedDivisionAlgebra) then
                    D := RealZ2NDivisionAlgebra(fam!.whichRealZ2NGradedDivisionAlgebra[1], fam!.whichRealZ2NGradedDivisionAlgebra[2], fam!.whichRealZ2NGradedDivisionAlgebra[3]);
                    if ForAll(gens, x -> ForAll(x, y -> y in D)) and LeftActingDomain(D) = R then
                        SetActingAlgebraOfFreeModule(V, D);
                        return true;
                    fi;
                fi;
            fi;
        fi;

        return false;
    end,
    NiceFreeLeftModuleInfo := function(V)
        return rec( );
    end,
    NiceVector := function(V, x)
        local A, dimA, basisA, nicevec;

        A := ActingAlgebraOfFreeModule(V);
        dimA := Dimension(A);
        basisA := Basis(A);
        nicevec := Concatenation( List(x, v -> Coefficients(basisA, v)) );

        return nicevec;
    end,
    UglyVector := function(V, x)
        local A, dimA, basisA, uglyvec;

        A := ActingAlgebraOfFreeModule(V);
        dimA := Dimension(A);
        basisA := Basis(A);
        uglyvec := List( [1..Length(x)/dimA], i -> LinearCombination( basisA, x{[ (i-1)*dimA + 1 .. i*dimA ]} ) );

        return uglyvec;
    end)
);

# AsVectorSpaceOverGroundField( M )
# The input should be a RowModule over an algebra A. It returns a vector space over the field F.
InstallMethod( AsVectorSpaceOverGroundField, "for a IsRowModule", [ IsRowModule and IsFreeLeftModule ],
    function(M)
        local A, F, dimA, basisA, dimM, basisV, V, triple;

        A := LeftActingDomain(M);
        F := LeftActingDomain(A);
        dimA := Dimension(A);
        basisA := BasisVectors(Basis(A));
        dimM := Dimension(M);
        basisV := Concatenation(List([1..dimM], function(i)
                local v, list, b;

                list := [];
                for v in basisA do
                    b := List([1..dimM], x -> Zero(A));
                    b[i] := v;
                    Add(list, b);
                od;

                return list;            
            end 
        ));

        V := VectorSpace(F, basisV);
        SetActingAlgebraOfFreeModule(V, A);
        # This a routine to reset all filters corresponding to the nice basis. In the creation of a vector space, nice basis has been checked.
        for triple in NiceBasisFiltersInfo do
            ResetFilterObj(V, triple[1]);
        od;
        # We set the correct filter. But we can also use 
        # ResetFilterObj(V, IsHandledByNiceBasis);
        # CheckForHandlingByNiceBasis( F, GeneratorsOfVectorSpace(V), V, false );
        # to check it again.
        SetFilterObj(V, IsSpaceOfAlgebraElementsRowModule);

        # The default method for RowModule will return a zero vector over LeftActingDomain.
        SetZero(V, Zero(M));

        return V;
    end 
);

# This nice basis works for MatrixModule over an algebra A.
InstallHandlingByNiceBasis( "IsSpaceOfAlgebraElementsMatrixModule", rec( 
    detect := function( R, gens, V, zero )
        local fam, D;

        if IsRealDivisionAlgebraElementCollCollColl(gens) then
            if IsBound(gens[1][1][1]) then
                fam := FamilyObj(gens[1][1][1]);
                if IsBound(fam!.whichRealDivisionAlgebra) then
                    D := RealDivisionAlgebra(fam!.whichRealDivisionAlgebra);
                    if ForAll( gens, x -> ForAll( x, y -> ForAll(y, z -> z in D) ) ) and LeftActingDomain(D) = R then
                        SetActingAlgebraOfFreeModule(V, D);

                        return true;
                    fi;
                fi;
            fi;
        fi;

        if IsRealZ2NGradedDivisionAlgebraElementCollCollColl(gens) then
            if IsBound(gens[1][1][1]) then
                fam := FamilyObj(gens[1][1][1]);
                if IsBound(fam!.whichRealZ2NGradedDivisionAlgebra) then
                    D := RealZ2NDivisionAlgebra(fam!.whichRealZ2NGradedDivisionAlgebra[1], fam!.whichRealZ2NGradedDivisionAlgebra[2], fam!.whichRealZ2NGradedDivisionAlgebra[3]);
                    if ForAll( gens, x -> ForAll( x, y -> ForAll(y, z -> z in D) ) ) and LeftActingDomain(D) = R then
                        SetActingAlgebraOfFreeModule(V, D);
                        
                        return true;
                    fi;
                fi;
            fi;
        fi;

        return false;
    end,
    NiceFreeLeftModuleInfo := function(V)
        return rec( );
    end,
    NiceVector := function(V, x)
        local A, dimA, basisA, nicevec;

        A := ActingAlgebraOfFreeModule(V);
        dimA := Dimension(A);
        basisA := Basis(A);
        # The matrix [[a11, a12], [a21, a22]] becomes [[a111, a112,..., a121, a121,...], [a211, a212..., a221, a222,...]]
        nicevec := List(x, 
            y -> Concatenation( List( y, v -> Coefficients(basisA, v) ) ) 
        );

        return nicevec;
    end,
    UglyVector := function(V, x)
        local A, dimA, basisA, uglyvec;

        A := ActingAlgebraOfFreeModule(V);
        dimA := Dimension(A);
        basisA := Basis(A);
        uglyvec := List( x, 
            y -> List( [1..Length(y)/dimA], i -> LinearCombination( basisA, y{[ (i-1)*dimA + 1 .. i*dimA ]} ) )
        );
        return uglyvec;
    end)
);

# AsVectorSpaceOverGroundField( M )
# The input should be a MatrixModule over an algebra A. It returns a vector space over the field F.
InstallMethod( AsVectorSpaceOverGroundField, "for a IsMatrixModule", [ IsMatrixModule and IsFreeLeftModule ],
    function(M)
        local A, F, dimA, basisA, dimM, basisV, i, j, k, b, V, triple;

        A := LeftActingDomain(M);
        F := LeftActingDomain(A);
        dimA := Dimension(A);
        basisA := BasisVectors(Basis(A));
        dimM := DimensionOfVectors(M);
        basisV := [];
        for i in [1..dimM[1]] do
            for j in [1..dimM[2]] do
                for k in basisA do
                    b := List( [1..dimM[1]], 
                        x -> List( [1..dimM[2]], y -> Zero(A) )
                    );
                    b[i, j] := k;
                    Add(basisV, b);
                od;
            od;
        od;

        V := VectorSpace(F, basisV);
        SetActingAlgebraOfFreeModule(V, A);
        # This a routine to reset all filters corresponding to the nice basis. In the creation of a vector space, nice basis has been checked.
        for triple in NiceBasisFiltersInfo do
            ResetFilterObj(V, triple[1]);
        od;
        # We set the correct filter. But we can also use 
        # ResetFilterObj(V, IsHandledByNiceBasis);
        # CheckForHandlingByNiceBasis( F, GeneratorsOfVectorSpace(V), V, false );
        # to check it again.
        SetFilterObj(V, IsSpaceOfAlgebraElementsMatrixModule);

        # The default method for matrix module will return a zero matrix over LeftActingDomain.
        SetZero(V, Zero(M));

        return V;
    end 
);

#######################################################################
# direct product of vector spaces
# Not used. There is a bug here, I don't know how to set basis.

InstallMethod( DirectProductOfVectorSpaces, "for a list", [ IsList ],
    function(list)
        local zeros, tup, first, i, V, gens, x, new, D;

        zeros := List( list, Zero );
        tup := [];
        first := [1];
        for i in [1..Length( list )] do
            V := list[i];
            gens := GeneratorsOfVectorSpace( V );
            for x in gens do
                new := ShallowCopy( zeros );
                new[i] := x;
                new := DirectProductElement( new );
                Add( tup, new );
            od;
            Add( first, Length( tup )+1 );
        od;

        D := VectorSpace(LeftActingDomain(list[1]), tup);
        #SetBasis(D, BasisNC( D, tup ));
        SetFilterObj(D, IsDirectProductVectorSpace);
        SetDirectProductInfo( D, rec( vectorspaces := list,
                                    first  := first,
                                    embeddings := [],
                                    projections := [] ) );

        return D;
    end 
);

InstallMethod( Embedding, "for a direct product vector space and a positive integer",
    [ IsDirectProductVectorSpace, IsPosInt ],
    function(D, i)
        local info, V, imgs, hom, gens;

        # check
        info := DirectProductInfo( D );
        if IsBound( info.embeddings[i] ) then
            return info.embeddings[i];
        fi;

        info.zerolist := List(info.vectorspaces, Zero);
        # compute embedding
        V := info.vectorspaces[i];
        gens := GeneratorsOfVectorSpace( V );
        imgs := GeneratorsOfVectorSpace( D ){[info.first[i] .. info.first[i+1]-1]};
        
        hom  := LeftModuleHomomorphismByImagesNC( V, D, gens, imgs );
        SetIsInjective( hom, true );

        # store information
        info.embeddings[i] := hom;

        return hom;
    end 
);

InstallMethod( Projection, "for a direct product vector space and a positive integer",
    [ IsDirectProductVectorSpace, IsPosInt ],
    function( D, i )
    local info, V, imgs, hom, N, gens;

    # check
    info := DirectProductInfo( D );
    if IsBound( info.projections[i] ) then
        return info.projections[i];
    fi;

    # compute projection
    V    := info.vectorspaces[i];
    gens := GeneratorsOfVectorSpace( D );
    imgs := Concatenation(
               List( [1..info.first[i]-1], x -> Zero( V ) ),
               GeneratorsOfVectorSpace( V ),
               List( [info.first[i+1]..Length(gens)], x -> Zero( V )));

    hom := LeftModuleHomomorphismByImagesNC( D, V, gens, imgs );
    N := SubspaceNC( D, gens{Concatenation( [1..info.first[i]-1],
                           [info.first[i+1]..Length(gens)])});
    SetIsSurjective( hom, true );
    KernelOfAdditiveGeneralMapping( hom, N );

    # store information
    info.projections[i] := hom;
    return hom;
end );