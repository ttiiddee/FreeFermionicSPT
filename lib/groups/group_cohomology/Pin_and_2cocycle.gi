# VectorToCliffordAlgebraElement( A, v )
# It inputs a vector v, and returns an corresponding vector in twisted group Clifford algebra A. 
InstallMethod( VectorToCliffordAlgebraElement, "for a twisted group Clifford algebra and a vector", [ IsTwistedGroupCliffordAlgebra, IsVector ],
function(A, v)
    local e, gens, one, i;

    # 0 dimensional (V, Q) defines Cl^{0,0}. V -> Cl^{0,0} is the zero space.
    if Length(v) = 0 then
        return Zero(A);
    fi;
    gens := GeneratorsOfCliffordAlgebra(A);
    one := FamilyObj(Representative(A))!.oneCoefficient;

    # Calculate the vector e in the Clifford algebra
    e := v[1] * gens[1];
    for i in [2..Length(gens)] do
        # Cyclotomics act as D := RealDivisionAlgebra(2) for twisted group Clifford algebra with coefficient D.
        e := e + v[i] * gens[i];
    od;

    return e;
end );

# ReflectionMatMink( v, p, q )
# It returns a reflection matrix across the hyperplane orthogonal to the vector `v` in the Minkovski space with signature (p,q). It is a generalization of inner build function in GAP, see ref manual 24.5-10.
# The formula is I - 2/(v,v) * (vv^T) * metric.
InstallMethod( ReflectionMatMink, "for a matrix in cyclotomics", [ IsVector and IsCyclotomicCollection, IsInt, IsInt ],
    function( v, p, q )
        local one, metric, i, m, vT, coeff;

        one := One(v[1]);
        metric := IdentityMat(p+q, one);
        for i in [1..p] do
            metric[i][i] := -one;
        od;

        m := IdentityMat(p+q, one);
        vT := v * metric;
        coeff := -2/(v * metric * v);

        m := m + coeff * List( [1..p+q], i -> List( [1..p+q], j -> v[i] * vT[j] ) );

        return m;
    end 
);

# ReflectionsFromMatrix( m )
# Given a matrix `m` in O(q,p) (p still represents negative generators.), return the list of vectors [v1,v2,...] corresponding to the hyperplanes it reflects across. Let's denote the reflection matrix corresponding to vi by mi. It satisfies that ...*m2*m1*m = id, since mi^2 = id, we have that m = m1*m2*...
InstallMethod( ReflectionsFromMatrix, "for a matrix in cyclotomics", [ IsMatrix and IsCyclotomicCollColl, IsInt, IsInt ],
    function( m, p, q )
        # Algorithm: We start with the first column of the matrix, which is a vector `v`. The reflection that maps `v` to e1=[1,0,...,0] is the reflection along `e1 - v`, so the reflection matrix is given by `h := reflectionMat(e1 - v)`. So `h*m` is a matrix with the first column and row both being e1, since `m` preserves the inner product. Then we can repeat this process for the second column, and so on.
        # If `e1 - v` is "lightlike" i.e. it's length is 0, then we can use `e1 + v` to reflect v to -e1, and then we reflect -e1 back to e1.

        # ReflectionMat(v) returns a reflection matrix across the hyperplane orthogonal to the vector `v`. It is a inner build function in GAP, see ref manual 24.5-10.
        local one, zero, metric, i, e, dim, v, u, h, refl;
        
        one := One(m[1][1]);
        zero := Zero(m[1][1]);
        metric := IdentityMat(p+q, one);
        for i in [1..p] do
            metric[i][i] := -one;
        od;

        refl := [];
        dim := DimensionsMat(m)[1];
        for i in [1..dim] do
            # Get the i-th column of the matrix `m`, which is a vector.
            v := TransposedMat(m)[i];
            # The zero vector in the same dimension and the same type as `m`.
            e := ZeroVector(dim,m); 
            e[i] := one;
            # vector of the reflection.
            u := e - v;
            # When `u` is 0, we don't need to reflect.
            if not ( u = ZeroVector(dim,m) ) then
                if not ( u * metric * u = zero ) then
                    Add(refl, u);
                    # Get the reflection matrix `h` across the hyperplane orthogonal to the vector `u`.
                    h := ReflectionMatMink(u, p, q);
                    # Apply the reflection matrix to the matrix `m`.
                    m := h * m;
                elif not ( e + v = ZeroVector(dim,m) ) then
                    # If e - v is lightlike, we reflect v to -e.
                    u := e + v;
                    Add(refl, u);
                    h := ReflectionMatMink(u, p, q);
                    m := h * m;
                    # Reflect along e.
                    Add(refl, e);
                    h := ReflectionMatMink(u, p, q);
                    m := h * m;
                else
                    # If e + v = 0, v = -e. So we only need to reflect along e.
                    Add(refl, e);
                    h := ReflectionMatMink(u, p, q);
                    m := h * m;
                fi;
            fi;
        od;
        # Check if `m` becomes the identity matrix.
        if m = IdentityMat(dim) then
            return refl;
        else
            Error("The matrix is not identity matrix after reflection: ", m, "\n");
        fi;
    end 
);

# LiftMatrixToCliffordAlgebra( A, m )
# It inputs an orthogonal matrix `m`, and returns a list that consists of lift of m in A and its inverse.
# We use Sqrt here, cyclotomic numbers don't always have Sqrt, but if the matrix is in O(q,p) with entries in cyclotomics, then the lifting should exist, so Sqrt of the Pin norm should exist.
InstallMethod( LiftMatrixToCliffordAlgebra, "for a twisted group Clifford algebra and a vector", [ IsTwistedGroupCliffordAlgebra, IsMatrix ], 
    function(A, m)
        local p, q, l, d, mult, mult_inv, i, pin_norm, rst;

        p := WhichCliffordAlgebra(A)[1];
        q := WhichCliffordAlgebra(A)[2];
        # Dimension of the matrix `m`
        d := DimensionsMat(m)[1];
        # When d is 0, A is Cl^{0, 0}, then O group is just a trivial group, and Pin group is just Z2, so we can always return 1.
        if d = 0 then
            return [One(A),One(A)];
        fi;

        # Calculate the decomposition of m into vectors of reflections.
        l := ReflectionsFromMatrix(m, p, q);

        # Multiplication of vectors in Clifford algebra.    
        mult := One(A);
        for i in [1..Length(l)] do
            mult := mult * VectorToCliffordAlgebraElement(A, l[i]);
        od;
        # We need to normalize the element to make it in Pin gorup. 
        # Calculate the Pin norm.
        mult_inv := One(A);
        for i in [1..Length(l)] do
            mult_inv := VectorToCliffordAlgebraElement(A, l[i]) * mult_inv;
        od;
        if IsEvenInt(Length(l)) then
            pin_norm := mult_inv * mult;
        else
            pin_norm := -mult_inv * mult;
        fi;
        # Take the coefficient.
        pin_norm := ExtRepOfObj(pin_norm)[2];
        if IsRealDivisionAlgebraElement(pin_norm) then
            pin_norm := AsCyclotomic(pin_norm);
        fi;
        # Normalization
        mult := 1/Sqrt(AbsoluteValue(pin_norm)) * mult;
        mult_inv := 1/Sqrt(AbsoluteValue(pin_norm)) * mult_inv;
        if ( IsEvenInt(Length(l)) and pin_norm < 0 ) or ( IsOddInt(Length(l)) and pin_norm>0 ) then
            mult_inv := -mult_inv;
        fi;

        return [mult, mult_inv];
    end 
);

# Fermionic2Cocycle( V )
# V is a group algebra module such that it has OrthogonalBasis and SignatureOfMetric.
InstallMethod( Fermionic2Cocycle, "for an orthogonal group algebra module", [ IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis ],
    function( V )
        # r is a group homomorphism from G to a subgroup H of O(d), it returns a 2-cocycle b:GxG->Z/2Z which is a Mapping. Z2 is a domain of 1 and -1. Notice that construction of mappings need the source and range to be domain.
        local FG, A, omega;

        FG := ActingAlgebra(V);
        A := CliffordAlgebraFromGroupAlgebraModule(V);

        # For any elements gg in GxG, we first get two lists l1 and l2 of vectors of reflections using `ReflectionsFromMatrix` for g1 and g2. And then using `VectorToCliffordAlgebraElement` to get vectors in Cl^{d,0}. Now we get the lifting of si=s(gi) by multiplying these vectors in Cl^{d,0}. Finally, we calculate s(g1)s(g2)s(g1g2)^{-1}.
        if Dimension(V) = 0 then
            omega := function(g1, g2)
                return ZmodnZObj(0, 2);
            end;
        else
            omega := function(g1, g2)
                # Input an element gg in GxG. We get a function f:GxG->Z2 for using MappingByFunction.
                local result, s, g12, s1, s2, s12_inv;

                g12 := g1 * g2;
                
                s1 := LiftGroupElementToCliffordAlgebra(V, g1)[1];
                s2 := LiftGroupElementToCliffordAlgebra(V, g2)[1];
                # The inverse of lifting.
                s12_inv := LiftGroupElementToCliffordAlgebra(V, g12)[2];

                s := s1 * s2 * s12_inv;
                if s = One(A) then
                    return ZmodnZObj(0,2);
                else
                    return ZmodnZObj(1,2);
                fi;
            end;
        fi;

        return StandardGCochain( UnderlyingGroup(FG), omega, 2, 2);
    end 
);

# Fermionic2CocycleCached( V )
# V is a group algebra module such that it has OrthogonalBasis and SignatureOfMetric.
# We make a cache for lifting and cocycle.
InstallMethod( Fermionic2CocycleCached, "for an orthogonal group algebra module", [ IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis ],
    function( V )
        # r is a group homomorphism from G to a subgroup H of O(d), it returns a 2-cocycle b:GxG->Z/2Z which is a Mapping. Z2 is a domain of 1 and -1. Notice that construction of mappings need the source and range to be domain.
        local FG, A, omega;

        FG := ActingAlgebra(V);
        A := CliffordAlgebraFromGroupAlgebraModule(V);

        # For any elements gg in GxG, we first get two lists l1 and l2 of vectors of reflections using `ReflectionsFromMatrix` for g1 and g2. And then using `VectorToCliffordAlgebraElement` to get vectors in Cl^{d,0}. Now we get the lifting of si=s(gi) by multiplying these vectors in Cl^{d,0}. Finally, we calculate s(g1)s(g2)s(g1g2)^{-1}.
        if Dimension(V) = 0 then
            omega := function(g1, g2)
                return ZmodnZObj(0, 2);
            end;
        else
            omega := function(g1, g2)
                # Input an element gg in GxG. We get a function f:GxG->Z2 for using MappingByFunction.
                local result, s, g12, s1, s2, s12_inv;

                g12 := g1 * g2;
                
                s1 := LiftGroupElementToCliffordAlgebra(V, g1)[1];
                s2 := LiftGroupElementToCliffordAlgebra(V, g2)[1];
                # The inverse of lifting.
                s12_inv := LiftGroupElementToCliffordAlgebra(V, g12)[2];

                s := s1 * s2 * s12_inv;
                if s = One(A) then
                    return ZmodnZObj(0,2);
                else
                    return ZmodnZObj(1,2);
                fi;
            end;
        fi;

        return StandardGCochainCached( UnderlyingGroup(FG), omega, 2, 2);
    end 
);

# CliffordAlgebraFromGroupAlgebraModule( V )
# Construct a Clifford algebra from SignatureOfMetrix.
InstallMethod( CliffordAlgebraFromGroupAlgebraModule, "for a module of group algebra", [ IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis ],
    function(V)
        SetLiftGroupElementToCliffordAlgebraCache(V, []);

        return CliffordAlgebra(RealCyclotomics, SignatureOfMetric(V)[1], SignatureOfMetric(V)[2]);
    end 
);

# LiftGroupElementToCliffordAlgebra( V, g )
# It returns the lift of a group elment in the Clifford algebra and its inverse.
InstallMethod( LiftGroupElementToCliffordAlgebra, "for a module of group algebra and a group element", [ IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis, IsMultiplicativeElementWithInverse and IsMultiplicativeElementWithOne ],
    function(V, g)
        local G, fam, one, pos, A, a, s;

        G := UnderlyingGroup(ActingAlgebra(V));
        pos := Position(Elements(G), g);
        if HasLiftGroupElementToCliffordAlgebraCache(V) and IsBound(LiftGroupElementToCliffordAlgebraCache(V)[pos]) then
            return LiftGroupElementToCliffordAlgebraCache(V)[pos];
        fi;

        fam := FamilyObj(Representative(ActingAlgebra(V)));
        one := fam!.oneCoefficient;
        A := CliffordAlgebraFromGroupAlgebraModule(V);
        
        if Dimension(V) = 0 then
            s := [One(A),One(A)];
        else
            a := ObjByExtRep(fam, [[g], one]);
            s := LiftMatrixToCliffordAlgebra(A, MatrixOfAction(OrthogonalBasis(V), a));
        fi;
        LiftGroupElementToCliffordAlgebraCache(V)[pos] := s;

        return s;
    end 
);

# LiftGroupElementToCliffordAlgebra( V, a )
# It returns the lift of a group elment in the Clifford algebra and its inverse.
# The input a is an element in the group algebra.
InstallMethod( LiftGroupElementToCliffordAlgebra, "for a module of group algebra and a group element", [ IsLeftTwistedGroupAlgebraModule and HasSignatureOfMetric and HasOrthogonalBasis, IsTwistedGroupAlgebraElement ],
    function(V, a)
        local G, g;

        G := UnderlyingGroup(ActingAlgebra(V));
        if ExtRepOfObj(a)[1] = [] then
            g := One(G);
        else
            g := ExtRepOfObj(a)[1][1];
        fi;

        return LiftGroupElementToCliffordAlgebra(V, g);
    end 
);