# LeftTwistedGroupAlgebraModule( A, op, V )
# op is a function with input a group element g and a vector v in V. It returns the action of g on v.
InstallMethod( LeftTwistedGroupAlgebraModule, "for a twisted group algebra, an acting function and a vector space", [ IsTwistedGroupAlgebra, IsFunction, IsVectorSpace ], 
    function(A, op, V)
        local op_alg, G, M;

        G := UnderlyingGroup(A);

        op_alg := function(a, v)
            local ea, elms, coeffs, i, res;

            ea := ExtRepOfObj(a);
            elms := List( [1,3..Length(ea)-1],
                function(x)
                    if ea[x] = [] then
                        return One(G);
                    else
                        return ea[x][1];
                    fi;
                end 
            );
            coeffs := List( [1,3..Length(ea)-1], x -> ea[x+1] );

            res := Zero(V);
            for i in [1..Length(elms)] do
                res := res + coeffs[i] * op(elms[i], v);
            od;

            return res;
        end;

        M := LeftAlgebraModule( A, op_alg, V );
        SetFilterObj(M, IsLeftTwistedGroupAlgebraModule);
        Basis(M);

        return M;
    end 
);

# LeftTwistedGroupAlgebraModule( A, gens, imags )
# A is a twisted group algebra, gens is a list of group elements, imags is a list of matrix of images of gens.
InstallMethod( LeftTwistedGroupAlgebraModule, "for a twisted group algebra, generators of group and image of gens in matrix algebra", [ IsTwistedGroupAlgebra, IsList, IsList ], 
    function(A, gens, imags)
        local fam, F, B, f, M;

        fam := FamilyObj(Representative(A));

        F := LeftActingDomain(A);
        B := MatrixAlgebra(F, Length(imags[1]));
        gens := List( [1..Length(gens)], x -> ObjByExtRep( fam, [[gens[x]], fam!.oneCoefficient] ) );
        gens := List([1..Length(gens)], x -> ConvertToNormalFormMonomialElement(gens[x]));
        f := AlgebraWithOneHomomorphismByImages( A, B, gens, imags );

        M := LeftModuleByHomomorphismToMatAlg(A, f);
        SetFilterObj(M, IsLeftTwistedGroupAlgebraModule);
        Basis(M);

        return M;
    end 
);

InstallMethod( LeftTwistedGroupAlgebraModuleNC, "for a twisted group algebra, generators of group and image of gens in matrix algebra", [ IsTwistedGroupAlgebra, IsList, IsList ], 
    function(A, gens, imags)
        local fam, F, B, f, M;

        fam := FamilyObj(Representative(A));

        F := LeftActingDomain(A);
        B := MatrixAlgebra(F, Length(imags[1]));
        gens := List( [1..Length(gens)], x -> ObjByExtRep( fam, [[gens[x]], fam!.oneCoefficient] ) );
        gens := List([1..Length(gens)], x -> ConvertToNormalFormMonomialElement(gens[x]));
        f := AlgebraWithOneHomomorphismByImagesNC( A, B, gens, imags );

        M := LeftModuleByHomomorphismToMatAlg(A, f);
        SetFilterObj(M, IsLeftTwistedGroupAlgebraModule);
        Basis(M);

        return M;
    end 
);

# LeftGroupAlgebraModule( F, G, gens, imags )
# F is a field, G is a group, gens is a list of group elements, imags is a list of matrix of images of gens.
InstallMethod( LeftGroupAlgebraModule, "for a field, a group, generators of group and image of gens in matrix algebra", [ IsField, IsGroup, IsList, IsList ], 
    function(F, G, gens, imags)
        local A;

        A := GroupAlgebra(F, G);

        return LeftTwistedGroupAlgebraModule(A, gens, imags);
    end 
);

InstallMethod( LeftGroupAlgebraModuleNC, "for a field, a group, generators of group and image of gens in matrix algebra", [ IsField, IsGroup, IsList, IsList ], 
    function(F, G, gens, imags)
        local A;

        A := GroupAlgebra(F, G);

        return LeftTwistedGroupAlgebraModuleNC(A, gens, imags);
    end 
);

# TrivialGroupAlgebraModule( A, d )
# A must be a group algebra with trivial grading.
InstallMethod( LeftTrivialGroupAlgebraModule, "for a group algebra and an integer", [ IsTwistedGroupAlgebra, IsInt ],
    function(A, d)
        local F, func, gens, V;

        F := LeftActingDomain(A);

        func := function(g, v) 
            return v;
        end;

        if d = 0 then
            V := VectorSpace(RealCyclotomics, [[0]]);
        else
            gens := IdentityMat(d, F);
            V := VectorSpace(F, gens);
        fi;
        V := LeftTwistedGroupAlgebraModule(A, func, V);

        SetOrthogonalBasis(V, Basis(V));
        SetSignatureOfMetric(V, [0, Dimension(V)]);

        return V;
    end 
);

# TrivialGroupAlgebraModule( F, G, d )
InstallMethod( LeftTrivialGroupAlgebraModule, "for a field, a group and an integer", [ IsField, IsGroup, IsInt ],
    function(F, G, d)
        local A;

        A := GroupAlgebra(F, G);

        return LeftTrivialGroupAlgebraModule(A, d);
    end 
);

# Determinant( M )
# A group homomorphism G -> Z2 given by the determinant of a representation.
InstallMethod( Determinant, "for a LeftTwistedGroupAlgebraModule", [ IsLeftTwistedGroupAlgebraModule and HasOrthogonalBasis ], 
    function(M)
        local f, A, G, fam;

        A := LeftActingAlgebra(M);
        fam:= FamilyObj( Representative(A) );
        G := UnderlyingGroup(A);

        if Dimension(M) = 0 then
            f := function(g)
                return One(GroupOfZ2N(1));
            end;
        else
            f := function(g)
                local a, m;

                if g = One(G) then
                    a := ObjByExtRep(fam, [[], fam!.oneCoefficient]);
                else
                    a := ObjByExtRep(fam, [[g], fam!.oneCoefficient]);
                fi;
                m := MatrixOfAction(OrthogonalBasis(M), a);
                m := Determinant(m);

                if m = 1 then
                    return One(GroupOfZ2N(1));
                elif m = -1 then
                    if not ( GeneratorsOfGroup(GroupOfZ2N(1))[1] = One(GroupOfZ2N(1)) ) then
                        return GeneratorsOfGroup(GroupOfZ2N(1))[1];
                    else
                        return GeneratorsOfGroup(GroupOfZ2N(1))[2];
                    fi;
                fi;
            end;
        fi;

        return GroupHomomorphismByFunction(G, GroupOfZ2N(1), f);
    end 
);

# SubalgebraBySubgroup( V, H )
# H is a subgroup of the underlying group of ActingAlgebra(V).
# It returns the LeftTwistedGroupAlgebraModule with the action of subalgebra defined by H.
InstallMethod( SubalgebraBySubgroup, "for a LeftTwistedGroupAlgebraModule and a subgroup", [ IsLeftTwistedGroupAlgebraModule, IsGroup ], 
    function(V, H)
        local CG, CH, op, W;

        CG := ActingAlgebra(V);
        CH := SubalgebraBySubgroup(CG, H);
        op := function(g, v)
            local a, fam_V, v_in_V, rst_in_V, rst;

            a := TwistedGroupAlgebraElement(CG, g);
            fam_V := FamilyObj(Zero(V));
            v_in_V := ObjByExtRep(fam_V, v);
            rst_in_V := a ^ v_in_V;
            # rst in underlying left module of V.
            rst := ExtRepOfObj(rst_in_V);

            return rst;
        end;
        W := LeftTwistedGroupAlgebraModule( CH, op, UnderlyingLeftModule(V) );;

        return W;
    end 
);

# StabilizerOfVector( V, v )
# It returns the stabilizer group of v.
InstallMethod( StabilizerOfVector, "for a LeftTwistedGroupAlgebraModule and a vector", 
    [ IsLeftTwistedGroupAlgebraModule, IsVector ],
    function(V, v)
        local RG, G, custom_action;

        RG := ActingAlgebra(V);
        G := UnderlyingGroup(RG); 

        # The group action in GAP is from right.
        custom_action := function(vec, g)
            local a;

            a := TwistedGroupAlgebraElement(RG, g^-1);
            
            return a^vec; 
        end;

        return Stabilizer(G, v, custom_action);
    end 
);


# RealSpaceModule( A )
# It return a new module with g \cdot v = (-1)^s(g)gv.
InstallMethod( RealSpaceModule, "for a TwistedGroupCliffordAlgebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        # The algebra module gap makes a further objectification on the elements in its underlying module. So v in the algebra module is not in the underlying module.
        # The algebra action is given by a^v, a in algebra, v in module. The action is not defined on the underlying module, so you need to transform it into the original module.
        # ExtRepOfObj and ObjByExtRep can be used to transform between them.
        # ObjByExtRep(fam, v), fam is obtained by FamilyObj(v) for v in underlying module.
        # LeftTwistedGroupAlgebraModule( A, op, V )
        # op is a function with input a group element g and a vector v in the underlying module. It returns the action of g on v which also should be an element in the underlying module.
        local V, V_underlying, RG, s, W, op, fam, obasisV, obasisW;

        V := SymmetryInfo(A).V;
        V_underlying := UnderlyingLeftModule(V);
        RG := ActingAlgebra(V);
        # s is a group homomorphism that takes values in a group of size 2, you should use g = One(Range(s)). 
        s := SymmetryInfo(A).s;
        
        # Get the family of the algebra module elements to reconstruct them from the underlying module
        fam := FamilyObj(Representative(V));

        op := function(g, v)
            local a, v_alg, act_alg, act;
            
            # Embed the group element g into the acting group algebra RG
            a := TwistedGroupAlgebraElement(RG, g);
            
            # Transform the underlying module vector v into the algebra module vector
            v_alg := ObjByExtRep(fam, v);
            
            # Apply the algebra action as specified
            act_alg := a^v_alg;
            
            # Transform the result back to the underlying module
            act := ExtRepOfObj(act_alg);
            
            # Apply the sign (-1)^s(g)
            if ImageElm(s, g) = One(Range(s)) then
                return act;
            else
                return -act;
            fi;
        end;

        W := LeftTwistedGroupAlgebraModule( RG, op, V_underlying );
        SetFilterObj(W, IsLeftTwistedGroupAlgebraModule);
        obasisV := OrthogonalBasis(V);
        obasisW := List( obasisV,
            function(v)
                local ev, w;

                ev := ExtRepOfObj(v);
                w := ObjByExtRep(FamilyObj(Zero(W)), ev);

                return w;
            end 
        );
        SetOrthogonalBasis(W, Basis(W, obasisW));
        SetSignatureOfMetric(W, [0, Dimension(W)]);
        
        return W;
    end 
);

InstallMethod( SubAlgebraModule, 
    "for a IsLeftTwistedGroupAlgebraModule and a IsAlgebraModuleElementCollection", 
    [ IsFreeLeftModule and IsLeftTwistedGroupAlgebraModule, IsAlgebraModuleElementCollection ], 
    function(M, gens)
        local N;

        N := _SubAlgebraModuleHelper(M, gens);
        SetFilterObj(N, IsLeftTwistedGroupAlgebraModule);

        return N;
    end                             
);
