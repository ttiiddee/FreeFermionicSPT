##########################################################
# TenfoldSymmetryInfo

# TODO: Now theta only support sign representation. Generalize it to general representation.

# TenfoldSymmetryInfo( Gcry, list, spin, theta )
# It returns a record of SymmetryInfo.
# Gcry is a CrystallinePointGroup.
# list = [T, C, P] C and T = -1, 0 or 1, P = 0, 1.
# spin = 0 or 1, where 0 is for spinless fermions and 1 is for spin-1/2 fermions.
# theta is a 1-dimensional Gcry-representation. The image takes values in a 1-dimension matrix group.  
InstallMethod( TenfoldSymmetryInfo, "for a CrystallinePointGroup, a list, a Int and a GroupHomomorphism", [ IsCrystallinePointGroup, IsList, IsInt, IsGroupHomomorphism ], 
    function( Gcry, list, spin, theta )
        # G is the total symmetry, we need to product it with Z2.
        # When one of the T and C is not 0, we only need to consider T and C. If both are 0, we need to consider P. Notice that P = CT.
        # s is the group homomorphism of antilienar elements.
        # T and C are antilinear, P is not.
        # h is the group homomorphism of antisymmetries.
        # C is antisymmetry, T is not, so P is also anti.
        # V is a module of the group algebra.
        # T and C acts as reflection on all axis. P acts trivially.

        # omega is determined by spin and theta.
        # The elements have the form of (gcry, g1,...). The cocycle of gcry is determined by spin = 0 or 1. g1,g2,... are T C P, it is determined square of T C, equal to 1 or -1. But P^2 is always 1.
        # The commutation relation is trivial unless theta is nontirival.
        # The commutation relation between C and gcry has an extra phase given by theta(g).
        # omega is a StandardGCochain.    
        # StandardGCochainCached( G, s, func, m, A )
        # G is a group, s is a group homomorphism from G to Z2, func is a function of cochain, m is the degree, A is the coefficient additive group.

        local get_G, G, get_s, s, get_h, h, get_V, V, get_omega, omega, symmetryinfo;

        get_G := function(Gcry, list)
            local Z2, rst;

            Z2 := GroupOfZ2N(1);

            if list[1] = 0 and list[2] = 0 then
                if list[3] = 0 then
                    rst := Gcry;
                elif list[3] = 1 then
                    rst := DirectProduct(Gcry, Z2);
                else
                    Error( "TenfoldSymmetryInfo: Invalid input: P should be 0 or 1." );
                fi;
            elif list[1] <> 0 and list[2] <> 0 then
                rst := DirectProduct(Gcry, Z2, Z2);
            elif list[1] <> 0 or list[2] <> 0 then
                rst := DirectProduct(Gcry, Z2);
            fi; 

            return rst;         
        end;
        G := get_G(Gcry, list);

        get_s := function(G, list)
            local Z2, func, rst;

            Z2 := GroupOfZ2N(1);
            func := function(g)
                local T, C;

                if list[1] = 0 then
                    T := One(Z2);
                    if list[2] = 0 then
                        C := One(Z2);
                    else
                        C := Projection(G, 2)(g);
                    fi;
                else
                    T := Projection(G, 2)(g);
                    if list[2] = 0 then
                        C := One(Z2);
                    else
                        C := Projection(G, 3)(g);
                    fi;
                fi;

                return T * C;
            end;
            rst := GroupHomomorphismByFunction(G, Z2, func);

            return rst;
        end;
        s := get_s(G, list);

        get_h := function(G, list)
            local Z2, func, rst;

            Z2 := GroupOfZ2N(1);
            func := function(g)
                if list[1] = 0 and list[2] = 0 then
                    if list[3] = 0 then
                        return One(Z2);
                    else
                        return Projection(G, 2)(g); # P is anti
                    fi;
                elif list[1] = 0 then
                    return Projection(G, 2)(g); # C is anti
                elif list[2] = 0 then
                    return One(Z2); # T is not anti
                else
                    return Projection(G, 3)(g); # C is anti
                fi;
            end;
            rst := GroupHomomorphismByFunction(G, Z2, func);

            return rst;
        end;
        h := get_h(G, list);

        get_V := function(G, list)
            # The algebra module gap makes a further objectification on the elements in its underlying module. So v in the algebra module is not in the underlying module.
            # The algebra action is given by a^v, a in algebra, v in module.
            # ExtRepOfObj and ObjByExtRep can be used to transform between them.
            # ObjByExtRep(fam, v), fam is obtained by FamilyObj(v) for v in underlying module.
            # LeftTwistedGroupAlgebraModule( A, op, V )
            # op is a function with input a group element g and a vector v in V. It returns the action of g on v.
            local Gcry, Vcry, d, RG, op, rst, b_rst, V_underlying;

            if HasDirectProductInfo(G) then
                Gcry := DirectProductInfo(G).groups[1];
            else
                Gcry := G;
            fi;
            Vcry := CanonicalModule(Gcry);
            d := Dimension(Vcry);

            RG := GroupAlgebra(RealCyclotomics, G); 
            op := function(g, v)
                # T and C acts as reflection on all axis. P acts trivially.
                # You need to use TwistedGroupAlgebraElement(A, g) to get an algebra element in the ActingAlgebra(Vcry)
                # You need to transform v into an element in Vcry, and then transform it back into underlying module.
                local gcry, T_val, C_val, sign, v_cry, v_cry_acted;
                
                if list[1] = 0 and list[2] = 0 then
                    if list[3] = 0 then
                        gcry := g;
                    else
                        gcry := Projection(G, 1)(g);
                    fi;
                    sign := 1;
                elif list[1] = 0 then
                    gcry := Projection(G, 1)(g);
                    C_val := Projection(G, 2)(g);
                    if C_val = One(GroupOfZ2N(1)) then sign := 1; else sign := -1; fi;
                elif list[2] = 0 then
                    gcry := Projection(G, 1)(g);
                    T_val := Projection(G, 2)(g);
                    if T_val = One(GroupOfZ2N(1)) then sign := 1; else sign := -1; fi;
                else
                    gcry := Projection(G, 1)(g);
                    T_val := Projection(G, 2)(g);
                    C_val := Projection(G, 3)(g);
                    if T_val * C_val = One(GroupOfZ2N(1)) then sign := 1; else sign := -1; fi;
                fi;

                v_cry := ObjByExtRep(FamilyObj(Basis(Vcry)[1]), v);
                v_cry_acted := sign * (TwistedGroupAlgebraElement(ActingAlgebra(Vcry), gcry) ^ v_cry);
                return ExtRepOfObj(v_cry_acted);
            end;
            V_underlying := UnderlyingLeftModule(Vcry);

            rst := LeftTwistedGroupAlgebraModule( RG, op, V_underlying );
            
            SetOrthogonalBasis(rst, Basis(rst));
            SetSignatureOfMetric(rst, [0, Dimension(rst)]);

            return rst;
        end;
        V := get_V(G, list);

        get_omega := function(G, Gcry, list, spin, theta, s)
            local Z2, W, omega_Pin_minus, omega_func, rst;
            
            Z2 := GroupOfZ2N(1);
            
            if spin = 1 then
                W := LeftGroupAlgebraModuleNC(RealCyclotomics, Gcry, GeneratorsOfGroup(Gcry), GeneratorsOfGroup(Gcry));
                SetOrthogonalBasis(W, Basis(W));
                SetSignatureOfMetric(W, [Dimension(W), 0]);
                omega_Pin_minus := Fermionic2CocycleCached(W);
            fi;
            
            omega_func := function(g1, g2)
                local gcry1, gcry2, T1, T2, C1, C2, val;
                
                val := ZmodnZObj(0, 2);
                
                if list[1] = 0 and list[2] = 0 then
                    if list[3] = 0 then
                        gcry1 := g1;
                        gcry2 := g2;
                    else
                        gcry1 := Projection(G, 1)(g1);
                        gcry2 := Projection(G, 1)(g2);
                    fi;
                elif list[1] = 0 then
                    gcry1 := Projection(G, 1)(g1);
                    gcry2 := Projection(G, 1)(g2);
                    C1 := Projection(G, 2)(g1);
                    C2 := Projection(G, 2)(g2);
                elif list[2] = 0 then
                    gcry1 := Projection(G, 1)(g1);
                    gcry2 := Projection(G, 1)(g2);
                    T1 := Projection(G, 2)(g1);
                    T2 := Projection(G, 2)(g2);
                else
                    gcry1 := Projection(G, 1)(g1);
                    gcry2 := Projection(G, 1)(g2);
                    T1 := Projection(G, 2)(g1);
                    T2 := Projection(G, 2)(g2);
                    C1 := Projection(G, 3)(g1);
                    C2 := Projection(G, 3)(g2);
                fi;
                
                # Spin contribution
                if spin = 1 then
                    val := val + omega_Pin_minus(gcry1, gcry2);
                fi;
                
                # T contribution
                if list[1] = -1 then
                    if T1 <> One(Z2) and T2 <> One(Z2) then
                        val := val + ZmodnZObj(1, 2);
                    fi;
                fi;
                
                # C contribution
                if list[2] = -1 then
                    if C1 <> One(Z2) and C2 <> One(Z2) then
                        val := val + ZmodnZObj(1, 2);
                    fi;
                fi;
                
                # Commutation contribution
                if list[2] <> 0 then
                    if C1 <> One(Z2) and theta(gcry2)[1][1] = -1 then
                        val := val + ZmodnZObj(1, 2);
                    fi;
                fi;
                
                return val;
            end;
            
            rst := StandardGCochainCached(G, s, omega_func, 2, ZmodnZ(2));
            return rst;
        end;
        omega := get_omega(G, Gcry, list, spin, theta, s);

        symmetryinfo := rec(G := G, omega := omega, s := s, h := h, V := V);

        return symmetryinfo;
    end 
);

# TenfoldSymmetryInfo( Gcry, list, spin )
# theta is trivial by default.
InstallMethod( TenfoldSymmetryInfo, "for a CrystallinePointGroup, a list, a Int", [ IsCrystallinePointGroup, IsList, IsInt ],
    function( Gcry, list, spin )
        local gens, imgs, mat_group, theta;
        
        # Create a trivial 1-dimensional representation
        gens := GeneratorsOfGroup(Gcry);
        imgs := List(gens, g -> [[1]]);
        mat_group := Group([[1]]);
        
        # GroupHomomorphismByImages is generally more efficient and standard for finitely generated groups in GAP
        theta := GroupHomomorphismByImages(Gcry, mat_group, gens, imgs);
        
        return TenfoldSymmetryInfo( Gcry, list, spin, theta );
    end 
);

# TenfoldSymmetryInfo( Gcry, list, theta )
# spin-1/2 by default.
InstallMethod( TenfoldSymmetryInfo, "for a CrystallinePointGroup, a list, a GroupHomomorphism", [ IsCrystallinePointGroup, IsList, IsGroupHomomorphism ],
    function( Gcry, list, theta )
        local spin;
        
        # Default spin is 1 (spin-1/2 fermions)
        spin := 1;
        
        return TenfoldSymmetryInfo( Gcry, list, spin, theta );
    end 
);

# TenfoldSymmetryInfo( Gcry, list )
# spin-1/2 and trivial theta by default.
InstallMethod( TenfoldSymmetryInfo, "for a CrystallinePointGroup, a list", [ IsCrystallinePointGroup, IsList ],
    function( Gcry, list )
        local spin;
        
        # Default spin is 1 (spin-1/2 fermions)
        spin := 1;
        
        # We can directly call the (Gcry, list, spin) method defined above, 
        # which will automatically handle the default trivial theta.
        return TenfoldSymmetryInfo( Gcry, list, spin );
    end 
);