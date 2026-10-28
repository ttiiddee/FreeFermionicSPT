#############################################################
# for Clifford algebra

# Z2WedderburnDecomposition( A )
# It returns [iso], where iso is the algebra homormorphism from A to a graded matrix algebra.
InstallMethod( Z2WedderburnDecomposition, "for a Clifford algebra", [ IsCliffordAlgebra ],
    function(A)
        local F, one, zero, Z2, func_rst_small, contract_H, func_minus3_plus1, func_plus1_minus3, func_minus1_minus1, func_p_equal_5, func_q_equal_5, p, q, get_process, process, apply_func, root_rst, D, iso, iso_inv, gens, imgs, curr_p, curr_q, imgs_pos, imgs_neg, kron, curr_state, i, iso_func, Dmatalg, H, I, J, K, get_complex_iso;

        F := LeftActingDomain(A);
        one := One(F);
        zero := Zero(F);
        Z2 := GroupOfZ2N(1);  
        p := WhichCliffordAlgebra(A)[1];
        q := WhichCliffordAlgebra(A)[2];

        # Use a custom tensor product to combine the associative algebra D with real matrices S into a block algebra.
        kron := function(M, S)
            local r1, c1, r2, c2, res, i, j, k, l, row;
            r1 := Length(M); c1 := Length(M[1]);
            r2 := Length(S); c2 := Length(S[1]);
            res := [];
            for i in [1..r1] do
                for k in [1..r2] do
                    row := [];
                    for j in [1..c1] do
                        for l in [1..c2] do
                            Add(row, M[i][j] * S[k][l]);
                        od;
                    od;
                    Add(res, row);
                od;
            od;
            return res;
        end;

        # For Clifford algebra over complex number.
        if FieldInfo(A).starAction <> IdFunc then
            get_complex_iso := function(A)
                # We want to get an iso:\mathbb{C}l^{p,q} -> M_n(D).
                # D is a RealZ2NDivisionAlgebra.

                # The possible D.
                # C is RealZ2NDivisionAlgebra( 2, [], [] )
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
                # M_n(D) should has a nontrivial matrix grading only when D itself is C, the matrix grading is always first half of the dimension trivial, the second half of the dimension nontrivial.

                # We have \mathbb{C}l^{p,q} \cong \mathbb{C}l^{0,p+q} by e1 \mapsto i * f1
                # CliffordAlgebra(p, q) is \mathbb{C}l^{p,q} 
                # GeneratorsOfCliffordAlgebra is the list [e1,...,ep,f1,...,fq]
                # ei^2 = -1 fi^2 = 1 and they anticommutes with each other.

                # If p + q = 0, then it is just Cl^{0,0} -> M_1(C).
                # If p + q > 0, we need to use \mathbb{C}l^{0,p+q} \cong M_2(\mathbb{C}l^{0,p+q-2}) several times until D is Cl^{0,1} or Cl^{0,2}, i.e. RealZ2NDivisionAlgebra( 2, [], [] ) or RealZ2NDivisionAlgebra( 2, [0], [] ).
                # \mathbb{C}l^{0,p+q} \cong M_2(\mathbb{C}l^{0,p+q-2}) is given by 
                # f_{p+q} \mapsto f_{p+q-2} \otimes sX
                # f_{p+q-1} \mapsto f_{p+q-2} \otimes sY
                # f_{p+q-2} \mapsto f_{p+q-2} \otimes sZ
                # other f_{i} \mapsto f_{i} \otimes I2
                # sX sY sZ are pauli matrices.
                # RealZ2NDivisionAlgebra( 2, [], [] ) and RealZ2NDivisionAlgebra( 2, [0], [] ) cannot be multiplied by complex number directly.
                # We need to use GeneratorsOfD0(D)[1] of above two  algebra to get the imaginary unit, and then construct the pauli matrices, i.e. for a complex number z, AsCyclotomic(RealPart(z)) + AsCyclotomic(ImaginaryPart(z)) * GeneratorsOfD0(D)[1] can be multiplied with elements in these algebras.
                # The last step is to transform \mathbb{C}l^{0,2} to be M_2(C) with a nontrivial matrix grading.
                # SetMatrixGrading such that the matrix grading is always first half of the dimension trivial, the second half of the dimension nontrivial.
                # For \mathbb{C}l^{0,1} the matrix grading is trivial.
                
                # You should get all imgs of the gens, and then use AlgebraWithOneHomomorphismByFunction.
                # use iso_func below as a reference of how to do it.
                # eb is [mono1, coeff1, mono2, coeff2,...]. It represents something like "coeff1 * mono1 + coeff2 * mono2 +..."
                # mono is a list of numbers.
                # The number is from 1 to p+q represents Clifford generators.
                # [] represents unit.
                # coeff_in_CG := ExtRepOfObj(fam_CG, [[], coeff]) is the element in CG.
                # Clifford algebra generators is ExtRepOfObj(fam_CG, [[i], oneCoeff_CG]) i is a number from 1 to p+q.
              local n, build_F, rst, D_alg, F_mats, cI_D, imgs, m_img, idx, dim, Dmatalg, iso_func, iso, gens;

                n := p + q;

                # This closure builds the [D, list_of_matrices] iteratively using the rules
                build_F := function(n_val)
                    local prev, D, cI, I2, sX, sY, sZ, old_imgs, new_imgs, j;
                    
                    if n_val = 0 then
                        D := RealZ2NDivisionAlgebra( 2, [], [] );
                        return [D, []];
                    elif n_val = 1 then
                        D := RealZ2NDivisionAlgebra( 2, [0], [] );
                        return [D, [ [[ GeneratorsOfGrading(D)[1] ]] ] ];
                    elif n_val = 2 then
                        D := RealZ2NDivisionAlgebra( 2, [], [] );
                        cI := GeneratorsOfD0(D)[1];
                        sX := [[Zero(D), One(D)], [One(D), Zero(D)]];
                        sY := [[Zero(D), -cI], [cI, Zero(D)]];
                        return [D, [ sX, sY ] ];
                    else
                        # n_val > 2, reduce by 2 and expand dimension by 2 via Pauli tensor injection
                        prev := build_F(n_val - 2);
                        D := prev[1];
                        old_imgs := prev[2];
                        cI := GeneratorsOfD0(D)[1];
                        
                        I2 := [[One(D), Zero(D)], [Zero(D), One(D)]];
                        sX := [[Zero(D), One(D)], [One(D), Zero(D)]];
                        sY := [[Zero(D), -cI], [cI, Zero(D)]];
                        sZ := [[One(D), Zero(D)], [Zero(D), -One(D)]];
                        
                        new_imgs := [];
                        
                        # other f_{i} |-> f_{i} \otimes I2
                        for j in [1 .. n_val - 3] do
                            Add(new_imgs, kron(old_imgs[j], I2));
                        od;
                        
                        # Specific trailing generator tensor mappings
                        Add(new_imgs, kron(old_imgs[n_val - 2], sZ));
                        Add(new_imgs, kron(old_imgs[n_val - 2], sY));
                        Add(new_imgs, kron(old_imgs[n_val - 2], sX));
                        
                        return [D, new_imgs];
                    fi;
                end;

                rst := build_F(n);
                D_alg := rst[1];
                F_mats := rst[2];

                if n = 0 then
                    # Base extreme case: p = 0, q = 0
                    Dmatalg := AsAlgebraOverGroundField(D_alg^[1, 1]);
                    gens := [ImaginaryUnit(A)];
                    imgs := [[[GeneratorsOfD0(D_alg)[1]]]];
                    iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
                    SetMatrixGrading(Dmatalg, [One(Z2)]);
                    return iso;
                fi;

                cI_D := GeneratorsOfD0(D_alg)[1];
                imgs := [];
                
                # e_k generator mappings: we multiply by the internal imaginary unit to flip characteristic correctly
                for idx in [1 .. p] do
                    m_img := List(F_mats[idx], row -> List(row, x -> cI_D * x));
                    Add(imgs, m_img);
                od;
                
                # f_j generator mappings directly assigned sequentially
                for idx in [1 .. q] do
                    Add(imgs, F_mats[p + idx]);
                od;

                dim := Length(imgs[1]);
                Dmatalg := AsAlgebraOverGroundField(D_alg^[dim, dim]);

                # Provide evaluation rule using mapped matrices 
                iso_func := function(a)
                    local ea, list_terms, i_idx, mono, coeff, list, term, c_r, c_i, coeff_element, coeff_mat;
                    
                    ea := ExtRepOfObj(a);
                    list_terms := [];
                    for i_idx in [1,3..Length(ea)-1] do
                        mono := ea[i_idx];
                        coeff := ea[i_idx+1];
                        list := List(mono, x -> imgs[x]);
                        
                        # Ground acting field may contain complex coefficients, manually convert it to a coefficient matrix representation of D_alg
                        c_r := AsCyclotomic(RealPart(coeff));
                        c_i := AsCyclotomic(ImaginaryPart(coeff));
                        coeff_element := c_r * One(D_alg) + c_i * cI_D;
                        coeff_mat := List([1..dim], r -> List([1..dim], 
                                function(c)
                                    if r=c then 
                                        return coeff_element; 
                                    else 
                                        return Zero(D_alg); 
                                    fi;
                                end 
                            )
                        );
                        
                        Add(list, coeff_mat);
                        term := Product(list);
                        Add(list_terms, term);
                    od;
                    
                    if Length(list_terms) = 0 then
                        return Zero(Dmatalg);
                    fi;
                    
                    return Sum(list_terms) * One(Dmatalg); # Return fully populated M_n(D) object
                end;

                iso := AlgebraWithOneHomomorphismByFunction(A, Dmatalg, iso_func);

                # Grading logic allocation dependent on whether we converged on a standard scalar field.
                if n mod 2 = 0 then
                    SetMatrixGrading(Dmatalg, 
                        List([1..dim], function(k)
                            if k <= dim/2 then
                                return One(Z2);
                            else
                                return Elements(Z2)[2];
                            fi;
                        end)
                    );
                else
                    SetMatrixGrading(Dmatalg, 
                        List([1..dim], k -> One(Z2))
                    );
                fi;

                return iso;
            end;

            iso := get_complex_iso(A);

            return [iso];
        fi;

        H := RealZ2NDivisionAlgebra(3, [], []);
        I := GeneratorsOfD0(H)[1];
        J := GeneratorsOfD0(H)[2];
        K := I * J;

        if not LeftActingDomain(A) = RealCyclotomics then
            TryNextMethod();
        fi;

        # Get the result for small p and q
        func_rst_small := function(p, q)
            local A, D, Dmatalg, gens, imgs, iso, iso_inv, I_H, J_H, K_H;

            A := CliffordAlgebra(RealCyclotomics, p, q);
            if p = 0 and q = 0 then
                D := RealZ2NDivisionAlgebra(1, [], []);
                Dmatalg := AsAlgebraOverGroundField(D^[1, 1]);
                gens := [One(A)];
                imgs := [[[One(D)]]];
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
            elif p = 1 and q = 0 then
                D := RealZ2NDivisionAlgebra(1, [-1], []);
                Dmatalg := AsAlgebraOverGroundField(D^[1, 1]);
                gens := GeneratorsOfCliffordAlgebra(A);
                imgs := GeneratorsOfGrading(D);
                imgs := List(imgs, x -> [[x]]);
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
            elif p = 2 and q = 0 then
                D := RealZ2NDivisionAlgebra(2, [-1], []);
                Dmatalg := AsAlgebraOverGroundField(D^[1, 1]);
                gens := GeneratorsOfCliffordAlgebra(A);
                imgs := [GeneratorsOfGrading(D)[1], GeneratorsOfD0(D)[1]*GeneratorsOfGrading(D)[1]];
                imgs := List(imgs, x -> [[x]]);
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
            elif p = 3 and q = 0 then
                D := RealZ2NDivisionAlgebra(3, [1], []);
                Dmatalg := AsAlgebraOverGroundField(D^[1, 1]);
                gens := GeneratorsOfCliffordAlgebra(A);
                imgs := [GeneratorsOfD0(D)[1]*GeneratorsOfGrading(D)[1], GeneratorsOfD0(D)[2]*GeneratorsOfGrading(D)[1], GeneratorsOfD0(D)[1]*GeneratorsOfD0(D)[2]*GeneratorsOfGrading(D)[1],];
                imgs := List(imgs, x -> [[x]]);
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
            elif p = 0 and q = 1 then
                D := RealZ2NDivisionAlgebra(1, [1], []);
                Dmatalg := AsAlgebraOverGroundField(D^[1, 1]);
                gens := GeneratorsOfCliffordAlgebra(A);
                imgs := GeneratorsOfGrading(D);
                imgs := List(imgs, x -> [[x]]);
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
            elif p = 0 and q = 2 then
                D := RealZ2NDivisionAlgebra(2, [1], []);
                Dmatalg := AsAlgebraOverGroundField(D^[1, 1]);
                gens := GeneratorsOfCliffordAlgebra(A);
                imgs := [GeneratorsOfGrading(D)[1], GeneratorsOfD0(D)[1]*GeneratorsOfGrading(D)[1]];
                imgs := List(imgs, x -> [[x]]);
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
            elif p = 0 and q = 3 then
                D := RealZ2NDivisionAlgebra(3, [-1], []);
                Dmatalg := AsAlgebraOverGroundField(D^[1, 1]);
                gens := GeneratorsOfCliffordAlgebra(A);
                imgs := [GeneratorsOfD0(D)[1]*GeneratorsOfGrading(D)[1], GeneratorsOfD0(D)[2]*GeneratorsOfGrading(D)[1], GeneratorsOfD0(D)[1]*GeneratorsOfD0(D)[2]*GeneratorsOfGrading(D)[1]];
                imgs := List(imgs, x -> [[x]]);
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
                
            # Base cases added extending the table logic
            elif p = 1 and q = 1 then
                D := RealZ2NDivisionAlgebra(1, [], []);
                Dmatalg := AsAlgebraOverGroundField(D^[2, 2]);
                gens := GeneratorsOfCliffordAlgebra(A);
                imgs := [
                    [[Zero(D), One(D)], [-One(D), Zero(D)]],
                    [[Zero(D), One(D)], [One(D), Zero(D)]]
                ];
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
            elif p = 4 and q = 0 then
                D := RealZ2NDivisionAlgebra(3, [], []); # Represent H
                Dmatalg := AsAlgebraOverGroundField(D^[2, 2]);
                gens := GeneratorsOfCliffordAlgebra(A);
                I_H := GeneratorsOfD0(D)[1];
                J_H := GeneratorsOfD0(D)[2];
                K_H := I_H * J_H;
                imgs := [
                    [[Zero(D), I_H], [I_H, Zero(D)]],
                    [[Zero(D), J_H], [J_H, Zero(D)]],
                    [[Zero(D), K_H], [K_H, Zero(D)]],
                    [[Zero(D), One(D)], [-One(D), Zero(D)]]
                ];
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
            elif p = 0 and q = 4 then
                D := RealZ2NDivisionAlgebra(3, [], []); # Represent H
                Dmatalg := AsAlgebraOverGroundField(D^[2, 2]);
                gens := GeneratorsOfCliffordAlgebra(A);
                I_H := GeneratorsOfD0(D)[1];
                J_H := GeneratorsOfD0(D)[2];
                K_H := I_H * J_H;
                imgs := [
                    [[Zero(D), I_H], [-I_H, Zero(D)]],
                    [[Zero(D), J_H], [-J_H, Zero(D)]],
                    [[Zero(D), K_H], [-K_H, Zero(D)]],
                    [[Zero(D), One(D)], [One(D), Zero(D)]]
                ];
                iso := AlgebraWithOneHomomorphismByImagesNC(A, Dmatalg, gens, imgs);
            fi;

            return [iso, D];
        end;

        # Define five inverse evaluation functions; reverse execution reconstructs the matrices under the inverse isomorphisms.
        # neg and pos are lists with length at most to be 3.
        func_minus1_minus1 := function(neg, pos)
            local I2, sX, isY, sZ, neg_new, pos_new, item, new_item, neg_last, pos_last;
        
            # Pauli matrices
            I2 := [[one,zero],[zero,one]]; sX := [[zero,one],[one,zero]]; isY := [[zero,one],[-one,zero]]; sZ := [[one,zero],[zero,-one]];
            neg_new := []; pos_new := [];         
            if Length(neg) > 0 then
                # Process neg (except the last element)
                for item in neg{[1..Length(neg)-1]} do 
                    new_item := ShallowCopy(item);
                    new_item[1] := kron(item[1], I2);
                    Add(neg_new, new_item);
                od;               
                # Process all pos
                for item in pos do 
                    new_item := ShallowCopy(item);
                    new_item[1] := kron(item[1], I2);
                    Add(pos_new, new_item); 
                od;                
                # Process the last element of neg
                neg_last := neg[Length(neg)];               
                new_item := ShallowCopy(neg_last);
                new_item[1] := kron(neg_last[1], sZ);
                Add(neg_new, new_item);               
                new_item := ShallowCopy(neg_last);
                new_item[1] := kron(neg_last[1], sX);
                Add(neg_new, new_item);                
                new_item := ShallowCopy(neg_last);
                new_item[1] := kron(neg_last[1], isY);
                Add(pos_new, new_item);                
            elif Length(pos) > 0 then
                # Process all neg
                for item in neg do 
                    new_item := ShallowCopy(item);
                    new_item[1] := kron(item[1], I2);
                    Add(neg_new, new_item); 
                od;           
                # Process pos (except the last element)
                for item in pos{[1..Length(pos)-1]} do 
                    new_item := ShallowCopy(item);
                    new_item[1] := kron(item[1], I2);
                    Add(pos_new, new_item); 
                od;               
                # Process the last element of pos
                pos_last := pos[Length(pos)];              
                new_item := ShallowCopy(pos_last);
                new_item[1] := kron(pos_last[1], isY);
                Add(neg_new, new_item);               
                new_item := ShallowCopy(pos_last);
                new_item[1] := kron(pos_last[1], sZ);
                Add(pos_new, new_item);                
                new_item := ShallowCopy(pos_last);
                new_item[1] := kron(pos_last[1], sX);
                Add(pos_new, new_item);
            fi;       
            return [neg_new, pos_new];
        end;
        # When there are two H, then contract them to M_4(R).
        contract_H := function(neg, pos)
            local iso, neg_new, pos_new, item, h, h_mat;

            iso := GetHTensorH();
            # Check for two H factors: such elements have the form [matrix, H1, H2], of length 3.
            if (Length(neg) > 0 and Length(neg[1]) = 3) or (Length(pos) > 0 and Length(pos[1]) = 3) then
                neg_new := [];       
                for item in neg do
                    # Extract the H factors in the second and third positions.
                    h := [item[2], item[3]];
                    h_mat := iso( AlgebraTensorElement(Source(iso), h) );              
                    # After contraction, retain only the new matrix in a list of length 1.
                    Add(neg_new, [kron(item[1], h_mat)]);
                od;          
                pos_new := []; 
                for item in pos do
                    # Extract and contract the H factors in the same way.
                    h := [item[2], item[3]];
                    h_mat := iso( AlgebraTensorElement(Source(iso), h) );         
                    # Store the new matrix in a list of length 1.
                    Add(pos_new, [kron(item[1], h_mat)]);
                od;               
                return [neg_new, pos_new];
            else
                # Return unchanged if there are fewer than two H factors or the lists are empty.
                return [neg, pos];
            fi;
        end;
        func_minus3_plus1 := function(neg, pos)
            local neg_new, pos_new, item, new_item, pos_last, rst;

            neg_new := []; 
            # Append the coefficient One(H) to each inner list in neg.
            for item in neg do 
                new_item := ShallowCopy(item);
                Add(new_item, One(H));   # Append to the list.
                Add(neg_new, new_item); 
            od;                   
            pos_new := []; 
            # Iterate over pos, excluding its last element.
            for item in pos{[1..Length(pos)-1]} do 
                new_item := ShallowCopy(item);
                Add(new_item, One(H));
                Add(pos_new, new_item); 
            od;               
            # Split the last element of pos.
            pos_last := pos[Length(pos)];              
            new_item := ShallowCopy(pos_last);
            Add(new_item, I);
            Add(neg_new, new_item);     
            new_item := ShallowCopy(pos_last);
            Add(new_item, J);
            Add(neg_new, new_item);         
            new_item := ShallowCopy(pos_last);
            Add(new_item, K);
            Add(neg_new, new_item);   
            rst := contract_H(neg_new, pos_new);       
            return rst; 
        end;
        func_plus1_minus3 := function(neg, pos)
            local neg_new, pos_new, item, new_item, neg_last, rst;

            neg_new := []; 
            # Iterate over neg, excluding its last element.
            for item in neg{[1..Length(neg)-1]} do 
                new_item := ShallowCopy(item);
                Add(new_item, One(H));
                Add(neg_new, new_item); 
            od;   
            pos_new := [];  
            # Append the coefficient One(H) to each inner list in pos.
            for item in pos do 
                new_item := ShallowCopy(item);
                Add(new_item, One(H));   # Append to the list.
                Add(pos_new, new_item); 
            od;                              
            # Split the last element of neg.
            neg_last := neg[Length(neg)];              
            new_item := ShallowCopy(neg_last);
            Add(new_item, I);
            Add(pos_new, new_item);     
            new_item := ShallowCopy(neg_last);
            Add(new_item, J);
            Add(pos_new, new_item);         
            new_item := ShallowCopy(neg_last);
            Add(new_item, K);
            Add(pos_new, new_item);   
            rst := contract_H(neg_new, pos_new);       
            return rst; 
        end;
        # We directly get the images of Cl^{5,0} in M_2(D), D is the Z2-graded division algebra isomorphic to Cl^{0,3}.
        # The input is the images of Cl^{0,3} in D.
        func_p_equal_5 := function(neg, pos)
            local f1, f2, f3, v, zero, neg_new, pos_new, term;

            # pos := [[ mat1 ], [ mat2 ]]
            f1 := pos[1][1][1, 1];
            f2 := pos[2][1][1, 1];
            f3 := pos[3][1][1, 1];
            v := f1 * f2 * f3;
            zero := f1 - f1;
            neg_new := [];
            # e1
            term := [[v, zero],[zero, -v]];
            Add(neg_new, [term]);
            # e2
            term := [[zero, -v],[-v, zero]];
            Add(neg_new, [term]);
            # e3
            term := [[zero, -f1],[f1, zero]];
            Add(neg_new, [term]);
            # e4
            term := [[zero, -f2],[f2, zero]];
            Add(neg_new, [term]);
            # e5
            term := [[zero, -f3],[f3, zero]];
            Add(neg_new, [term]);
            pos_new := [];

            return [neg_new, pos_new];
        end;
        # We directly get the images of Cl^{0,5} in M_2(D), D is the Z2-graded division algebra isomorphic to Cl^{3,0}.
        # The input is the images of Cl^{3,0} in D.
        func_q_equal_5 := function(neg, pos)
            local e1, e2, e3, v, zero, neg_new, pos_new, term;

            # neg := [[ mat1 ], [ mat2 ]]
            e1 := neg[1][1][1, 1];
            e2 := neg[2][1][1, 1];
            e3 := neg[3][1][1, 1];
            v := e1 * e2 * e3;
            zero := e1 - e1;
            neg_new := [];
            pos_new := [];
            # f1
            term := [[v, zero],[zero, -v]];
            Add(pos_new, [term]);
            # f2
            term := [[zero, -v],[-v, zero]];
            Add(pos_new, [term]);
            # f3
            term := [[zero, -e1],[e1, zero]];
            Add(pos_new, [term]);
            # f4
            term := [[zero, -e2],[e2, zero]];
            Add(pos_new, [term]);
            # f5
            term := [[zero, -e3],[e3, zero]];
            Add(pos_new, [term]);

            return [neg_new, pos_new];
        end;

        # Determine the sequence of reduction steps.
        get_process := function(p, q)
            local process_list;
            
            process_list := [];
            curr_p := p;
            curr_q := q;

            # Stage 1: cancel matched positive and negative generators.
            # Extract M_2(R) while both indices are positive, stopping at (1,1) to avoid the invalid (0,0) reduction.
            while curr_p > 0 and curr_q > 0 do
                if curr_p = 1 and curr_q = 1 then
                    break; # Stop cancellation at the base algebra Cl^{1,1}.
                fi;
                Add(process_list, func_minus1_minus1);
                curr_p := curr_p - 1;
                curr_q := curr_q - 1;
            od;

            # Stage 2: reduce the indices using periodicity modulo 8.
            # For p >= 9, apply formula 4 three times and formula 5 once, giving a net change of (-8, 0).
            while curr_p >= 9 do
                Add(process_list, func_minus3_plus1);
                Add(process_list, func_minus3_plus1);
                Add(process_list, func_minus3_plus1);
                Add(process_list, func_plus1_minus3);
                curr_p := curr_p - 8;
            od;

            # For q >= 9, apply formula 5 three times and formula 4 once, giving a net change of (0, -8).
            while curr_q >= 9 do
                Add(process_list, func_plus1_minus3);
                Add(process_list, func_plus1_minus3);
                Add(process_list, func_plus1_minus3);
                Add(process_list, func_minus3_plus1);
                curr_q := curr_q - 8;
            od;

            # Stage 3: reduce the remaining cases with 5 <= n <= 8, avoiding Cl^{0,0}.
            if curr_p > 0 and curr_q = 0 then
                if curr_p = 5 then
                    Add(process_list, func_p_equal_5);
                    curr_p := 0; curr_q := 3;
                elif curr_p = 6 then
                    Add(process_list, func_minus3_plus1);
                    Add(process_list, func_minus3_plus1);
                    curr_p := 0; curr_q := 2;
                elif curr_p = 7 then
                    Add(process_list, func_minus3_plus1);
                    Add(process_list, func_minus3_plus1);
                    Add(process_list, func_minus1_minus1);
                    curr_p := 0; curr_q := 1;
                elif curr_p = 8 then
                    Add(process_list, func_minus3_plus1);
                    Add(process_list, func_minus3_plus1);
                    Add(process_list, func_minus1_minus1);
                    curr_p := 1; curr_q := 1; # Reduce to Cl^{1,1}.
                fi;
                
            elif curr_p = 0 and curr_q > 0 then
                if curr_q = 5 then
                    Add(process_list, func_q_equal_5);
                    curr_p := 3; curr_q := 0;
                elif curr_q = 6 then
                    Add(process_list, func_plus1_minus3);
                    Add(process_list, func_plus1_minus3);
                    curr_p := 2; curr_q := 0;
                elif curr_q = 7 then
                    Add(process_list, func_plus1_minus3);
                    Add(process_list, func_plus1_minus3);
                    Add(process_list, func_minus1_minus1);
                    curr_p := 1; curr_q := 0;
                elif curr_q = 8 then
                    Add(process_list, func_plus1_minus3);
                    Add(process_list, func_plus1_minus3);
                    Add(process_list, func_minus1_minus1);
                    curr_p := 1; curr_q := 1; # Reduce to Cl^{1,1}.
                fi;
            fi;

            # The final indices lie in (1,0),(2,0),(3,0),(4,0),(0,1),(0,2),(0,3),(0,4),(1,1), or (0,0) only for an original input of (0,0).
            # Return the list of reduction functions.
            return process_list;
        end;

        process := get_process(p, q);

        # Construct the matrices in the base algebra for the final indices.
        root_rst := func_rst_small(curr_p, curr_q);
        iso := root_rst[1];
        D := root_rst[2];

        imgs_neg := List([1..curr_p], i -> [ MappingGeneratorsImages(iso)[2][i] ]);
        imgs_pos := List([1..curr_q], i -> [ MappingGeneratorsImages(iso)[2][curr_p + i] ]);

        # Reverse the reduction steps to reconstruct the images of the original algebra generators.
        for i in [Length(process), Length(process)-1 .. 1] do
            apply_func := process[i];
            curr_state := apply_func(imgs_neg, imgs_pos);
            imgs_neg := curr_state[1];
            imgs_pos := curr_state[2];
        od;

        imgs_neg := List(imgs_neg, x -> x[1]);
        imgs_pos := List(imgs_pos, x -> x[1]);
        if not (p = 0 and q = 0) then
            gens := GeneratorsOfCliffordAlgebra(A);
            imgs := Concatenation(imgs_neg, imgs_pos);
            Dmatalg := AsAlgebraOverGroundField(D^DimensionsMat(imgs[1]));
            iso_func := function(a)
                local ea, list_terms, i, mono, coeff, list, term;

                ea := ExtRepOfObj(a);
                list_terms := [];
                for i in [1,3..Length(ea)-1] do
                    mono := ea[i];
                    coeff := ea[i+1];
                    list := List(mono, x -> imgs[x]);
                    Add(list, coeff * One(Dmatalg));
                    term := Product(list);
                    Add(list_terms, term);
                od;

                return Sum(list_terms);
            end;
            iso := AlgebraWithOneHomomorphismByFunction(A, Dmatalg, iso_func);
            
            if (p - q) mod 4 = 0 then
                SetMatrixGrading(Dmatalg, 
                    List([1..DimensionsMat(imgs[1])[1]],
                        function(n)
                            if n <= DimensionsMat(imgs[1])[1]/2 then
                                return One(Z2);
                            else
                                return Elements(Z2)[2];
                            fi;
                        end 
                    )
                );
            else
                SetMatrixGrading(Dmatalg, 
                    List([1..DimensionsMat(imgs[1])[1]], n -> One(Z2))
                );
            fi;
        fi;

        return [iso];
    end  
);

# Not finished. And I don't think I should use this. See n = 3 Length(a) = 1 case.
# It returns a list of rec(CliffordAlgebra := cl, dim := dim, WhichCliffordAlgebra := pq).
# When pq has length 1, the Clifford algebra is over complex.
InstallMethod( CliffordGradedWedderburnDecompositionInfo, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local rst, info, D, Dinfo, n, a, cl, dim, pq;

        rst := [];
        for info in Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A) do
            D := info.D;
            Dinfo := WhichRealZ2NGradedDivisionAlgebra(D);
            n := Dinfo[1];
            a := Dinfo[2];
            if n = 1 then
                if Length(a) = 0 then
                    if dim = 1 then
                        cl := CliffordAlgebra(RealCyclotomics, 0, 0);
                        dim := info.dim;
                        pq := [0, 0];
                    else
                        cl := CliffordAlgebra(RealCyclotomics, 1, 1);
                        dim := info.dim/2;
                        pq := [1, 1];
                    fi;
                elif a[1] = 1 then
                    cl := CliffordAlgebra(RealCyclotomics, 0, 1);
                    dim := info.dim;
                    pq := [0, 1];
                elif a[1] = -1 then
                    cl := CliffordAlgebra(RealCyclotomics, 1, 0);
                    dim := info.dim;
                    pq := [1, 0];
                else
                    Error("CliffordGradedWedderburnDecompositionInfo: a[1] must be 1, -1 or unbound when n = 1.");
                fi;
            elif n = 2 then
                if Length(a) = 0 then
                    if dim = 1 then
                        cl := CliffordAlgebra(0, 0);
                        dim := info.dim;
                        pq := [0];
                    else
                        cl := CliffordAlgebra(2);
                        dim := info.dim/2;
                        pq := [2];
                    fi;
                elif a[1] = 0 then
                    cl := CliffordAlgebra(1);
                    dim := info.dim;
                    pq := [1];
                elif a[1] = 1 then
                    cl := CliffordAlgebra(RealCyclotomics, 0, 2);
                    dim := info.dim;
                    pq := [0, 2];
                elif a[1] = -1 then
                    cl := CliffordAlgebra(RealCyclotomics, 2, 0);
                    dim := info.dim;
                    pq := [2, 0];
                else
                    Error("CliffordGradedWedderburnDecompositionInfo: a[1] must be 1, 0, -1 or unbound when n = 2.");
                fi;
            elif n = 3 then
                if Length(a) = 0 then
                    # When dim = 1, there is no Clifford algebra, it is just H.
                    cl := CliffordAlgebra(RealCyclotomics, 4, 0);
                    dim := info.dim/2;
                    pq := [4, 0];
                elif a[1] = 1 then
                    cl := CliffordAlgebra(RealCyclotomics, 3, 0);
                    dim := info.dim;
                    pq := [3, 0];
                elif a[1] = -1 then
                    cl := CliffordAlgebra(RealCyclotomics, 0, 3);
                    dim := info.dim;
                    pq := [0, 3];
                else
                    Error("CliffordGradedWedderburnDecompositionInfo: a[1] must be 1, -1 or unbound when n = 3.");
                fi;
            else 
                Error("Classification: n must be 1, 2 or 3.");
            fi;   
            Add(rst, rec(CliffordAlgebra := cl, dim := dim, WhichCliffordAlgebra := pq));
        od;

        return rst;  
    end 
);