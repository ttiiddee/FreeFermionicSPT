InstallValue( TensorProductOfRealZ2NDivisionAlgebrasCache, [[],[],[]] );

# Not finished for n1 = 2 and n2 = 2.
InstallMethod( TensorProductOfRealZ2NDivisionAlgebras, "for two RealZ2NDivisionAlgebra", [ IsRealZ2NDivisionAlgebra, IsRealZ2NDivisionAlgebra ], 

    function(D1, D2)
        local D1info, D2info, n1, a1, n2, a2, R, C, H, i, gensH, I, J, one, zero, I2, sX, isY, sZ, rst, tensor, gens, imgs, iso, iso_inv;

        D1info := WhichRealZ2NGradedDivisionAlgebra(D1);
        D2info := WhichRealZ2NGradedDivisionAlgebra(D2);
        n1 := D1info[1];
        a1 := D1info[2];
        n2 := D2info[1];
        a2 := D2info[2];

        if IsBound(TensorProductOfRealZ2NDivisionAlgebrasCache[n1][n2]) then
            return TensorProductOfRealZ2NDivisionAlgebrasCache[n1][n2];
        fi;

        if Length(a1) > 0 or Length(a2) > 0 then
            Error("TensorProductOfRealZ2NDivisionAlgebras: The length of a1 and a2 are not 0.");
        fi;

        R := RealZ2NDivisionAlgebra(1, [], []);
        C := RealZ2NDivisionAlgebra(2, [], []);
        H := RealZ2NDivisionAlgebra(3, [], []);

        # i in C
        i := GeneratorsOfD0(C)[1];
        gensH := GeneratorsOfD0(H);
        # I J in H
        I := gensH[1];
        J := gensH[2];

        # Pauli matrices
        one := 1;
        zero := 0;
        I2 := [[one,zero],[zero,one]]; sX := [[zero,one],[one,zero]]; isY := [[zero,one],[-one,zero]]; sZ := [[one,zero],[zero,-one]];

        if n1 = 1 and n2 = 1 then
            rst := R;
            tensor := TensorProductOfAlgebraWithOne(R, R);
            gens := [One(tensor)];
            imgs := [One(rst)];
            
        elif n1 = 1 and n2 = 2 then
            rst := C;
            tensor := TensorProductOfAlgebraWithOne(R, C);
            gens := [AlgebraTensorElement(tensor, [One(R), i])];
            imgs := [i];
            
        elif n1 = 2 and n2 = 1 then
            rst := C;
            tensor := TensorProductOfAlgebraWithOne(C, R);
            gens := [AlgebraTensorElement(tensor, [i, One(R)])];
            imgs := [i];
            
        elif n1 = 1 and n2 = 3 then
            rst := H;
            tensor := TensorProductOfAlgebraWithOne(R, H);
            gens := [];
            imgs := [];
            Add(gens, AlgebraTensorElement(tensor, [One(R), I]));
            Add(imgs, I);
            Add(gens, AlgebraTensorElement(tensor, [One(R), J]));
            Add(imgs, J);
            
        elif n1 = 3 and n2 = 1 then
            rst := H;
            tensor := TensorProductOfAlgebraWithOne(H, R);
            gens := [];
            imgs := [];
            Add(gens, AlgebraTensorElement(tensor, [I, One(R)]));
            Add(imgs, I);
            Add(gens, AlgebraTensorElement(tensor, [J, One(R)]));
            Add(imgs, J);
            
        elif n1 = 2 and n2 = 2 then 
            # Not used, implemented later.
            # need Direct product
            Error("TensorProductOfRealZ2NDivisionAlgebras: C x C is not implemented yet.");

        elif n1 = 2 and n2 = 3 then 
            rst := AsAlgebraOverGroundField(C^[2,2]);
            tensor := TensorProductOfAlgebraWithOne(C, H);
            gens := [];
            imgs := [];
            Add(gens, AlgebraTensorElement(tensor, [i, One(H)]));
            Add(imgs, i * One(rst));
            Add(gens, AlgebraTensorElement(tensor, [One(C), I]));
            Add(imgs, i * sZ * One(rst));
            Add(gens, AlgebraTensorElement(tensor, [One(C), J]));
            Add(imgs, i * sX * One(rst));
            
        elif n1 = 3 and n2 = 2 then 
            rst := AsAlgebraOverGroundField(C^[2,2]);
            tensor := TensorProductOfAlgebraWithOne(H, C);
            gens := [];
            imgs := [];
            Add(gens, AlgebraTensorElement(tensor, [I, One(C)]));
            Add(imgs, i * sZ * One(rst));
            Add(gens, AlgebraTensorElement(tensor, [J, One(C)]));
            Add(imgs, i * sX * One(rst));
            Add(gens, AlgebraTensorElement(tensor, [One(H), i]));
            Add(imgs, i * One(rst));
            
        elif n1 = 3 and n2 = 3 then
            rst := AsAlgebraOverGroundField(R^[4,4]);
            tensor := TensorProductOfAlgebraWithOne(H, H);
            gens := [];
            imgs := [];
            Add(gens, AlgebraTensorElement(tensor, [I, One(H)]));
            Add(imgs, KroneckerProduct(isY, sZ) * One(rst));
            Add(gens, AlgebraTensorElement(tensor, [J, One(H)]));
            Add(imgs, KroneckerProduct(isY, sX) * One(rst));
            Add(gens, AlgebraTensorElement(tensor, [One(H), I]));
            Add(imgs, KroneckerProduct(sZ, isY) * One(rst));
            Add(gens, AlgebraTensorElement(tensor, [One(H), J]));
            Add(imgs, KroneckerProduct(sX, isY) * One(rst));
        fi;

        iso := AlgebraWithOneHomomorphismByImages(tensor, rst, gens, imgs);
        iso_inv := AlgebraWithOneHomomorphismByImages(rst, tensor, imgs, gens);
        SetInverseGeneralMapping(iso, iso_inv);
        SetFromTensorProduct(rst, iso);

        TensorProductOfRealZ2NDivisionAlgebrasCache[n1][n2] := rst;

        return rst;
    end 
);

InstallMethod( SuperTensorProductInfo, "for two IsRealZ2NDivisionAlgebra", [ IsRealZ2NDivisionAlgebra, IsRealZ2NDivisionAlgebra ], 
    function(D1, D2)
        local D1info, D2info, n1, a1, n2, a2, Z2, rst, a, Dinfo, D, dim, matrixgrading, DivsionToClifford, cl1, cl2, cl;

        D1info := WhichRealZ2NGradedDivisionAlgebra(D1);
        D2info := WhichRealZ2NGradedDivisionAlgebra(D2);
        n1 := D1info[1];
        a1 := D1info[2];
        n2 := D2info[1];
        a2 := D2info[2];
        Z2 := GroupOfZ2N(1);

        if Length(a1) > 1 or Length(a2) > 1 then
            Error("SuperTensorProductInfo: The length of a1 or a2 are greater than 1.");
        fi;

        # list is a list of record rec(n, a, dim)
        rst := [];
        if ( n1 = 2 and ( Length(a1) = 0 or a1[1] = 0 ) ) and ( n2 = 2 and ( Length(a2) = 0 or a2[1] = 0 ) ) then
            # When both D1 and D2 are \mathbb{C} and \mathbb{C}l^1.
            a := [ Length(a1) + Length(a2) ];
            Dinfo := Z2WADecompOfCliffordAlgebraInfo(a);
            D := Dinfo.D;
            dim := Dinfo.dim;
            if Length(a1) = 0 or Length(a2) = 0 then
                matrixgrading := List([1..dim], x -> One(Z2));
            else
                matrixgrading := Dinfo.matrixgrading;
            fi;
            Add(rst, rec(D := D, dim := dim, matrixgrading := matrixgrading));
            Add(rst, rec(D := D, dim := dim, matrixgrading := matrixgrading));
        elif ( n1 = 2 and ( Length(a1) = 0 or a1[1] = 0 ) ) or ( n2 = 2 and ( Length(a2) = 0 or a2[1] = 0 ) ) then
            # When either D1 or D2 is \mathbb{C} or \mathbb{C}l^1.
                # [[p, q], k], k is number of extra Cl^{1,1}.
            DivsionToClifford := function(D)
                local info, n, a;

                info := WhichRealZ2NGradedDivisionAlgebra(D);
                n := info[1];
                a := info[2];
                if n = 1 then
                    if Length(a) = 0 then
                        return [[2], 1];
                    elif a[1] = 1 then
                        return [[1], 0];
                    elif a[1] = -1 then
                        return [[1], 0];
                    fi;
                elif n = 2 then
                    if Length(a) = 0 then
                        return [[2], 1];
                    elif a[1] = 0 then
                        return [[1], 0];
                    elif a[1] = 1 then
                        return [[2], 0];
                    elif a[1] = -1 then
                        return [[2], 0];
                    fi;
                elif n = 3 then
                    if Length(a) = 0 then
                        return [[4], 1];
                    elif a[1] = 1 then
                        return [[3], 0];
                    elif a[1] = -1 then
                        return [[3], 0];
                    fi;
                fi;
            end;
            cl1 := DivsionToClifford(D1);
            cl2 := DivsionToClifford(D2);
            cl := [cl1[1] + cl2[1], cl1[2] + cl2[2]];
            Dinfo := Z2WADecompOfCliffordAlgebraInfo(cl[1]);
            D := Dinfo.D;
            dim := Dinfo.dim / 2^cl[2];
            if cl1[2] = 1 and cl2[2] = 1 then
                matrixgrading := List([1..dim], x -> One(Z2));
            elif cl1[2] = 1 or cl2[2] = 1 then
                matrixgrading := Dinfo.matrixgrading;
                if dim = 1 then
                    matrixgrading := List([1..dim], x -> One(Z2));
                else
                    matrixgrading := Concatenation(List([1..dim/2], n -> matrixgrading[n]), List([dim/2+1..dim], n -> matrixgrading[n]));
                fi;
            else
                matrixgrading := Dinfo.matrixgrading;
            fi;

            Add(rst, rec(D := D, dim := dim, matrixgrading := matrixgrading));
        else
            # [[p, q], k], k is number of extra Cl^{1,1}.
            DivsionToClifford := function(D)
                local info, n, a;

                info := WhichRealZ2NGradedDivisionAlgebra(D);
                n := info[1];
                a := info[2];
                if n = 1 then
                    if Length(a) = 0 then
                        return [[1, 1], 1];
                    elif a[1] = 1 then
                        return [[0, 1], 0];
                    elif a[1] = -1 then
                        return [[1, 0], 0];
                    fi;
                elif n = 2 then
                    if a[1] = 1 then
                        return [[0, 2], 0];
                    elif a[1] = -1 then
                        return [[2, 0], 0];
                    fi;
                elif n = 3 then
                    if Length(a) = 0 then
                        return [[4, 0], 1];
                    elif a[1] = 1 then
                        return [[3, 0], 0];
                    elif a[1] = -1 then
                        return [[0, 3], 0];
                    fi;
                fi;
            end;
            cl1 := DivsionToClifford(D1);
            cl2 := DivsionToClifford(D2);
            cl := [cl1[1] + cl2[1], cl1[2] + cl2[2]];
            Dinfo := Z2WADecompOfCliffordAlgebraInfo(cl[1]);
            D := Dinfo.D;
            dim := Dinfo.dim / 2^cl[2];
            if cl1[2] = 1 and cl2[2] = 1 then
                matrixgrading := List([1..dim], x -> One(Z2));
            elif cl1[2] = 1 or cl2[2] = 1 then
                matrixgrading := Dinfo.matrixgrading;
                if dim = 1 then
                    matrixgrading := List([1..dim], x -> One(Z2));
                else
                    matrixgrading := Concatenation(List([1..dim/2], n -> matrixgrading[n]), List([dim/2+1..dim], n -> matrixgrading[n]));
                fi;
            else
                matrixgrading := Dinfo.matrixgrading;
            fi;

            Add(rst, rec(D := D, dim := dim, matrixgrading := matrixgrading));
        fi;

        return rst;
    end 
);

# Not finished.
# SuperTensorProductInfo(cl, D)
# Temperarily, it returns a record rec(imgsCl, imgsD, alg).
# For genscl, it gives imgsCl.
# for gensD = Concatenation(gensD0, [\theta]), it gives imgsD.
# alg is R C H or CliffordAlgebra.
InstallMethod( SuperTensorProductInfo, "for a CliffordAlgebra and a IsRealZ2NDivisionAlgebra", [ IsCliffordAlgebra, IsRealZ2NDivisionAlgebra ], 
    function(cl, D)
        # For the graded tensor product $\hat{\otimes}$ of a real Clifford algebra with one of the ten $\mathbb{Z}_2$-graded division algebras, obtain a Clifford algebra using $Cl^{p,q}\hat{\otimes}\allowbreak Cl^{p\prime,q\prime}\cong Cl^{p+p\prime,q+q\prime}$, $Cl^{p,q}\hat{\otimes}\mathbb{C}l^{p\prime}\cong \mathbb{C}l^{p+p\prime+q}$, $Cl^{p,q}\hat{\otimes}\mathbb{H}\cong Cl^{p+3,p-1}$, and $Cl^{p,q}\hat{\otimes}\mathbb{H}\cong Cl^{p-1,p+3}$.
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

        # local Dinfo, n, a, p, q;
        local Dinfo, n, a, p, q, alg, gens, eC, fC, eD, fD, u, v, imgsCl, imgsD;

        Dinfo := WhichRealZ2NGradedDivisionAlgebra(D);
        n := Dinfo[1];
        a := Dinfo[2];

        if Length(a) > 1 then
            Error("SuperTensorProduct: The length of a is greater than 1.");
        fi;
        
        # When p and q = 0, we tackle with it as a special case.
        # alg is just D. But you still need to transform the D with nontrivial grading to CliffordAlgebra, since that is the demand.
        # For 7 cases that D has nontrivial grading, we can transform it to a Clifford algebra, and then super tensor product easily using $Cl^{p,q}\hat{\otimes} Cl^{p',q'}\cong Cl^{p+p',q+q'}$ and get the result rec(imgsCl, imgsD, alg).
        # When D is \mathbb{C}l^{1}, we get alg = \mathbb{C}l^{p, q+1} which is CliffordAlgebra(p, q+1).
        # For D to be RCH, we need to tackle with it one by one.
        # R is easy.
        # C gives alg := \mathbb{C}l^{p, q} which is CliffordAlgebra(p, q).
        # H gives alg := Cl^{p+3, q-1} or Cl^{p-1, q+3} depending on p > 0 or q > 0.
        # Cl^{p,q}\otimes H \cong Cl^{p+3, q-1} is given by 
        # f_q \otimes I \mapsto e_{p+1}
        # f_q \otimes J \mapsto e_{p+2}
        # f_q \otimes K \mapsto e_{p+3}
        # other ei or fi \otimes 1 \mapsto ei or fi
        # Another one is similar.

        p := WhichCliffordAlgebra(cl)[1];
        q := WhichCliffordAlgebra(cl)[2];

        # When D has a nontrivial grading, lengths of 'a' is 1. We map it to Cl^{u,v}
        if Length(a) = 1 then
            if n = 1 and a[1] = -1 then # D is Cl^{1,0}
                u := 1; v := 0;
                alg := CliffordAlgebra(RealCyclotomics, p+u, q+v);
                gens := GeneratorsOfCliffordAlgebra(alg);
                eC := gens{[1..p+u]}; fC := gens{[p+u+1..p+q+u+v]};
                imgsCl := Concatenation( eC{[1..p]}, fC{[1..q]} );
                eD := eC{[p+1..p+u]};
                imgsD := [ One(alg), eD[1] ];
            elif n = 1 and a[1] = 1 then # D is Cl^{0,1}
                u := 0; v := 1;
                alg := CliffordAlgebra(RealCyclotomics, p+u, q+v);
                gens := GeneratorsOfCliffordAlgebra(alg);
                eC := gens{[1..p+u]}; fC := gens{[p+u+1..p+q+u+v]};
                imgsCl := Concatenation( eC{[1..p]}, fC{[1..q]} );
                fD := fC{[q+1..q+v]};
                imgsD := [ One(alg), fD[1] ];
            elif n = 2 and a[1] = -1 then # D is Cl^{2,0}
                u := 2; v := 0;
                alg := CliffordAlgebra(RealCyclotomics, p+u, q+v);
                gens := GeneratorsOfCliffordAlgebra(alg);
                eC := gens{[1..p+u]}; fC := gens{[p+u+1..p+q+u+v]};
                imgsCl := Concatenation( eC{[1..p]}, fC{[1..q]} );
                eD := eC{[p+1..p+u]};
                imgsD := [ eD[1]*eD[2], eD[1] ];
            elif n = 2 and a[1] = 1 then # D is Cl^{0,2}
                u := 0; v := 2;
                alg := CliffordAlgebra(RealCyclotomics, p+u, q+v);
                gens := GeneratorsOfCliffordAlgebra(alg);
                eC := gens{[1..p+u]}; fC := gens{[p+u+1..p+q+u+v]};
                imgsCl := Concatenation( eC{[1..p]}, fC{[1..q]} );
                fD := fC{[q+1..q+v]};
                imgsD := [ fD[1]*fD[2], fD[1] ];
            elif n = 2 and a[1] = 0 then # D is \mathbb{C}l^{0,1}
                alg := CliffordAlgebra(p, q+1);
                gens := GeneratorsOfCliffordAlgebra(alg);
                eC := gens{[1..p]}; fC := gens{[p+1..p+q+1]};
                imgsCl := Concatenation( eC{[1..p]}, fC{[1..q]} );
                fD := fC{[q+1]};
                imgsD := [ E(4)*One(alg), fD[1] ];
            elif n = 3 and a[1] = -1 then # D is Cl^{0,3}
                u := 0; v := 3;
                alg := CliffordAlgebra(RealCyclotomics, p+u, q+v);
                gens := GeneratorsOfCliffordAlgebra(alg);
                eC := gens{[1..p+u]}; fC := gens{[p+u+1..p+q+u+v]};
                imgsCl := Concatenation( eC{[1..p]}, fC{[1..q]} );
                fD := fC{[q+1..q+v]};
                imgsD := [ fD[1]*fD[2], fD[2]*fD[3], fD[1]*fD[2]*fD[3] ];
            elif n = 3 and a[1] = 1 then # D is Cl^{3,0}
                u := 3; v := 0;
                alg := CliffordAlgebra(RealCyclotomics, p+u, q+v);
                gens := GeneratorsOfCliffordAlgebra(alg);
                eC := gens{[1..p+u]}; fC := gens{[p+u+1..p+q+u+v]};
                imgsCl := Concatenation( eC{[1..p]}, fC{[1..q]} );
                eD := eC{[p+1..p+u]};
                imgsD := [ eD[1]*eD[2], eD[2]*eD[3], eD[1]*eD[2]*eD[3] ];
            fi;
        else 
            # Length(a) = 0 meaning D specifies trivial grading (R, C, or H)
            if p = 0 and q = 0 then
                # Special case handled uniformly; mapping identically to trivialized domain algebra
                alg := D;
                imgsCl := [];
                imgsD := Concatenation(GeneratorsOfD0(D), GeneratorsOfGrading(D));
            else
                if n = 1 then # D is R
                    alg := cl;
                    imgsCl := GeneratorsOfCliffordAlgebra(cl);
                    imgsD := [ One(alg) ];
                elif n = 2 then # D is C
                    alg := CliffordAlgebra(p, q);
                    gens := GeneratorsOfCliffordAlgebra(alg);
                    imgsCl := gens{[1..p+q]};
                    imgsD := [ E(4) * One(alg) ];
                elif n = 3 then # D is H
                    if q > 0 then
                        alg := CliffordAlgebra(RealCyclotomics, p+3, q-1);
                        gens := GeneratorsOfCliffordAlgebra(alg);
                        eC := gens{[1..p+3]}; fC := gens{[p+4..p+q+2]};
                        
                        # Apply mapping associated with Cl^{p,q}\otimes H \cong Cl^{p+3, q-1}
                        imgsCl := Concatenation( eC{[1..p]}, fC{[1..q-1]}, [ -eC[p+1]*eC[p+2]*eC[p+3] ] );
                        imgsD := [ eC[p+2]*eC[p+3], -eC[p+1]*eC[p+3] ];
                    elif p > 0 then
                        alg := CliffordAlgebra(RealCyclotomics, p-1, q+3);
                        gens := GeneratorsOfCliffordAlgebra(alg);
                        eC := gens{[1..p-1]}; fC := gens{[p..p+q+2]};
                        
                        # Apply counterpart mapping Cl^{p,q}\otimes H \cong Cl^{p-1, q+3}
                        imgsCl := Concatenation( eC{[1..p-1]}, [ fC[q+1]*fC[q+2]*fC[q+3] ], fC{[1..q]} );
                        imgsD := [ -fC[q+2]*fC[q+3], fC[q+1]*fC[q+3] ];
                    fi;
                fi;
            fi;
        fi;

        return rec( imgsCl := imgsCl, imgsD := imgsD, alg := alg );
    end 
);

###########################################################
# Not finished

InstallValue( SuperTensorProductOfRealZ2NDivisionAlgebrasCache, List([1..10], x -> []) );

# Not finished.
# Temporarily, given generators in D1 and D2, it gives the images in the super tensor product.
InstallMethod( SuperTensorProductOfRealZ2NDivisionAlgebras, "for two RealZ2NDivisionAlgebra", [ IsRealZ2NDivisionAlgebra, IsRealZ2NDivisionAlgebra ], 
    function(D1, D2)
        local D1info, D2info, n1, a1, n2, a2, tensor, D10, D20, tensor0;

        D1info := WhichRealZ2NGradedDivisionAlgebra(D1);
        D2info := WhichRealZ2NGradedDivisionAlgebra(D2);
        n1 := D1info[1];
        a1 := D1info[2];
        n2 := D2info[1];
        a2 := D2info[2];

        if Length(a1) > 1 or Length(a2) > 1 then
            Error("SuperTensorProductOfRealZ2NDivisionAlgebras: The length of a1 or a2 are greater than 1.");
        fi;

        if IsBound(SuperTensorProductOfRealZ2NDivisionAlgebrasCache[n1][n2]) then
            return SuperTensorProductOfRealZ2NDivisionAlgebrasCache[n1][n2];
        fi;

        D10 := RealZ2NDivisionAlgebra(n1, [], []);
        D20 := RealZ2NDivisionAlgebra(n2, [], []);
        tensor0 := TensorProductOfRealZ2NDivisionAlgebras(D10, D20);
        if (n1 = 1 or n1 = 3) or (n2 = 1 or n2 = 3) then

        fi;
    end 
);

# Not finished.
# Temporarily, given generators in A1 and A2, it gives the images in the super tensor product.
InstallMethod( SuperTensorProductOfGradedMatrixAlgebras, "for two Z2-graded algebras", [ IsAlgebraWithOne and HasMatrixGrading and HasActingAlgebraOfFreeModule, IsAlgebraWithOne and HasMatrixGrading and HasActingAlgebraOfFreeModule ], 
    function(A1, A2)
        local D1, D2, D1info, D2info, n1, a1, n2, a2, tensor, D10, D20, tensor0;

        D1 := ActingAlgebraOfFreeModule(A1);
        D2 := ActingAlgebraOfFreeModule(A2);

        D1info := WhichRealZ2NGradedDivisionAlgebra(D1);
        D2info := WhichRealZ2NGradedDivisionAlgebra(D2);
        n1 := D1info[1];
        a1 := D1info[2];
        n2 := D2info[1];
        a2 := D2info[2];

        if Length(a1) > 1 or Length(a2) > 1 then
            Error("SuperTensorProductOfRealZ2NDivisionAlgebras: The length of a1 or a2 are greater than 1.");
        fi;

        if IsBound(SuperTensorProductOfRealZ2NDivisionAlgebrasCache[n1][n2]) then
            return SuperTensorProductOfRealZ2NDivisionAlgebrasCache[n1][n2];
        fi;

        D10 := RealZ2NDivisionAlgebra(n1, [], []);
        D20 := RealZ2NDivisionAlgebra(n2, [], []);
        tensor0 := TensorProductOfRealZ2NDivisionAlgebras(D10, D20);
        if (n1 = 1 or n1 = 3) or (n2 = 1 or n2 = 3) then

        fi;
    end 
);