# Unifortuantely, HAP doesn't have a good support of group cohomology over U1 and cocycle, we have to realize this by myself, and I don't know much about extending the GAP system, so I just use record to represent Cochain complex, and a mapping to represent cocycle.

# One side effect is that, I don't bind a cochain complex to a cocycle, so we may waste time to make repeated calculation, e.g. when we call `isUnitalGCocycle`.

# Unital means f(g1,g2)=1 for g1 or g2=1.
# UnitalGCocycle is a mapping from G^n to a domain (set) of cyclotomics numbers.
unitalStandardGCochainU1 := function(s)
    # It inputs a group s or a group homomorphism s:G->Z2 and an integer n, and it returns `[elts, coboundary, group, grading, dimension, groupCohomologyU1, isUnitalGCocycle, isUnitalGCoboundary]`, a record of unital standard G-cochain, where `elts` is a function, `elts(n)` is a list of elements of G^n without identity, `coboundary(n)` is the matrix of coboundary map over integers with the basis given by `elts`,  `group`, `grading` and `dimension` are obvious. `groupCohomologyU1(n)`
    # `groupCohomologyU1` outputs a list `[group cohomology, generators, generatorsU1]`, `group cohomology` is a list of integers, which represents the finitely generated abelian group H^n(G,U(1)), `generators` is a list of unital G-cocycles having same order as `group cohomology`.
    # For `generatorsU1`, we just return the list of the form [0,..,0,1,0,..,0] before we make the basis change, we can think it as a cocycle over R, and after multiply a number in R/Z and mod 1, we get the cocycle.
    # `isUnitalGCocycle(b)` inputs a mapping G^n->U(1), we check if it is an G-cocycle. It returns `true` or `false`.
    # `isUnitalGCocycle(b)` inputs a mapping G^n->U(1), we check if it is an G-cocycle. It returns `true` or `false`.
    local result, G, elts, const, Z2, coboundary, dimension, groupCohomologyU1, groupCohomologyU1InGroup, isUnitalGCocycle, isUnitalGCoboundary, eltsListToCocycle, cocycleToeltsList, normalFormOfCoboundary, GPower;

    # Input data processing
    if IsGroup(s) then
        G := s;
        const := function(g)
            return One(Group((1,2)));
        end;
        s := GroupHomomorphismByFunction(G, Group((1,2)), const);
    elif IsGroupHomomorphism(s) then
        G := Source(s);
    else
        Error("unitalStandardGCochainU1: The first input must be a group homomorphism s:G->Z2.");
    fi;

    Z2 := Range(s);

    # G^n is a list of n tuply group elements.
    GPower := function(n)
        return Tuples(G, n);
    end;

    # Elements of G^n without identity
    elts := function(n)
        local i, j, cyci, cycj, eltsId, eltswrtId, hasIdentity, result, GPower_n;
        # When n = 0, the cochain only has one generators, but there is no group elements.
        if n = 0 then
            Print("There is a U1 in the 0-th cochain, but it is not corresponding to group elements.");
            return;
        fi;

        GPower_n := GPower(n);

        # `eltsId` is the list of elements with identity.
        eltsId := GPower_n;
        # remove the identies
        eltswrtId := [];
        for i in eltsId do
            # Check if each component is identity
            hasIdentity := false;
            for j in [1..n] do
                if i[j] = One(G) then
                    hasIdentity := true;
                fi;
            od;
            # If `hasIdentity` is `false`, we put it in `eltswrtId`.
            if not hasIdentity then
                Add(eltswrtId, i);
            fi;
        od;
        result := eltswrtId;

        return result;
    end;
    
    # We start with an element `i` in `elts(n)`, for a cocycle with f(i)=1 and others 0, we calculate d(f) for each `j` in `elts(n+1)`, and this is the column of `i` of the matrix.
    coboundary := function(n)
        # It outputs the matrix in integers with basis given by `elts(n)` 
        local f, H, eltsPerm, sPerm, # For isomorphic permutation group
        cyc, cycj, j, dom, cod, domSparse, dj, m, col, pos, result;

        # elts with isomorphic permutation group of G, since matrix group is slow.      
        f := IsomorphismPermGroup(G);
        H := Range(f);
        eltsPerm := function(n)
            local fPower;

            fPower := function(g)
                # It returns f(g1,g2,..,gn).
                local i, lstg;

                lstg := [];
                for i in [1..n] do
                    Add(lstg, Image(f, g[i]));
                od;

                return lstg;
            end;

            return List(elts(n), fPower);
        end;

        sPerm := function(h)
            return Image(s, Image( InverseGeneralMapping(f), h ) );
        end;

        # The matrix is Length(elts(1)) x 1 dimensional.
        if n = 0 then
            cod := eltsPerm(1);
            m := [];
            col := [];
            for j in cod do
                if sPerm(j[1]) = One(Z2) then
                    Add(col, 0);
                else
                    Add(col, -2);
                fi;
                Add(m, col);
            od;
            return TransposedMat(m);
        fi;

        # domain and codomain
        dom := eltsPerm(n);
        cod := eltsPerm(n+1);

        # calculate the matrix
        # To improve the efficiency, we note that the coboundary matrix is actually sparse, so for j = (j1,j2,..,jn+1) in cod, we don't need to enumerate all i in dom, we only need to calculate i=(j1j2,..,jn+1)...(j1,..,jnjn+1).
        # Start with zero matrix m
        m := List( [1..Length(cod)], x -> List( [1..Length(dom)], x -> 0 ) );
        for cycj in [1..Length(cod)] do
            j := cod[cycj];

            # (j2,..,jn+1)
            dj := j{[2..n+1]};
            pos := Position(dom, dj);
            # Check if dj has identities.
            if not (pos = fail) then
                # check if s(g1) is 1
                if sPerm(j[1]) = One(Z2) then
                    m[cycj, pos] := m[cycj, pos] + 1;
                else
                    m[cycj, pos] := m[cycj, pos] - 1;
                fi;
            fi;

            # (j1j2,..,jn+1)...(j1,..,jnjn+1)
            for cyc in [2..n+1] do
                dj := Concatenation(j{[1..cyc-2]}, [ j[cyc-1]*j[cyc] ], j{[cyc+1..n+1]});
                pos := Position(dom, dj);               
                if not (pos = fail) then
                    m[cycj, pos] := m[cycj, pos] + (-1)^(cyc+1);
                fi;
            od;

            # (j1,j2,..,jn)
            dj := j{[1..n]};
            pos := Position(dom, dj);
            if not (pos = fail) then
                m[cycj, pos] := m[cycj, pos] + (-1)^(n+3);
            fi;
        od;
        result := m;
        
        return result;
    end;

    dimension := function(n)
        return (Size(G) - 1)^n;
    end;

    eltsListToCocycle := function(lst, n)
        # `eltsListToCocycle(lst)` inputs a list of rationals (mod 1) of `Length(elts(n))`, and returns a mapping G^n -> U1.
        local f, b, cod, GPower_n, elts_n, exp, result;

        exp := function(x)
            # We calculate exp(2*\pi*x), x=p/q must be a rational number.
            local p, q;
            p := NumeratorRat(x);
            q := DenominatorRat(x);
            return E(q)^p;
        end;

        GPower_n := GPower(n);
        elts_n := elts(n);

        f := function(i)
            local pos;

            pos := Position(elts_n, i);
            if pos = fail then
                return 1;
            else
                return exp(lst[pos]);
            fi;
        end;
        b := MappingByFunction(Domain(GPower_n), Cyclotomics, f);
        cod := Domain(Image(b));
        b := MappingByFunction(Domain(GPower_n), cod, f);

        result := b;
        return result;
    end;

    cocycleToeltsList := function(b, n)
        # `cocycleToeltsList(lb)` inputs a function G^n -> U1, and returns a list of `Length(elts(n))`.
        local i, lst, result;

        # For a cyclotomic number `cyc`, `N := Conductor(cyc)` is the smallest n such that `cyc` is in Z(e^{2\pi/N}).
        # Warning: `AbsoluteValue` only works for rationals.
        cyclotomicToRational := function(cyc)
            # `cyc` should be a cyclotomic number with |cyc|=1. It returns a rational x with cyc = e^{2\pi i x}
            local N, i;

            if not IsCyclotomic(cyc) then
                Error("cyclotomicToRational: cyc is not a cyclotomic number.");
            fi;

            N := Conductor(cyc);
            # When N is odd, it exists -1 is not the root of unity for N.
            if IsOddInt(N) then
                N := 2 * N;
            fi;

            for i in [0..N-1] do
                if cyc = E(N)^i then
                    return i/N;
                fi;
            od;
            
            Error("cyclotomicToRational: Can't find i.");
            return fail;
        end;


        lst := [];
        for i in elts(n) do
            Add(lst, cyclotomicToRational( Image(b, i) ) );
        od;

        result := lst;
        return result;
    end;

    # For the coboundary matrix dn and dn-1, we can make a basis change such that both dn and dn-1 are diagonal. Moreover, dn becomes [a1,a2,...,al,0,...,0], dn-1 becomes [0,...,0,bl+1,...,bl+k,0,...,0].
    # We denote C to be the cochain complex, C' is the diagonalized one, dn: Cn -> Cn+1, qn: C'n -> Cn, pn: Cn+1 -> C'n+1, dnDiag: C'n -> C'n+1.
    normalFormOfCoboundary := function(n)
        # It returns a record. pn*dn*qn=dnDiag. lstdnDiag is the list of diagonals. For dn_minus, it is similar. lstlstdnDiagNZ is the list of nonzero diagonals.
        local result, i, dn, dnSnf, dnDiag, lstdnDiag, lstdnDiagNZ, pn, qn, dn_minus, dn_minusSnf, dn_minusDiag, pn_minus, qn_minus, A, ASnf, ADiag, lstADiag, lstADiagNZ, zeroMat, blkMat, myBlockMatrix;

        # The GAP one can only input blocks with the same dimensions. Here we give a generalization of it by assuming `rowShape` and `colShape` are lists of numbers. We assume the matrix M(i,j) to have the shape of `rowShape[i]`x`colShape[j]`.
        myBlockMatrix := function(blocks, rowShape, colShape)
            local M, i, j, a, b, aM, bM, sum, result;

            # M(i,j) is a matrix of block ij.
            M := function(i, j)
                local blk, result;

                # Check if blocks have [i,j] block
                for blk in blocks do
                    if (blk[1] = i) and (blk[2] = j) then
                        result := blk[3];

                        return result;                
                    fi;
                od;

                result := List([1..rowShape[i]], x -> List([1..colShape[j]], x -> 0));

                return result;
            end;

            result := List([1..Sum(rowShape)], x -> List([1..Sum(colShape)], x -> 0));
            for a in [1..Sum(rowShape)] do
                for b in [1..Sum(colShape)] do
                    # We find the number of block of a.
                    for i in [1..Length(rowShape)] do
                        if Sum( rowShape{[1..i]} ) >= a then
                            break;
                        fi;
                    od;
                    # we find the number of block of b.
                    for j in [1..Length(colShape)] do
                        if Sum( colShape{[1..j]} ) >= b then
                            break;
                        fi;
                    od;

                    # Position of a and b in M(i,j)
                    aM := a - Sum( rowShape{[1..i-1]} );
                    bM := b - Sum( colShape{[1..j-1]} );

                    result[a, b] := M(i,j)[ aM , bM ];
                od;
            od;

            return result;
        end;

        dn := coboundary(n);
        dnSnf := SmithNormalFormIntegerMatTransforms(dn);
        dnDiag := dnSnf.normal;
        pn := dnSnf.rowtrans;
        qn := dnSnf.coltrans;
        # Construct lstdnDiag and lstlstdnDiagNZ
        lstdnDiag := [];
        lstdnDiagNZ := [];
        for i in [1..Minimum(DimensionsMat(dn))] do
            Add(lstdnDiag, dnDiag[i,i]);
            if not (dnDiag[i,i] = 0) then
                Add(lstdnDiagNZ, dnDiag[i,i]);
            fi;
        od;

        dn_minus := coboundary(n-1);
        # We transform dn_minus and it will have the form of [[0],[A]].
        dn_minusDiag := Inverse(qn)*dn_minus;
        pn_minus := Inverse(qn);
        qn_minus := IdentityMat(DimensionsMat(dn_minus)[2]);

        # We take `A` from `dn_minusDiag`, and then normalize it.
        A := dn_minusDiag{[ Length(lstdnDiagNZ)+1..DimensionsMat(dn)[2] ]};
        # Check if `A` is empty.
        if not (Length(A) = 0) then
            ASnf := SmithNormalFormIntegerMatTransforms(A);
            ADiag := ASnf.normal;
            # We add zeros back to A.
            if not (Length(lstdnDiagNZ) = 0) then
                zeroMat := List([1..Length(lstdnDiagNZ)], x -> List([1..DimensionsMat(dn_minus)[2]], x -> 0));
                dn_minusDiag := myBlockMatrix(
                    [[1, 1, zeroMat], 
                    [2, 1, ADiag]], 
                    [ DimensionsMat(zeroMat)[1] , DimensionsMat(ADiag)[1] ], 
                    [DimensionsMat(zeroMat)[2]] );
            else
                dn_minusDiag := ADiag;
            fi;
            # Add identities to pn-1
            if not (Length(lstdnDiagNZ) = 0) then
                blkMat := myBlockMatrix(
                    [[1, 1, IdentityMat(Length(lstdnDiagNZ))],
                    [2, 2, ASnf.rowtrans]],
                    [ DimensionsMat(IdentityMat(Length(lstdnDiagNZ)))[1], DimensionsMat(ASnf.rowtrans)[1] ], 
                    [ DimensionsMat(IdentityMat(Length(lstdnDiagNZ)))[2], DimensionsMat(ASnf.rowtrans)[2] ]
                    );
                pn_minus := blkMat * pn_minus;
            else
                pn_minus := ASnf.rowtrans * pn_minus;
            fi;
            qn_minus := ASnf.coltrans;
            qn := Inverse(pn_minus);
        fi;
        # Get lstADiag and lstADiagNZ from A
        lstADiag := [];
        lstADiagNZ := [];
        if not (Length(A) = 0) then
            for i in [ 1.. Minimum( DimensionsMat(A) ) ] do
                Add(lstADiag, ADiag[i,i]);
                if not (ADiag[i,i] = 0) then
                    Add(lstADiagNZ, A[i,i]);
                fi;
            od;
        fi;

        result := rec(
            dnDiag := dnDiag,
            lstdnDiag := lstdnDiag,
            lstdnDiagNZ := lstdnDiagNZ,
            pn := pn,
            qn := qn,
            dn_minusDiag := dn_minusDiag,
            pn_minus := pn_minus,
            qn_minus := qn_minus,
            lstADiag := lstADiag,
            lstADiagNZ := lstADiagNZ
        );

        return result;
    end;

    groupCohomologyU1 := function(n)
        # `groupCohomologyU1` outputs a list `[group cohomology, generators, generatorU1]`, `group cohomology` is a list of integers, which represents the finitely generated abelian group H^n(G,U(1)), `generators` is a list of unital G-cocycles having same order as `group cohomology`.
        # For `generatorU1`, we just return the list of the form [0,..,0,1,0,..,0] before we make the basis change, we can think it as a cocycle over R, and after multiply a number in R/Z and mod 1, we get the cocycle.
        local normalForm, i, grpCohomo, numOf1, numOfU1, gens, gensU1, genCocycle, genlst, result;

        normalForm := normalFormOfCoboundary(n);
        # Calculate grpCohomo
        grpCohomo := ShallowCopy(normalForm.lstdnDiagNZ);
        Apply(grpCohomo, AbsInt);
        # Remove all 1, and set the numOf1
        numOf1 := 0;
        for i in grpCohomo do
            if i = 1 then
                numOf1 := numOf1 + 1;
            fi;    
        od;
        grpCohomo := grpCohomo{[numOf1 + 1..Length(grpCohomo)]};

        # Get the information of U(1)
        numOfU1 := dimension(n) - Length(normalForm.lstdnDiagNZ) - Length(normalForm.lstADiagNZ);
        if numOfU1 > 0 then
            Add(grpCohomo, Concatenation("U(1)^",String(numOfU1)));
        fi;

        # Calculate gens
        gens := [];
        for i in [numOf1 + 1..Length(normalForm.lstdnDiagNZ)] do
            genlst := List([1..dimension(n)], i -> 0);
            genlst[i] := 1/normalForm.lstdnDiagNZ[i];
            genlst := normalForm.qn * genlst;
            genCocycle := eltsListToCocycle(genlst, n);
            Add(gens, genCocycle);
        od;
        # For U1, we just return the list of the form [0,..,0,1,0,..,0] before we make the basis change, we can think it as a cocycle over R, and after multiply a number in R/Z and mod 1, we get the cocycle.
        gensU1 := [];
        for i in [Length(normalForm.lstdnDiagNZ) + Length(normalForm.lstADiagNZ) + 1 .. dimension(n)] do
            genlst := List([1..dimension(n)], i -> 0);
            genlst[i] := 1;
            genlst := normalForm.qn * genlst;
            Add(gensU1, genlst);
        od;

        result := [grpCohomo, gens, gensU1];
        return result;
    end;

    groupCohomologyU1InGroup := function(n)
        local grpCohomo, inGroup, i, j, k, gen, gens, cod, num, N, ZN, result;

        grpCohomo := groupCohomologyU1(n);

        # Transform each generators to cocycle in groups
        gens := [];
        for i in [1..Length(grpCohomo[2])] do
            # codmain of the cocycle
            cod := Range(grpCohomo[2][i]);

            # Given the correct size of the group.
            cyclotomicsToGroup := function(lst)
                # For a (or a list of) cyclotomics `lst`, it returns a number `N`, which is the smallest number of ZN which contains `lst`.
                local nums, N, j, k, hasNo;

                if IsCyclotomic(lst) then
                    nums := [lst];
                elif IsList(List(lst)) then
                    nums := lst;
                else
                    Error("cyclotomicsToGroup: Input data has wrong type.");
                fi;

                # For a list cyclotomic numbers, `N := Conductor(lst)` is the smallest n such that all elements in `lst` is in Z(e^{2\pi i/N}).
                N := Conductor(List(nums));

                # If N is even, then it contains -1, so there is no subtlety.
                if IsEvenInt(N) then
                    return N;
                fi;

                # If N is odd, we check if the elements in cod all has the form of e^{2\pi i n/N}, if there is -e^{2\pi i n/N}, then we need to set N to 2N.
                # When we find an element in nums has the form of -e^{2\pi i n/N}, we set hasNo to false.
                hasNo := true;
                for j in nums do
                    for k in [0..N-1] do
                        if j = -E(N)^k then
                            hasNo := false;
                        fi;
                    od;
                od;

                if not hasNo then
                    N := 2 * N;
                fi;

                return N;
            end;
            N := cyclotomicsToGroup(cod);

            # ZN
            ZN := Group(CycleFromList([1..N]));

            cyclotomicToCycle := function(cyc, N)
                # For a cyclotomic number `cyc` with |cyc|=1, it returns an element in Z_N. 
                local i;

                for i in [0..N-1] do
                    if cyc = E(N)^i then
                        return CycleFromList([1..N])^i;
                    fi;
                od;

                Error("cyclotomicToCycle: Can't find i.");
                return fail;
            end;

            # We define a mapping in Group.
            gen := function(g)
                num := Image(grpCohomo[2][i], g);

                return cyclotomicToCycle(num, N); 
            end;

            Add(gens, MappingByFunction( Domain(GPower(n)), ZN, gen) );            
        od;

        result := [ ShallowCopy(grpCohomo[1]), gens ];

        return result;
    end;

    isUnitalGCocycle := function(b, n)
        # It inputs a mapping G^n->U(1), we check if it is an G-cocycle. It returns `true` or `false`.
        local lst, d, result;
        
        lst := cocycleToeltsList(b, n);
        d := coboundary(n)*lst;
        Apply(d, x -> x mod 1 );
        if d = List([1..dimension(n+1)], i -> 0) then
            result := true;
        else
            result := false;
        fi; 

        return result;
    end;

    isUnitalGCoboundary := function(b)
        # It inputs a mapping G^n->U(1), we check if it is an G-cocycle. It returns `true` or `false`.
        return;
    end;
        
    result := rec(
        elts := elts,
        coboundary := coboundary,
        group := G,
        grading := s,
        dimension := dimension,
        groupCohomologyU1 := groupCohomologyU1,
        groupCohomologyU1InGroup := groupCohomologyU1InGroup,
        isUnitalGCocycle := isUnitalGCocycle,
        isUnitalGCoboundary := isUnitalGCoboundary
        );

    return result;
end;

addUnitalGCocycle := function(b1, b2)
    # It adds the cocycles b1 and b2.
    return;
end;

inverseUnitalGCocycle := function(b)
    # It returns the inverse of the cocycle b.
    return;
end;

trivialUnitalGCocycle := function(G, n)
    # It returns the trivial cocycle b.
    return;
end;