###############################################################
# for Classification

# It returns a list [a1, a2,...]. When ai = 0, it corresponds Z. When ai = n, it corresponds to Z/nZ. We left all Z/1Z here, but it is actually 0.
InstallMethod( ClassificationInfo, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local bott, bottcomplex, V, cliffordinfo, WAinfo, rst, info, D, Dinfo, n, a, bottnum;

        bott := [0, 2, 2, 1, 0, 1, 1, 1];
        bottcomplex := [0, 1];
        V := SymmetryInfo(A).V;
        cliffordinfo := SignatureOfMetric(V)[2] - SignatureOfMetric(V)[1];

        WAinfo := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);
        rst := [];
        for info in WAinfo do
            D := info.D;
            Dinfo := WhichRealZ2NGradedDivisionAlgebra(D);
            n := Dinfo[1];
            a := Dinfo[2];

            if n = 1 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo;
                elif a[1] = 1 then
                    bottnum := cliffordinfo + 1;
                elif a[1] = -1 then
                    bottnum := cliffordinfo - 1;
                else
                    Error("Classification: a[1] must be 1, -1 or unbound when n = 1.");
                fi;
                Add(rst, bott[bottnum mod 8 + 1]);
            elif n = 2 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo;
                    Add(rst, bottcomplex[bottnum mod 2 + 1]);
                elif a[1] = 0 then
                    bottnum := cliffordinfo + 1;
                    Add(rst, bottcomplex[bottnum mod 2 + 1]);
                elif a[1] = 1 then
                    bottnum := cliffordinfo + 2;
                    Add(rst, bott[bottnum mod 8 + 1]);
                elif a[1] = -1 then
                    bottnum := cliffordinfo - 2;
                    Add(rst, bott[bottnum mod 8 + 1]);
                else
                    Error("Classification: a[1] must be 1, 0, -1 or unbound when n = 2.");
                fi;
            elif n = 3 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo + 4;
                elif a[1] = 1 then
                    bottnum := cliffordinfo - 3;
                elif a[1] = -1 then
                    bottnum := cliffordinfo + 3;
                else
                    Error("Classification: a[1] must be 1, -1 or unbound when n = 3.");
                fi;
                Add(rst, bott[bottnum mod 8 + 1]);
            else 
                Error("Classification: n must be 1, 2 or 3.");
            fi;
        od;      

        return rst;  
    end 
);

# It returns the classification abelian group.
InstallMethod( Classification, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        return FGAb(ClassificationInfo(A));
    end 
);

# It returns a list of number
InstallMethod( ClassificationSymmetryClass, "for a twisted group Clifford algebra", [ IsTwistedGroupCliffordAlgebra ], 
    function(A)
        local bott, bottcomplex, V, cliffordinfo, WAinfo, rst, info, D, Dinfo, n, a, bottnum;

        bott := List([0..7], n -> ["real", n]);
        bottcomplex := List([0..7], n -> ["complex", n]);
        V := SymmetryInfo(A).V;
        cliffordinfo := SignatureOfMetric(V)[2] - SignatureOfMetric(V)[1];

        WAinfo := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);
        rst := [];
        for info in WAinfo do
            D := info.D;
            Dinfo := WhichRealZ2NGradedDivisionAlgebra(D);
            n := Dinfo[1];
            a := Dinfo[2];

            if n = 1 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo;
                elif a[1] = 1 then
                    bottnum := cliffordinfo + 1;
                elif a[1] = -1 then
                    bottnum := cliffordinfo - 1;
                else
                    Error("ClassificationSymmetryClass: a[1] must be 1, -1 or unbound when n = 1.");
                fi;
                Add(rst, bott[bottnum mod 8 + 1]);
            elif n = 2 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo;
                    Add(rst, bottcomplex[bottnum mod 2 + 1]);
                elif a[1] = 0 then
                    bottnum := cliffordinfo + 1;
                    Add(rst, bottcomplex[bottnum mod 2 + 1]);
                elif a[1] = 1 then
                    bottnum := cliffordinfo + 2;
                    Add(rst, bott[bottnum mod 8 + 1]);
                elif a[1] = -1 then
                    bottnum := cliffordinfo - 2;
                    Add(rst, bott[bottnum mod 8 + 1]);
                else
                    Error("ClassificationSymmetryClass: a[1] must be 1, 0, -1 or unbound when n = 2.");
                fi;
            elif n = 3 then
                if Length(a) = 0 then
                    bottnum := cliffordinfo + 4;
                elif a[1] = 1 then
                    bottnum := cliffordinfo - 3;
                elif a[1] = -1 then
                    bottnum := cliffordinfo + 3;
                else
                    Error("ClassificationSymmetryClass: a[1] must be 1, -1 or unbound when n = 3.");
                fi;
                Add(rst, bott[bottnum mod 8 + 1]);
            else 
                Error("ClassificationSymmetryClass: n must be 1, 2 or 3.");
            fi;
        od;      

        return rst;  
    end 
);

# Z2WADecompOfCliffordAlgebraInfo( list )
# For Clifford algebras
# If list has length 1, then the Clifford algebra is over C, otherwise, over R.
InstallMethod( Z2WADecompOfCliffordAlgebraInfo, "for a list", [ IsList ], 
    function(list)
        local dim, p, q, min, D, a, Z2, matrixgrading;

        if Length(list) = 1 then
            q := list[1] mod 2;
            dim := 2^QuoInt(list[1], 2);
            if q = 0 then
                D := RealZ2NDivisionAlgebra(2, [], []);
            elif q = 1 then
                D := RealZ2NDivisionAlgebra(2, [0], []);
            fi;
        elif Length(list) = 2 then
            p := list[1];
            q := list[2];
            min := Minimum(p, q);
            dim := 2^min;
            p := p - min;
            q := q - min;
            if p = 0 then
                dim := dim * 16^(QuoInt(q, 8));
                q := q mod 8;
                if q = 0 then
                    D := RealZ2NDivisionAlgebra(1, [], []);
                elif q = 1 then
                    D := RealZ2NDivisionAlgebra(1, [1], []);
                elif q = 2 then
                    D := RealZ2NDivisionAlgebra(2, [1], []);
                elif q = 3 then
                    D := RealZ2NDivisionAlgebra(3, [-1], []);
                elif q = 4 then
                    D := RealZ2NDivisionAlgebra(3, [], []);
                    dim := dim * 2;
                elif q = 5 then
                    D := RealZ2NDivisionAlgebra(3, [1], []);
                    dim := dim * 2;
                elif q = 6 then
                    D := RealZ2NDivisionAlgebra(2, [-1], []);
                    dim := dim * 4;
                elif q = 7 then
                    D := RealZ2NDivisionAlgebra(1, [-1], []);
                    dim := dim * 8;
                fi;
            elif q = 0 then
                dim := dim * 16^(QuoInt(p, 8));
                p := p mod 8;
                if p = 0 then
                    D := RealZ2NDivisionAlgebra(1, [], []);
                elif p = 1 then
                    D := RealZ2NDivisionAlgebra(1, [-1], []);
                elif p = 2 then
                    D := RealZ2NDivisionAlgebra(2, [-1], []);
                elif p = 3 then
                    D := RealZ2NDivisionAlgebra(3, [1], []);
                elif p = 4 then
                    D := RealZ2NDivisionAlgebra(3, [], []);
                    dim := dim * 2;
                elif p = 5 then
                    D := RealZ2NDivisionAlgebra(3, [-1], []);
                    dim := dim * 2;
                elif p = 6 then
                    D := RealZ2NDivisionAlgebra(2, [1], []);
                    dim := dim * 4;
                elif p = 7 then
                    D := RealZ2NDivisionAlgebra(1, [1], []);
                    dim := dim * 8; 
                fi;
            fi;   
        fi;
        a := WhichRealZ2NGradedDivisionAlgebra(D)[2];
        Z2 := GroupOfZ2N(1);
        if Length(a) = 0 and dim > 1 then
            matrixgrading := Concatenation(List(Elements(Z2), x -> List([1..dim/2], y -> x)));
        else
            matrixgrading := List([1..dim], x -> One(Z2));
        fi;

        return rec( D := D, dim := dim, matrixgrading := matrixgrading );
    end 
);

InstallMethod(PhiInverse, "for a algebra homomorphism and a matrix", [ IsAlgebraHomomorphism, IsMatrix ],
    function(rho, f)
        local CG, matalg, G, omega, D, rst, g, a, a_inv, iunit;

        CG := Source(rho);
        matalg := Range(rho);
        G := UnderlyingGroup(CG);
        omega := SymmetryInfo(CG).omega;
        D := ActingAlgebraOfFreeModule(matalg);
        iunit := ImaginaryUnit(CG);

        rst := Zero(CG);
        for g in G do
            a := TwistedGroupAlgebraElement(CG, g);
            a_inv := TwistedGroupAlgebraElement(CG, g^(-1));
            rst := rst + AsCyclotomic(-omega(g^(-1), g)) * ( CoefficientOfOne(D, TraceMat(rho(a_inv) * f)) * a - CoefficientOfOne(D, TraceMat(rho(iunit * a_inv) * f)) * iunit * a );
        od;
        rst := DimensionsMat(rho(One(CG)))[1] * Dimension(D)/(2 * Size(G)) * rst;
        
        return rst;
    end 
);

# Shared exact restriction engine for subgroup and Clifford forgetting.
# All K coordinates use the standard graded columns of the complete WA map.

# FFSPTClassificationGradingMatrix( rho, grading, square )
# Return an internal matrix implementing grading with the requested square.
# This fixes the square only; its sign is calibrated against complete WA below.
InstallGlobalFunction(FFSPTClassificationGradingMatrix, function(rho, grading, square)
    local D, type, q;
    D := ActingAlgebraOfFreeModule(Range(rho));
    type := WhichRealZ2NGradedDivisionAlgebra(D);
    if IsEmpty(type[2]) then
        q := DiagonalMat(List(grading,function(g)
            if IsOne(g) then return One(D); else return -One(D); fi;
        end));
    else
        q := GradingElement(D)*One(Range(rho));
    fi;
    if q^2 <> square*One(Range(rho)) then
        if type[1] <> 2 then Error("classification: invalid internal grading square"); fi;
        q := GeneratorsOfD0(D)[1]*q;
    fi;
    if q^2 <> square*One(Range(rho)) then Error("classification: grading normalization failed"); fi;
    return q;
end);

# Cached per algebra: small internal WA blocks and ordinary scalar characters.
# Integer grading data is deliberately separate: a parity-valued map does not
# require any complete WA decomposition of its source.
# FFSPTClassificationTraceData( A )
# Return/cache ordinary trace data in ClassificationInfo(A) order. Normalizing
# by the target simple real dimension later converts traces into multiplicities.
InstallMethod(FFSPTClassificationTraceData, [IsTwistedGroupCliffordAlgebra], function(A)
    local data, info, maps, moduli, V, cl, clinfo, i, entry, tensor, cg,ri,g,rg;
    info := Z2WADecompOfUnderlyingTwistedGroupAlgebraInfo(A);
    maps := Z2WADecompOfUnderlyingTwistedGroupAlgebra(A);
    moduli := ClassificationInfo(A);
    V := SymmetryInfo(A).V;
    cl := CliffordAlgebraFromGroupAlgebraModule(V);
    clinfo := Z2WADecompOfCliffordAlgebraInfo(SignatureOfMetric(V));
    data := rec(algebra:=A,moduli:=moduli,V:=V,clifford:=cl,volume:=GradingElement(cl),
        parity:=Dimension(V) mod 2,orientation:=Determinant(V),
        groups:=Elements(UnderlyingGroup(A)),internalInfo:=info,components:=[]);
    for i in [1..Length(moduli)] do
        tensor := SuperTensorProductInfo(clinfo.D,info[i].D)[1];
        entry := rec(modulus:=moduli[i],rho:=maps[i],D:=info[i].D,
            matrixSize:=clinfo.dim*info[i].dim*tensor.dim);
        entry.simpleDimension := entry.matrixSize*Dimension(tensor.D);
        # Tr_R(left multiplication on the full block) / full matrix size.
        entry.traceScale := Dimension(cl)*info[i].dim*Dimension(info[i].D)/entry.matrixSize;
        if moduli[i] = 2 then
            entry.probe := PhiInverse(maps[i],One(Range(maps[i])));
        fi;
        if moduli[i] <> 1 then
            cg := Source(maps[i]);
            ri := maps[i](ImaginaryUnit(cg));
            entry.characters := [];
            for g in data.groups do
                rg := maps[i](TwistedGroupAlgebraElement(cg,g));
                Add(entry.characters,[CoefficientOfOne(entry.D,TraceMat(rg)),
                    CoefficientOfOne(entry.D,TraceMat(ri*rg))]);
            od;
        fi;
        Add(data.components,entry);
    od;
    return data;
end);

# v*q is an inner grading but may be minus the canonical column grading.
# Compare in the separated factor of the actual complete WA map, not by an
# inverse physical-algebra expansion. This fixes the sign once per algebra.
# FFSPTClassificationGradedTraceData( A )
# Return/cache signed trace data for Z factors, with fail in all other slots.
# Full WA is evaluated first so the separated map cache is available.
InstallMethod(FFSPTClassificationGradedTraceData, [IsTwistedGroupCliffordAlgebra], function(A)
    local data, full, separated, sep, square, result, i, component, entry,
          q, lift, image, Dfull, expected, ri, g, rg;
    data := FFSPTClassificationTraceData(A);
    full := Z2WedderburnDecomposition(A);
    separated := FFSPTSeparatedWedderburnDecomposition(A);
    sep := Range(SeperationOfVariable(A));
    square := (-1)^data.parity*CoefficientOfOne(data.clifford,data.volume^2);
    result := [];
    for i in [1..Length(data.moduli)] do
        if data.moduli[i]<>0 then Add(result,fail); continue; fi;
        component := data.components[i];
        q := FFSPTClassificationGradingMatrix(component.rho,data.internalInfo[i].matrixgrading,square);
        entry := rec(orientationSign:=1,probe:=PhiInverse(component.rho,q),characters:=[]);
        lift := ObjByExtRep(FamilyObj(One(sep)),ExtRepOfObj(entry.probe));
        lift := Product(GeneratorsOfCliffordAlgebra(sep),One(sep))*lift;
        image := separated[i](lift);
        Dfull := ActingAlgebraOfFreeModule(Range(full[i]));
        expected := DiagonalMat(List(MatrixGrading(Range(full[i])),function(g)
            if IsOne(g) then return One(Dfull); else return -One(Dfull); fi;
        end));
        if image = -expected then
            q := -q; entry.probe := -entry.probe; entry.orientationSign := -1;
        elif image <> expected then
            Error("classification: internal and complete WA gradings are not aligned");
        fi;
        if Length(expected)<>component.matrixSize then Error("classification: inconsistent WA dimensions"); fi;
        entry.grading := q;
        ri := component.rho(ImaginaryUnit(Source(component.rho)));
        for g in data.groups do
            rg := component.rho(TwistedGroupAlgebraElement(Source(component.rho),g));
            Add(entry.characters,[CoefficientOfOne(component.D,TraceMat(q*rg)),
                CoefficientOfOne(component.D,TraceMat(q*ri*rg))]);
        od;
        Add(result,entry);
    od;
    return result;
end);

# Embed Clifford monomials using explicitly ordered generator indices. This
# also handles mixed signatures and the negative-before-positive ordering.
# FFSPTEmbedClassificationClifford( a, cl, indices )
# Return the Clifford element obtained by sending the ordered generators of a
# to generators[indices] in cl; preserve product order and coefficients.
InstallGlobalFunction(FFSPTEmbedClassificationClifford, function(a,cl,indices)
    local ext, generators, result, k, monomial, index;
    ext := ExtRepOfObj(a); generators := GeneratorsOfCliffordAlgebra(cl);
    result := Zero(cl);
    for k in [1,3..Length(ext)-1] do
        monomial := One(cl);
        for index in ext[k] do monomial := monomial*generators[indices[index]]; od;
        result := result + ext[k+1]*monomial;
    od;
    return result;
end);

# For the algebra inclusion target -> source, return K(source) -> K(target).
# indices specifies the target Clifford generators inside source. Subgroups
# use all indices; a sphere extension retains just the old V directions.
# FFSPTClassificationRestrictionMatrix( source, target, indices )
# Return a target-by-source integer matrix, with parity rows reduced modulo two.
# Ordinary traces give Z/2 multiplicities; canonical grading traces give signed
# Z multiplicities. Target probes are embedded with the relative separation lifts.
InstallGlobalFunction(FFSPTClassificationRestrictionMatrix, function(source,target,indices)
    local sourceModuli, targetModuli, m, S, T, SG, TG, embeddedVolume, twists,
          g, lift, parity, position, j, targetEntry, ext, k, coefficient,
          realPart, imagPart, weight, terms, i, sourceEntry, term, character,
          value, sourceSignature, targetSignature;
    sourceModuli := ClassificationInfo(source); targetModuli := ClassificationInfo(target);
    m := List(targetModuli,x->List(sourceModuli,y->0));
    if ForAll(sourceModuli,x->x=1) or ForAll(targetModuli,x->x=1) then return m; fi;
    S := FFSPTClassificationTraceData(source); T := FFSPTClassificationTraceData(target);
    if 0 in sourceModuli and 0 in targetModuli then
        SG := FFSPTClassificationGradedTraceData(source);
        TG := FFSPTClassificationGradedTraceData(target);
    fi;
    if not IsSubgroup(UnderlyingGroup(source),UnderlyingGroup(target))
       or Length(indices)<>Dimension(T.V) or Length(Set(indices))<>Length(indices) then
        Error("classification: invalid restriction inclusion");
    fi;
    sourceSignature := SignatureOfMetric(S.V); targetSignature := SignatureOfMetric(T.V);
    if not ForAll([1..Length(indices)],k->indices[k]>=1 and indices[k]<=Dimension(S.V)
        and ((k<=targetSignature[1])=(indices[k]<=sourceSignature[1]))) then
        Error("classification: Clifford inclusion does not preserve the metric");
    fi;
    embeddedVolume := FFSPTEmbedClassificationClifford(T.volume,S.clifford,indices);
    twists := [];
    for g in T.groups do
        # After separation, the same physical g is lift_V(g)*g_internal.
        # Hence j(g_internal_target)=lift_target(g)^(-1)*lift_source(g)*g_internal_source.
        lift := FFSPTEmbedClassificationClifford(
            LiftGroupElementToCliffordAlgebra(T.V,g)[2],S.clifford,indices)
            *LiftGroupElementToCliffordAlgebra(S.V,g)[1];
        parity := 0;
        if S.orientation(g)<>T.orientation(g) then parity := 1; fi;
        Add(twists,rec(position:=Position(S.groups,g),
            ordinary:=CoefficientOfOne(S.clifford,lift),
            graded:=(-1)^(S.parity*(T.parity+parity))
                *CoefficientOfOne(S.clifford,S.volume*embeddedVolume*lift)));
    od;
    for j in [1..Length(targetModuli)] do
        if targetModuli[j]=1 or (targetModuli[j]=0 and not 0 in sourceModuli) then continue; fi;
        targetEntry := T.components[j];
        if targetModuli[j]=0 then ext := ExtRepOfObj(TG[j].probe);
        else ext := ExtRepOfObj(targetEntry.probe); fi;
        terms := [];
        for k in [1,3..Length(ext)-1] do
            if IsEmpty(ext[k]) then g := One(UnderlyingGroup(target)); else g := ext[k][1]; fi;
            position := Position(T.groups,g);
            coefficient := AsCyclotomic(ext[k+1]);
            realPart := (coefficient+ComplexConjugate(coefficient))/2;
            imagPart := (coefficient-ComplexConjugate(coefficient))/(2*E(4));
            if targetModuli[j]=0 then weight := twists[position].graded;
            else weight := twists[position].ordinary; fi;
            if not IsZero(weight) then
                Add(terms,rec(position:=twists[position].position,
                    real:=weight*realPart,imag:=weight*imagPart));
            fi;
        od;
        for i in [1..Length(sourceModuli)] do
            if sourceModuli[i]=1 or (targetModuli[j]=0 and sourceModuli[i]=2) then continue; fi;
            sourceEntry := S.components[i]; value := 0;
            for term in terms do
                if targetModuli[j]=0 then character := SG[i].characters[term.position];
                else character := sourceEntry.characters[term.position]; fi;
                value := value + term.real*character[1] + term.imag*character[2];
            od;
            value := sourceEntry.traceScale/targetEntry.simpleDimension*value;
            if not IsInt(value) then Error("classification: restriction multiplicity is not integral: ",value); fi;
            if targetModuli[j]=2 then value := value mod 2; fi;
            m[j][i] := value;
        od;
    od;
    return m;
end);

# ClassificationOfSubgroupInfo( A, H )
# Restrict the complete symmetry algebra to H while retaining all Clifford
# directions. Return B, the K(A)->K(B) matrix/mapping and its kernel in K(A).
InstallMethod(ClassificationOfSubgroupInfo, [IsTwistedGroupCliffordAlgebra,IsGroup], function(A,H)
    local B,m,mapping;
    B := SubalgebraBySubgroup(A,H);
    m := FFSPTClassificationRestrictionMatrix(A,B,[1..Dimension(SymmetryInfo(A).V)]);
    mapping := FGAbHomomorphism(Classification(A),Classification(B),m);
    return rec(matrix:=m,B:=B,mapping:=mapping,kernel:=Kernel(mapping));
end);

# ClassificationOfMoreSphereInfo( A, W )
# Build B from V plus W and forget the added Clifford directions. Return the
# K(B)->K(A) matrix/mapping and its image in K(A); group elements are retained.
InstallMethod(ClassificationOfMoreSphereInfo, [IsTwistedGroupCliffordAlgebra,IsLeftTwistedGroupAlgebraModule], function(A,W)
    local V,B,p,q,indices,m,mapping;
    V := SymmetryInfo(A).V;
    B := TwistedGroupCliffordAlgebra(SymmetryInfo(A),[V,W]);
    p := SignatureOfMetric(V)[1]; q := SignatureOfMetric(V)[2];
    # Direct sums order negative generators before positive ones. Old positive
    # V directions therefore move past the negative W directions.
    indices := Concatenation([1..p],List([1..q],k->p+SignatureOfMetric(W)[1]+k));
    m := FFSPTClassificationRestrictionMatrix(B,A,indices);
    mapping := FGAbHomomorphism(Classification(B),Classification(A),m);
    return rec(matrix:=m,B:=B,mapping:=mapping,images:=Images(mapping));
end);

# ClassificationOfSubgroup( A, H )
# Return the kernel of the subgroup restriction as a subgroup of Classification(A).
InstallMethod(ClassificationOfSubgroup, [IsTwistedGroupCliffordAlgebra,IsGroup],
    function(A,H) return ClassificationOfSubgroupInfo(A,H).kernel; end);

# InducedMappingOnClassification( A, H )
# Return the subgroup restriction homomorphism itself.
InstallMethod(InducedMappingOnClassification, [IsTwistedGroupCliffordAlgebra,IsGroup],
    function(A,H) return ClassificationOfSubgroupInfo(A,H).mapping; end);

# ClassificationOfMoreSphere( A, W )
# Return the image of the Clifford-forgetting map inside Classification(A).
InstallMethod(ClassificationOfMoreSphere, [IsTwistedGroupCliffordAlgebra,IsLeftTwistedGroupAlgebraModule],
    function(A,W) return ClassificationOfMoreSphereInfo(A,W).images; end);
