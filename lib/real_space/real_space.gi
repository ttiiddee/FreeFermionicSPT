# All coordinates use the REFERENCE grading on the flip module.  In particular
# the difference of the two whole-module classes is NOT used (it loses Z/2).

# FFSPTRSAdjoint( m )
# Return conjugate transpose of a finite complex matrix.
InstallGlobalFunction(FFSPTRSAdjoint, m -> TransposedMat(List(m, r -> List(r, ComplexConjugate))));

# FFSPTRSConjugate( m )
# Return entrywise conjugation for the semilinear group composition rule.
InstallGlobalFunction(FFSPTRSConjugate, m -> List(m, r -> List(r, ComplexConjugate)));
# FFSPTRSSign( g )
# Convert a multiplicative Z2 grading element to +1 or -1.
InstallGlobalFunction(FFSPTRSSign, function(g) if IsOne(g) then return 1; else return -1; fi; end);

# FFSPTRSGroupMatrices( A, rep )
# Expand generator matrices to Elements(G) order, checking antiunitary flags and
# U_g conjugate^s(g)(U_h)=exp(2*pi*i*omega(g,h))*U_(gh) along the Cayley traversal.
InstallGlobalFunction(FFSPTRSGroupMatrices, function(A, rep)
    local info, elms, gens, result, id, queue, pos, i, j, k, g, phase, m;
    info := SymmetryInfo(A); elms := Elements(info.G);
    gens := GeneratorsOfGroup(info.G); id := IdentityMat(Length(rep.M));
    if Length(rep.gensG) <> Length(gens) then
        Error("RS: gensG must follow GeneratorsOfGroup(UnderlyingGroup(A))");
    fi;
    for j in [1..Length(gens)] do
        if (rep.gensG[j][2] = 1) <> (not IsOne(info.s(gens[j])))
           or not rep.gensG[j][2] in [0,1] then Error("RS: wrong antiunitary flag"); fi;
    od;
    result := []; pos := Position(elms, One(info.G));
    result[pos] := id; queue := [pos];
    for i in queue do
        for j in [1..Length(gens)] do
            g := elms[i] * gens[j]; k := Position(elms, g);
            m := rep.gensG[j][1];
            if not IsOne(info.s(elms[i])) then m := FFSPTRSConjugate(m); fi;
            phase := AsCyclotomic(info.omega(elms[i], gens[j]));
            m := result[i] * m / phase;
            if IsBound(result[k]) then
                if result[k] <> m then Error("RS: projective group relations fail"); fi;
            else
                result[k] := m; Add(queue, k);
            fi;
        od;
    od;
    return result;
end);

# An algebra element is a sum of semilinear monomials.  Return its linear and
# antilinear coefficient matrices separately, never discard antiunitarity.
# FFSPTRSEvaluate( A, a, rep, groups )
# Evaluate a in the supplied representation as [linear,antilinear] coefficient
# matrices, where the second matrix is followed by complex conjugation.
InstallGlobalFunction(FFSPTRSEvaluate, function(A, a, rep, groups)
    local ext, n, lin, anti, k, mon, x, mat, flag, b, q, idx, elms;
    ext := ExtRepOfObj(a); n := Length(rep.M);
    lin := NullMat(n,n); anti := NullMat(n,n); elms := Elements(UnderlyingGroup(A));
    for k in [1,3..Length(ext)-1] do
        mon := ext[k]; mat := AsCyclotomic(ext[k+1]) * IdentityMat(n); flag := false;
        for x in mon do
            if IsInt(x) then b := rep.gensCl[x]; q := false;
            else
                idx := Position(elms,x); b := groups[idx];
                q := not IsOne(SymmetryInfo(A).s(x));
            fi;
            if flag then b := FFSPTRSConjugate(b); fi;
            mat := mat * b; flag := flag <> q;
        od;
        if flag then anti := anti + mat; else lin := lin + mat; fi;
    od;
    return [lin,anti];
end);

# RSClassificationData( A )
# Invert the complete WA map on grading/identity blocks to produce exact probes.
# Return/cache their simple real dimensions and all module projections.
InstallMethod(RSClassificationData, [IsTwistedGroupCliffordAlgebra], function(A)
    local wa, basis, flatten, imageRows, info, dims, probes, i, j, f, target,
          coeff, a, m, grading, D, V, zeroCl, cache, projections, p;
    if WhichCliffordAlgebra(A)[1] <> 0 then
        Error("RS: this frontend uses self-adjoint positive Clifford generators");
    fi;
    V := SymmetryInfo(A).V;
    if Dimension(V) = 0 then
        # The old Pin helper has an IsMatrix dispatch, which excludes [].
        # Its mathematically unique zero-dimensional lift is the identity.
        # Fill only this module's existing cache, without changing old methods.
        zeroCl := CliffordAlgebraFromGroupAlgebraModule(V);
        cache := LiftGroupElementToCliffordAlgebraCache(V);
        for i in [1..Size(UnderlyingGroup(ActingAlgebra(V)))] do
            cache[i] := [One(zeroCl),One(zeroCl)];
        od;
    fi;
    wa := Z2WedderburnDecomposition(A); basis := BasisVectors(Basis(A));
    info := ClassificationInfo(A);
    if Length(wa) <> Length(info) then Error("RS: inconsistent WA component order"); fi;
    flatten := function(m, D)
        return Concatenation(List(Concatenation(m), x -> Coefficients(Basis(D),x)));
    end;
    imageRows := List(basis, b -> Concatenation(List(wa,
        f -> flatten(f(b),ActingAlgebraOfFreeModule(Range(f))))));
    if Sum(wa,f->Dimension(Range(f))) <> Dimension(A) or RankMat(imageRows) <> Dimension(A) then
        Error("RS: WA maps are not a full real algebra decomposition");
    fi;
    dims := List(wa, f -> Length(One(Range(f))) * Dimension(ActingAlgebraOfFreeModule(Range(f))));
    probes := [];
    for i in [1..Length(info)] do
        if info[i] = 1 then Add(probes,Zero(A)); continue; fi;
        target := [];
        for j in [1..Length(wa)] do
            f := wa[j]; D := ActingAlgebraOfFreeModule(Range(f));
            m := Zero(Range(f));
            if i = j then
                m := One(Range(f));
                if info[i] = 0 then
                    # A Z factor has purely even graded division algebra.
                    if not IsEmpty(WhichRealZ2NGradedDivisionAlgebra(D)[2]) then
                        Error("RS: integer component is not an even division algebra: ",
                              WhichRealZ2NGradedDivisionAlgebra(D), " generators=", GeneratorsOfGrading(D));
                    fi;
                    grading := MatrixGrading(Range(f));
                    m := DiagonalMat(List(grading, g -> FFSPTRSSign(g)*One(D)));
                fi;
            fi;
            Append(target,flatten(m,D));
        od;
        coeff := SolutionMat(imageRows,target);
        if coeff = fail then Error("RS: unable to invert the exact WA decomposition"); fi;
        a := LinearCombination(basis,coeff);
        # An exact round-trip check also fixes the sign convention of Z factors.
        if Concatenation(List(wa,f -> flatten(f(a),ActingAlgebraOfFreeModule(Range(f))))) <> target then
            Error("RS: exact WA inverse check failed");
        fi;
        Add(probes,a);
    od;
    # Every graded-simple component is needed to identify a representation,
    # including factors with trivial stable classification. They cannot be
    # discarded merely because their final topological coordinate is zero.
    projections := [];
    for i in [1..Length(info)] do
        if info[i] = 0 then p := probes[i]^2;
        elif info[i] = 2 then p := probes[i];
        else
            target := [];
            for j in [1..Length(wa)] do
                f := wa[j]; D := ActingAlgebraOfFreeModule(Range(f));
                m := Zero(Range(f));
                if i = j then m := One(Range(f)); fi;
                Append(target,flatten(m,D));
            od;
            coeff := SolutionMat(imageRows,target);
            if coeff = fail then Error("RS: cannot recover full module projection"); fi;
            p := LinearCombination(basis,coeff);
            if Concatenation(List(wa,f -> flatten(f(p),ActingAlgebraOfFreeModule(Range(f))))) <> target then
                Error("RS: module projection inverse check failed");
            fi;
        fi;
        if p^2 <> p or ForAny(projections,q->p*q<>Zero(A) or q*p<>Zero(A)) then
            Error("RS: full module projections are not orthogonal idempotents");
        fi;
        Add(projections,p);
    od;
    if Sum(projections) <> One(A) then Error("RS: incomplete module projections"); fi;
    return rec(moduli:=info, realDimensions:=dims, probes:=probes,
               moduleDivisionDimensions:=List(wa,f->Dimension(ActingAlgebraOfFreeModule(Range(f)))),
               moduleProjections:=projections, moduleParityPairs:=List(info,x->x=0));
end);

# FFSPTRSCyclotomic( x )
# Encode x as [conductor, [[numerator,denominator],...]] for exact JSON transport.
InstallGlobalFunction(FFSPTRSCyclotomic, function(x)
    local c, N;
    if not IsCyc(x) then x := AsCyclotomic(x); fi;
    N := Conductor(x); c := CoeffsCyc(x,N);
    return [N,List(c,q->[NumeratorRat(q),DenominatorRat(q)])];
end);

# Exact ordinary real commutant of a canonical GRADED simple module.
# Removing the reference-grading constraint is essential: the Hamiltonian
# can mix the two grading orientations. A basis starting with 1 is orthogonal
# for Re Tr(X*Y)/complex_dim, without introducing algebraic square roots.
# FFSPTRSCommutantData( model, expectedDimension )
# Return an exact real commutant basis, norms, multiplication, adjoint and grading
# tables for the canonical module. expectedDimension checks the WA normalization.
InstallGlobalFunction(FFSPTRSCommutantData, function(model, expectedDimension)
    local n, units, a, b, x, realvec, equations, kernel, vectors, scalar,
          basis, norms, v, j, coefficient, coordinates, mult, star, grading,
          regularTrace, encmat;
    n := Length(model.M); units := [];
    for a in [1..n] do
        for b in [1..n] do
            x := NullMat(n,n); x[a][b] := 1;
            Add(units,x); Add(units,E(4)*x);
        od;
    od;
    realvec := m -> Concatenation(
        List(Concatenation(m),z->(z+ComplexConjugate(z))/2),
        List(Concatenation(m),z->(z-ComplexConjugate(z))/(2*E(4))));
    equations := List(units,x->Concatenation(
        Concatenation(List(model.gensCl,c->realvec(x*c-c*x))),
        Concatenation(List(model.gensG,function(g)
            if g[2]=1 then return realvec(x*g[1]-g[1]*FFSPTRSConjugate(x));
            else return realvec(x*g[1]-g[1]*x); fi;
        end))));
    if IsEmpty(equations[1]) then kernel := IdentityMat(Length(units));
    else kernel := NullspaceMat(equations); fi;
    if Length(kernel) <> expectedDimension then Error("RS: incorrect simple commutant dimension"); fi;
    vectors := Concatenation([IdentityMat(n)],List(kernel,row->Sum([1..Length(units)],i->row[i]*units[i])));
    scalar := function(a,b)
        local z;
        z := TraceMat(FFSPTRSAdjoint(a)*b);
        return (z+ComplexConjugate(z))/(2*n);
    end;
    basis := []; norms := [];
    for v in vectors do
        for j in [1..Length(basis)] do
            v := v-scalar(basis[j],v)/norms[j]*basis[j];
        od;
        if v <> NullMat(n,n) then Add(basis,v); Add(norms,scalar(v,v)); fi;
    od;
    if Length(basis) <> expectedDimension or basis[1] <> IdentityMat(n) then
        Error("RS: incomplete orthogonal commutant basis");
    fi;
    coordinates := function(v)
        local result;
        result := List([1..Length(basis)],j->scalar(basis[j],v)/norms[j]);
        if Sum([1..Length(basis)],j->result[j]*basis[j]) <> v then
            Error("RS: commutant multiplication/star/grading failed exact reconstruction");
        fi;
        return result;
    end;
    mult := List(basis,a->List(basis,b->coordinates(a*b)));
    star := List(basis,a->coordinates(FFSPTRSAdjoint(a)));
    grading := List(basis,a->coordinates(model.M*a*model.M));
    for a in [1..Length(basis)] do
        regularTrace := Sum([1..Length(basis)],j->mult[a][j][j]);
        if 2*n/expectedDimension*regularTrace <> 2*n*scalar(IdentityMat(n),basis[a]) then
            Error("RS: simple-module and regular-commutant trace normalization disagree");
        fi;
    od;
    encmat := m->List(m,row->List(row,FFSPTRSCyclotomic));
    return rec(dimension:=expectedDimension, basis:=List(basis,encmat),
               squaredNorms:=List(norms,FFSPTRSCyclotomic),
               multiplication:=List(mult,m->List(m,row->List(row,FFSPTRSCyclotomic))),
               adjoint:=encmat(star), grading:=encmat(grading));
end);

# RSClassifyMass( A, rep, m[, options] )
# Read the relative flat-mass class with reference e=rep.M. The exact path uses
# ker(m+e) as the reference-flip module; integer traces include e and the canonical
# grading probe, while parity traces count simple modules modulo two.
# m=e gives zero, and m=-e gives the class of the reference graded module.
InstallGlobalFunction(RSClassifyMass, function(arg)
    local n, e, id, zero, adj, info, groups, i, j, g, hsign, cl, Vmat,
          basis, P, pp, z, value, coords, data, cls, expected,A,rep,mass,options;
    if not Length(arg) in [3,4] then Error("usage: RSClassifyMass(A,rep,m[,options])"); fi;
    A:=arg[1]; rep:=arg[2]; mass:=arg[3]; options:=rec();
    if Length(arg)=4 then options:=arg[4]; fi;
    if not IsRecord(options) then Error("RS: options must be a record"); fi;
    if IsBound(options.backend) and options.backend="python" then
        return FFSPTRSClassifyFinite(A,rep,mass,options,true);
    fi;
    if ForAny(RecNames(options),key->key<>"backend")
       or (IsBound(options.backend) and options.backend<>"gap") then
        Error("RS: exact mass reading accepts only backend gap; use backend python for numerical options");
    fi;
    n := Length(rep.M); e := rep.M; id := IdentityMat(n); zero := NullMat(n,n);
    adj := FFSPTRSAdjoint; info := SymmetryInfo(A);
    if DimensionsMat(mass) <> [n,n] or mass <> adj(mass) or mass^2 <> id
       or e <> adj(e) or e^2 <> id then
        Error("RS: mass and reference must be exact self-adjoint involutions");
    fi;
    cl := rep.gensCl;
    if Length(cl) <> Length(GeneratorsOfCliffordAlgebra(A)) then Error("RS: wrong Clifford count"); fi;
    for i in [1..Length(cl)] do
        if cl[i] <> adj(cl[i]) or cl[i]^2 <> id or cl[i]*mass+mass*cl[i] <> zero
           or cl[i]*e+e*cl[i] <> zero then Error("RS: Clifford/mass relations fail"); fi;
        for j in [1..i-1] do
            if cl[i]*cl[j]+cl[j]*cl[i] <> zero then Error("RS: Clifford relations fail"); fi;
        od;
    od;
    groups := FFSPTRSGroupMatrices(A,rep);
    for i in [1..Length(Elements(info.G))] do
        g := Elements(info.G)[i]; hsign := FFSPTRSSign(info.h(g));
        expected := [e,mass];
        if not IsOne(info.s(g)) then expected := List(expected,FFSPTRSConjugate); fi;
        if groups[i]*adj(groups[i]) <> id or groups[i]*expected[1] <> hsign*e*groups[i]
           or groups[i]*expected[2] <> hsign*mass*groups[i] then Error("RS: symmetry/mass relations fail"); fi;
        Vmat := MatrixOfAction(OrthogonalBasis(info.V),TwistedGroupAlgebraElement(ActingAlgebra(info.V),g));
        for j in [1..Length(cl)] do
            expected := cl[j];
            if not IsOne(info.s(g)) then expected := FFSPTRSConjugate(expected); fi;
            if groups[i]*expected <> hsign*Sum([1..Length(cl)],k->Vmat[k][j]*cl[k])*groups[i] then
                Error("RS: group/Clifford covariance fails");
            fi;
        od;
    od;
    # Exact kernel is the lambda -> -1 spectral-window representative.  It is
    # used ONLY with exact matrices, never to threshold noisy eigenvalues.
    basis := NullspaceMat(TransposedMat(mass+e));
    P := zero;
    if not IsEmpty(basis) then
        pp := TransposedMat(basis);
        P := pp * Inverse(adj(pp)*pp) * adj(pp);
    fi;
    data := RSClassificationData(A); coords := [];
    for i in [1..Length(data.moduli)] do
        if data.moduli[i] = 1 then Add(coords,0); continue; fi;
        z := FFSPTRSEvaluate(A,data.probes[i],rep,groups);
        if z[2] <> zero then Error("RS: classification probe is not complex linear"); fi;
        if data.moduli[i] = 0 then value := TraceMat(P*e*z[1]);
        else value := TraceMat(P*z[1]); fi;
        value := (value+ComplexConjugate(value))/data.realDimensions[i];
        if not IsInt(value) then Error("RS: nonintegral module multiplicity"); fi;
        if data.moduli[i] > 0 then value := value mod data.moduli[i]; fi;
        Add(coords,value);
    od;
    cls := Classification(A);
    return rec(coordinates:=coords, classification:=cls, element:=FGAbElement(cls,coords),
               flipDimension:=Length(basis), convention:="reference-flip",status:="classified",
               backend:="gap",coordinateBasis:="complete-wa-reference-grading");
end);

# JSON contains exact cyclotomic coefficients as conductor + rational pairs.
# No executable expressions or lossy decimal algebra data cross the boundary.
# FFSPTRSJSON( x )
# Serialize only the backend's explicit data schema, without evaluating input.
InstallGlobalFunction(FFSPTRSJSON, function(x)
    if IsString(x) and not IsEmpty(x) then
        return Concatenation("\"",ReplacedString(ReplacedString(ReplacedString(x,"\\","\\\\"),"\"","\\\""),"\n","\\n"),"\"");
    elif IsInt(x) then return String(x);
    elif x = true then return "true";
    elif x = false then return "false";
    elif IsList(x) then return Concatenation("[",JoinStringsWithSeparator(List(x,FFSPTRSJSON),","),"]");
    elif IsRecord(x) then return Concatenation("{",JoinStringsWithSeparator(List(RecNames(x),
        k->Concatenation(FFSPTRSJSON(k),":",FFSPTRSJSON(x.(k)))),","),"}");
    fi;
    Error("RS: unsupported JSON value");
end);

# FFSPTRSExportData( A )
# Return the exact algebra data used by the numerical bridge.
# Group/Clifford indices become zero-based for Python; K-factor order is unchanged.
InstallMethod(FFSPTRSExportData,[IsTwistedGroupCliffordAlgebra],function(A)
    local data, info, elms, encmat, term, encode, payload, models;
    data := RSClassificationData(A); info := SymmetryInfo(A); elms := Elements(info.G);
    encmat := m -> List(m,r->List(r,FFSPTRSCyclotomic));
    term := function(mon,coeff)
        local cl,g;
        cl := Filtered(mon,IsInt); g := Filtered(mon,x->not IsInt(x));
        if IsEmpty(g) then g := Position(elms,One(info.G)); else g := Position(elms,g[1]); fi;
        return rec(clifford:=List(cl,i->i-1), group:=g-1, coefficient:=FFSPTRSCyclotomic(coeff));
    end;
    encode := function(a)
        local ext;
        ext := ExtRepOfObj(a);
        return List([1,3..Length(ext)-1],i->term(ext[i],ext[i+1]));
    end;
    models := Hamiltonians(A);
    payload := rec(schema:="freefermionicSPT.real_space.v1",
        moduli:=data.moduli, realDimensions:=data.realDimensions,
        probes:=List(data.probes,encode),
        moduleProjections:=List(data.moduleProjections,encode),
        moduleParityPairs:=data.moduleParityPairs,
        moduleDivisionDimensions:=data.moduleDivisionDimensions,
        canonicalCommutants:=List([1..Length(models)],i->FFSPTRSCommutantData(models[i],data.moduleDivisionDimensions[i])),
        dimension:=Length(GeneratorsOfCliffordAlgebra(A)),
        identity:=Position(elms,One(info.G))-1,
        generators:=List(GeneratorsOfGroup(info.G),g->Position(elms,g)-1),
        multiplication:=List(elms,g->List(elms,k->Position(elms,g*k)-1)),
        antiunitary:=List(elms,g->not IsOne(info.s(g))),
        odd:=List(elms,g->not IsOne(info.h(g))),
        multiplier:=List(elms,g->List(elms,k->FFSPTRSCyclotomic(AsCyclotomic(info.omega(g,k))))),
        cliffordAction:=List(elms,g->encmat(MatrixOfAction(OrthogonalBasis(info.V),
            TwistedGroupAlgebraElement(ActingAlgebra(info.V),g)))),
        canonicalModels:=List(models,m->rec(reference:=encmat(m.M),clifford:=List(m.gensCl,encmat),
            generators:=List(m.gensG,p->encmat(p[1])))));
    return payload;
end);

