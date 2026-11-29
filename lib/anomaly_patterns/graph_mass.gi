# Stable path compatibility on finite G-CW graphs. No two-cell filling is used.
# References and transports are exact matrices. A failed reference construction
# within the resource/field limits is unresolved, never a topological obstruction.

# FFSPTAPContains( K, coordinates, moduli )
# Integer lattice membership, including ambient cyclic relations.
InstallGlobalFunction(FFSPTAPContains,function(K,coordinates,moduli)
    local rows,j,v;
    rows:=List(GeneratorsOfAdditiveGroup(K),g->List(ExtRepOfObj(g)));
    for j in [1..Length(moduli)] do
        if moduli[j]>0 then
            v:=List(moduli,x->0); v[j]:=moduli[j]; Add(rows,v);
        fi;
    od;
    if IsEmpty(rows) then return ForAll(coordinates,IsZero); fi;
    return SolutionIntMat(rows,coordinates)<>fail;
end);

# FFSPTAPBlockDiagonal( parts )
# Exact direct sum of square matrices in the supplied order.
InstallGlobalFunction(FFSPTAPBlockDiagonal,function(parts)
    local out,offset,m,ix;
    out:=NullMat(Sum(parts,Length),Sum(parts,Length)); offset:=0;
    for m in parts do
        ix:=[offset+1..offset+Length(m)];
        out{ix}{ix}:=m; offset:=offset+Length(m);
    od;
    return out;
end);

# FFSPTAPUnitaryHamiltonians( A [, indices] )
# Canonical graded representations need not use an orthonormal basis (e.g. Td).
# Average over the reference/Clifford involutions and then the finite group,
# including conjugation for antiunitary elements, before exact Gram-Schmidt.
# This makes the full graded representation a star representation and preserves
# the canonical K generators. Already self-adjoint Clifford data leave the
# first average equal to the identity, recovering the group-only formula.
# Return fail when a required normalization is unavailable over cyclotomics.
InstallGlobalFunction(FFSPTAPUnitaryHamiltonians,function(arg)
    local A,models,indices,index,result,rep,groups,info,els,id,Q,Qcl,basis,v,w,norm,root,C,Cinv,p,i;
    A:=arg[1]; models:=Hamiltonians(A); indices:=[1..Length(models)];
    if Length(arg)=2 then indices:=arg[2]; fi;
    if HasAnomalyPathHamiltonians(A) then result:=AnomalyPathHamiltonians(A);
    else result:=[]; SetAnomalyPathHamiltonians(A,result); fi;
    info:=SymmetryInfo(A); els:=Elements(info.G);
    for index in indices do
        if IsBound(result[index]) then continue; fi;
        rep:=models[index];
        id:=IdentityMat(Length(rep.M));
        if ForAll(rep.gensG,g->g[1]*FFSPTRSAdjoint(g[1])=id)
            and rep.M=FFSPTRSAdjoint(rep.M)
            and ForAll(rep.gensCl,c->c=FFSPTRSAdjoint(c)) then result[index]:=rep;
        else
            groups:=FFSPTRSGroupMatrices(A,rep);
            Qcl:=id;
            for p in Concatenation([rep.M],rep.gensCl) do
                Qcl:=(Qcl+FFSPTRSAdjoint(p)*Qcl*p)/2;
            od;
            Q:=0*id;
            for i in [1..Length(els)] do
                p:=FFSPTRSAdjoint(groups[i])*Qcl*groups[i];
                if not IsOne(info.s(els[i])) then p:=FFSPTRSConjugate(p); fi;
                Q:=Q+p;
            od;
            Q:=Q/Length(els); basis:=[];
            for i in [1..Length(id)] do
                v:=ShallowCopy(id[i]);
                for w in basis do v:=v-(List(w,ComplexConjugate)*Q*v)*w; od;
                norm:=List(v,ComplexConjugate)*Q*v;
                root:=PariSqrt(norm : returnFail:=true);
                if root=fail or root*ComplexConjugate(root)<>norm then return fail; fi;
                Add(basis,v/root);
            od;
            C:=TransposedMat(basis); Cinv:=Inverse(C);
            p:=rec(M:=Cinv*rep.M*C,gensCl:=List(rep.gensCl,c->Cinv*c*C),
                gensG:=List(rep.gensG,function(g)
                    if g[2]=1 then return [Cinv*g[1]*FFSPTRSConjugate(C),g[2]];
                    else return [Cinv*g[1]*C,g[2]]; fi;
                end));
            if FFSPTRSAdjoint(C)*Q*C<>id or
                not ForAll(p.gensG,g->g[1]*FFSPTRSAdjoint(g[1])=id) or
                p.M<>FFSPTRSAdjoint(p.M) or
                not ForAll(p.gensCl,c->c=FFSPTRSAdjoint(c)) then
                Error("exact invariant-metric normalization failed");
            fi;
            result[index]:=p;
        fi;
    od;
    return result;
end);

# FFSPTAPBulk( A, coordinates, limit )
# Signed representative in the canonical Classification basis. A negative
# coefficient reverses the grading M, keeping the physical symmetry matrices.
InstallGlobalFunction(FFSPTAPBulk,function(A,coordinates,limit)
    local models,parts,i,j,p,dimension;
    models:=Hamiltonians(A); parts:=[];
    dimension:=Sum([1..Length(models)],i->AbsInt(coordinates[i])*Length(models[i].M));
    if dimension=0 or dimension>limit then return fail; fi;
    models:=FFSPTAPUnitaryHamiltonians(A,Filtered([1..Length(models)],i->coordinates[i]<>0));
    if models=fail then return fail; fi;
    for i in [1..Length(models)] do for j in [1..AbsInt(coordinates[i])] do
        p:=ShallowCopy(models[i]); if coordinates[i]<0 then p.M:=-p.M; fi;
        Add(parts,p);
    od; od;
    return rec(M:=FFSPTAPBlockDiagonal(List(parts,p->p.M)),
        gensCl:=List([1..Length(parts[1].gensCl)],j->FFSPTAPBlockDiagonal(List(parts,p->p.gensCl[j]))),
        gensG:=List([1..Length(parts[1].gensG)],j->
            [FFSPTAPBlockDiagonal(List(parts,p->p.gensG[j][1])),parts[1].gensG[j][2]]));
end);

# FFSPTAPPathContext( aps )
# Cache restrictions, branch maps and successful references on this poset.
# The extra positive Clifford generator is the FROZEN bulk M, not a new
# physical spatial direction. Its coefficient representation is trivial.
InstallGlobalFunction(FFSPTAPAlgebraPathContext,function(A)
    local info,trivial,ctx;
    if HasAnomalyPathAlgebraContext(A) then return AnomalyPathAlgebraContext(A); fi;
    info:=SymmetryInfo(A);
    trivial:=LeftTrivialGroupAlgebraModule(ActingAlgebra(info.V),1);
    SetOrthogonalBasis(trivial,Basis(trivial)); SetSignatureOfMetric(trivial,[0,1]);
    ctx:=rec(A:=A,info:=info,elms:=Elements(info.G),
        B:=TwistedGroupCliffordAlgebra(info,[info.V,trivial]),
        subgroups:=[],transports:=[],bulks:=[]);
    SetAnomalyPathAlgebraContext(A,ctx); return ctx;
end);

# Add the geometry-specific graph catalog without duplicating algebra caches.
InstallGlobalFunction(FFSPTAPPathContext,function(aps)
    local ctx;
    if HasAnomalyPathContext(aps) then return AnomalyPathContext(aps); fi;
    ctx:=ShallowCopy(FFSPTAPAlgebraPathContext(AnomalyPatternAlgebra(aps)));
    ctx.graphs:=FFSPTAPGraphCatalog(ctx.A,AnomalyPatternGeometry(aps));
    SetAnomalyPathContext(aps,ctx); return ctx;
end);

# FFSPTAPNode( context, H )
# K(A)->K(A|H) tests vertex existence; K(B|H) parameterizes boundary branches.
InstallGlobalFunction(FFSPTAPNode,function(ctx,H)
    local item,r;
    item:=First(ctx.subgroups,x->x.H=H);
    if item<>fail then return item; fi;
    r:=ClassificationOfSubgroupInfo(ctx.A,H);
    item:=rec(H:=H,bulkRestriction:=r,B:=SubalgebraBySubgroup(ctx.B,H));
    item.moduli:=ClassificationInfo(item.B);
    Add(ctx.subgroups,item); return item;
end);

# FFSPTAPTransport( context, H, K, g )
# Map boundary branch coordinates from H to K <= g H g^-1. Transport the
# entire graded module, retaining anti-linearity, omega and Clifford axes.
InstallGlobalFunction(FFSPTAPTransport,function(ctx,H,K,g)
    local cached,source,target,info,models,columns,rep,groups,els,Rinv,sign,anti,
        cc,moved,cl,gg,a,b,phase,result,j;
    cached:=First(ctx.transports,x->x.H=H and x.K=K and x.g=g);
    if cached<>fail then return cached.matrix; fi;
    source:=FFSPTAPNode(ctx,H); target:=FFSPTAPNode(ctx,K);
    # Equal subgroups can have different generator lists. Representations must
    # follow the exact group objects stored on the cached source/target algebras.
    H:=UnderlyingGroup(source.B); K:=UnderlyingGroup(target.B);
    if IsOne(g) then
        if H=K then result:=IdentityMat(Length(source.moduli));
        else result:=FFSPTClassificationRestrictionMatrix(source.B,target.B,
            [1..Dimension(SymmetryInfo(source.B).V)]); fi;
    elif ForAll(source.moduli,x->x=1) or ForAll(target.moduli,x->x=1) then
        result:=NullMat(Length(target.moduli),Length(source.moduli));
    else
        info:=SymmetryInfo(ctx.B); els:=Elements(H);
        Rinv:=Inverse(MatrixOfAction(OrthogonalBasis(info.V),
            TwistedGroupAlgebraElement(ActingAlgebra(info.V),g)));
        sign:=FFSPTRSSign(info.h(g)); anti:=not IsOne(info.s(g));
        cc:=function(m) if anti then return FFSPTRSConjugate(m); else return m; fi; end;
        models:=FFSPTAPUnitaryHamiltonians(source.B,
            Filtered([1..Length(source.moduli)],j->source.moduli[j]<>1)); columns:=[];
        if models=fail then return fail; fi;
        for j in [1..Length(source.moduli)] do
            if source.moduli[j]=1 then Add(columns,List(target.moduli,x->0));
            else
                rep:=models[j]; groups:=FFSPTRSGroupMatrices(source.B,rep);
                cl:=List([1..Length(rep.gensCl)],i->sign*cc(
                    Sum([1..Length(rep.gensCl)],k->Rinv[k][i]*rep.gensCl[k])));
                gg:=[];
                for a in GeneratorsOfGroup(K) do
                    b:=g^-1*a*g;
                    if not b in H then Error("invalid endpoint transporter"); fi;
                    phase:=AsCyclotomic(info.omega(a,g))/AsCyclotomic(info.omega(g,b));
                    Add(gg,[phase*cc(groups[Position(els,b)]),FFSPTSTNontrivial(Image(info.s,a))]);
                od;
                moved:=rec(M:=sign*cc(rep.M),gensCl:=cl,gensG:=gg);
                Add(columns,RSClassifyMass(target.B,moved,-moved.M).coordinates);
            fi;
        od;
        result:=TransposedMat(columns);
    fi;
    Add(ctx.transports,rec(H:=H,K:=K,g:=g,matrix:=result)); return result;
end);

# FFSPTAPNiceFactorAction( A, H )
# The factorwise nice shortcut requires fixed component labels, not merely a
# normal internal subgroup. Test the physical action on the nontrivial boundary
# factors (all 0/Z2 here); otherwise leave the graph for the full affine method.
InstallGlobalFunction(FFSPTAPNiceFactorAction,function(A,H)
    local ctx,node,g,T,j,v,e;
    ctx:=FFSPTAPAlgebraPathContext(A); node:=FFSPTAPNode(ctx,H);
    if ForAll(node.moduli,x->x=1) then return true; fi;
    for g in GeneratorsOfGroup(UnderlyingGroup(A)) do
        T:=FFSPTAPTransport(ctx,H,H,g);
        if T=fail then return false; fi;
        for j in [1..Length(node.moduli)] do
            if node.moduli[j]<>1 then
                v:=List(T,row->row[j]); e:=List(node.moduli,x->0); e[j]:=1;
                if not IsZero(FGAbElement(Classification(node.B),v-e)) then return false; fi;
            fi;
        od;
    od;
    return true;
end);

# FFSPTAPPartialMass( m )
# Flatten cyclotomic spectral subspaces of m^2 to a self-adjoint partial
# involution. A missing root is an algebraic implementation limit, not "no gap".
InstallGlobalFunction(FFSPTAPPartialMass,function(m)
    local sq,q,root,poly,values,ind,quotient,coeff,P,lambda,i,id,out,field;
    if IsZero(m) then return fail; fi;
    sq:=m*m; q:=TraceMat(sq*sq)/TraceMat(sq);
    if sq*sq=q*sq then
        root:=PariSqrt(q : returnFail:=true);
        if root=fail then return fail; fi;
        return m/root;
    fi;
    # GAP factors over finite number fields, not the infinite Cyclotomics field.
    # Linear factors supply certified spectral projectors; other factors remain
    # for later matrix-unit seeds rather than causing a failed factorization.
    field:=DefaultFieldOfMatrix(sq); poly:=MinimalPolynomial(field,sq);
    values:=Eigenvalues(field,sq); ind:=IndeterminateOfUnivariateRationalFunction(poly);
    id:=IdentityMat(Length(m)); out:=0*m;
    for lambda in values do
        if lambda<>0 then
            root:=PariSqrt(lambda : returnFail:=true);
            if root<>fail then
                quotient:=QuotientRemainder(poly,ind-lambda)[1];
                coeff:=CoefficientsOfUnivariatePolynomial(quotient); P:=0*m;
                for i in Reversed([1..Length(coeff)]) do P:=P*sq+coeff[i]*id; od;
                P:=P/Value(quotient,lambda); out:=out+m*P/root;
            fi;
        fi;
    od;
    if IsZero(out) then return fail; fi;
    if out<>FFSPTRSAdjoint(out) or out^4<>out^2 then Error("invalid spectral partial mass"); fi;
    return out;
end);

# FFSPTAPFindMass( context, bulkData, H )
# Try Pauli involutions, then project a complete Hermitian matrix-unit basis
# onto the Clifford and H constraints and assemble orthogonal partial masses.
# This handles non-power-of-two dimensions and non-Pauli linear combinations.
InstallGlobalFunction(FFSPTAPFindMass,function(ctx,data,H)
    local old,d,id,cl,els,actions,valid,m,pauli,candidates,n,mass,P,seed,i,j,
        part,project,cc;
    old:=First(data.references,x->x.H=H);
    if old<>fail then return old.mass; fi;
    d:=Length(data.bulk.M); id:=IdentityMat(d);
    cl:=Concatenation(data.bulk.gensCl,[data.bulk.M]); els:=Elements(H);
    actions:=List(els,g->rec(U:=data.groups[Position(ctx.elms,g)],
        sign:=FFSPTRSSign(ctx.info.h(g)),anti:=not IsOne(ctx.info.s(g))));
    cc:=function(m,a) if a then return FFSPTRSConjugate(m); else return m; fi; end;
    valid:=m->ForAll(cl,c->m*c=-c*m) and ForAll(actions,
        a->a.U*cc(m,a.anti)=a.sign*m*a.U);
    n:=1; candidates:=[[[1]]];
    pauli:=[IdentityMat(2),[[0,1],[1,0]],[[0,-E(4)],[E(4),0]],[[1,0],[0,-1]]];
    while n<d do n:=2*n; od;
    if d<=16 and n=d then
        n:=1;
        while n<d do
            candidates:=Concatenation(List(candidates,a->List(pauli,b->KroneckerProduct(a,b)))); n:=2*n;
        od;
        m:=First(candidates,valid);
        if m<>fail then Add(data.references,rec(H:=H,mass:=m)); return m; fi;
    fi;
    project:=function(x)
        local c;
        for c in cl do x:=(x-c*x*c)/2; od;
        return Sum(actions,a->a.sign*a.U*cc(x,a.anti)*FFSPTRSAdjoint(a.U))/Length(actions);
    end;
    mass:=NullMat(d,d); P:=id;
    for i in [1..d] do for j in [i..d] do
        for n in [1..2] do
            if i<>j or n=1 then
                seed:=NullMat(d,d);
                if i=j then seed[i][i]:=1;
                elif n=1 then seed[i][j]:=1; seed[j][i]:=1;
                else seed[i][j]:=E(4); seed[j][i]:=-E(4); fi;
                m:=P*project(seed)*P; part:=FFSPTAPPartialMass(m);
                if part<>fail then
                    mass:=mass+part; P:=id-mass^2;
                    if IsZero(P) then
                        if mass<>FFSPTRSAdjoint(mass) or not valid(mass) then Error("invalid constructed reference mass"); fi;
                        Add(data.references,rec(H:=H,mass:=mass)); return mass;
                    fi;
                fi;
            fi;
        od;
    od; od;
    return fail;
end);

# FFSPTAPBulkData( context, coordinates, limit )
# Cache successes only; raising a resource limit can retry a failed attempt.
InstallGlobalFunction(FFSPTAPBulkData,function(ctx,coordinates,limit)
    local data,bulk;
    data:=First(ctx.bulks,x->x.coordinates=coordinates);
    if data<>fail and Length(data.bulk.M)<=limit then return data; fi;
    bulk:=FFSPTAPBulk(ctx.A,coordinates,limit);
    if bulk=fail then return fail; fi;
    data:=rec(coordinates:=coordinates,bulk:=bulk,
        groups:=FFSPTRSGroupMatrices(ctx.A,bulk),references:=[]);
    Add(ctx.bulks,data); return data;
end);

# FFSPTAPGraphLinearData( context, graph )
# Assemble target minus source restrictions with ONE variable per vertex.
# Add rather than assign contributions: a loop has both ends in the same column.
InstallGlobalFunction(FFSPTAPGraphLinearData,function(ctx,graph)
    local nodes,dims,offsets,edges,e,source,target,K,p,moduli,D,offset,j,k,relations,row;
    if IsBound(graph.linear) then return graph.linear; fi;
    nodes:=List(graph.vertices,H->FFSPTAPNode(ctx,H)); dims:=List(nodes,x->Length(x.moduli));
    offsets:=List([1..Length(nodes)],i->Sum(dims{[1..i-1]})); edges:=[];
    for e in graph.edges do
        K:=FFSPTAPNode(ctx,e[5]);
        source:=FFSPTAPTransport(ctx,graph.vertices[e[1]],e[5],e[2]);
        target:=FFSPTAPTransport(ctx,graph.vertices[e[3]],e[5],e[4]);
        if source=fail or target=fail then return fail; fi;
        Add(edges,rec(spec:=e,node:=K,sourceMap:=source,targetMap:=target));
    od;
    moduli:=Concatenation(List(edges,e->e.node.moduli)); p:=Length(moduli);
    D:=NullMat(p,Sum(dims)); offset:=0;
    for e in edges do
        for j in [1..Length(e.node.moduli)] do
            for k in [1..dims[e.spec[1]]] do
                D[offset+j][offsets[e.spec[1]]+k]:=D[offset+j][offsets[e.spec[1]]+k]-e.sourceMap[j][k];
            od;
            for k in [1..dims[e.spec[3]]] do
                D[offset+j][offsets[e.spec[3]]+k]:=D[offset+j][offsets[e.spec[3]]+k]+e.targetMap[j][k];
            od;
        od;
        offset:=offset+Length(e.node.moduli);
    od;
    relations:=[];
    if p>0 and Sum(dims)>0 then relations:=List(TransposedMat(D),ShallowCopy); fi;
    for j in [1..p] do
        if moduli[j]>0 then row:=List(moduli,x->0); row[j]:=moduli[j]; Add(relations,row); fi;
    od;
    graph.linear:=rec(nodes:=nodes,edges:=edges,moduli:=moduli,D:=D,relations:=relations);
    return graph.linear;
end);

# FFSPTAPGraphObstruction( context, graph, coordinates, limit )
# Choose vertex references and read each physically transported pair in one
# reference. Solve delta + D*a = 0 modulo target torsion. Existence means stable
# paths after adjusting the shared vertex branches, not two-cell filling.
InstallGlobalFunction(FFSPTAPGraphObstruction,function(ctx,graph,coordinates,limit,provided)
    local data,linear,node,masses,m,e,move,left,right,rep,delta,values,edges,solution,H,i,result,vertices;
    linear:=FFSPTAPGraphLinearData(ctx,graph);
    if linear=fail then return rec(status:="unresolved",reason:="exact branch normalization unavailable",bulk:=coordinates); fi;
    # Stabilizers and transporters use indices in Elements(UnderlyingGroup(A)).
    # Vertex order is also the order of referenceMasses and of D's column blocks.
    vertices:=List([1..Length(graph.vertices)],i->rec(index:=i,
        stabilizerIndices:=List(Elements(graph.vertices[i]),g->Position(ctx.elms,g)),
        branchModuli:=linear.nodes[i].moduli));
    for node in linear.nodes do
        if not FFSPTAPContains(node.bulkRestriction.kernel,coordinates,ClassificationInfo(ctx.A)) then
            return rec(status:="computed",exists:=false,reason:="nonzero vertex restriction",bulk:=coordinates);
        fi;
    od;
    if ForAll(coordinates,IsZero) then
        if provided<>fail then Error("referenceMasses requires a nonzero canonical bulk representative"); fi;
        return rec(status:="computed",exists:=true,bulk:=coordinates,
            delta:=List(linear.moduli,x->0),equationRows:=linear.relations,edges:=[],
            referencesConnect:=true,references:=[],matrixDimension:=0,vertices:=vertices,
            solution:=List(linear.relations,x->0));
    fi;
    if Sum([1..Length(coordinates)],i->AbsInt(coordinates[i])*Length(Hamiltonians(ctx.A)[i].M))>limit then
        return rec(status:="unresolved",reason:="representative exceeds massDimensionLimit",bulk:=coordinates);
    fi;
    data:=FFSPTAPBulkData(ctx,coordinates,limit);
    if data=fail then return rec(status:="unresolved",reason:="exact bulk normalization unavailable",bulk:=coordinates); fi;
    masses:=[];
    if provided<>fail and (not IsList(provided) or Length(provided)<>Length(graph.vertices)) then
        Error("referenceMasses must contain one matrix per vertex orbit");
    fi;
    for i in [1..Length(graph.vertices)] do
        H:=graph.vertices[i];
        if provided=fail then m:=FFSPTAPFindMass(ctx,data,H);
        else
            m:=provided[i];
            rep:=rec(M:=m,gensCl:=Concatenation(data.bulk.gensCl,[data.bulk.M]),
                gensG:=List(GeneratorsOfGroup(UnderlyingGroup(linear.nodes[i].B)),g->
                    [data.groups[Position(ctx.elms,g)],FFSPTSTNontrivial(Image(ctx.info.s,g))]));
            RSClassifyMass(linear.nodes[i].B,rep,m);
        fi;
        if m=fail then return rec(status:="unresolved",reason:="reference mass unavailable over cyclotomics",bulk:=coordinates); fi;
        Add(masses,m);
    od;
    move:=function(m,g)
        local U;
        U:=data.groups[Position(ctx.elms,g)];
        if not IsOne(ctx.info.s(g)) then m:=FFSPTRSConjugate(m); fi;
        return FFSPTRSSign(ctx.info.h(g))*U*m*FFSPTRSAdjoint(U);
    end;
    values:=[]; edges:=[];
    for e in linear.edges do
        left:=move(masses[e.spec[1]],e.spec[2]); right:=move(masses[e.spec[3]],e.spec[4]);
        rep:=rec(M:=left,gensCl:=Concatenation(data.bulk.gensCl,[data.bulk.M]),
            gensG:=List(GeneratorsOfGroup(UnderlyingGroup(e.node.B)),g->
                [data.groups[Position(ctx.elms,g)],FFSPTSTNontrivial(Image(ctx.info.s,g))]));
        delta:=RSClassifyMass(e.node.B,rep,right).coordinates;
        Append(values,delta);
        Add(edges,rec(delta:=delta,moduli:=e.node.moduli,sourceMap:=e.sourceMap,targetMap:=e.targetMap,
            sameComponent:=IsZero(FGAbElement(Classification(e.node.B),delta)),
            sourceMass:=left,targetMass:=right,sourceVertex:=e.spec[1],targetVertex:=e.spec[3],
            sourceTransport:=Position(ctx.elms,e.spec[2]),
            targetTransport:=Position(ctx.elms,e.spec[4]),stabilizerOrder:=Size(e.spec[5])));
    od;
    if IsEmpty(values) then solution:=[];
    elif IsEmpty(linear.relations) then
        if ForAll(values,IsZero) then solution:=[]; else solution:=fail; fi;
    else solution:=SolutionIntMat(linear.relations,-values); fi;
    if solution<>fail and not IsEmpty(values) and not IsEmpty(linear.relations)
        and solution*linear.relations<>-values then Error("invalid path compatibility certificate"); fi;
    result:=rec(status:="computed",exists:=solution<>fail,bulk:=coordinates,delta:=values,
        equationRows:=linear.relations,edges:=edges,referencesConnect:=ForAll(edges,e->e.sameComponent),
        references:=masses,vertices:=vertices,bulkRepresentation:=data.bulk,matrixDimension:=Length(data.bulk.M));
    if solution<>fail then result.solution:=solution; fi;
    return result;
end);

# FFSPTAPGraphKGroup( context, graph, upper, limit )
# Evaluate the additive obstruction U -> coker D on generators. Its integral
# kernel computes the whole K_X, including free factors, without enumeration.
InstallGlobalFunction(FFSPTAPGraphKGroup,function(ctx,graph,upper,limit)
    local linear,U,node,generators,values,certs,c,result,relations,ker,rows,cls,
        sourceRows,sourceRelations,j,row,relation,v,K;
    U:=upper;
    for node in List(graph.vertices,H->FFSPTAPNode(ctx,H)) do U:=Intersection(U,node.bulkRestriction.kernel); od;
    generators:=FFSPTAPGeneratorCoordinates(U); cls:=Classification(ctx.A);
    if IsEmpty(generators) then
        return rec(status:="computed",KGroup:=U,generators:=generators,classes:=[]);
    fi;
    linear:=FFSPTAPGraphLinearData(ctx,graph);
    if linear=fail then return rec(status:="unresolved",reason:="exact branch normalization unavailable",classes:=[]); fi;
    if IsEmpty(linear.moduli) then
        return rec(status:="computed",KGroup:=U,generators:=generators,classes:=[]);
    fi;
    values:=[]; certs:=[];
    for c in generators do
        result:=FFSPTAPGraphObstruction(ctx,graph,c,limit,fail); Add(certs,result);
        if result.status<>"computed" then return rec(status:="unresolved",classes:=certs,reason:=result.reason); fi;
        if not IsBound(result.delta) then Error("vertex-compatible generator has no obstruction data"); fi;
        Add(values,result.delta);
    od;
    relations:=linear.relations;
    # Relations among U's generators must vanish in coker D; this checks that
    # the measured offsets descend to the claimed bulk subgroup homomorphism.
    sourceRows:=ShallowCopy(generators);
    for j in [1..Length(ClassificationInfo(ctx.A))] do
        if ClassificationInfo(ctx.A)[j]>0 then
            row:=List(ClassificationInfo(ctx.A),x->0); row[j]:=ClassificationInfo(ctx.A)[j]; Add(sourceRows,row);
        fi;
    od;
    sourceRelations:=NullspaceIntMat(sourceRows);
    for relation in sourceRelations do
        v:=relation{[1..Length(generators)]}*values;
        if not ForAll(v,IsZero) and (IsEmpty(relations) or SolutionIntMat(relations,v)=fail) then
            Error("mass obstruction does not respect bulk generator relations");
        fi;
    od;
    ker:=NullspaceIntMat(Concatenation(values,relations));
    rows:=List(ker,x->x{[1..Length(generators)]}*generators);
    K:=SubFGAb(cls,List(rows,x->FGAbElement(cls,x)));
    return rec(status:="computed",KGroup:=K,generators:=generators,classes:=certs,
        obstructionRows:=values,equationRows:=relations);
end);

# AnomalyPatternMassTest( input, name, coordinates )
# Test one class independently of previously computed K_X. "exists" refers
# to stable path compatibility; unresolved has no yes/no classification.
InstallGlobalFunction(AnomalyPatternMassTest,function(input,name,coordinates)
    local aps,ctx,limit,c;
    if IsAnomalyPatterns(input) then aps:=input; else aps:=AnomalyPatterns(input); fi;
    ctx:=FFSPTAPPathContext(aps);
    if not IsBound(ctx.graphs.(name)) then
        return rec(status:="not_applicable",reason:="no graph representative (two-cells are not tested)");
    fi;
    limit:=ValueOption("massDimensionLimit"); if limit=fail then limit:=64; fi;
    if not IsPosInt(limit) then Error("massDimensionLimit must be a positive integer"); fi;
    c:=List(ExtRepOfObj(FGAbElement(Classification(ctx.A),coordinates)));
    # Returned matrices are for inspection/editing; do not expose cached models.
    return StructuralCopy(FFSPTAPGraphObstruction(ctx,ctx.graphs.(name),c,limit,ValueOption("referenceMasses")));
end);

# RefineAnomalyPatternsByMasses( aps )
# Close bounds before EVERY expensive pattern; skip cached results. Close
# after each success and once on exit, even if no new mass was constructed.
InstallGlobalFunction(RefineAnomalyPatternsByMasses,function(aps)
    local ctx,limit,audit,patterns,ap,name,result,c,lower,moduli,certificate,e;
    if not HasKGroup(GetAnomalyPatternByName(aps,"X0")) then
        CalculationProcessOfAnomalyPatterns(aps)();
    fi;
    ClosureOfAnomalyPatterns(aps);
    ctx:=FFSPTAPPathContext(aps); limit:=ValueOption("massDimensionLimit");
    if limit=fail then limit:=64; fi;
    if not IsPosInt(limit) then Error("massDimensionLimit must be a positive integer"); fi;
    audit:=rec(status:="partial",method:="stable affine graph paths",patterns:=[],classes:=[]);
    patterns:=Filtered(Set(aps),ap->IsBound(ctx.graphs.(Name(ap))));
    Sort(patterns,function(a,b)
        return Length(ctx.graphs.(Name(a)).edges)<Length(ctx.graphs.(Name(b)).edges);
    end);
    moduli:=ClassificationInfo(ctx.A);
    for ap in patterns do
        ClosureOfAnomalyPatterns(aps);
        if not HasKGroup(ap) then
            name:=Name(ap); lower:=LowerBoundKGroup(ap);
            result:=FFSPTAPGraphKGroup(ctx,ctx.graphs.(name),UpperBoundKGroup(ap),limit);
            for c in result.classes do
                certificate:=ShallowCopy(c);
                if c.status="computed" then
                    certificate.patterns:=[rec(name:=name,exists:=c.exists)];
                    # Keep the table/audit JSON-friendly. The public mass test
                    # returns the actual matrices for inspecting a chosen gap.
                    Unbind(certificate.references); Unbind(certificate.bulkRepresentation);
                    certificate.edges:=[];
                    for e in c.edges do
                        e:=ShallowCopy(e); Unbind(e.sourceMass); Unbind(e.targetMass);
                        Add(certificate.edges,e);
                    od;
                fi;
                Add(audit.classes,certificate);
            od;
            if result.status="computed" then
                if not ForAll(FFSPTAPGeneratorCoordinates(lower),c->FFSPTAPContains(result.KGroup,c,moduli)) then
                    Error("graph paths contradict a known lower bound for ",name);
                fi;
                SetKGroup(ap,result.KGroup);
                Add(audit.patterns,rec(name:=name,status:="computed",generators:=FFSPTAPGeneratorCoordinates(result.KGroup)));
                ClosureOfAnomalyPatterns(aps);
            else Add(audit.patterns,rec(name:=name,status:="unresolved",reason:=result.reason)); fi;
        fi;
    od;
    ClosureOfAnomalyPatterns(aps);
    if ForAll(Set(aps),HasKGroup) then audit.status:="complete"; fi;
    if IsEmpty(patterns) and audit.status<>"complete" then audit.status:="not_applicable"; fi;
    SetAnomalyMassAudit(aps,audit); return audit;
end);
