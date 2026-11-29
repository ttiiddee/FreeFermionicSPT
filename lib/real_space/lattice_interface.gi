# GAP callbacks run in this process with their original coordinate objects.
# The numerical worker selects the active sites using the same hemisphere as
# the direct numerical entry. GAP matches neighbors in exact coordinates.
InstallGlobalFunction(RSClassifyRealSpace, function(arg)
    local A, model, R, opts, options, name, bad, required, info, n, d,
          validMatrix, validPoint, encodePoint, encodeMatrix, rawSites,
          points, active, encodedSites, row, i, j, edges, blocks, y, count,
          reply, schema, request, result, numericOpts, scalarReal, exactCoord,
          exactSites, sortedSites, positions, finiteReal;
    if not Length(arg) in [3,4] then Error("usage: RSClassifyRealSpace(A,model,R[,options])"); fi;
    A:=arg[1]; model:=arg[2]; R:=arg[3];
    bad:=function(status,reason)
        return rec(status:=status,reason:=reason,certified:=false,finite_only:=true);
    end;
    opts:=rec(maxSites:=20000,maxNeighbors:=4096,maxQueries:=1000000,
              maxDimension:=4096,maxOrbitDimension:=2048,rtol:=1/10^8,atol:=1/10^10);
    if Length(arg)=4 then
        options:=arg[4];
        if not IsRecord(options) then return bad("invalid_input","options must be a record"); fi;
        for name in RecNames(options) do
            if not IsBound(opts.(name)) and name<>"python" then
                return bad("invalid_input",Concatenation("unknown lattice option: ",name));
            fi;
            opts.(name):=options.(name);
        od;
    fi;
    for name in ["maxSites","maxNeighbors","maxQueries","maxDimension","maxOrbitDimension"] do
        if not IsPosInt(opts.(name)) then return bad("invalid_input","resource limits must be positive integers"); fi;
    od;
    finiteReal:=t->(IsRat(t) or IsFloat(t)) and not IsNaN(Float(t)) and not IsInfinity(Float(t));
    if not finiteReal(R) or not (Float(R)>0.0)
       or ForAny([opts.rtol,opts.atol],t->not finiteReal(t) or Float(t)<0.0) then
        return bad("invalid_input","radius must be positive and tolerances finite and nonnegative");
    fi;
    if not IsTwistedGroupCliffordAlgebra(A) then
        if not IsRecord(A) or not ForAll(["G","s","h","omega","V"],k->IsBound(A.(k)))
           or not IsGroup(A.G) or not IsFinite(A.G) then
            return bad("invalid_input","supply a symmetry algebra or complete finite-group symmetry data");
        fi;
        A:=TwistedGroupCliffordAlgebra(A);
    fi;
    info:=SymmetryInfo(A); d:=Dimension(info.V);
    if SignatureOfMetric(info.V)[1]<>0 then
        return bad("unsupported_input","the lattice reader requires positive-square target Clifford generators");
    fi;
    required:=["reference","generators","sitesInBall","neighbors","block"];
    if not IsRecord(model) or not ForAll(required,k->IsBound(model.(k)))
       or not ForAll(["sitesInBall","neighbors","block"],k->IsFunction(model.(k))) then
        return bad("invalid_input","model requires reference, generators, sitesInBall, neighbors and block");
    fi;
    if not IsMatrix(model.reference) or IsEmpty(model.reference) then
        return bad("invalid_input","reference must be a nonempty square matrix");
    fi;
    n:=Length(model.reference);
    validMatrix:=m->IsMatrix(m) and DimensionsMat(m)=[n,n]
        and ForAll(m,row->ForAll(row,x->IsCyc(x) or IsFloat(x)));
    if not validMatrix(model.reference) or not IsList(model.generators)
       or Length(model.generators)<>Length(GeneratorsOfGroup(info.G))
       or not ForAll(model.generators,validMatrix) then
        return bad("invalid_input","reference and generator matrices must match the algebra and internal dimension");
    fi;
    scalarReal:=x->(IsFloat(x) and not IsNaN(x) and not IsInfinity(x))
        or (IsCyc(x) and ComplexConjugate(x)=x);
    validPoint:=x->IsList(x) and IsDenseList(x) and Length(x)=d and ForAll(x,scalarReal);
    exactCoord:=function(x)
        local parts;
        if not IsFloat(x) then return x; fi;
        if IsZero(x) then return 0; fi;
        # GAP's float external representation is a mantissa and binary exponent.
        parts:=ExtRepOfObj(x);
        return parts[1]*2^(parts[2]-LogInt(AbsInt(parts[1]),2)-1);
    end;
    encodePoint:=x->List(x,FFSPTRSCyclotomic);
    encodeMatrix:=m->List(m,row->List(row,FFSPTRSEncodeNumber));

    rawSites:=model.sitesInBall(R);
    if not IsList(rawSites) or not IsDenseList(rawSites) then
        return bad("invalid_input","sitesInBall must return a finite list of coordinate lists");
    fi;
    if Length(rawSites)>opts.maxSites then return bad("resource_limit","site budget exceeded"); fi;
    if not ForAll(rawSites,validPoint) then return bad("invalid_input","invalid site coordinates"); fi;
    exactSites:=List(rawSites,x->List(x,exactCoord));
    encodedSites:=List(exactSites,encodePoint);
    schema:="freefermionicSPT.lattice.request.v1";
    reply:=FFSPTRSRunWorker(opts,rec(schema:=schema,kind:="window",sites:=encodedSites,
        radius:=FFSPTRSCyclotomic(exactCoord(R)),dimension:=d,max_sites:=opts.maxSites));
    if reply.status<>"window" then reply.finite_only:=true; return reply; fi;
    active:=reply.active;
    points:=rawSites{active}; encodedSites:=encodedSites{active};
    exactSites:=exactSites{active}; sortedSites:=ShallowCopy(exactSites);
    positions:=[1..Length(points)]; SortParallel(sortedSites,positions);
    edges:=[]; count:=0;
    for i in [1..Length(points)] do
        row:=model.neighbors(points[i]);
        if not IsList(row) or not IsDenseList(row) then
            return bad("invalid_input","neighbors must return a finite list of coordinate lists");
        fi;
        if not ForAll(row,validPoint) then return bad("invalid_input","invalid neighbor coordinates"); fi;
        row:=Set(List(row,x->List(x,exactCoord)));
        AddSet(row,exactSites[i]);
        if Length(row)>opts.maxNeighbors then return bad("resource_limit","neighbor budget exceeded"); fi;
        edges[i]:=[];
        for y in row do
            j:=PositionSorted(sortedSites,y);
            if j<=Length(sortedSites) and sortedSites[j]=y then Add(edges[i],positions[j]); fi;
        od;
        count:=count+Length(edges[i]);
        if count>opts.maxQueries then return bad("resource_limit","local-query budget exceeded"); fi;
    od;
    blocks:=[];
    for i in [1..Length(points)] do
        row:=[];
        for j in edges[i] do
            request:=model.block(points[i],points[j]);
            if not validMatrix(request) then return bad("invalid_input","invalid local Hamiltonian block"); fi;
            Add(row,encodeMatrix(request));
        od;
        Add(blocks,row);
    od;
    numericOpts:=rec(max_dimension:=opts.maxDimension,max_sites:=opts.maxSites,
        max_neighbors:=opts.maxNeighbors,max_queries:=opts.maxQueries,
        max_orbit_dimension:=opts.maxOrbitDimension,rtol:=String(Float(opts.rtol)),
        atol:=String(Float(opts.atol)));
    request:=rec(schema:=schema,kind:="classify",backend:=FFSPTRSExportData(A),
        sites:=encodedSites,edges:=edges,blocks:=blocks,radius:=FFSPTRSCyclotomic(exactCoord(R)),
        reference:=encodeMatrix(model.reference),generators:=List(model.generators,encodeMatrix),
        options:=numericOpts);
    result:=FFSPTRSReadClassResult(A,FFSPTRSRunWorker(opts,request));
    result.finite_only:=true;
    if result.status="classified" then result.moduli:=ClassificationInfo(A); fi;
    return result;
end);
