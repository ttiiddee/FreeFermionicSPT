# Internal pipe transport shared by finite and lattice requests.
InstallGlobalFunction(FFSPTRSRunWorker,function(opts,request)
    local candidates,key,path,executable,positions,python,worker,input,output,
          code,responseText,response,result,schema,bad;
    bad:=function(status,reason)
        return rec(status:=status, reason:=reason, backend:="python", certified:=false);
    end;
    # Prefer the Python beside the running GAP (not a hard-coded installation).
    candidates:=[];
    if IsBound(opts.python) then
        if not IsString(opts.python) or IsEmpty(opts.python) then
            return bad("invalid_input","python must name an executable");
        fi;
        Add(candidates,opts.python);
        path:=Filename(DirectoriesSystemPrograms(),opts.python);
        if path<>fail then Add(candidates,path); fi;
    else
        executable:=GAPInfo.SystemCommandLine[1]; positions:=Positions(executable,'/');
        if not IsEmpty(positions) then
            path:=Directory(executable{[1..Last(positions)]});
            Append(candidates,List(["python3","python","python.exe"],name->Filename(path,name)));
        fi;
        for key in ["python3","python","python.exe"] do
            path:=Filename(DirectoriesSystemPrograms(),key);
            if path<>fail then Add(candidates,path); fi;
        od;
    fi;
    python:=First(candidates,path->IsExistingFile(path) and IsExecutableFile(path));
    if python=fail then
        return bad("backend_unavailable","no Python executable found; supply rec(python:=\"/path/to/python\")");
    fi;
    if not IsBoundGlobal("JsonStringToGap") and LoadPackage("json")<>true then
        return bad("backend_unavailable","the GAP json package is required for numerical classification");
    fi;
    worker:=Filename(DirectoriesPackageLibrary("freefermionicSPT","python/real_space"),"gap_bridge.py");
    if worker=fail then return bad("backend_unavailable","bundled numerical Python bridge is missing"); fi;
    input:=InputTextString(FFSPTRSJSON(request));
    responseText:=""; output:=OutputTextString(responseText,false);
    code:=Process(DirectoryCurrent(),python,input,output,[worker]);
    CloseStream(input); CloseStream(output);
    if code<>0 or IsEmpty(responseText) or responseText[1]<>'{' then
        result:=bad("backend_error","Python did not return a numerical JSON response");
        result.exitCode:=code; return result;
    fi;
    response:=ValueGlobal("JsonStringToGap")(responseText);
    schema:=ReplacedString(request.schema,".request.",".response.");
    if not IsRecord(response) or not IsBound(response.schema)
       or response.schema<>schema
       or not IsBound(response.status) or not IsString(response.status) then
        return bad("backend_error","invalid numerical response schema");
    fi;
    return response;
end);

# GAP checks the numerical label against its own algebra before forming an element.
InstallGlobalFunction(FFSPTRSReadClassResult,function(A,response)
    local result,moduli,i;
    if not IsBound(response.schema) then return response; fi;
    result:=rec(status:=response.status,backend:="python",certified:=false,
        convention:="reference-flip",coordinateBasis:="complete-wa-reference-grading");
    if IsBound(response.reason) then result.reason:=response.reason; fi;
    if IsBound(response.diagnostics) then result.diagnostics:=response.diagnostics; fi;
    if IsBound(response.real_space_version) then result.pythonModuleVersion:=response.real_space_version; fi;
    if response.status<>"classified" then return result; fi;
    # Python supplies coordinates only. GAP checks the basis, factor moduli,
    # coordinate count and torsion representatives before constructing an element.
    moduli:=ClassificationInfo(A);
    if not IsBound(response.coordinate_basis) or response.coordinate_basis<>result.coordinateBasis
       or not IsBound(response.moduli) or response.moduli<>moduli
       or not IsBound(response.coordinates) or not IsList(response.coordinates)
       or Length(response.coordinates)<>Length(moduli) or not ForAll(response.coordinates,IsInt) then
        return rec(status:="backend_error",backend:="python",certified:=false,
            reason:="Python classification coordinates do not match the GAP algebra");
    fi;
    for i in [1..Length(moduli)] do
        if moduli[i]>0 and (response.coordinates[i]<0 or response.coordinates[i]>=moduli[i]) then
            return rec(status:="backend_error",backend:="python",certified:=false,
                reason:="Python returned a noncanonical torsion coordinate");
        fi;
    od;
    result.coordinates:=response.coordinates;
    result.classification:=Classification(A);
    result.element:=FGAbElement(result.classification,result.coordinates);
    if IsBound(response.gap_estimate) then result.gapEstimate:=response.gap_estimate; fi;
    return result;
end);

InstallGlobalFunction(FFSPTRSEncodeNumber,function(x)
    if IsFloat(x) then return rec(float:=String(x)); fi;
    return FFSPTRSCyclotomic(x);
end);

# GAP owns the algebra, reference and K-group. Python returns numerical data.
# FFSPTRSClassifyFinite( A, rep, H, options, isMass )
# Validate finite input, send the exact algebra/reference data to the bundled
# Python worker and validate its returned coordinates against Classification(A).
# isMass or options.flat selects the involution path, skipping H flattening.
# Numerical/backend failures return a status without a classification element.
InstallGlobalFunction(FFSPTRSClassifyFinite, function(A,rep,H,options,isMass)
    local bad, allowed, opts, key, n, validMatrix, info, gens, i,
          encodeMatrix, request, result;
    bad := function(status,reason)
        return rec(status:=status,reason:=reason,backend:="python",certified:=false);
    end;
    if not IsRecord(options) then return bad("invalid_input","options must be a record"); fi;
    allowed := ["backend","python","flat","maxInputDimension","maxDimension","rtol","atol"];
    if ForAny(RecNames(options),key->not key in allowed) then
        return bad("invalid_input","unknown finite classification option");
    fi;
    opts := rec(flat:=isMass,maxInputDimension:=1024,maxDimension:=4096,rtol:=1/10^8,atol:=1/10^10);
    for key in RecNames(options) do opts.(key):=options.(key); od;
    if not IsBool(opts.flat) or (isMass and not opts.flat) then
        return bad("invalid_input","flat must be boolean and a mass requires flat=true");
    fi;
    if IsBound(opts.backend) and opts.backend<>"python" then
        return bad("invalid_input","RSClassifyHamiltonian uses backend python");
    fi;
    if not IsInt(opts.maxDimension) or opts.maxDimension<1
       or not IsInt(opts.maxInputDimension) or opts.maxInputDimension<1 then
        return bad("invalid_input","dimension limits must be positive integers");
    fi;
    if not (IsRat(opts.rtol) or IsFloat(opts.rtol))
       or not (IsRat(opts.atol) or IsFloat(opts.atol)) then
        return bad("invalid_input","rtol and atol must be real numbers");
    fi;
    if not IsRecord(rep) or not IsBound(rep.M) or not IsMatrix(rep.M)
       or not IsBound(rep.gensCl) or not IsList(rep.gensCl)
       or not IsBound(rep.gensG) or not IsList(rep.gensG) then
        return bad("invalid_input","rep must contain M, gensCl and gensG in Hamiltonians format");
    fi;
    n := Length(rep.M);
    validMatrix := m->IsMatrix(m) and DimensionsMat(m)=[n,n]
        and ForAll(m,row->ForAll(row,x->IsCyc(x) or IsFloat(x)));
    if not validMatrix(rep.M) or not validMatrix(H) or not ForAll(rep.gensCl,validMatrix) then
        return bad("invalid_input","matrices must have the reference size and cyclotomic or real float entries");
    fi;
    if n>opts.maxInputDimension then
        result:=bad("resource_limit","input matrix exceeds maxInputDimension");
        result.requiredDimension:=n; result.maxInputDimension:=opts.maxInputDimension;
        return result;
    fi;
    info:=SymmetryInfo(A); gens:=GeneratorsOfGroup(info.G);
    if SignatureOfMetric(info.V)[1]<>0 then
        return bad("unsupported_input","the finite reader requires positive-square self-adjoint Clifford generators");
    fi;
    if Length(rep.gensCl)<>Dimension(info.V) or Length(rep.gensG)<>Length(gens) then
        return bad("invalid_input","wrong number of Clifford or group generators");
    fi;
    for i in [1..Length(gens)] do
        if not IsList(rep.gensG[i]) or Length(rep.gensG[i])<>2
           or not validMatrix(rep.gensG[i][1]) or not rep.gensG[i][2] in [0,1]
           or ((rep.gensG[i][2]=1) <> (not IsOne(info.s(gens[i])))) then
            return bad("invalid_input","invalid group matrix or antiunitary flag");
        fi;
    od;
    encodeMatrix:=m->List(m,row->List(row,FFSPTRSEncodeNumber));
    # Algebra coefficients remain exact in transit. The Python reader performs
    # numerical matrix calculations and returns ordinary, uncertified results.
    request:=rec(schema:="freefermionicSPT.finite.request.v1",kind:="hamiltonian",
        backend:=FFSPTRSExportData(A),reference:=encodeMatrix(rep.M),
        hamiltonian:=encodeMatrix(H),clifford:=List(rep.gensCl,encodeMatrix),
        generators:=List(rep.gensG,p->encodeMatrix(p[1])),
        options:=rec(max_input_dimension:=opts.maxInputDimension,max_dimension:=opts.maxDimension,
                     rtol:=String(Float(opts.rtol)),atol:=String(Float(opts.atol))));
    # The mass request is the flat-H fast path, not an instruction to flatten H.
    if opts.flat then request.kind:="mass"; fi;
    return FFSPTRSReadClassResult(A,FFSPTRSRunWorker(opts,request));
end);

# RSClassifyHamiltonian( A, rep, H[, options] )
# Public numerical wrapper for a finite H relative to rep.M. H need not be flat;
# an explicit options record may request flat=true for an already flat input.
InstallGlobalFunction(RSClassifyHamiltonian,function(arg)
    local options;
    if not Length(arg) in [3,4] then Error("usage: RSClassifyHamiltonian(A,rep,H[,options])"); fi;
    options:=rec(); if Length(arg)=4 then options:=arg[4]; fi;
    return FFSPTRSClassifyFinite(arg[1],arg[2],arg[3],options,false);
end);
