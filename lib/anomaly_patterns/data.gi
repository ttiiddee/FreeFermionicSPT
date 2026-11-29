# Exact native 1D/2D ordinary and magnetic catalog calculations and export.

InstallGlobalFunction(LowDimensionalAnomalyJSON, function(value)
    local ready;
    ready := function(x)
        local out,k;
        if IsInt(x) or IsString(x) or x=true or x=false or x=fail then return x;
        elif IsList(x) then return List(x,ready);
        elif IsRecord(x) then
            out:=rec();
            for k in RecNames(x) do out.(k):=ready(x.(k)); od;
            return out;
        elif IsCyclotomic(x) then return String(x);
        fi;
        Error("Unexpected non-JSON export value");
    end;
    # Nonintegral exact metadata (for example a coordinate frame) becomes
    # a GAP expression string; classification coordinates remain integers.
    return Concatenation(FFSPTRSJSON(ready(value)),"\n");
end);

InstallGlobalFunction(LowDimensionalAnomalyInputs, function(arg)
    local d,kind,jobs,family,names,index,name,meta,spin,lift,label,az,tenfold,
          system,spec,job;
    if not Length(arg) in [1,2] then Error("Use dimension and optional input family"); fi;
    d:=arg[1]; kind:="all";
    if Length(arg)=2 then kind:=arg[2]; fi;
    if not d in [1,2] or not kind in ["all","point","magnetic-point"] then
        Error("Dimension must be 1 or 2; family is all, point, or magnetic-point");
    fi;
    jobs:=[];
    for family in ["point","magnetic-point"] do
        if kind="all" or kind=family then
            if family="point" then names:=PointGroupNames(d : notation:="Schoenflies");
            else names:=MagneticPointGroupNames(d); fi;
            for index in [1..Length(names)] do
                name:=names[index];
                if family="point" then meta:=PointGroupData(name,d).catalog;
                else meta:=MagneticPointGroupData(name,d).catalog; fi;
                for spin in [0,1] do
                    if spin=0 then lift:="spinless"; label:="spinless";
                    else lift:="spin-half"; label:="spinful"; fi;
                    if family="point" then
                        for az in ["A","AIII","AI","BDI","D","DIII","AII","CII","C","CI"] do
                            tenfold:=FFSPTSTAZ(az);
                            if tenfold[2]=0 then system:="TI"; else system:="TSC"; fi;
                            spec:=rec(template:=family,group:=name,catalogDimension:=d,lift:=lift,azClass:=az);
                            job:=rec(id:=Concatenation("point-",String(d),"d-",name,"-",label,"-",az),
                                kind:=family,Gcry:=name,catalogIndex:=index,dimension:=d,catalogDimension:=d,
                                spin:=spin,system:=system,azClass:=az,tenfold:=StructuralCopy(tenfold),
                                input:=spec,catalog:=StructuralCopy(meta),groupNames:=StructuralCopy(meta.names));
                            if system="TSC" then job.pairingLabel:="Trivial";
                            else job.pairingLabel:="Not applicable"; fi;
                            Add(jobs,job);
                        od;
                    else
                        for system in ["TI","TSC"] do
                            spec:=rec(template:=family,group:=name,catalogDimension:=d,lift:=lift);
                            if system="TSC" then spec.system:="bdg"; spec.pairing:=rec(kind:="trivial"); fi;
                            job:=rec(id:=Concatenation("magnetic-",String(d),"d-",ReplacedString(name,"'","p"),
                                "-",label,"-",LowercaseString(system)),kind:=family,Gcry:=name,
                                catalogIndex:=index,dimension:=d,catalogDimension:=d,spin:=spin,
                                system:=system,input:=spec,catalog:=StructuralCopy(meta));
                            if system="TSC" then job.pairingLabel:="Trivial";
                            else job.pairingLabel:="Not applicable"; fi;
                            Add(jobs,job);
                        od;
                    fi;
                od;
            od;
        fi;
    od;
    return jobs;
end);

# The pattern-object helper is useful when checking its subgroup maps in the
# same bulk coordinate basis. Ordinary callers use the one-argument wrapper.
InstallGlobalFunction(LowDimensionalAnomalyRow, function(job,aps)
    local data,row,p,entry,started;
    started:=Runtime();
    data:=AnomalyPatternData(aps);
    if data.geometry.dimension<>job.dimension then Error("Wrong spatial dimension in calculation"); fi;
    row:=StructuralCopy(job);
    row.schemaVersion:=1;
    row.packageVersion:=PackageInfo("freefermionicSPT")[1].Version;
    row.symmetryCatalog:=rec(scope:="native crystallographic point and magnetic groups",
        dimension:=job.dimension,source:=StructuralCopy(FFSPTSTLowDimCatalogSource));
    row.classification:=data.classification;
    row.geometry:=data.geometry;
    row.complete:=data.complete;
    row.covers:=data.covers;
    row.anomalypatterns:=[];
    for p in data.patterns do
        entry:=StructuralCopy(p);
        if p.computed then entry.KGroup:=entry.generators; Unbind(entry.generators);
        else
            entry.status:="unresolved";
            if IsBound(entry.lowerGenerators) then entry.lowerBound:=entry.lowerGenerators; Unbind(entry.lowerGenerators); fi;
            if IsBound(entry.upperGenerators) then entry.upperBound:=entry.upperGenerators; Unbind(entry.upperGenerators); fi;
        fi;
        Add(row.anomalypatterns,entry);
    od;
    if not row.complete then
        row.status:="unresolved";
        if IsBound(data.massAudit) then row.massAudit:=data.massAudit; fi;
    fi;
    row.source:="AnomalyPatternData; exact native low-dimensional calculation";
    row.calculationMilliseconds:=Runtime()-started;
    return row;
end);

InstallGlobalFunction(CalculateLowDimensionalAnomalyInput, function(job)
    local started,row;
    started:=Runtime();
    row:=LowDimensionalAnomalyRow(job,AnomalyPatterns(job.input));
    row.computationMilliseconds:=Runtime()-started;
    return row;
end);

InstallGlobalFunction(CalculateLowDimensionalAnomalyCatalog, function(d,kind,outputDirectory)
    local jobs,job,row,directory,path,text,written;
    if not (IsString(outputDirectory) or IsDirectory(outputDirectory)) then
        Error("Output directory must be a path string or a GAP directory object");
    fi;
    if not IsDirectoryPath(outputDirectory) then
        Error("Output directory must already exist: ",outputDirectory);
    fi;
    if IsDirectory(outputDirectory) then directory:=outputDirectory;
    else directory:=Directory(outputDirectory); fi;
    jobs:=LowDimensionalAnomalyInputs(d,kind);
    for job in jobs do
        row:=CalculateLowDimensionalAnomalyInput(job);
        path:=Filename(directory,Concatenation(job.id,".json"));
        text:=LowDimensionalAnomalyJSON(row);
        written:=FileString(path,text);
        if written=fail or written<>Length(text) then
            Error("Could not write anomaly data to ",path);
        fi;
        Print("Exported ",job.id," complete=",row.complete,"\n");
    od;
    return Length(jobs);
end);
