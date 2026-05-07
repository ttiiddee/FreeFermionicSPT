# PlotAnomalyPatterns( aps, filename )
# To produce plots, the function needs the software graphviz (https://www.graphviz.org) to be installed.
InstallMethod( PlotAnomalyPatterns, "for a AnomalyPatterns and a string", [ IsAnomalyPatterns, IsString ],
    function(X,filename)
        local dot_code, params;
        params := NewDictionary("",true);
        AddDictionary(params,"use_names",true);
        AddDictionary(params,"direction_edges",x -> "back");
        dot_code:=DotCode(X,params);
        DotCodeToFile(dot_code,filename);
    end 
);