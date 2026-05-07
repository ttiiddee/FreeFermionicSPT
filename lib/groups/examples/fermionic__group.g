# Ensure the Cryst package is loaded
if not IsPackageLoaded("hap") then
    if LoadPackage("hap") <> true then
        Error("HAP package could not be loaded. Please ensure it is installed correctly.");
    fi;
fi;

# Given a 2-cocycle b: GxG->Z_N, Z_N is a group, and a group homomorphism s:G->Z2, we can construct a group extesion of G over Z_N. 
ExtentionOfGroupByCocycle := function(G, b, arg...)
    # ExtentionOfGroupByCocycle(G, b, [s]). b: GxG -> Z_N is a mapping from [[g1,g2],...] to a group Z_N. s:G -> Z2 is a group homomorphism.
    local s, f, ZN, Z2, alpha, GMod, barg, bStandardNCocycle;

    # If s is not given, we set it as trivial homomorphism.
    if Length(arg) = 0 then
        Z2 := Group((1,2));
        # trivial function
        f := function(g)
            return One(Z2);
        end;

        s := GroupHomomorphismByFunction(G, Z2, f);
    elif Length(arg) = 1 then
        s := arg[1];
    else
        Error("ExtentionOfGroupByCocycle: There should have at most 3 arguments.");
    fi;
    
    # Z_N
    ZN := Range(b);
    # Z2
    Z2 := Range(s);
    # We define how G acts on Z_N. It is the composition of s and Z2 acting on Z_N
    alpha := function(g, a)
        local sg;
        sg := Image(s, g);

        if sg = One(Z2) then
            return a;
        else
            return Inverse(a);
        fi;
    end;

    # Construct the G-Outer group (G-module) structure on A, see HAP tutorial 7.8. and the invitation book.
    GMod := GModuleAsGOuterGroup(G, ZN, alpha);

    # Cocycle should be a `StandardNCocycle`, which is constructed by `StandardNCocycle(A,f,n)`, where `A` is a G-Outer group, `f` is a mapping from `G^n` to `A`, here `f` is defined from `f(arg)`, so the input should be `f(g1,g2,...)` but not `f([g1,g2,...])`, and `n` is the dimension of the cocycle. The cocycle `StandardNCocycle(A,f,n)` has three attributes: `CoefficientModule`, `Mapping` and `Arity`, which correspond to `A`, `f` and `n` respectively.
    barg := function(arg)
        return b( [arg[1], arg[2]] );
    end;

    bStandardNCocycle := StandardNCocycle(GMod,barg,2);
    

    return CcGroup(GMod, bStandardNCocycle);
end;

fibreToCcGroup := function(ccg)
    # `ccg` is a cocyclic group, and it returns the first group homomorphism in A->ccg->G 
    local result, f, A, G;

    A := Fibre(ccg);
    G := ActingGroup( OuterGroup(ccg) );

    f := function(a)
        local i, Aelm, Gelm, result;

        for i in Elements(ccg) do
            Aelm := FibreElement(i);
            Gelm := BaseElement(i);

            if (a = Aelm) and (Gelm = One(G)) then
                return i;
            fi;
        od;
        
        Error("fibreToCcGroup: Can't find fiber elements.");
        return fail;
    end;

    result := GroupHomomorphismByFunction(A, ccg, f);

    return result;
end;

liftOfBaseToCcGroup := function(ccg)
    local G, A, f;

    A := Fibre(ccg);
    G := ActingGroup( OuterGroup(ccg) );

    f := function(g)
        local i, Aelm, Gelm;

        for i in Elements(ccg) do
            Aelm := FibreElement(i);
            Gelm := BaseElement(i);

            if (Aelm = One(A)) and (Gelm = g) then
                return i;
            fi;
        od;
        Error("liftOfBaseToCcGroup: Can't find lifted elements.");
        return fail;
    end;
    
    return MappingByFunction(G, ccg, f);
end;