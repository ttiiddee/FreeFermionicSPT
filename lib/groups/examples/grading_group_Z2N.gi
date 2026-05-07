# GroupOfZ2N( N )
# N is an integer and N>=0.
InstallGlobalFunction( GroupOfZ2N,
    function( N )
        local Z2, i, lst, Z2N;

        if N < 0 or ( not IsInt(N) ) then
            Error("usage: GroupOfZ2N( N )");
        fi;

        if N = 0 then
            return TrivialGroup();
        fi;

        Z2 := Group((1,2));
        
        lst := List([1..N], x -> Z2);
        Z2N := DirectProduct(lst);

        return Z2N;
    end 
);

# TwistingSuper( N )
# It returns b, where b[j, i] is a function from Z2\times Z2 to +1 or -1. It records the twsiting of super algebra.
InstallGlobalFunction( TwistingSuper, function(N) 
        local bfunc, b;

        bfunc := function(g1,g2)
            if g1 = (1,2) and g2 = (1,2) then
                    return -1;
            else
                    return 1;
            fi;
        end;

        b := List( [1..N], j -> List([1..N], i -> bfunc) );
        
        return b;
    end 
);