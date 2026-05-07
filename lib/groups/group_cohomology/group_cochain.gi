# StandardGCochain( G, s, func, m, A )
# G is a group, s is a group homomorphism from G to Z2, func is a function of cochain, m is the degree, A is the coefficient additive group.
InstallMethod( StandardGCochain, "for a group, a group homomorphism, a function, an integer and an additive group", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsAdditiveGroup ],
    function(G, s, func, m, A)
        local fam, type, data, rst;

        if not NamesLocalVariablesFunction(func)[1] = "arg" then
        fi;

        fam := NewFamily("StandardGCochainFam", IsStandardGCochain);
        type := NewType(fam, IsStandardGCochain and IsStandardGCochainRep);
        data := rec( Group := G, Grading := s, Cochain := func, Degree := m, Coefficient := A );

        rst := Objectify(type, data);

        # For cup product
        if IsRing(A) then
            SetFilterObj(rst, IsMultiplicativeStandardGCochain);
        fi;

        return rst;
    end 
);

# StandardGCochain( G, s, func, m, n )
# n represents the coefficient additive group A := ZmodnZ(n). ZmodnZ(n) is cached when we first call it, so func can valued in ZmodnZ(n) without worrying about the values func returns are not ZmodnZ(n).
InstallMethod( StandardGCochain, "for a group, a group homomorphism, a function, an integer and an integer", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsInt ],
    function(G, s, func, m, n)
        local A;

        A := ZmodnZ(n);

        return StandardGCochain(G, s, func, m, A);
    end 
);

# StandardGCochain( G, func, m, n )
# Trivial s.
InstallMethod( StandardGCochain, "for a group, a function, an integer and an integer", [ IsGroup, IsFunction, IsInt, IsInt ],
    function(G, func, m, n)
        local s, Z2;

        Z2 := GroupOfZ2N(1);
        s := GroupHomomorphismByFunction(G, Z2, g -> One(Z2));

        return StandardGCochain(G, s, func, m, n);
    end 
);

# StandardGCochain( func, nu )
# Construct a m-StandardGCochain from another IsStandardGCochain and a function.
InstallMethod( StandardGCochain, "for a function and a StandardGCochain", [ IsFunction, IsStandardGCochain, IsInt ],
    function( func, nu, m )
        return StandardGCochain( nu!.Group, nu!.Grading, func, m, nu!.Coefficient );
    end 
);

############################### Cached ###################################

# StandardGCochainCached( G, s, func, m, A )
# G is a group, s is a group homomorphism from G to Z2, func is a function of cochain, m is the degree, A is the coefficient additive group.
# Use dictionary
InstallMethod( StandardGCochainCached, "for a group, a group homomorphism, a function, an integer and an additive group",
    [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsAdditiveGroup ], -1,
    function(G, s, func, m, A)
        local dictcache, sample_key, func_cached, rst;

        # 1. 创建缓存字典
        # sample_key 提供给 GAP 作为推断内部存储结构(如哈希或排序)的参考
        # 这里的键(Key)是传入 func 的参数列表 arg，它是一个长度为 m 的群元素列表
        sample_key := ListWithIdenticalEntries(m, One(G));
        
        # NewDictionary( sample, true ) 的 true 表示这是一个 Lookup Dictionary（键值对字典）
        dictcache := NewDictionary(sample_key, true);

        # 2. 定义带缓存的包装函数
        func_cached := function(arg)
            local value;

            # 尝试从字典中直接查找，传入的 arg 本身就是一个列表，可直接作为 Key
            value := LookupDictionary(dictcache, arg);

            # LookupDictionary 在找不到时会返回 fail。
            # （由于群和模对象计算通常返回代数元素，不会恰好等于内置关键字 fail，因此这样判断是安全的）
            if value <> fail then
                return value;
            else
                # 如果找不到，调用原函数计算结果
                value := CallFuncList(func, arg);
                
                # 将结果存入字典，以便下次直接读取
                AddDictionary(dictcache, arg, value);

                return value;
            fi;
        end;

        # 3. 生成 Cochain 并设定属性
        rst := StandardGCochain(G, s, func_cached, m, A);
        SetIsStandardGCochainCached(rst, true);

        return rst;
    end 
);

# StandardGCochainCached( G, s, func, m, A )
# G is a group, s is a group homomorphism from G to Z2, func is a function of cochain, m is the degree, A is the coefficient additive group.
InstallMethod( StandardGCochainCached, "for a group, a group homomorphism, a function, an integer and an additive group", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsAdditiveGroup ],
    function(G, s, func, m, A)
        local func_cached, listcache, index, rst;

        # The cache is flattened, it is a list.
        # listcache[1 + |G|^0 * (i1 - 1) + |G| * (i2 - 1) + |G|^2 * (i3 - 1)...] is the result of func(gi1, gi2,...) where gi are the i-th elements in Elements(G).
        # index calculates the index in the flattened list.
        index := function(arg)
            local i, rst;
            
            rst := 1;
            for i in [1..m] do
                rst := rst + Size(G)^(i - 1) * (arg[i] - 1);
            od;

            return rst;
        end;
        listcache := [];
        func_cached := function(arg)
            local pos, num, value;

            # The positions of arg in Elements(G).
            pos := List( [1..m], i -> Position(Elements(G), arg[i]) );
            num := CallFuncList(index, pos);

            if IsBound(listcache[num]) then
                return listcache[num];
            else
                value := CallFuncList(func, arg);
                listcache[num] := value;

                return value;
            fi;
        end;

        rst := StandardGCochain(G, s, func_cached, m, A);
        SetIsStandardGCochainCached(rst, true);

        return rst;
    end 
);

# StandardGCochainCached( G, s, func, m, n )
# n represents the coefficient additive group A := ZmodnZ(n). ZmodnZ(n) is cached when we first call it, so func can valued in ZmodnZ(n) without worrying about the values func returns are not ZmodnZ(n).
InstallMethod( StandardGCochainCached, "for a group, a group homomorphism, a function, an integer and an integer", [ IsGroup, IsGroupHomomorphism, IsFunction, IsInt, IsInt ],
    function(G, s, func, m, n)
        local A;

        A := ZmodnZ(n);

        return StandardGCochainCached(G, s, func, m, A);
    end 
);

# StandardGCochainCached( G, func, m, n )
# Trivial s.
InstallMethod( StandardGCochainCached, "for a group, a function, an integer and an integer", [ IsGroup, IsFunction, IsInt, IsInt ],
    function(G, func, m, n)
        local s, Z2;

        Z2 := GroupOfZ2N(1);
        s := GroupHomomorphismByFunction(G, Z2, g -> One(Z2));

        return StandardGCochainCached(G, s, func, m, n);
    end 
);

# StandardGCochainCached( func, nu )
# Construct a m-StandardGCochain from another IsStandardGCochain and a function.
InstallMethod( StandardGCochainCached, "for a function and a StandardGCochain", [ IsFunction, IsStandardGCochain, IsInt ],
    function( func, nu, m )
        return StandardGCochainCached( nu!.Group, nu!.Grading, func, m, nu!.Coefficient );
    end 
);

# StandardGCochainCached( c )
# func is itself a StandardGCochain.
InstallMethod( StandardGCochainCached, "for a StandardGCochain", [ IsStandardGCochain and IsStandardGCochainRep ],
    function( func )
        return StandardGCochainCached( func!.Group, func!.Grading, func!.Cochain, func!.Degree, func!.Coefficient );
    end 
);

#########################################################################

# We can use both f(g1,g2,...) and f([g1,g2,...]) to call the cochain.
InstallMethod( CallFuncList, "for StandardGCochain", [ IsStandardGCochain and IsStandardGCochainRep, IsList ],
    function(func, lst)
        # I canceled this because I think f([g1, g2,...]) should be used by CallFuncList(f, [g1, g2,...]);
        # Allow f([g1, g2,...])
        #if Length(lst) = 1 and IsList(lst[1]) and not (lst[1] in func!.Group) then
        #    lst := lst[1];
        #fi;
        return CallFuncList(func!.Cochain, lst);
    end 
);

InstallMethod( \+, "for two StandardGCochains", [ IsStandardGCochain and IsStandardGCochainRep, IsStandardGCochain and IsStandardGCochainRep ],
    function(func1, func2)
        local func;

        func := function(arg)
            return CallFuncList(func1, arg) + CallFuncList(func2, arg);
        end;

        return StandardGCochain(func1!.Group, func1!.Grading, func, func1!.Degree, func1!.Coefficient);
    end 
);

InstallMethod( \-, "for two StandardGCochains", [ IsStandardGCochain and IsStandardGCochainRep, IsStandardGCochain and IsStandardGCochainRep ],
    function(func1, func2)
        local func;

        func := function(arg)
            return CallFuncList(func1, arg) - CallFuncList(func2, arg);
        end;

        return StandardGCochain(func1!.Group, func1!.Grading, func, func1!.Degree, func1!.Coefficient);
    end 
);

InstallMethod( AdditiveInverseOp, "for a StandardGCochain", [ IsStandardGCochain and IsStandardGCochainRep ],
    function(func1)
        local func;

        func := function(arg)
            return - CallFuncList(func1, arg);
        end;

        return StandardGCochain(func1!.Group, func1!.Grading, func, func1!.Degree, func1!.Coefficient);
    end 
);

InstallMethod( ZeroOp, "for a StandardGCochain", [ IsStandardGCochain and IsStandardGCochainRep ],
    function(func1)
        local func;

        func := function(arg)
            return Zero(func1!.Coefficient);
        end;

        return StandardGCochain(func1!.Group, func1!.Grading, func, func1!.Degree, func1!.Coefficient);
    end 
);

InstallMethod( PrintObj, "for StandardGCochain", [ IsStandardGCochain and IsStandardGCochainRep ],
    function(func)
        Print("< ", func!.Degree, "-cocycle of group ", func!.Group, " in coefficient ", func!.Coefficient, " >");

        return;
    end 
);

# Coefficient( func );
# The coefficient group A.
InstallMethod( Coefficient, "for StandardGCochain", [ IsStandardGCochain and IsStandardGCochainRep ],
    function(func)
        return func!.Coefficient;
    end 
);

# QmodZObj( func )
# If the coefficient is ZmodnZ, then we embed it into QmodZ.
InstallMethod( QmodZObj, "for a StandardGCochain", [ IsStandardGCochain ], 
    function(func)
        local func1;

        func1 := function(arg)
            return QmodZObj( CallFuncList(func, arg) );
        end;

        return StandardGCochain( func!.Group, func!.Grading, func1, func!.Degree, QmodZ );
    end 
);

# ZmodnZObj( func, n )
# If the coefficient is ZmodmZ and m is a divisor of n, then we embed it into QmodnZ.
InstallMethod( ZmodnZObj, "for a StandardGCochain and an integer", [ IsStandardGCochain, IsInt ], 
    function(func, n)
        local func1, m;

        m := Size(Coefficient(func));
        if not (n mod m = 0) then
            Error("ZmodnZObj: The coefficient of func doesn't divide n.");
        fi;

        func1 := function(arg)
            return ZmodnZObj( n * ExtRepOfObj( QmodZObj( CallFuncList(func, arg) ) ), n);
        end;

        return StandardGCochain( func!.Group, func!.Grading, func1, func!.Degree, ZmodnZ(n) );
    end 
);

# CupProduct( func1, func2 )
# func1 and func2 are two StandardGCochain with a ring coefficient. So they are in IsMultiplicativeStandardGCochain.
InstallMethod( CupProduct, "for two MultiplicativeStandardGCochains", [ IsMultiplicativeStandardGCochain and IsStandardGCochainRep, IsMultiplicativeStandardGCochain and IsStandardGCochainRep ],
    function(func1, func2)
        local func;

        func := function(arg)
            return CallFuncList(func1, arg{[1..func1!.Degree]}) * CallFuncList(func2, arg{[func1!.Degree + 1..func1!.Degree + func2!.Degree]});
        end;

        return StandardGCochain(func1!.Group, func1!.Grading, func, func1!.Degree + func2!.Degree, func1!.Coefficient);
    end 
);