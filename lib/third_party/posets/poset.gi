# It returns a subposet Y of X that for each y in Y, we have y < x for some x in X. 
# 针对 x 为列表（子集）的情况
InstallMethod(ElementsBelow,
"for Poset, list of elements (subset)",
[IsPoset, IsList],
function(X, S)
    local subset_S, elements_below_lists;
    subset_S := Set(S); # 套个Set，去重并排序
    if not IsSubset(Set(X), subset_S) then
        Error("All elements in the subset must be elements of X");
    fi;
    # 分别求每个元素的下集，提取元素列表，然后求并集
    elements_below_lists := List(subset_S, y -> Set(ElementsBelow(X, y)));
    return SubPoset(X, Union(elements_below_lists));
end);

# 针对 x 为子偏序集的情况
InstallMethod(ElementsBelow,
"for Poset, SubPoset",
[IsPoset, IsPoset],
function(X, Y)
    # 直接提取子偏序集的元素集合，调用上面的 IsList 方法
    return ElementsBelow(X, Set(Y));
end);

# 针对 x 为列表（子集）的情况
InstallMethod(ElementsStrictlyBelow,
"for Poset, list of elements (subset)",
[IsPoset, IsList],
function(X, S)
    local subset_S, elements_strictly_below_lists;
    subset_S := Set(S);
    if not IsSubset(Set(X), subset_S) then
        Error("All elements in the subset must be elements of X");
    fi;
    elements_strictly_below_lists := List(subset_S, y -> Set(ElementsStrictlyBelow(X, y)));
    return SubPoset(X, Union(elements_strictly_below_lists));
end);

# 针对 x 为子偏序集的情况
InstallMethod(ElementsStrictlyBelow,
"for Poset, SubPoset",
[IsPoset, IsPoset],
function(X, Y)
    return ElementsStrictlyBelow(X, Set(Y));
end);

# 针对 x 为列表（子集）的情况
InstallMethod(ElementsAbove,
"for Poset, list of elements (subset)",
[IsPoset, IsList],
function(X, S)
    local subset_S, elements_above_lists;
    subset_S := Set(S);
    if not IsSubset(Set(X), subset_S) then
        Error("All elements in the subset must be elements of X");
    fi;
    elements_above_lists := List(subset_S, y -> Set(ElementsAbove(X, y)));
    return SubPoset(X, Union(elements_above_lists));
end);

# 针对 x 为子偏序集的情况
InstallMethod(ElementsAbove,
"for Poset, SubPoset",
[IsPoset, IsPoset],
function(X, Y)
    return ElementsAbove(X, Set(Y));
end);

# 针对 x 为列表（子集）的情况
InstallMethod(ElementsStrictlyAbove,
"for Poset, list of elements (subset)",
[IsPoset, IsList],
function(X, S)
    local subset_S, elements_strictly_above_lists;
    subset_S := Set(S);
    if not IsSubset(Set(X), subset_S) then
        Error("All elements in the subset must be elements of X");
    fi;
    elements_strictly_above_lists := List(subset_S, y -> Set(ElementsStrictlyAbove(X, y)));
    return SubPoset(X, Union(elements_strictly_above_lists));
end);

# 针对 x 为子偏序集的情况
InstallMethod(ElementsStrictlyAbove,
"for Poset, SubPoset",
[IsPoset, IsPoset],
function(X, Y)
    return ElementsStrictlyAbove(X, Set(Y));
end);