# FFSPTAPGraphCatalog( A, geometry )
# Return the finite G-CW graph representatives in the current manuscript labels.
# A vertex has the FULL stabilizer H, not just its spatial image. An edge
# [u,a,v,b,K] joins a*u to b*v and has pointwise stabilizer K. The two transport
# elements are physical elements of G. No two-cell or caption equivalence is used.
InstallGlobalFunction(FFSPTAPGraphCatalog,function(A,geometry)
    local G,W,basis,F,N,one,spatial,elms,mats,lift,gens,P,out,add,edge,loop,
        family,n,H,z,x,y,L,R,C,pole,mirror,c,s,m,t,right,axis,center,turn,
        other,connected,kinds,k,i,points,pairs,specs,hs,es,v;
    if geometry.dimension<>3 then return rec(); fi;
    G:=UnderlyingGroup(A); W:=RealSpaceModule(A); F:=geometry.frame;
    basis:=FFSPTAPBasis(W,F); one:=One(G); elms:=Elements(G);
    N:=StabilizerOfVector(W,FFSPTAPGenericPoint(W));
    mats:=List(FFSPTAPMatrices(W),r->F*r*TransposedMat(F));
    lift:=function(r)
        local index;
        index:=Position(mats,r);
        if index=fail then Error("graph transport is absent from the physical spatial image"); fi;
        return elms[index];
    end;
    family:=geometry.family; n:=geometry.n;
    if n=0 then spatial:=CallFuncList(ValueGlobal(Concatenation("CrystallinePointGroup",family)),[]);
    else spatial:=CallFuncList(ValueGlobal(Concatenation("CrystallinePointGroup",family)),[n]); fi;
    gens:=List(GeneratorsOfGroup(spatial),lift);
    P:=v->StabilizerOfVector(W,LinearCombination(basis,v));
    out:=rec();
    edge:=function(u,v,K,a,b) return [u,a,v,b,K]; end;
    loop:=function(K,g) return [edge(1,1,K,one,g)]; end;
    add:=function(number,vertices,edges)
        local e,name;
        for e in edges do
            if not IsSubgroup(vertices[e[1]]^(e[2]^-1),e[5]) or
               not IsSubgroup(vertices[e[3]]^(e[4]^-1),e[5]) then
                Error("edge stabilizer does not fix its transported endpoints");
            fi;
        od;
        name:=Concatenation("X",String(number));
        out.(name):=rec(name:=name,vertices:=vertices,edges:=edges);
    end;

    if family in ["Dnh","Td","Oh"] then
        if family="Dnh" then
            points:=[[0,0,1],[1,0,0],RotationMatrix(2*n,3,[1,2])*[1,0,0]];
        elif family="Td" then
            points:=[[0,0,1],[1,1,1],RotationMatrix(4,3,[1,2])*[1,1,1]];
        else points:=[[0,0,1],[1,1,1],[0,1,1]]; fi;
        z:=P(points[1]); x:=P(points[2]); y:=P(points[3]);
        L:=P(points[1]+points[2]); R:=P(points[1]+points[3]); C:=P(points[2]+points[3]);
        H:=[L,R,C,z,x,y];
        add(1,[N],[]);
        for i in [1..6] do add(i+1,[H[i]],[]); od;
        pairs:=[[1,2,N],[1,3,N],[2,3,N],[1,6,N],[2,5,N],[4,3,N],
            [4,5,N],[4,6,N],[5,6,N],[4,5,L],[4,6,R],[5,6,C]];
        specs:=[[8,[1]],[9,[2]],[10,[3]],[11,[4]],[12,[5]],[13,[6]],
            [14,[7]],[15,[8]],[16,[9]],[17,[10]],[18,[11]],[19,[12]],
            [20,[2,3]],[21,[7,8]],
            [22,[10,8]],[23,[11,7]],[24,[12,7]],
            [25,[10,11]],[26,[10,12]],[27,[11,12]],[28,[10,11,12]]];
        for s in specs do
            # Suppress unused vertex orbits: their masses need not exist.
            kinds:=Set(Concatenation(List(s[2],j->pairs[j]{[1,2]})));
            es:=List(s[2],j->edge(Position(kinds,pairs[j][1]),Position(kinds,pairs[j][2]),pairs[j][3],one,one));
            add(s[1],H{kinds},es);
        od;
    elif family in ["Dn","T","O"] then
        if family="Dn" then
            points:=[[0,0,1],[1,0,0],RotationMatrix(2*n,3,[1,2])*[1,0,0]];
        elif family="T" then
            points:=[[0,0,1],[1,1,1],RotationMatrix(4,3,[1,2])*[1,1,1]];
        else points:=[[1,1,1],[0,1,1],[0,0,1]]; fi;
        H:=List(points,P); add(1,[N],[]);
        for i in [1..3] do
            k:=[2,3,1][i];
            # Use a generator of the CYCLIC SPATIAL stabilizer, not of H/N
            # as an abstract group and not an arbitrary lift's physical order.
            c:=First(Elements(spatial),r->r*points[k]=points[k] and
                Order(r)=Size(H[k])/Size(N));
            if c=fail then Error("expected a cyclic axis stabilizer"); fi;
            add(i+1,[N],loop(N,lift(c))); add(i+5,[H[k]],[]);
        od;
        connected:=function(number,kinds)
            local vertices,edges,j;
            vertices:=Concatenation([N],H{kinds});
            edges:=List(gens,g->edge(1,1,N,one,g));
            for j in [2..Length(vertices)] do Add(edges,edge(1,j,N,one,one)); od;
            add(number,vertices,edges);
        end;
        connected(5,[]);
        for s in [[9,[2]],[10,[3]],[11,[1]],[12,[2,3]],
                  [13,[1,2]],[14,[1,3]],[15,[1,2,3]]] do connected(s[1],s[2]); od;
    elif family="Cn" then
        add(1,[N],[]); add(2,[N],loop(N,gens[1])); add(3,[G],[]);
    elif family="Sn" then
        s:=gens[1]; pole:=P([0,0,1]);
        add(1,[N],[]); add(2,[N],loop(N,s^2));
        add(3,[N],loop(N,s)); add(4,[pole],[]);
        add(5,[pole],loop(N,s));
    elif family="Cnv" then
        L:=P([1,0,0]); R:=P(RotationMatrix(2*n,3,[1,2])*[1,0,0]);
        add(1,[N],[]); add(2,[L],[]); add(3,[R],[]); add(4,[G],[]);
        add(5,[L,R],[edge(1,2,N,one,one)]);
    elif family="Cnh" then
        c:=gens[1]; pole:=P([0,0,1]); mirror:=P([1,0,0]);
        add(1,[N],[]); add(2,[N],loop(N,c)); add(3,[mirror],[]);
        add(4,[mirror],loop(mirror,c)); add(5,[pole],[]);
        add(6,[mirror],loop(N,c)); add(7,[pole,mirror],[edge(1,2,N,one,one)]);
        add(8,[pole,mirror],[edge(1,2,N,one,one),edge(2,2,mirror,one,c)]);
    elif family="Dnd" then
        s:=gens[1]; m:=gens[2]; t:=s*m;
        pole:=P([0,0,1]); L:=P([1,0,0]);
        axis:=P(RotationMatrix(4*n,3,[1,2])*[1,0,0]); right:=L^(s^-1);
        add(1,[N],[]); add(2,[N],loop(N,t));
        add(3,[L],[]); add(4,[axis],[]); add(5,[pole],[]);
        add(6,[L,right],[edge(1,2,N,one,one)]);
        add(7,[L],loop(N,t)); add(8,[pole],loop(N,t));
        add(9,[pole,L],[edge(1,2,L,one,one),edge(1,2,right,one,t)]);
        add(10,[L,axis],[edge(1,2,N,one,one)]);
        add(11,[pole,axis],[edge(1,2,N,one,one)]);
        add(12,[pole,L,axis],[edge(1,2,L,one,one),edge(1,2,right,one,t),edge(2,3,N,one,one)]);
    elif family="Th" then
        axis:=P([0,0,1]); center:=P([1,1,1]);
        # Physical lifts may have larger order; select by the spatial matrix.
        turn:=lift(First(GeneratorsOfGroup(spatial),g->Order(g)=3));
        mirror:=Intersection(axis,axis^(turn^-1));
        other:=First(List(elms,g->mirror^(g^-1)),H->H<>mirror and IsSubgroup(axis,H));
        if other=fail then Error("missing adjacent octant mirror"); fi;
        add(1,[N],[]); add(2,[N],loop(N,turn));
        add(3,[mirror],[]); add(4,[axis],[]); add(5,[center],[]);
        add(6,[mirror,other],[edge(1,2,N,one,one)]);
        add(7,[mirror],loop(N,turn)); add(8,[axis],loop(N,turn));
        add(9,[axis],loop(mirror,turn)); add(10,[mirror,center],[edge(1,2,N,one,one)]);
        add(11,[axis,center],[edge(1,2,N,one,one)]);
        add(12,[axis,center],[edge(1,2,N,one,one),edge(1,1,mirror,one,turn)]);
    fi;
    return out;
end);
