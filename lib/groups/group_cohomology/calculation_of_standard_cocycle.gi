# BarResolutionEquivalence(R);
# Constructing equivalence between R and bar resolution.

#############################################################################
#0
#F	NormalizedBarResolutionEquivalence
##	Input:	A HAP resolution
##	Output:	An equivariant chain homotopy between the normalized bar & the HAP resolution
##  
##  REVISION: This code has been modified from the original BarResolutionEquivalence
##            to work with the NORMALIZED bar resolution. The key changes are:
##            1. A new function `AddNormalizedElement` discards any degenerate
##               chains (i.e., those with an identity element `e` in the bar symbol).
##            2. `NormalizedBarBoundary` uses this new function to ensure its
##               output lies in the normalized complex.
##            3. `NormalizedBarHomotopy` implements the contracting homotopy S where
##               S(h[g_1|...|g_n]) = [h|g_1|...|g_n] if h<>e, and 0 otherwise.
##
#
InstallGlobalFunction(NormalizedBarResolutionEquivalence,function(R)
local 
	nElts,Elts,e,nR,n,k,
	SearchPosition,AddElement,AddNormalizedElement,
	HapHomotopy,NormalizedBarHomotopy,NormalizedBarBoundary,
	PsiBasis,BoundBasis,TmpPsi,tmp1,tmp2,sign,base,g,Stmp,
	Phi,Psi,Equiv;

	Elts:=R!.elts;
	nElts:=Length(Elts);
	e:=Identity(R!.group);
	nR:=EvaluateProperty(R,"length");
	
	######################################################################
	#1
	##	SearchPosition
	##	Input:	An element g of G
	##	Output:	The position of g in Elts
	##
	SearchPosition:=function(g)
	local 	pos;
	        pos:=Position(Elts,g);
                if not pos=fail then return pos;
                else Add(Elts,g); return Length(Elts);
                fi;
	end;
	##
	############### end of SearchPosition ################################
	
	######################################################################
	#1
	#F	AddElement
	##	Input:	A list L=[[m_1,h_1,g_11,...,g_1n],...,[m_k,h_k,g_k1,...,g_kn]]
	##				and an element x=[m',h',g'_1,...,g'_n]
	##	Output:	Add the element x into the list L
	##
	AddElement:=function(L,x)
	local	sx,nx,nL,flag,i,j;

		sx:=StructuralCopy(x);
		nx:=Length(sx);	
		nL:=Length(L);
		for i in [1..nL] do
			flag:=0;
			for j in [2..nx] do
				if L[i][j]<>sx[j] then
				   flag:=1;
				   break;
				fi;
			od;
			if flag=0 then
				L[i][1]:=L[i][1]+sx[1];
				if L[i][1]=0 then
					Remove(L,i);
				fi;
				return;
			fi;
		od;
		Add(L,sx);
	end;
	##
	#################### end of AddElement  ##############################
	
	######################################################################
	#1
	#F	AddNormalizedElement
	##	Input:	A list L and an element x=[m,h,g_1,...,g_n]
	##	Output:	Adds x to L only if it is not degenerate (no g_i = e).
	##
	AddNormalizedElement:=function(L,x)
	local i;
		# A chain term [m,h,g_1,...,g_n] is degenerate if any g_i is the identity.
		# In our list format, these are the elements from the 3rd position onwards.
		for i in [3..Length(x)] do
			if x[i] = e then
				return; # It's a degenerate chain, so it's zero. Do nothing.
			fi;
		od;
		AddElement(L,x); # It's not degenerate, add it.
	end;
	##
	############# end of AddNormalizedElement ############################
	
	######################################################################
	#1
	#F	NormalizedBarBoundary
	##	Input:	A word w =[[m_1,h_1,g_11,...,g_1n],...,[m_k,h_k,g_k1,...,g_kn]]
	##				and number n
	##	Output:	The image of w under the boundary d_n:N_n->N_{n-1} 
	##
	NormalizedBarBoundary:=function(n,w)
	local i,j,tmp,x,Rew;

		Rew:=[];
		for x in w do 
		
			############### Compute 0 #####################
			tmp:=[x[1],x[2]*x[3]];
			for j in [2..n] do
				Add(tmp,x[j+2]);
			od;
			AddNormalizedElement(Rew,tmp); # Use normalized add
			
			############### Compute 1 -> n-1 ##############
			for i in [1..n-1] do
				tmp:=[(-1)^i*x[1],x[2]];
				for j in [1..i-1]	do
					Add(tmp,x[j+2]);
				od;
				Add(tmp,x[i+2]*x[i+3]);
				for j in [i+2..n]do
					Add(tmp,x[j+2]);
				od;
				AddNormalizedElement(Rew,tmp); # Use normalized add
			od;
			
			############### Compute n #####################
			tmp:=[(-1)^n*x[1],x[2]];
			for j in [1..n-1] do
				Add(tmp,x[j+2]);
			od;
			AddNormalizedElement(Rew,tmp); # Use normalized add
		od;
	return Rew;
	end;
	##
	################### end of NormalizedBarBoundary #####################
	
	######################################################################
	#1
	#F	HapHomotopy	
	##	Input: A word w:=[[m_1,e_1,pos_1],...,[m_k,e_k,pos_k]] and number n
	##	Output: The image of w under the boundary h_n: R_n->R_{n+1}
	##
	HapHomotopy:=function(n,w)  
	local	Rew, x, Hw,iHw,m;
	
		Rew:=[];
		for x in w do
			m:=x[1];
			Hw:=R!.homotopy(n,[x[2],x[3]]);
			for iHw in Hw do
				if iHw[1]>0 then 
					AddElement(Rew,[m,iHw[1],iHw[2]]);
				else
					AddElement(Rew,[-m,-iHw[1],iHw[2]]);
				fi;
			od;
		od;
		return Rew;
	end;
	##
	############### end of HapHomotopy ###################################
	
	######################################################################
	#1
	#F	NormalizedBarHomotopy	
	##	Input:	A word w =[[m_1,h_1,g_11,...,g_1n],...,[m_k,h_k,g_k1,...,g_kn]]
	##				and number n
	##	Output: The image of w under the homotopy s_n: N_n->N_{n+1}
	##
	NormalizedBarHomotopy:=function(n,w) 
	local i,x,Rew,tmp;
	
		Rew:=[];
		for x in w do # x is a term m*h*[g_1,...,g_n]
			# The contracting homotopy is s(h[g_1...]) = [h|g_1...].
			# This is degenerate (zero) if h is the identity element.
			if x[2] <> e then
				# The result [h|g_1...] is represented as a basis element
				# in dimension n+1, with the list part being (h, g_1, ...).
				# This corresponds to coefficient m, actor e, and symbols [h, g_1, ...].
				tmp:=[x[1],e,x[2]];
				for i in [1..n] do
					Add(tmp,x[i+2]);
				od;
				# The new symbol starts with h. Since h<>e and the original
				# symbol was non-degenerate, the result is non-degenerate.
				# We can use the faster AddElement.
				AddElement(Rew,tmp);
			fi;
		od;	
		return Rew;
	end;
	##
	############### end of NormalizedBarHomotopy #########################
		
	########## Compute the image of basis of R under the map psi:R->N ####
	PsiBasis:=List([0..nR],x->[]);
	PsiBasis[1][1]:=[[1,e]];  					## [0+1][1], for R_0 generator. Image is 1*[] in N_0.
	for n in [1..nR] do
		for k in [1..R!.dimension(n)] do
			TmpPsi:=[];
			BoundBasis:=R!.boundary(n,k); 		## ex:[[2,3],[-3,5]]
			for tmp1 in BoundBasis do
				if tmp1[1]<0 then 
					sign:=-1;
					base:=-tmp1[1];
				else
					sign:=1;
					base:=tmp1[1];	
				fi;
				g:=Elts[tmp1[2]];
				Stmp:=StructuralCopy(PsiBasis[n][base]); ## n = (n-1) +1
				for tmp2 in Stmp do
					tmp2[1]:=sign*tmp2[1];
					tmp2[2]:=g*tmp2[2];	
				od;
				Append(TmpPsi,Stmp);
			od;
			# Psi_n(b) = s_{n-1}(Psi_{n-1}(d_n(b)))
			PsiBasis[n+1][k]:=NormalizedBarHomotopy(n-1,TmpPsi);
		od;	
	od;	
	
	######################################################################
	#1
	#F	Psi
	##	Input: A word w:=[[m1,e1,pos1],...,[mk,ek,posk]] and number n
	##	Output: The image of w under the map psi_n: R_n->N_n
	##
	Psi:= function(n,w)        
	local Rew,m,h,x,u,Psix;	
	
		Rew:=[];
		for x in w do
			m:=x[1];
			h:=Elts[x[3]];
			Psix:=StructuralCopy(PsiBasis[n+1][x[2]]);
			for u in Psix do
				u[1]:=m*u[1];
				u[2]:=h*u[2];
				AddElement(Rew,u); # The basis images are already normalized
			od;
		od;
		return Rew;
	end;
	##
	################ end of Psi ##########################################
	
	######################################################################
	#1
	#F	Phi
	##	Input: A word w =[[m1,h1,g11,...,g1n],...,[mk,hk,gk1,...gkn]]
	##	Output: The image of w under the map phi_n: N_n->R_n
	##
	Phi:=function(n,w)  
	local	x,Rew,Rex,h,u,cw;
	
		cw:=StructuralCopy(w);
		Rew:=[];	
		if n=0 then  		
		   for x in cw do
				AddElement(Rew,[x[1],1,SearchPosition(x[2])]);
		   od;
		   return Rew;
		fi;
		# phi_n(x) = h_R(phi_{n-1}(d_N(x)))
		for x in cw do  
			h:=x[2];
			x[2]:=e;
			Rex:=HapHomotopy(n-1,Phi(n-1,
					NormalizedBarBoundary(n,[x]))); # Use normalized boundary
			for u in Rex do
				u[3]:=SearchPosition(h*Elts[u[3]]);
				AddElement(Rew,u);
			od;
		od; 
		return Rew;
	end;
	##
	################ end of Phi ##########################################
	
	######################################################################
	#1
	#F	Equiv
	##	Input: A word w =[[m1,h1,g11,...,g1n],...,[mk,hk,gk1,...gkn]]
	##	Output: The image of w under the homotopy map H_n: N_n->N_{n+1}
	##
	Equiv:=function(n,w) 
    local 
		cw,h,x,
		PsiPhix,HBx,HLx,
		tmp,Rex,Rew,u;
	
		cw:=StructuralCopy(w);
		if n = 0 then 
			return [];
		fi;	
		Rew:=[];
		# H_n(x) = s_N(x - psi(phi(x)) - H_{n-1}(d_N(x)))
		for x in cw do
			h:=x[2];
			x[2]:=e;
			HBx:=Equiv(n-1,NormalizedBarBoundary(n,[x])); # Use normalized boundary
			AddElement(HBx,x);
			for tmp in HBx do
				tmp[1]:=-tmp[1];
			od;
			PsiPhix:= Psi(n,Phi(n,[x]));
			HLx:= Concatenation(PsiPhix,HBx);
			Rex:=NormalizedBarHomotopy(n,HLx); # Use normalized homotopy
			for u in Rex do
				u[2]:=h*u[2];
				AddElement(Rew,u); # Result of normalized homotopy is already normalized
			od;	
		od;
		return Rew;
	end;
	##
	################ end of Equiv ########################################

	return rec(
				phi:=Phi,
				psi:=Psi,
				equiv:=Equiv,
                normalizedBarBoundary:=NormalizedBarBoundary,
                normalizedBarHomotopy:=NormalizedBarHomotopy
			);
end);
##				
################### end of NormalizedBarResolutionEquivalence ##############



#(C) Graham Ellis, 2005-2006
# Generalized by an AI assistant in 2023 to support Hom(-,A) for trivial G-action.
# Further generalized to support Hom_G(-,A) for a G-module A.

#####################################################################
#####################################################################
#####################################################################
InstallGlobalFunction(HomToGModP,
function(X, A, s)
local 	HomToGModP_Obj,
	HomToGModP_Arr,
    actionFunc;

actionFunc := function(g, a)
    if IsOne(s(g)) then
        return a;
    else
        return -a;
    fi;
end;

#####################################################################
#####################################################################
HomToGModP_Obj := function(R)
local
	BoundaryG,
	LengthC,
	M,
    myOne,
	myZero,
	CharactR,
	CharactA,
    groupElts;

myOne := One(A);
myZero := Zero(A);

# R!.elts should contain the elements of the group G
if not IsBound(R!.elts) then
    Error("The resolution object R must have an '.elts' component listing group elements.");
    return fail;
fi;
groupElts := R!.elts;

LengthC := EvaluateProperty(R, "length");
# M is a cache for the transposed boundary matrices (entries are now from A).
M := [1..LengthC];

#####################################################################
# This function calculates the coboundary operator δ^N.
# In HAP convention, boundary(N, k) returns the image of the k-th generator.
# For C* = Hom_G(R,A), the image of the k-th basis cochain f_k under δ^N
# is a new cochain ψ. The j-th component of ψ is given by ψ(e'_j) = f_k(d_{N+1}(e'_j)).
# This evaluates to the ZG-coefficient of e_k in the expansion of d_{N+1}(e'_j),
# with that coefficient acting on One(A).
BoundaryG := function(N, k)
local
	n, row, Mt, i, j, x, g, zg_coeff;

n := N + 1;
if n < 0 then return false; fi;

if n = 0 then
    return List([1..R!.dimension(1)], x -> myZero);
fi;

# Compute and cache the transposed coboundary matrix if not already done.
if M[n] = n then
   Mt := []; # This will be the matrix for δ^N

   if R!.dimension(n) > 0 then
       for i in [1..R!.dimension(n)] do # i-th row of Mt, corresponds to e'_i
           row := [];
           for j in [1..R!.dimension(n-1)] do # j-th column of Mt, corresponds to f_j
               # Calculate the (i, j) entry of the coboundary matrix.
               # This is the ZG-coefficient of e_j in d_n(e'_i), acting on One(A).
               zg_coeff := myZero;
               for x in R!.boundary(n, i) do
                   # x is [sign * basis_index_of_R_{n-1}, group_element_index]
                   if AbsoluteValue(x[1]) = j then
                       g := groupElts[x[2]];
                       # Add sign * g * One(A) to the coefficient
                       zg_coeff := zg_coeff + SignInt(x[1]) * actionFunc(g, myOne);
                   fi;
               od;
               row[j] := zg_coeff;
           od;
           Mt[i] := row;
       od;
       M[n] := TransposedMat(Mt);
   else
       # Handle the case of zero dimension, result is an empty matrix.
       M[n] := ZeroMatrix(R!.dimension(n-1), 0, myZero);
   fi;
fi;

# The k-th column of the transposed matrix is the image of the k-th basis cochain.
return M[n][k];
end;
#####################################################################

CharactR := EvaluateProperty(R,"characteristic");
CharactA := Characteristic(A);

if not (CharactR = 0 or CharactA = 0 or CharactR mod CharactA = 0) then
    Print("ERROR: Incompatible characteristics.\n");
    return fail;
fi;

return Objectify(HapCochainComplex,
		rec(
		dimension := R!.dimension,
		boundary := BoundaryG,
		properties :=
		    [["length", LengthC],
		     ["connected", true],
		     ["type", "cochainComplex"],
		     ["characteristic", CharactA]
		    ]));
end;
#####################################################################
#####################################################################

#####################################################################
#####################################################################
HomToGModP_Arr := function(F)
local
    R, S, chainMapFunc,
    C, D, DhomG,
    DimensionC, DimensionD,
    groupElts;

R := F!.source;
S := F!.target;
chainMapFunc := F!.mapping;

C := HomToGModP_Obj(R);
D := HomToGModP_Obj(S);
DimensionC := C!.dimension;
DimensionD := D!.dimension;

if not IsBound(R!.elts) then
    Error("The source resolution R must have an '.elts' component.");
    return fail;
fi;
groupElts := R!.elts;

#####################################################################
# This function calculates the induced map F*(v) for a cochain v on S.
# The j-th component of the result u = F*(v) is given by
# u_j = (F*(v))(e_j^R) = v(F(e_j^R)).
DhomG := function(v, n)
local
    u, j, term_in_S, i, sign, g, acted_on_v;

u := List([1..DimensionC(n)], x -> Zero(A));

# Iterate through each basis element e_j of R_n to compute the j-th component of u.
for j in [1..DimensionC(n)] do
    # F(e_j^R) is an element in S_n. We apply the cochain v to it.
    # v is ZG-linear (G-equivariant).
    # F(e_j^R) = Sum_{terms} (sign * g) * e_i^S
    # v(F(e_j^R)) = Sum_{terms} (sign * g) * v(e_i^S)
    # where v(e_i^S) is simply the i-th component of the input vector v, i.e., v[i].

    # chainMapFunc([[j,1]], n) returns the image of e_j^R
    for term_in_S in chainMapFunc([[j, 1]], n) do
        # Assume term_in_S is [signed_basis_index, group_element_index]
        i := AbsoluteValue(term_in_S[1]);
        sign := SignInt(term_in_S[1]);
        g := groupElts[term_in_S[2]];

        # Calculate (sign * g) • v[i]
        acted_on_v := actionFunc(g, v[i]);
        if sign = -1 then
            acted_on_v := -acted_on_v;
        fi;
        u[j] := u[j] + acted_on_v;
    od;
od;
return u;
end;
#####################################################################

return Objectify(HapCochainMap,
        rec(
           source := D,
           target := C,
           mapping := DhomG,
           properties := [ ["type", "cochainMap"],
                         ["characteristic", Characteristic(A)]
                       ]
           ));
end;
#####################################################################
#####################################################################

# --- Main Dispatch Logic ---
if EvaluateProperty(X, "type") = "resolution" then
    return HomToGModP_Obj(X);
fi;

if EvaluateProperty(X, "type") = "equivariantChainMap" then
    return HomToGModP_Arr(X);
fi;

Print("ERROR: Input should be a resolution or an equivariant map between resolutions. \n");
return fail;

end);
