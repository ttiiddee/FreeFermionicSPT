/* Real cyclotomic polynomials. */
/* ref: https://projecteuclid.org/journals/missouri-journal-of-mathematical-sciences/volume-15/issue-1/Homogeneous-Polynomials-and-the-Minimal-Polynomial-of-COS-2pi/10.35834/2003/1501014.full */
/* This is the left hand side of the identity that we want to apply the mobius inversion formula. */
polcycloreal_lhsmoebiusinversion(d) = {
    my(s);

    if (d%2 == 0,
        s = d/2;
        return ( polchebyshev(s+1) - polchebyshev(s-1) );
    , d%2 == 1,
        s = (d - 1)/2;
        return ( polchebyshev(s+1) - polchebyshev(s) ); 
    );
}; 

polcycloreal(n) = {
    my(rst, d);

    /* The mobius inversion formula doesn't work for n=1. */
    if(n == 1, return(x-2););

    /* We apply the mobius formula. */
    rst = 1;
    for(d = 1, n, 
        if ( n%d == 0, rst = rst * polcycloreal_lhsmoebiusinversion(d)^moebius(n/d); ); 
    );
    rst = subst(rst, x, 1/2*x);
    return (rst);
};

/* Check if f is totally real in the cyclotomic field defined by $\zeta_n$. */
isTotallyRealCyclo(f, n, {margin = 30}) = {
    my(is_totally_real, pol, r, ri, i);

    pol = polcyclo(n);
    r = polroots(pol);

    is_totally_real = 1;
    for(i = 1, length(r),
        ri = imag( subst(f, x, r[i]) );
        if (
        ri > 10^(-margin) || ri < -10^(-margin),
            is_totally_real = 0;
            break();
        );
    );

    return (is_totally_real);
};

/* Check if f is totally nonnegative in the real cyclotomic field defined by $\zeta_n+\zeta_n^{-1}$. */
isTotallyNonnegativeCyclo(f, n, {margin = 30}) = {
    my(is_totally_nn, pol, r, ri, i);

    pol = polcycloreal(n);
    r = polrootsreal(pol);

    is_totally_nn = 1;
    for(i = 1, length(r),
        ri = subst(f, x, r[i]);
        if (
        ri < -10^(-margin),
            is_totally_nn = 0;
            break();
        );
    );

    return (is_totally_nn);
};

/* If g is a polynomial in real cyclotomic field of n, it solves norm equation in cyclotomic field of n. */
isnormcyclo(g, n) = {
    /* We denote the real cyclotomics by K, the cyclotomics by L. */
    /* Euler totient number is positive, and it is always even for n>2. So n=0,1,2 are special cases, K and L are both Q. For n>2, the galois group of L relative to Q always has a subgroup Z2 of complex conjugation. */

    my(K, polrel, T, f, fabs, q, nf, rnf);

    /* When n=0,1,2 the equation becomes f^2=g. */
    if ( n == 0 || n == 1 || n == 2,
        K = nfinit(x);
        q = nfeltissquare(K, g, &f);
        fabs = subst(f, x, 0);
        
        return ([f, fabs, q]);
    );

    g = subst(g, x, y);

    /* real cyclotomic polynomial K */
    K = polcycloreal(n);
    K = subst(K, x, y);
    
    /* The minimal polynomial of L/K is $(x - \zeta_n)(x - \zeta_n^{-1})$. */
    polrel = x^2 - Mod(y, K)*x + 1;
    T = rnfisnorminit(K, polrel);

    [f, q] = rnfisnorm(T, g);

    /* Absolute form. */
    nf = nfinit(K);
    rnf = rnfinit(nf, polrel);
    fabs = rnfeltreltoabs(rnf, f);

    return ([f, fabs, q]);
};

/* It inputs a polynomial g as a real element in the cyclotomic field, and it outputs gK as a polynomial in the real cyclotomic field. */
gtogK(n, g) = {
    my(gK, Kpol, K, polrel, rnf);

    /* If n=0,1,2, g is just a rational number. */
    if ( n == 0 || n == 1,
        /* polcyclo(1) is x - 1. */
        gK = subst(g, x, 1);
    , n == 2,
        /* polcyclo(2) is x + 1. */
        gK = subst(g, x, -1);
    ,
        /* real cyclotomic polynomial K */
        Kpol = polcycloreal(n);
        Kpol = subst(Kpol, x, y);
        K = nfinit(Kpol);
        /* The minimal polynomial of L/K is $(x - \zeta_n)(x - \zeta_n^{-1})$. */
        polrel = x^2 - Mod(y, Kpol)*x + 1;
        rnf = rnfinit(K, polrel);
        gK = rnfeltdown(rnf, g);
        gK = subst(lift(gK), y ,x);
    );
    
    return (gK);
};

/* Given a polynomial g in the cyclotomic field defined by $\zeta_n$, we solve the norm equation. It returns [hassolution, m, f], m is an integer that determines the extended cyclotomic field, if there is no solution, f is meaningless. */
normInUniversalCyclotomics(g, n, {margin = 30, bound = 10^3}) = {
    /* We denote the real cyclotomics by K, the cyclotomics by L. */
    /* Euler totient number is positive, and it is always even for n>2. So n=0,1,2 are special cases, K and L are both Q. For n>2, the galois group of L relative to Q always has a subgroup Z2 of complex conjugation. */
    
    my(gK, f, fabs, q, i, gi);

    /* Check if g is totally real. */
    if (!isTotallyRealCyclo(g, n, margin), print("g is not totally real."); return ([0, 0, 0]); );
    /* Else, we transform g to a polynomial in real cyclotomics. */
    /* It inputs a polynomial g as a real element in the cyclotomic field, and it outputs gK as a polynomial in the real cyclotomic field. */
    gK = gtogK(n, g);

    /* Check if gK is totally positive in K. If it is, then we have a solution. */
    if (!isTotallyNonnegativeCyclo( gK, n, margin), return ([0, 0, 0]); );

    for(i = 1, bound,
        gi = subst(g, x, x^i);
        gK = gtogK(i*n, gi);                   
        [f, fabs, q] = isnormcyclo(gK, i*n);
        if (q == 1, return ([1, i*n, fabs]); );
    );
    error("Out of the bound, there is no solution when n is in the bound.");
    return ([0, 0, 0]);
};

/* NoCheck version: Given a polynomial g in the cyclotomic field defined by $\zeta_n$, we solve the norm equation. It returns [hassolution, m, f], m is an integer that determines the extended cyclotomic field, if there is no solution, f is meaningless. */
normInUniversalCyclotomicsNC(g, n, {bound = 10^3}) = {
    /* We denote the real cyclotomics by K, the cyclotomics by L. */
    /* Euler totient number is positive, and it is always even for n>2. So n=0,1,2 are special cases, K and L are both Q. For n>2, the galois group of L relative to Q always has a subgroup Z2 of complex conjugation. */
    
    my(gK, f, fabs, q, i, gi);

    /* We transform g to a polynomial in real cyclotomics. */
    /* It inputs a polynomial g as a real element in the cyclotomic field, and it outputs gK as a polynomial in the real cyclotomic field. */
    gK = gtogK(n, g);

    for(i = 1, bound,
        gi = subst(g, x, x^i);
        gK = gtogK(i*n, gi);                   
        [f, fabs, q] = isnormcyclo(gK, i*n);
        if (q == 1, return ([1, i*n, fabs]); );
    );
    error("Out of the bound, there is no solution when n is in the bound.");
    return ([0, 0, 0]);
};