/* g is a polynomial with variable x as an element in cyclotomic field defined by primitive root of unity of x^n = 1. It returns the [rst, m, f], if rst = 1, f^2 = g such that f is in the cyclotomic field defined by m. if rst = 0, the m and f are meaningless. */

sqrtInUniversalCyclotomics(g, n) = {
    my(pol, K, rst, T, f, Lpolabs, rat, m, Kext, fext);

    /* Define the cyclotomic field K of n. */
    pol = polcyclo(n);
    /* Substitute x with y */
    pol = subst(pol, x, y);
    K = nfinit(pol);

    g = subst(g, x, y);
    T = x^2 - g;

    /* Solve the square root */
    rst = nfeltissquare(K, g, &f);
    f = nfbasistoalg(K, f);
    f = lift(f);
    f = subst(f, y ,x);
    if(rst,
        return ([1, n, f]); 
    ,
    /* If we fail to solve f^2 = g, it means we don't have a solution in K. We need a field extension L/K. We first check if the extension L/K is abelian, if it is, then the equation has a solution. */
    /* The minimal polynomial of the extension L/Q. */
    Lpolabs = rnfinit(K, T).polabs;
    rat = bnfinit(y); /* rational number */
    rnfisabelian(rat, Lpolabs),
        /* Next we need to find the cyclotomic field of m of which L is a subfield. */
        m = rnfconductor(rat, Lpolabs)[1][1][1 ,1];

        /* We define the cyclotomic field of m. */
        extpol = polcyclo(m);
        extpol = subst(extpol, x, y);
        Kext = nfinit(extpol);

        /* Solve the square root */
        g = subst(g, y, y^(m/n));
        rst = nfeltissquare(Kext, g, &fext);
        fext = nfbasistoalg(Kext, fext);
        fext = lift(fext);
        fext = subst(fext, y ,x);
        return ([1, m, fext]); 
    ,       
        return ([0, n, f]);
    );
};