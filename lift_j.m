// Computes the formulas for the j-invariant of the canonical lifting,
// using the classical modular polynomial and the Greenberg transform.

load "canlift_common.m";


// reduces the coefficients of a polynomial modulo p^n
// (since the modular polynomial is huge...)
function reducepol(f,p,n)
    res := 0;
    for mon in Monomials(f) do
        coef := MonomialCoefficient(f,mon) mod p^n;
        res +:=coef*mon;
    end for;
    return res;
end function;


// p^n-th root of a polynomial all of whose exponents are divisible by p^n
// (R is the parent of f, of rank r)
function pthroot_pol(f, R, r, p, n)
    res:=R!0;
    for term in Terms(f) do
        tterm:=term;
        for j in [1..r] do
            deg:=(r eq 1) select Degree(tterm) else Degree(tterm,j);
            error if (deg mod p^n) ne 0,
                "Exponent of ", tterm, " not divisible by ", p^n;
            if r eq 1 then
                tterm:=Evaluate(tterm,1)*(R.1)^(deg div p^n);
            else
                tterm:=Evaluate(tterm,j,1)*(R.j)^(deg div p^n);
            end if;
        end for;
        res+:=tterm;
    end for;
    return res;
end function;


// p^n-th root of a polynomial or rational function over GF(p)
function pthroot(x : n:=1)
    F:=Parent(x);
    p:=Characteristic(F);

    // let's check if we are in a function field
    if IsField(F) then
        num:=Numerator(x);
        den:=Denominator(x);
        R:=Parent(num);
    else
        num:=x;
        den:=F!1;
        R:=F;
    end if;

    r:=Rank(R);
    newnum:=pthroot_pol(num, R, r, p, n);
    newden:=(Degree(den) eq 0) select den else pthroot_pol(den, R, r, p, n);

    return F!newnum/F!newden;
end function;


// the modular polynomial mod p^(n+1), in the format used by GT
function ModPolGTForm(p,n)
    mpol := reducepol(ClassicalModularPolynomial(p),p,n+1);
    return Pol_GT_Form(mpol,p,n);
end function;


// Main loop of lift_j and lift_j0: lifts j0 (in a field of
// characteristic p) to length n+1, using root to take p-th roots.
// mpgt: ModPolGTForm(p,n) (computed if not given).
function LiftJLoop(j0, n, root : choice:=1, pols:=[], bintab:=[], tab:=[], mpgt:=[])
    F := Parent(j0);
    p := Characteristic(F);
    P<ji> := PolynomialRing(F);

    if #mpgt eq 0 then
        mpgt := ModPolGTForm(p,n);
    end if;

    if (choice eq 1) and (#pols eq 0) then
        pols := etapols(p,n);
    end if;
    if (choice ne 1) and (#bintab eq 0) then
        bintab := BinTab(p,n);
    end if;
    // maxdeg = p+1
    if #tab eq 0 then
        tab:=bin_tab(p+1,p^(n+1)); // table of binomials to use
    end if;

    vj := [ P!j0 ];
    for i in [1..n] do
        // the modular polynomial with coefficients of length i+1
        mp := [ [* t[1][1..(i+1)], t[2], t[3] *] : t in mpgt ];
        v1 := [ P!x : x in vj ] cat [ ji ];
        v2 := [ x^p : x in v1 ];
        eqtn := (GT(mp : choice:=choice, pols:=pols, bintab:=bintab, tab:=tab, vvars := v1 cat v2))[i+1];

        // eqtn = c_p*ji^p + c_0
        cp := Coefficient(eqtn,p);
        c0 := Coefficient(eqtn,0);
        error if eqtn ne cp*ji^p + c0,
            "Unexpected equation for j_", i, ": ", eqtn;
        delete eqtn;

        Append(~vj, P!root(-c0/cp));
    end for;

    return [ F!x : x in vj ];
end function;


// formulas for J_1, J_2, ... , J_n
function lift_j(p,n : choice:=1, pols:=[], bintab:=[], tab:=[])
    // n is length - 1.
    // Returns a Witt vector over F_p(j0).
    F<j0> := RationalFunctionField(GF(p));
    vj := LiftJLoop(j0, n, func< x | F!pthroot(x) > : choice:=choice,
                    pols:=pols, bintab:=bintab, tab:=tab);
    return WittVectorRing(F, n : choice:=choice)!vj;
end function;


// This one lifts a concrete j0, not formulas.
// It probably just works for finite fields, due to the
// use of Root( , p) to take p-th roots.
// j0 cannot be in GF(p^2)!!!
// mpgt: ModPolGTForm(p,n), to avoid recomputing it.
function lift_j0(j0,n : choice:=1, pols:=[], bintab:=[], tab:=[], mpgt:=[])
    // n is length - 1.
    // Returns a Witt vector over the field of j0.
    p := Characteristic(Parent(j0));
    error if j0^(p^2) eq j0, "j0 cannot be in GF(p^2).";
    vj := LiftJLoop(j0, n, func< x | Root(x,p) > : choice:=choice,
                    pols:=pols, bintab:=bintab, tab:=tab, mpgt:=mpgt);
    return WittVectorRing(Parent(j0), n : choice:=choice)!vj;
end function;


// deg (not exact) of Gi (denom of j_i)
// needed for interpolation
function degGi(p,i)
    r := (p-1) div 2;
    r1 := Ceiling(r/3);
    r2 := Floor(r/2);

    if (p mod 6) eq 5 then
        si := Max(0,((i-3)*p^i + i*p^(i-1)) div 3);
    else
        si := 0;
    end if;

    if (p mod 4) eq 3 then
        ri := (i-1)*p^(i-1);
    else
        ri := 0;
    end if;

    return (r2-r1)*(i*p^(i-1)+(i-1)*p^(i-2)) + ri + si;
end function;


// Computes formulas using interpolation.
// Needs p >= 5!
// Much slower, but uses a lot less memory.
function lift_j_int(p,n: choice:=1, pols:=[], bintab:=[], tab:=[])

    error if p lt 5, "The characteristic must be at least 5.";

    // precompute stuff!
    if (choice eq 1) and (#pols eq 0) then
        pols := etapols(p,n);
    end if;
    if (choice ne 1) and (#bintab eq 0) then
        bintab := BinTab(p,n);
    end if;
    // maxdeg = p+1
    if #tab eq 0 then
        tab:=bin_tab(p+1,p^(n+1)); // table of binomials to use
    end if;
    mpgt := ModPolGTForm(p,n);

    // enough elements to do all interpolations!
    k := Ceiling(Log(p,degGi(p,n)+p^n+1));
    F<a> := GF(p^k);
    P<j0> := RationalFunctionField(F);

    r := (p-1) div 2;
    r1 := Ceiling(r/3);
    r2 := Floor(r/2);

    Spol := F!(-2/9)^r *
            &+[ Binomial(r,i) * Binomial(i,3*i-r) * F!(27/4)^i * j0^(i-r1) * (j0-1728)^(r2-i) : i in [r1..r2] ];

    if p eq 31 then
        iota := 2;
    else
        iota := 1;
    end if;

    I := []; // inputs (for interpolation)
    M := []; // values (for interpolation)

    degFn := degGi(p,n) + p^n - iota;

    // compute enough "numerical" liftings for interpolation
    j := 1; // power of gen of F
    while #I lt degFn+1 do
        x := a^j;
        // make sure not in GF(p^2)!
        if x^(p^2) - x ne 0 then
            Append(~I,x);
            // (same as lift_j0, as a sequence)
            Append(~M,LiftJLoop(x, n, func< y | Root(y,p) > : choice:=choice,
                                pols:=pols, bintab:=bintab, tab:=tab, mpgt:=mpgt));
        end if;
        j +:= 1;
    end while;

    vj := [ j0 ];

    // interpolate each coordinate
    for i in [1..n] do
        degFi := degGi(p,i) + p^i - iota;

        if i eq 1 then
            Gi := Spol;
        else
            Gi := Spol^(i*p^(i-1)+(i-1)*p^(i-2));
        end if;

        if (p mod 6) eq 5 then
            si := Max(0,((i-3)*p^i + i*p^(i-1)) div 3);
            Gi *:= j0^si;
        end if;

        if (p mod 4) eq 3 then
            ri := (i-1)*p^(i-1);
            Gi *:= (j0-1728)^ri;
        end if;

        vI := [ I[j] : j in [1..degFi + 1] ];
        vV := [ M[j][i+1]*Evaluate(Gi,I[j]) : j in [1..degFi + 1] ];

        Append(~vj,P!Interpolation(vI,vV)/Gi);
    end for;

    // as a Witt vector over F_p(j0)
    PP<j0>:=RationalFunctionField(GF(p));

    return WittVectorRing(PP, n : choice:=choice)![ PP!x : x in vj];
end function;


// Computes the NON-universal Weierstrass coefficients using
// the lift of the j-invariant via:
//    a = lambda^4 * 27 * j/(4*(1728 - j))
//    b = lambda^6 * 27 * j/(4*(1728 - j))
// where
//    lambda^2 = (b0/a0, 0, 0, ...)
function jweier(p,n : choice:=1, pols:=[], bintab:=[], tab:=[])

    if (choice eq 1) and (#pols eq 0) then
        pols := etapols(p,n);
    end if;
    if (choice ne 1) and (#bintab eq 0) then
        bintab := BinTab(p,n);
    end if;
    // maxdeg = p+1
    if #tab eq 0 then
        tab:=bin_tab(p+1,p^(n+1)); // table of binomials to use
    end if;

    vj := Eltseq(lift_j(p,n : choice:=choice, pols:=pols, bintab:=bintab, tab:=tab));
    P := Universe(vj);

    v1728 := [ P!x : x in IntToWitt(1728,p,n) ];
    v27 := [ P!x : x in IntToWitt(27,p,n) ];
    v4 := [ P!x : x in IntToWitt(4,p,n) ];

    vv := WittDiff(v1728,vj : choice:=choice, pols:=pols, bintab:=bintab);
    vv := WittInv(vv : choice:=choice, pols:=pols, bintab:=bintab);
    vv := WittProd(vj,vv : choice:=choice, pols:=pols, bintab:=bintab);
    vv := WittProd(v27,vv: choice:=choice, pols:=pols, bintab:=bintab);
    vv := WittDiv(vv,v4 : choice:=choice, pols:=pols, bintab:=bintab);

    PP<a0,b0>:=RationalFunctionField(GF(p),2);

    j:=1728*4*a0^3/(4*a0^3+27*b0^2);

    vv := [ Evaluate(term,j) : term in vv ];

    va := [ vv[i]*(b0^2/a0^2)^(p^(i-1)) : i in [1..(n+1)]  ];
    vb := [ vv[i]*(b0^3/a0^3)^(p^(i-1)) : i in [1..(n+1)]  ];

    // as Witt vectors over F_p(a0, b0)
    W := WittVectorRing(PP, n : choice:=choice);
    return [ W!va, W!vb ];
end function;
