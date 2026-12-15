// Computes canonical and minimal degree liftings of ordinary
// elliptic curves y0^2 = x0^3 + a0*x0 + b0 (in characteristic p >= 5),
// using the Greenberg transform (GT, from the witt package in the witt
// submodule).
//
// Minimal degree liftings work for any length.  Canonical liftings
// are only implemented up to length 3 (n <= 2): for longer ones, the
// conditions that select the canonical lifting among the minimal
// degree ones are not implemented yet.

load "canlift_common.m";


function lift(a0,b0,n : choice:=1, pols:=[], bintab:=[], minimal:=false,
              verb:=false, timeit:=false)
    // computes the lifting of y0^2 = x0^3 + a0*x0 + b0 of length n+1
    // (i.e., up to a_n, b_n)
    // returns Witt vectors va, vb, vx, vy: the lifted curve is
    //   y^2 = x^3 + va*x + vb
    // (va and vb are over the field F of a0 and b0)
    // and the elliptic Teichmuller (or minimal degree) lift of points is
    //   (x0, y0) -> (vx, vy)
    // (vx and vy are over F[x0, ..., xn, y0, ..., yn]: the coordinates
    // of vx are polynomials in x0, and those of vy are y0 times
    // polynomials in x0)
    // computes the canonical lifting by default;
    // set minimal:=true to compute the minimal degree lifting
    // choice, pols, bintab: method for the Witt vector computations
    //   (see the README of witt)

    t:=Cputime();
    totaltime:=Cputime();

    F:=Parent(a0);
    p:=Characteristic(F);

    error if p lt 5, "The characteristic must be at least 5.";
    error if (not minimal) and (n gt 2),
        "Canonical liftings are only implemented for n <= 2.",
        "Use minimal:=true for minimal degree liftings.";

    // precompute the tables for the Witt vector computations
    if choice eq 1 and #pols eq 0 then
        pols:=etapols(p,n);
    elif choice ne 1 and #bintab eq 0 then
        bintab:=BinTab(p,n);
    end if;

    // ring for the resulting polynomials in x0
    Pres<x0>:=PolynomialRing(F);

    // results
    resa:=[a0];
    resb:=[b0];
    resF:=[x0];
    resH:=[Pres!1];

    f:=x0^3+a0*x0+b0;
    ff:=f^((p-1) div 2);

    // Hasse Invariant
    HI:=F!(Coefficient(ff,p-1));
    error if HI eq 0, "The curve is not ordinary.";

    // main loop
    for i in [1..n] do

        if verb or timeit then
            print "# ################################################ #";
            print "Working on i equals: ", i;
            print "";
        end if;
        ti:=Cputime();

        // polynomial ring for this coordinate
        M:=(3*p^(i-1)-1) div 2; // c_i's
        Pi:=PolynomialRing(F,2 + 2 + (M+1) + 1);
        // x_0, y_0, a_n, b_n, c_i's, Hn

        Report("Computing Fi.", ~t, verb, false);

        // a temporary power of f to help compute F_i's:
        // f^((p^i-1)/2)
        if i eq 1 then
            tmppf:=ff;
        else
            tmppf:=tmppf^p*ff;
        end if;

        Fi:= HI^(-(p^i-1) div (p-1))*tmppf - x0^(p^i-1);
        if i gt 1 then
            Fi-:=&+[ resF[j+1]^(p^(i-j)-1)*Derivative(resF[j+1]) :
                     j in [1..(i-1)] ];
        end if;
        Fi:=my_int(Fi);
        Fi:=Evaluate(Fi,Pi.1);

        // will make c_(p^(i-1))=0
        Fi+:=&+[ Pi.(5+j)*(Pi.1)^(p*j) : j in [0..M] | j ne p^(i-1) ];

        // condition for the canonical lifting
        if (not minimal) and (i eq 2) then
            tmp:= F!(3/4)*resF[2]^2;
            Fi+:= &+[ (Coefficient(tmp,Integers()!(e/p+p)))^p*Pi.1^e :
                      e in [Integers()!((3*p^2+p)/2) .. 2*p^2-p by p] ];
        end if;

        Report("Done with Fi.", ~t, verb, timeit);

        va:=[ Pi!x : x in resa ] cat [Pi.3];
        vb:=[ Pi!x : x in resb ] cat [Pi.4];
        vF:=[ Evaluate(x,Pi.1) : x in resF ] cat [Fi];
        vG:=[ Pi.2*Evaluate(x,Pi.1) : x in resH ] cat [Pi.2*Pi.(M+6)];
        vone:=[Pi!1] cat [ Pi!0 : j in [1..i]];

        vvars:=vF cat vG;

        Report("Computing the GT.", ~t, verb, false);

        GTx:=GT( [[* vone,3,0 *], [* va,1,0 *], [* vb,0,0 *]] :
                 choice:=choice, pols:=pols, bintab:=bintab, vvars:=vvars);
        GTy:=GT( [[* vone,0,2 *]] :
                 choice:=choice, pols:=pols, bintab:=bintab, vvars:=vvars);

        RHS:=GTx[i+1];
        LHS:=GTy[i+1];
        delete GTx, GTy;
        LHS:=Coefficient(LHS,M+6,0); // terms without Hn

        // now, replace y0^2 by f
        deg:=Degree(LHS,2);
        tmppf2:=1;
        tmpLHS:=Coefficient(LHS,2,0);
        for d in [2..deg by 2] do
            tmppf2*:=Evaluate(f,Pi.1);
            tmpLHS+:=Coefficient(LHS,2,d)*tmppf2;
        end for;

        RHS-:=tmpLHS;
        delete tmpLHS, LHS, tmppf2;

        Report("Done with GT.", ~t, verb, timeit);

        Report("Setting and solving the system.", ~t, verb, false);

        // long division by f^((p^i+1)/2)
        tmppf2:=Evaluate(tmppf*f,Pi.1);
        RHS*:=Pi!(1/2);
        deg1:=Degree(RHS,Pi.1);
        deg2:=(3*(p^i+1) div 2);
        quo:=0;

        while deg1 ge deg2 do
            lterm:=Coefficient(RHS,1,deg1)*((Pi.1)^(deg1-deg2));
            RHS-:=lterm*tmppf2;
            quo+:=lterm;
            deg1:=Degree(RHS,1);
        end while;
        // RHS is now the remainder, which must be zero
        delete tmppf2;

        vrem:=Coefficients(RHS,1);
        neqts:=#vrem;

        // matrix of coefficients (the c_(p^(i-1)) is not a variable)
        Mat:=Matrix(F,2+M,neqts,
             [[F!(Coefficient(vrem[j],k+2,1)) : j in [1..neqts]]
                 : k in [ ii : ii in [1..(2+(M+1))] | ii ne 3+p^(i-1) ]]);

        vec:=Vector(F,[ -Evaluate(vrem[j],[ 0 : k in [1..(2+2+(M+1)+1)]]) : j in [1..neqts]]);

        vsol:=SolveUnique(Mat,vec);

        // to convert solutions to Pres/F
        evalvec:=[x0,0] cat [ vsol[j] : j in [1..2+p^(i-1)] ] cat [0] cat
                 [vsol[j] : j in [2+p^(i-1)+1..(2+M)]] cat [0];

        Append(~resa,vsol[1]);
        Append(~resb,vsol[2]);
        Append(~resF,Evaluate(Fi,evalvec));
        Append(~resH,Evaluate(quo,evalvec));

        Report("Done solving the system.", ~t, verb, timeit);
        Report(Sprintf("Done with i = %o", i), ~ti, verb, timeit);
    end for;

    Report("Done.", ~totaltime, false, timeit);

    // the results as Witt vectors
    W:=WittVectorRing(F, n : choice:=choice);
    P:=PointRing(F, n);
    WP:=WittVectorRing(P, n : choice:=choice);
    vx:=WP![ Evaluate(f, P.1) : f in resF ];
    vy:=WP![ P.(n+2)*Evaluate(h, P.1) : h in resH ];

    return W!resa, W!resb, vx, vy;

end function;
