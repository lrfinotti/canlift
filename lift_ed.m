// Computes the canonical lifting of an elliptic curve in (twisted)
// Edwards form
//     b0^2*x0^2 + y0^2 = 1 + a0*x0^2*y0^2
// by computing the coefficients of the lifting of the points.

load "canlift_common.m";


function lift_ted(a0, b0, n : choice:=1, pols:=[], bintab:=[], minimal:=false,
                  verb:=false, timeit:=false)
    // Lift of length n+1 of the twisted Edwards curve
    //     b0^2*x0^2 + y0^2 = 1 + a0*x0^2*y0^2.
    // The lifting is b^2*x^2 + y^2 = 1 + a*x^2*y^2 with b = (b0, 0, 0, ...).
    // Returns Witt vectors va, vb, vx, vy, where va, vb are the
    // coefficients (over the field F of a0 and b0) and
    // (x0, y0) -> (vx, vy) is the lifting of points (over
    // F[x0, ..., xn, y0, ..., yn]: the coordinates of vx are polynomials
    // in x0, and those of vy are polynomials in y0).
    // Set minimal:=true for the minimal degree lifting.
    // choice, pols, bintab: method for the Witt vector computations
    //   (see the README of witt)

    t:=Cputime();
    totaltime:=Cputime();

    F:=Universe([a0,b0]);
    p:=Characteristic(F);

    // precompute the tables for the Witt vector computations
    if choice eq 1 and #pols eq 0 then
        pols:=etapols(p,n);
    elif choice ne 1 and #bintab eq 0 then
        bintab:=BinTab(p,n);
    end if;

    Pres<x0,y0>:=PolynomialRing(F,2);

    resa:=[a0];
    resb:=[b0];
    resx:=[x0];
    resy:=[y0];

    xf:=(b0^2*x0^2-1)*(a0*x0^2-1); // used in the derivative of x_n
    ff:=xf^((p-1) div 2);

    HI:=F!(Coefficient(ff, 1, p-1)); // Hasse invariant
    error if HI eq 0, "The curve is not ordinary.";

    // main loop
    for i in [1..n] do
        if verb or timeit then
            print "# ################################################ #";
            print "Working on i equals: ", i;
            print "";
        end if;
        ti:=Cputime();

        // we only need the coefficients below the degree of the
        // derivative, and only odd powers
        M:=p^(i-1);

        Pi:=PolynomialRing(F,2 + 1 + M + 1);
        // x_0, y_0, a_n, c_i's (recall c_0=0),
        // plus one additional variable to help with inverses in the
        // computation of higher degree terms

        // a temporary power of f to help compute x_i's:
        if i eq 1 then
            tmppf:=ff;
        else
            tmppf:=tmppf^p*ff;
        end if;

        Report("Computing x_i.", ~t, verb, false);

        xi:= HI^(-(p^i-1) div (p-1))*tmppf - x0^(p^i-1);
        if i gt 1 then
            xi-:=&+[ resx[j+1]^(p^(i-j)-1)*Derivative(resx[j+1],1) :
                     j in [1..(i-1)] ];
        end if;

        xi:=my_int(xi : var:=1);
        xi:=Evaluate(xi,[Pi.1,Pi.2]);

        xi+:=&+[ Pi.(3+j)*(Pi.1)^((2*j-1)*p) : j in [1..M] ];

        // get yi from xi (by the symmetry x -> y/b, y -> x*b)
        yi := &+[ b0^(p^i-j)*Coefficient(xi, 1, j) * (Pi.2)^j : j in [0..Degree(xi, 1)]];

        Report("Done with derivative.", ~t, verb, timeit);

        // find higher degree terms
        if (i gt 1) and (not minimal) then
            Report("Computing higher degree terms.", ~t, verb, false);

            // to invert
            FF := FieldOfFractions(Pi);

            vx:=[ FF!Evaluate(x,[Pi.1,Pi.2]) : x in resx ] cat [FF.(M+4)];

            vinvi:=WittInv(vx : choice:=choice, pols:=pols, bintab:=bintab)[i+1];
            num:=Pi!Numerator(vinvi);
            den:=Pi!Denominator(vinvi);

            rem_terms:=Coefficient(num,Pi.(M+4),0); // terms without xi

            degn:=Degree(Coefficient(num,Pi.(M+4),1),1);
            degd := Degree(den,Pi.1);

            for k in [((degd-degn) div p)..((i+1)*p^(i-1)-i*p^(i-2))] do
                cur_coef := Coefficient(rem_terms,1,k*p+degn);
                xi +:= cur_coef*(Pi.1)^(k*p);
                yi +:= b0^(p^i - k*p)*cur_coef*(Pi.2)^(k*p);
            end for;

            Report("Done with higher degree terms.", ~t, verb, timeit);
        end if;

        va:=[ Pi!x : x in resa ] cat [Pi.3];
        // b = (b0, 0, 0, ...), so b^2 = (b0^2, 0, 0, ...)
        vb2:=[Pi!b0^2] cat [Pi!0 : j in [1..i]];
        vx:=[ Evaluate(x,[Pi.1,Pi.2]) : x in resx ] cat [xi];
        vy:=[ Evaluate(y,[Pi.1,Pi.2]) : y in resy ] cat [yi];
        vone:=[Pi!1] cat [ Pi!0 : j in [1..i]];

        Report("Computing the GT.", ~t, verb, false);

        if b0 eq 1 then
            // Edwards curve: only x^2 and y^2 show up in the equation,
            // and vy is vx with x0 and y0 swapped, so we compute x^2
            // once and use the GT of linear polynomials
            vx2:=WittPower(vx, 2 : choice:=choice, pols:=pols, bintab:=bintab);
            vy2:=[ Evaluate(x,[Pi.2,Pi.1] cat [Pi.j : j in [3..(M+4)]]) : x in vx2 ];
            vvars:=vx2 cat vy2;
            LeftGT:=GT( [[* vb2,1,0 *], [* vone,0,1 *]] :
                        choice:=choice, pols:=pols, bintab:=bintab, vvars:=vvars);
            RightGT:=GT( [[* va,1,1 *], [* vone,0,0 *]] :
                         choice:=choice, pols:=pols, bintab:=bintab, vvars:=vvars);
        else
            vvars:=vx cat vy;
            LeftGT:=GT( [[* vb2,2,0 *], [* vone,0,2 *]] :
                        choice:=choice, pols:=pols, bintab:=bintab, vvars:=vvars);
            RightGT:=GT( [[* va,2,2 *], [* vone,0,0 *]] :
                         choice:=choice, pols:=pols, bintab:=bintab, vvars:=vvars);
        end if;

        difference:=RightGT[i+1] - LeftGT[i+1];
        delete LeftGT, RightGT;

        // We need to add the extra conditions from tau(0,1)=(0,1)
        maxd := Degree(difference,1);
        difference +:= Evaluate(yi, Pi.2, 1)*Pi.1^(maxd + 1);

        Report("Done with GT.", ~t, verb, timeit);

        // mod out by the curve -- this does the job of reducing
        CurveEq := b0^2*(Pi.1)^2 + (Pi.2)^2 - 1 - a0*(Pi.1)^2*(Pi.2)^2;
        Qi:=quo<Pi | CurveEq>;
        difference := Pi!(Qi!difference);

        Report("Done reducing the GT.", ~t, verb, timeit);

        // collect the coefficients, which then have to be zero
        eqts:=[];
        for coefx in Coefficients(difference, Pi.1) do
            for coefxy in Coefficients(coefx, Pi.2) do
                if coefxy ne 0 then
                    Append(~eqts, coefxy);
                end if;
            end for;
        end for;

        neqts:=#eqts;

        Mat:=Matrix(F,1 + M,neqts,
                [[F!Coefficient(eqts[j],k+2,1) : j in [1..neqts]]
                        : k in [1..(1+M)]]);

        vec:=Vector(F,
                 [ -Evaluate(eqts[j], [ 0 : k in [1..(3+M+1)] ]) : j in [1..neqts] ]);

        vsol:=SolveUnique(Mat,vec);

        // to convert solutions to Pres/F
        evalvec:=[x0,y0] cat [ vsol[j] : j in [1..1+M]] cat [0];

        Append(~resa,vsol[1]);
        Append(~resb,0);
        Append(~resx,Evaluate(xi,evalvec));
        Append(~resy,Evaluate(yi,evalvec));

        Report("Done solving the system.", ~t, verb, timeit);
        Report(Sprintf("Done with i = %o", i), ~ti, verb, timeit);
    end for;

    Report("Done.", ~totaltime, false, timeit);

    // the results as Witt vectors
    W:=WittVectorRing(F, n : choice:=choice);
    P:=PointRing(F, n);
    WP:=WittVectorRing(P, n : choice:=choice);
    ev:=[ P.1, P.(n+2) ]; // x0, y0
    vx:=WP![ Evaluate(f, ev) : f in resx ];
    vy:=WP![ Evaluate(f, ev) : f in resy ];

    return W!resa, W!resb, vx, vy;
end function;


function lift_ed(a0, n : choice:=1, pols:=[], bintab:=[], minimal:=false,
                 verb:=false, timeit:=false)
    // Lift of length n+1 of the Edwards curve
    //     x0^2 + y0^2 = 1 + a0*x0^2*y0^2.
    // Returns Witt vectors va, vx, vy, where the lifting is
    // x^2 + y^2 = 1 + va*x^2*y^2 and (x0, y0) -> (vx, vy) is the lifting
    // of points.
    // (Same as lift_ted with b0 = 1.)
    va, _, vx, vy := lift_ted(a0, Parent(a0)!1, n : choice:=choice, pols:=pols,
                              bintab:=bintab, minimal:=minimal, verb:=verb,
                              timeit:=timeit);
    return va, vx, vy;
end function;
