// Shared helpers for lift.m, lift_ed.m and lift_j.m.
// Load MAGMA from this (the canlift) directory.

// gt.m (and the files it loads) live in the witt submodule;
// MAGMA resolves nested loads relative to the current directory.
ChangeDirectory("witt");
load "gt.m"; // which loads witt.m and etas.m
ChangeDirectory("..");


function my_int(f : var:=1)
    // formal integral of the polynomial f with respect to the
    // variable number var, skipping the terms whose integral would
    // need a division by p (i.e., the terms of degree -1 mod p)
    P:=Parent(f);
    p:=Characteristic(P);
    univ:=(Rank(P) eq 1);
    deg:=univ select Degree(f) else Degree(f,var);
    res:=P!0;
    for d in [0..deg] do
        if ((d+1) mod p) ne 0 then
            coef:=univ select Coefficient(f,d) else Coefficient(f,var,d);
            res+:=coef/(d+1)*(P.var)^(d+1);
        end if;
    end for;
    return res;
end function;


function SolveUnique(Mat, vec)
    // the unique solution v of v*Mat = vec
    ok, sol, ker := IsConsistent(Mat, vec);
    error if not ok, "The linear system has no solution.";
    error if Dimension(ker) ne 0,
        "The linear system has more than one solution.";
    return sol;
end function;


procedure Report(msg, ~t, show, timeit)
    // prints msg (if show or timeit) and, if timeit, the time since t
    // (and then resets t)
    if show or timeit then
        print msg;
        if timeit then
            print "    Time: ", Cputime(t);
            print "";
        end if;
    end if;
    t:=Cputime();
end procedure;
