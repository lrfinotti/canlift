// Quick tests for lift.m, lift_ed.m and lift_j.m.
// Run from this directory with:  magma -b testall.m
// Prints "All tests passed." (or stops at the first failing assert).
//
// The main check is mathematical: the j-invariant of the canonical
// lifting of a curve (computed with lift, lift_ed or lift_ted) must be
// the lift of the j-invariant computed by lift_j.

load "lift.m";
load "lift_ed.m";
load "lift_j.m";

SetAssertions(true);

// true if f() raises an error
function Fails(f)
    try
        _:=f();
    catch e
        return true;
    end try;
    return false;
end function;

// the integer k as a Witt vector of length n+1 over L
WI := func< k, p, n, L | [ L!x : x in IntToWitt(k,p,n) ] >;

// Witt vector j-invariants:
// y^2 = x^3 + A*x + B:  j = 1728*4*A^3/(4*A^3 + 27*B^2)
function JWeier(A,B)
    L:=Universe(A cat B); p:=Characteristic(L); n:=#A-1;
    A3:=WittPower(A,3);
    num:=WittProd(WI(1728*4,p,n,L), A3);
    den:=WittSum(WittProd(WI(4,p,n,L),A3), WittProd(WI(27,p,n,L),WittPower(B,2)));
    return WittDiv(num,den);
end function;

// C*x^2 + y^2 = 1 + D*x^2*y^2:  j = 16*(C^2+14*C*D+D^2)^3/(C*D*(C-D)^4)
function JEdwards(C,D)
    L:=Universe(C cat D); p:=Characteristic(L); n:=#C-1;
    t:=WittSum(WittSum(WittPower(C,2), WittProd(WI(14,p,n,L),WittProd(C,D))), WittPower(D,2));
    num:=WittProd(WI(16,p,n,L), WittPower(t,3));
    den:=WittProd(WittProd(C,D), WittPower(WittDiff(C,D),4));
    return WittDiv(num,den);
end function;

// lift_j's formulas evaluated at the first coordinate of jv
LiftJAt := func< js, jv | [ Evaluate(x, jv[1]) : x in js ] >;

n:=2;
for p in [5,7] do
    printf "p = %o\n", p;
    js:=lift_j(p,n);
    F<a0,b0>:=RationalFunctionField(GF(p),2);

    // Weierstrass curves
    va,vb,vF,vH:=lift(a0,b0,n);
    jv:=JWeier(va,vb);
    assert jv eq LiftJAt(js,jv);
    assert jv[1] eq 1728*4*a0^3/(4*a0^3+27*b0^2);

    // the choice of method does not change the result
    wa,wb,wF,wH:=lift(a0,b0,n : choice:=2);
    assert [* wa,wb,wF,wH *] eq [* va,vb,vF,vH *];

    // jweier gives a curve with the right j-invariant
    w:=jweier(p,n);
    jw:=JWeier(w[1],w[2]);
    assert jw eq LiftJAt(js,jw);

    // lift_j0 and lift_j_int agree with lift_j
    G<z>:=GF(p^3);
    assert lift_j0(z,n) eq [ Evaluate(x,z) : x in js ];
    if p eq 5 then
        assert lift_j_int(p,n) eq js;
    end if;

    // the Edwards and twisted Edwards liftings take long for p=7
    if p eq 5 then
        // Edwards curves: x^2 + y^2 = 1 + d*x^2*y^2
        K<d0>:=RationalFunctionField(GF(p));
        ea,ex,ey:=lift_ed(d0,n);
        jv:=JEdwards(WI(1,p,n,K),ea);
        assert jv eq LiftJAt(js,jv);

        // twisted Edwards: b0^2*x^2 + y^2 = 1 + a0*x^2*y^2
        ta,tb,tx,ty:=lift_ted(a0,b0,n);
        jv:=JEdwards(WittPower(tb,2),ta);
        assert jv eq LiftJAt(js,jv);

        // lift_ed is the twisted version with b0 = 1
        // (compared as strings: each call makes its own polynomial ring)
        ta,tb,tx,ty:=lift_ted(d0,K!1,n);
        assert Sprint([* ta,tx,ty *]) eq Sprint([* ea,ex,ey *]);
    end if;

    // errors (and a control: valid calls do not fail)
    assert not Fails(func< | lift(a0,b0,2) >);
    assert not Fails(func< | lift_j0(GF(p^3).1,1) >);
    assert Fails(func< | lift(a0,b0,3) >);         // canonical needs n <= 2
    // supersingular: y^2 = x^3 + 1 for p = 2 mod 3, y^2 = x^3 + x for p = 3 mod 4
    ss:=(p mod 3 eq 2) select [GF(p) | 0, 1] else [GF(p) | 1, 0];
    assert Fails(func< | lift(ss[1],ss[2],1) >);
    assert Fails(func< | lift_j0(GF(p)!2,1) >);    // j0 in GF(p^2)
end for;

// supersingular Edwards curve (j = 1728) for p = 3 mod 4
assert Fails(func< | lift_ed(GF(7)!(-1),1) >);
assert Fails(func< | lift_ted(GF(7)!(-1),GF(7)!1,1) >);
assert not Fails(func< | lift_ed(GF(7)!3,1) >);
// characteristic must be at least 5
F3<a0,b0>:=RationalFunctionField(GF(3),2);
assert Fails(func< | lift(a0,b0,1) >);

print "All tests passed.";
quit;
