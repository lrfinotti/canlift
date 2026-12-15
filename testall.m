// Quick tests for lift.m, lift_ed.m and lift_j.m.
// Run from this directory with:  magma -b testall.m
// Prints "All tests passed." (or stops at the first failing assert).
//
// The main checks are mathematical: the j-invariant of the canonical
// lifting of a curve (computed with lift, lift_ed or lift_ted) must be
// the lift of the j-invariant computed by lift_j, and the lifting of
// points must give points of the lifted curve.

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

// j-invariants (of Witt vector coefficients):
// y^2 = x^3 + A*x + B:  j = 1728*4*A^3/(4*A^3 + 27*B^2)
JWeier := func< A, B | 1728*4*A^3/(4*A^3 + 27*B^2) >;
// C*x^2 + y^2 = 1 + D*x^2*y^2:  j = 16*(C^2+14*C*D+D^2)^3/(C*D*(C-D)^4)
JEdwards := func< C, D | 16*(C^2 + 14*C*D + D^2)^3/(C*D*(C-D)^4) >;

// lift_j's formulas js evaluated at the first coordinate of jv
function LiftJAt(js, jv)
    j0 := WittCoordinate(jv, 0);
    return Parent(jv)![ Evaluate(x, j0) : x in Eltseq(js) ];
end function;

// true if the lifting of points (vx, vy) is on the lifted curve
// eqn(x, y, W) = 0 (with W the ring of Witt vectors of x and y),
// working modulo the equation rel(x0, y0) = 0 of the original curve
function OnCurve(vx, vy, eqn, rel)
    P := BaseRing(Parent(vx));
    n := Length(Parent(vx)) - 1;
    Q := quo< P | rel(P.1, P.(n+2)) >;
    WQ := WittVectorRing(Q, n);
    return IsZero(eqn(WQ!Eltseq(vx), WQ!Eltseq(vy), WQ));
end function;

// the Witt vector v (over F) in the ring W (over an extension of F)
Lift := func< v, W | W!Eltseq(v) >;

n:=2;
for p in [5,7] do
    printf "p = %o\n", p;
    js:=lift_j(p,n);
    F<a0,b0>:=RationalFunctionField(GF(p),2);

    // Weierstrass curves
    va,vb,vx,vy:=lift(a0,b0,n);
    jv:=JWeier(va,vb);
    assert jv eq LiftJAt(js,jv);
    assert WittCoordinate(jv,0) eq 1728*4*a0^3/(4*a0^3+27*b0^2);
    WeierEq := func< x, y, W | y^2 - x^3 - Lift(va,W)*x - Lift(vb,W) >;
    WeierRel := func< x0, y0 | y0^2 - x0^3 - a0*x0 - b0 >;
    assert OnCurve(vx, vy, WeierEq, WeierRel);
    assert not OnCurve(vx, vy+1, WeierEq, WeierRel);  // control

    // the types of the results
    assert BaseRing(Parent(va)) eq F and Length(Parent(va)) eq n+1;
    assert Parent(vb) eq Parent(va);
    P:=BaseRing(Parent(vx));
    assert Rank(P) eq 2*n+2 and Sprint(P.1) eq "x0" and Sprint(P.(n+2)) eq "y0";
    // vx only involves x0, and vy only x0 and y0
    Vars := func< v | { i : i in [1..Rank(P)], f in Eltseq(v) | Degree(f,i) gt 0 } >;
    assert Vars(vx) eq {1} and Vars(vy) eq {1, n+2};

    // the choice of method does not change the result
    // (compared as strings: each call makes its own polynomial ring)
    wa,wb,wx,wy:=lift(a0,b0,n : choice:=2);
    assert Sprint([* wa,wb,wx,wy *]) eq Sprint([* va,vb,vx,vy *]);

    // the minimal degree lifting of points is also on the curve
    ma,mb,mx,my:=lift(a0,b0,n : minimal:=true);
    assert OnCurve(mx, my, func< x, y, W | y^2 - x^3 - Lift(ma,W)*x - Lift(mb,W) >,
                   WeierRel);

    // jweier gives a curve with the right j-invariant
    w:=jweier(p,n);
    assert Parent(w[1]) eq Parent(w[2]);
    jw:=JWeier(w[1],w[2]);
    assert jw eq LiftJAt(js,jw);

    // lift_j0 and lift_j_int agree with lift_j
    G<z>:=GF(p^3);
    jz:=lift_j0(z,n);
    assert BaseRing(Parent(jz)) eq G;
    assert Eltseq(jz) eq [ Evaluate(x,z) : x in Eltseq(js) ];
    if p eq 5 then
        assert Eltseq(lift_j_int(p,n)) eq Eltseq(js);
    end if;

    // the Edwards and twisted Edwards liftings take long for p=7
    if p eq 5 then
        // Edwards curves: x^2 + y^2 = 1 + d*x^2*y^2
        K<d0>:=RationalFunctionField(GF(p));
        ea,ex,ey:=lift_ed(d0,n);
        jv:=JEdwards(One(Parent(ea)),ea);
        assert jv eq LiftJAt(js,jv);
        assert OnCurve(ex, ey, func< x, y, W | x^2 + y^2 - 1 - Lift(ea,W)*x^2*y^2 >,
                       func< x0, y0 | x0^2 + y0^2 - 1 - d0*x0^2*y0^2 >);

        // twisted Edwards: b0^2*x^2 + y^2 = 1 + a0*x^2*y^2
        ta,tb,tx,ty:=lift_ted(a0,b0,n);
        jv:=JEdwards(tb^2,ta);
        assert jv eq LiftJAt(js,jv);
        TEdRel := func< x0, y0 | b0^2*x0^2 + y0^2 - 1 - a0*x0^2*y0^2 >;
        assert OnCurve(tx, ty, func< x, y, W | Lift(tb,W)^2*x^2 + y^2 - 1
                                             - Lift(ta,W)*x^2*y^2 >, TEdRel);
        assert not OnCurve(tx, ty+1, func< x, y, W | Lift(tb,W)^2*x^2 + y^2 - 1
                                                   - Lift(ta,W)*x^2*y^2 >, TEdRel);

        // minimal degree
        ma,mb,mx,my:=lift_ted(a0,b0,n : minimal:=true);
        assert OnCurve(mx, my, func< x, y, W | Lift(mb,W)^2*x^2 + y^2 - 1
                                             - Lift(ma,W)*x^2*y^2 >, TEdRel);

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
