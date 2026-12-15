// Time the canonical and minimal degree liftings (lift.m).

load "lift.m";

p:=11;
F<a0,b0>:=RationalFunctionField(GF(p),2);

time va, vb, vF, vH := lift(a0,b0,2);

time wa, wb, wF, wH := lift(a0,b0,2 : minimal:=true);

// the first two coordinates agree
[ va[1..2], vb[1..2] ] eq [ wa[1..2], wb[1..2] ];
