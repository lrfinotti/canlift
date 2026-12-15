// Time the canonical and minimal degree liftings (lift.m).

load "lift.m";

p:=11;
F<a0,b0>:=RationalFunctionField(GF(p),2);

time va, vb, vx, vy := lift(a0,b0,2);

time wa, wb, wx, wy := lift(a0,b0,2 : minimal:=true);

// the first two coordinates agree
[ Eltseq(va)[1..2], Eltseq(vb)[1..2] ] eq [ Eltseq(wa)[1..2], Eltseq(wb)[1..2] ];
