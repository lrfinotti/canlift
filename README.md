# Canonical Liftings #

This contains various routines to compute canonical and minimal degree
liftings of elliptic curves (in Weierstrass and in Edwards form), the
elliptic Teichmüller lift, minimal degree liftings, and the lift of
the j-invariant on [MAGMA](https://magma-maths.org/).

**Note:** These routines do not have many checks for consistency
of the input!  So it might output errors or, even worse, garbage, if
the input is not consistent with what is expected it to be.


## Installation ##

These routines need the Witt vector routines from the
[witt](https://github.com/lrfinotti/witt) repository, which is
included here as a git submodule in the `witt` subdirectory.  To get
both at once, clone with:

```
git clone --recurse-submodules https://github.com/lrfinotti/canlift.git
```

If you already cloned without `--recurse-submodules`, run (inside
`canlift`):

```
git submodule update --init
```

To update later, including the submodule:

```
git pull --recurse-submodules
```

The Witt vector routines form a MAGMA package (witt version 2.0.0 or
later), which the files below attach themselves with
`AttachSpec("witt/witt.spec")`.

**Important:** MAGMA resolves `load` and `AttachSpec` paths relative
to the *current directory*, so start MAGMA from the top level
`canlift` directory (or use `ChangeDirectory` to go there) before
loading any of the files below.


## Files ##

* `lift.m`: Contains `lift`, to compute canonical liftings and the
  elliptic Teichmüller lift (up to 3 coordinates) and minimal degree
  liftings (any length) of ordinary elliptic curves
  `y0^2 = x0^3 + a0*x0 + b0`, in characteristic at least 5.

* `lift_j.m`: Contains routines to find the coordinates of the
  j-invariant of the canonical lifting.  It also contains routines to
  compute (non-universal) Weierstrass coefficients of the canonical
  lifting.

* `lift_ed.m`: Contains `lift_ted`, to compute the canonical and
  minimgal lifting of elliptic curves in twisted Edwards form
  `b0^2*x0^2 + y0^2 = 1 + a0*x0^2*y0^2`, and `lift_ed` for Edwards
  curves (`b0 = 1`).

* `canlift_common.m`: Helpers used by the files above.  It attaches
  the witt package (`witt/witt.spec`), with all the Witt vector
  routines.

* `testall.m`: Quick tests (a few seconds).  Run it (from this
  directory) with `magma -b testall.m` after making changes; it should
  print `All tests passed.`  Besides comparing the routines with each
  other, it checks that the j-invariant of each computed canonical
  lifting is the lift of the j-invariant given by `lift_j`.

* `lift_ed_pol.m`, `lift_ed_rat.m`, `lift_ed_red.m`,
  `lift_ed_myred.m`: Experimental variants of `lift_ed.m`, kept for
  comparison (e.g., timings in `run_test.m`).

* `run_test.m`, other `test*.m`: Older tests and benchmarks.  They can
  be ignored.

`lift`, `lift_ted` and `lift_ed` raise an error for curves that are
not ordinary (and `lift` also for canonical liftings longer than 3
coordinates), and `lift_j0` for `j0` in `GF(p^2)`.  All routines
accept the optional arguments `choice`, `pols` and `bintab` to choose
the method for the computations with Witt vectors (see the
[witt](https://github.com/lrfinotti/witt) repository), and `lift`,
`lift_ted` and `lift_ed` also accept `verb:=true` and `timeit:=true`
to print their progress.


## Theory ##

The routines use the methods for computing with Witt vectors developed
in [Computations with Witt Vectors and the Greenberg
Transform][comp].  (See the [witt](https://github.com/lrfinotti/witt)
repository for those routines.)

The algorithm to compute the canonical lifting is described in
[Degrees of the Elliptic Teichmuller Lift][canlift], and the one to
compute minimal degree liftings is described in [Minimal Degree
Liftings of Hyperelliptic Curves][minlift].

For the liftings of the j-invariant, see [Coordinates of the
j-Invariant of the Canonical Lifting][jinv].

For the Weierstrass coefficients using the lift of the j-invariant,
see [Weierstrass Coefficients of the Canonical Lifting][wcoef].

For canonical liftings of Edwards curves, see [Canonical Liftings of
Edwards Curves][caned] and [Minimal Degree Liftings of Edwards Curves][mined].

[comp]: http://luisfinotti.org/math/papers/witt.pdf

[canlift]: http://luisfinotti.org/math/papers/degs.pdf

[minlift]: http://luisfinotti.org/math/papers/mindeg.pdf

[jinv]: http://luisfinotti.org/math/papers/jn.pdf

[wcoef]: http://luisfinotti.org/math/papers/wcoef.pdf

[caned]: http://luisfinotti.org/math/papers/liam1.pdf

[mined]: http://luisfinotti.org/math/papers/liam2.pdf


## Usage ##

### Canonical and Minimal Degree Liftings


The file `lift.m` has routines to compute the canonical and minimal
degree liftings of ordinary elliptic curves, along with their
corresponding lifting of points: the elliptic Teichmüller and minimal
degree respectively.  The curves are given by their Weierstrass
coefficients.

The canonical liftings can be computed up to length 3, while minimal
degree liftings can have any length.

The output is four vectors, say, `va`, `vb`, `vF`, and `vH`.  `va` and
`vb` are the Weierstrass coefficients of the canonical lifting, while
the Teichmüller/minimal degree lift is given by `(vF, y0*vH)`.  (See
[Weierstrass Coefficients of the Canonical Lifting][wcoef] for more
information, including the description of the algorithm.)

[wcoef]: http://luisfinotti.org/math/papers/wcoef.pdf

For example, to find some generic formulas for the canonical lifting
of `y0^2 = x0^3 + a0*x0 + b0` in characteristic 5 for length 2:
```
> load 'lift.m';
Loading "lift.m"
Loading "canlift_common.m"

> p:=5; F<a0,b0>:=RationalFunctionField(GF(p),2);
> lift(a0,b0,1);
[
    a0,
    (a0^3*b0^2 + b0^4)/a0
]
[
    b0,
    4*a0^6*b0 + a0^3*b0^3 + b0^5
]
[
    x0,
    4/a0*x0^7 + 4*b0/a0*x0^4 + a0*x0^3 + 3*b0*x0^2 + 3*b0^2/a0*x0 + a0*b0
]
[
    1,
    1/a0*x0^8 + 2*x0^6 + 3*b0/a0*x0^5 + 2*a0*x0^4 + 3*b0*x0^3 + a0^2*x0^2 + 3*a0*b0*x0 + 3*a0^3 + 3*b0^2
]
>
```

For minimal degree, we set the optional argument `minimal:=true`.
```
> lift(a0,b0,2 : minimal:=true);
[
    a0,
    (a0^3*b0^2 + b0^4)/a0,
    (4*a0^36 + a0^33*b0^2 + a0^30*b0^4 + 3*a0^27*b0^6 + 2*a0^24*b0^8 + a0^18*b0^12 + 4*a0^12*b0^16 + 3*a0^9*b0^18 + 4*a0^6*b0^20 +
        4*a0^3*b0^22 + 4*b0^24)/a0^11
]
[
    b0,
    4*a0^6*b0 + a0^3*b0^3 + b0^5,
    a0^36*b0 + 4*a0^33*b0^3 + 3*a0^27*b0^7 + 4*a0^21*b0^11 + 4*a0^15*b0^15 + a0^12*b0^17 + 3*a0^6*b0^21 + 4*b0^25
]
[
    x0,
    4/a0*x0^7 + 4*b0/a0*x0^4 + a0*x0^3 + 3*b0*x0^2 + 3*b0^2/a0*x0 + a0*b0,
    2/a0^6*x0^37 + (a0^3*b0^2 + b0^4)/a0^11*x0^35 + 2*b0/a0^6*x0^34 + 3/a0^4*x0^33 + (4*a0^3 + 4*b0^2)/a0^6*x0^31 +
        3*b0^5/a0^10*x0^30 + 4*b0^2/a0^5*x0^29 + (a0^3 + 3*b0^2)/a0^4*x0^27 + 2*b0/a0^2*x0^26 + (4*a0^3*b0 + 3*b0^3)/a0^4*x0^24 +
        (4*a0^6 + 3*a0^3*b0^2 + b0^4)/a0^5*x0^23 + (2*a0^3*b0^3 + 4*b0^5)/a0^6*x0^22 + (a0^3*b0^2 + b0^4)/a0^4*x0^21 + (2*a0^12*b0 +
        4*a0^9*b0^3 + a0^3*b0^7 + b0^9)/a0^11*x0^20 + (a0^9 + 3*a0^6*b0^2 + 4*b0^6)/a0^6*x0^19 + (2*a0^6*b0 + a0^3*b0^3 +
        4*b0^5)/a0^4*x0^18 + (2*a0^6 + a0^3*b0^2 + b0^4)/a0^2*x0^17 + (3*a0^6*b0^3 + 4*a0^3*b0^5 + 3*b0^7)/a0^6*x0^16 + (2*a0^15 +
        4*a0^12*b0^2 + 3*a0^6*b0^6 + 4*b0^10)/a0^10*x0^15 + (4*a0^6*b0 + 2*b0^5)/a0^2*x0^14 + (3*a0^9 + 4*a0^6*b0^2 + 3*a0^3*b0^4 +
        2*b0^6)/a0^3*x0^13 + (3*a0^9*b0 + 2*a0^6*b0^3 + a0^3*b0^5 + 2*b0^7)/a0^4*x0^12 + (2*a0^9*b0^2 + 3*a0^6*b0^4 + 4*a0^3*b0^6 +
        2*b0^8)/a0^5*x0^11 + (2*a0^6*b0^3 + 3*a0^3*b0^5 + 3*b0^7)/a0^3*x0^10 + (3*a0^9*b0^2 + 2*a0^6*b0^4 + 4*a0^3*b0^6 +
        4*b0^8)/a0^4*x0^9 + (2*a0^9*b0^3 + 2*a0^6*b0^5 + 4*a0^3*b0^7 + b0^9)/a0^5*x0^8 + (3*a0^9*b0^4 + 3*a0^6*b0^6 + a0^3*b0^8 +
        2*b0^10)/a0^6*x0^7 + (3*a0^9*b0^3 + 3*a0^3*b0^7 + 2*b0^9)/a0^4*x0^6 + (4*a0^21 + 3*a0^15*b0^4 + a0^12*b0^6 + 2*a0^9*b0^8 +
        2*a0^3*b0^12 + 2*b0^14)/a0^11*x0^5 + (a0^9*b0^5 + 3*a0^6*b0^7 + 4*a0^3*b0^9 + 2*b0^11)/a0^6*x0^4 + (4*a0^9*b0^4 + 4*a0^6*b0^6
        + a0^3*b0^8 + 3*b0^10)/a0^4*x0^3 + (2*a0^9*b0^5 + 2*a0^6*b0^7 + 4*b0^11)/a0^5*x0^2 + (2*a0^9*b0^6 + 4*b0^12)/a0^6*x0 +
        (4*a0^21*b0 + a0^18*b0^3 + 4*a0^15*b0^5 + a0^12*b0^7 + a0^9*b0^9 + 3*a0^6*b0^11 + b0^15)/a0^10
]
[
    1,
    1/a0*x0^8 + 2*x0^6 + 3*b0/a0*x0^5 + 2*a0*x0^4 + 3*b0*x0^3 + a0^2*x0^2 + 3*a0*b0*x0 + 3*a0^3 + 3*b0^2,
    1/a0^10*x0^56 + 2/a0^9*x0^54 + 2*b0/a0^10*x0^53 + 1/a0^8*x0^52 + 2*b0/a0^9*x0^51 + b0^2/a0^10*x0^50 + 3/a0^6*x0^48 + (4*a0^3*b0^2
        + 4*b0^4)/a0^11*x0^46 + 4*b0/a0^6*x0^45 + (3*a0^6 + 3*a0^3*b0^2 + 3*b0^4)/a0^10*x0^44 + (3*a0^3*b0^3 + 3*b0^5)/a0^11*x0^43 +
        (2*a0^6 + 4*a0^3*b0^2 + 4*b0^4)/a0^9*x0^42 + (3*a0^6*b0 + 3*a0^3*b0^3 + 4*b0^5)/a0^10*x0^41 + (a0^9 + 3*a0^6*b0^2 +
        4*a0^3*b0^4 + 4*b0^6)/a0^11*x0^40 + (2*a0^6*b0 + 2*b0^5)/a0^9*x0^39 + (2*a0^9 + a0^6*b0^2 + 2*b0^6)/a0^10*x0^38 + (2*a0^6*b0
        + 4*a0^3*b0^3 + b0^5)/a0^8*x0^37 + (4*a0^9 + a0^6*b0^2 + 4*a0^3*b0^4 + 2*b0^6)/a0^9*x0^36 + (4*a0^6*b0^3 + b0^7)/a0^10*x0^35
        + (3*a0^6 + 3*b0^4)/a0^5*x0^34 + (3*a0^6*b0 + 4*a0^3*b0^3 + 3*b0^5)/a0^6*x0^33 + (a0^6 + 2*b0^4)/a0^4*x0^32 + (4*a0^12*b0 +
        a0^9*b0^3 + 3*a0^6*b0^5 + 2*a0^3*b0^7 + 2*b0^9)/a0^11*x0^31 + (4*a0^9 + 4*a0^6*b0^2 + 4*b0^6)/a0^6*x0^30 + (2*a0^12*b0 +
        2*a0^9*b0^3 + 3*a0^6*b0^5 + 4*a0^3*b0^7 + 4*b0^9)/a0^10*x0^29 + (2*a0^12*b0^2 + a0^9*b0^4 + 4*a0^6*b0^6 + 4*a0^3*b0^8 +
        4*b0^10)/a0^11*x0^28 + (4*a0^12*b0 + a0^9*b0^3 + 4*a0^6*b0^5 + 2*a0^3*b0^7 + 2*b0^9)/a0^9*x0^27 + (2*a0^15 + 2*a0^12*b0^2 +
        4*a0^3*b0^8 + 4*b0^10)/a0^10*x0^26 + (4*a0^15*b0 + a0^12*b0^3 + 2*a0^9*b0^5 + 2*a0^6*b0^7 + 2*a0^3*b0^9 +
        2*b0^11)/a0^11*x0^25 + (4*a0^3*b0^2 + 2*b0^4)*x0^24 + (4*a0^9*b0 + 3*a0^6*b0^3 + 2*b0^7)/a0^4*x0^23 + (a0^9 + 3*a0^6*b0^2 +
        4*a0^3*b0^4 + 2*b0^6)/a0^2*x0^22 + (3*a0^9*b0 + 3*a0^3*b0^5 + b0^7)/a0^3*x0^21 + (a0^9*b0^2 + 4*a0^3*b0^6 +
        2*b0^8)/a0^4*x0^20 + (4*a0^7*b0 + a0^4*b0^3 + a0*b0^5)*x0^19 + (3*a0^6*b0^2 + 3*a0^3*b0^4 + 3*b0^6)*x0^18 + (3*a0^9*b0 +
        4*a0^6*b0^3 + a0^3*b0^5 + 3*b0^7)/a0*x0^17 + (4*a0^15 + 3*a0^12*b0^2 + a0^6*b0^6 + 2*b0^10)/a0^5*x0^16 + (a0^12*b0 +
        2*a0^9*b0^3 + 4*a0^6*b0^5 + 2*a0^3*b0^7 + 4*b0^9)/a0^3*x0^15 + (2*a0^15 + a0^9*b0^4 + 2*a0^3*b0^8 + 4*b0^10)/a0^4*x0^14 +
        (3*a0^12*b0^3 + 3*a0^9*b0^5 + a0^6*b0^7 + a0^3*b0^9 + 4*b0^11)/a0^5*x0^13 + (3*a0^15 + 4*a0^9*b0^4 + 2*a0^6*b0^6 +
        2*a0^3*b0^8 + 2*b0^10)/a0^3*x0^12 + (3*a0^21*b0 + 2*a0^18*b0^3 + 4*a0^15*b0^5 + a0^12*b0^7 + a0^9*b0^9 + 4*a0^6*b0^11 +
        4*b0^15)/a0^10*x0^11 + (a0^18 + 3*a0^15*b0^2 + 3*a0^9*b0^6 + 2*a0^6*b0^8 + 4*a0^3*b0^10 + 2*b0^12)/a0^5*x0^10 + (a0^21*b0 +
        4*a0^18*b0^3 + a0^15*b0^5 + 4*a0^12*b0^7 + 4*a0^9*b0^9 + 3*b0^15)/a0^9*x0^9 + (4*a0^24 + a0^21*b0^2 + 2*a0^18*b0^4 +
        2*a0^15*b0^6 + 4*a0^12*b0^8 + a0^9*b0^10 + 3*b0^16)/a0^10*x0^8 + (a0^21*b0 + a0^18*b0^3 + 4*a0^15*b0^5 + 3*a0^12*b0^7 +
        2*a0^9*b0^9 + 4*b0^15)/a0^8*x0^7 + (3*a0^24 + 2*a0^21*b0^2 + 3*a0^18*b0^4 + 4*a0^15*b0^6 + 4*a0^12*b0^8 + 2*a0^9*b0^10 +
        3*b0^16)/a0^9*x0^6 + (2*a0^24*b0 + 2*a0^21*b0^3 + a0^18*b0^5 + 2*a0^15*b0^7 + 2*a0^9*b0^11 + 4*b0^17)/a0^10*x0^5 +
        (a0^13*b0^2 + 4*a0^4*b0^8 + 2*a0*b0^10)*x0^4 + (4*a0^15*b0 + 3*a0^12*b0^3 + 4*a0^6*b0^7 + 2*a0^3*b0^9 + 4*b0^11)*x0^3 +
        (3*a0^17 + 4*a0^14*b0^2 + 4*a0^11*b0^4 + a0^8*b0^6 + 4*a0^5*b0^8 + a0^2*b0^10)*x0^2 + (4*a0^16*b0 + 4*a0^13*b0^3 +
        4*a0^10*b0^5 + 4*a0^7*b0^7 + 3*a0^4*b0^9 + 4*a0*b0^11)*x0 + 4*a0^18 + 4*a0^15*b0^2 + a0^12*b0^4 + 3*a0^9*b0^6 + a0^6*b0^8 +
        2*b0^12
]
```
(Note that for length 2 the minimal and canonical liftings coincide.)

If also allows us to pass the eta polynomials to be used in the
computations using the optional argument `pols` as with the functions
above.

For minimal degree liftings, we can get higher lengths:
```
> epols:=etapols(5,3);

> lift(GF(5)!1,GF(5)!2,3 : minimal:=true, pols:=epols);
[ 1, 0, 4, 0 ]
[ 2, 3, 3, 0 ]
[
    x0,
    4*x0^7 + 3*x0^4 + x0^3 + x0^2 + 2*x0 + 2,
    2*x0^37 + 4*x0^34 + 3*x0^33 + x0^30 + x0^29 + 3*x0^27 + 4*x0^26 + 2*x0^24 + 2*x0^23 + 4*x0^22 + x0^20 + 4*x0^19 + 2*x0^17 + x0^16
        + x0^15 + 2*x0^14 + 4*x0^11 + x0^10 + 4*x0^9 + 4*x0^8 + 4*x0^7 + 2*x0^6 + 3*x0^5 + 3*x0^3 + 2*x0^2 + 2*x0 + 1,
    x0^187 + 3*x0^185 + 2*x0^184 + 4*x0^183 + 3*x0^180 + 4*x0^179 + 2*x0^177 + 3*x0^176 + x0^175 + 2*x0^174 + 4*x0^173 + 3*x0^172 +
        4*x0^171 + 3*x0^170 + 2*x0^169 + 3*x0^167 + x0^166 + 2*x0^165 + 2*x0^164 + 3*x0^163 + 2*x0^162 + x0^161 + 3*x0^159 + x0^158 +
        2*x0^156 + 3*x0^155 + 2*x0^154 + 2*x0^153 + 2*x0^152 + 3*x0^149 + 4*x0^147 + 3*x0^143 + x0^142 + 2*x0^141 + 4*x0^139 +
        4*x0^137 + x0^136 + 3*x0^134 + 2*x0^133 + 3*x0^132 + 4*x0^131 + 2*x0^130 + 4*x0^129 + 2*x0^128 + 2*x0^126 + 2*x0^123 +
        4*x0^122 + 4*x0^121 + x0^119 + x0^118 + 4*x0^117 + 4*x0^116 + 3*x0^115 + 3*x0^113 + 2*x0^112 + 3*x0^111 + 3*x0^110 + 3*x0^109
        + x0^108 + 2*x0^106 + 3*x0^105 + 3*x0^104 + 2*x0^103 + 4*x0^102 + 3*x0^101 + 3*x0^100 + 2*x0^99 + x0^98 + 3*x0^97 + 2*x0^96 +
        3*x0^95 + 4*x0^94 + 3*x0^93 + 3*x0^92 + x0^91 + 3*x0^90 + x0^88 + 3*x0^87 + 4*x0^85 + x0^84 + x0^83 + x0^81 + x0^80 + 2*x0^79
        + 3*x0^78 + 4*x0^77 + x0^76 + 3*x0^74 + x0^73 + 2*x0^72 + 3*x0^71 + x0^69 + 2*x0^68 + x0^67 + x0^65 + 3*x0^64 + 4*x0^63 +
        x0^62 + 4*x0^61 + 4*x0^60 + 3*x0^59 + x0^58 + 3*x0^57 + 2*x0^56 + x0^55 + 4*x0^54 + x0^53 + 3*x0^52 + 4*x0^51 + 4*x0^50 +
        3*x0^49 + x0^48 + 2*x0^47 + 4*x0^46 + x0^45 + 3*x0^43 + 3*x0^42 + 4*x0^41 + x0^39 + 4*x0^38 + x0^37 + 2*x0^36 + 4*x0^35 +
        3*x0^33 + 4*x0^31 + x0^30 + 3*x0^28 + 4*x0^27 + 2*x0^26 + 4*x0^24 + 2*x0^23 + 3*x0^22 + 2*x0^21 + 2*x0^20 + x0^19 + 2*x0^18 +
        4*x0^16 + 4*x0^14 + 3*x0^13 + 2*x0^11 + 3*x0^9 + 4*x0^7 + 2*x0^5 + 4*x0^2 + 4*x0 + 3
]
[
    1,
    x0^8 + 2*x0^6 + x0^5 + 2*x0^4 + x0^3 + x0^2 + x0,
    x0^56 + 2*x0^54 + 4*x0^53 + x0^52 + 4*x0^51 + 4*x0^50 + 3*x0^48 + 3*x0^45 + 3*x0^44 + 2*x0^42 + 3*x0^41 + 3*x0^40 + 3*x0^39 +
        4*x0^38 + 3*x0^37 + x0^34 + 4*x0^33 + 3*x0^32 + 2*x0^31 + x0^30 + x0^29 + 4*x0^27 + x0^25 + 3*x0^24 + 3*x0^23 + 2*x0^20 +
        3*x0^19 + 2*x0^18 + 4*x0^17 + 3*x0^16 + x0^14 + 2*x0^13 + 4*x0^11 + 4*x0^8 + 3*x0^7 + 2*x0^5 + x0^4 + 3*x0 + 1,
    x0^336 + 2*x0^334 + 4*x0^333 + x0^332 + 4*x0^331 + 4*x0^330 + 2*x0^326 + 4*x0^324 + 3*x0^323 + 2*x0^322 + 2*x0^321 + 3*x0^320 +
        3*x0^319 + x0^318 + 4*x0^317 + 2*x0^316 + x0^315 + 2*x0^314 + 4*x0^313 + x0^312 + 3*x0^311 + 4*x0^310 + 3*x0^309 + x0^308 +
        4*x0^307 + x0^305 + 3*x0^304 + x0^303 + 4*x0^302 + x0^301 + x0^300 + x0^296 + 2*x0^294 + 4*x0^293 + x0^292 + 4*x0^291 +
        4*x0^290 + 2*x0^286 + 4*x0^284 + 3*x0^283 + 2*x0^282 + 4*x0^281 + 3*x0^280 + 2*x0^279 + x0^278 + x0^277 + x0^276 + x0^275 +
        x0^274 + 3*x0^273 + x0^271 + 2*x0^270 + 4*x0^269 + 4*x0^267 + 4*x0^265 + 4*x0^263 + 4*x0^262 + 3*x0^261 + x0^260 + 4*x0^259 +
        3*x0^258 + x0^257 + 3*x0^255 + 2*x0^254 + 4*x0^253 + x0^252 + 2*x0^251 + x0^250 + 3*x0^249 + 3*x0^248 + x0^247 + 4*x0^246 +
        x0^245 + 3*x0^244 + x0^242 + 4*x0^241 + x0^240 + x0^239 + 4*x0^238 + x0^237 + 4*x0^236 + 2*x0^234 + 3*x0^233 + 4*x0^229 +
        2*x0^228 + 4*x0^227 + x0^226 + 4*x0^224 + 2*x0^223 + 3*x0^222 + 2*x0^221 + x0^220 + x0^219 + x0^217 + x0^216 + 3*x0^215 +
        x0^214 + x0^213 + 3*x0^212 + 3*x0^211 + 4*x0^210 + 4*x0^208 + 3*x0^207 + 4*x0^206 + 3*x0^205 + 3*x0^204 + 4*x0^203 + 4*x0^202
        + 2*x0^201 + 2*x0^199 + 2*x0^198 + x0^196 + 4*x0^195 + x0^194 + 3*x0^193 + 4*x0^192 + 3*x0^191 + 4*x0^190 + x0^188 + 4*x0^187
        + 4*x0^186 + 2*x0^185 + 3*x0^184 + 2*x0^182 + 4*x0^181 + 2*x0^180 + x0^178 + 2*x0^177 + 4*x0^176 + x0^175 + 3*x0^174 +
        4*x0^173 + 2*x0^172 + 3*x0^170 + 3*x0^169 + 4*x0^168 + x0^166 + 2*x0^165 + 3*x0^164 + x0^163 + 3*x0^162 + 4*x0^161 + 2*x0^159
        + x0^158 + x0^157 + 2*x0^156 + 2*x0^154 + 4*x0^152 + 2*x0^151 + 4*x0^150 + x0^149 + 4*x0^148 + 3*x0^146 + x0^145 + 3*x0^144 +
        x0^142 + 2*x0^141 + 3*x0^140 + 4*x0^139 + 2*x0^138 + 2*x0^137 + 4*x0^136 + 4*x0^135 + x0^134 + 3*x0^133 + x0^131 + x0^129 +
        x0^128 + 2*x0^126 + x0^125 + x0^124 + 2*x0^123 + 4*x0^122 + 2*x0^121 + 3*x0^120 + 3*x0^119 + 3*x0^118 + x0^117 + 3*x0^116 +
        2*x0^114 + 4*x0^113 + 3*x0^111 + 3*x0^110 + 3*x0^109 + 4*x0^108 + x0^107 + 4*x0^106 + 2*x0^104 + 3*x0^103 + x0^101 + 3*x0^100
        + 4*x0^99 + 3*x0^98 + 4*x0^97 + 4*x0^95 + 3*x0^94 + 2*x0^93 + 2*x0^92 + 2*x0^91 + 3*x0^90 + 4*x0^89 + 4*x0^88 + x0^87 + x0^86
        + 3*x0^85 + 2*x0^84 + x0^82 + 4*x0^81 + 2*x0^80 + 3*x0^78 + 4*x0^75 + 3*x0^74 + x0^73 + 4*x0^72 + 2*x0^70 + x0^69 + 4*x0^68 +
        3*x0^66 + 3*x0^64 + 2*x0^63 + 3*x0^62 + x0^61 + x0^59 + 4*x0^58 + 4*x0^57 + x0^56 + 3*x0^55 + x0^54 + x0^53 + 3*x0^52 +
        3*x0^51 + 2*x0^50 + 3*x0^49 + 4*x0^48 + 2*x0^47 + 4*x0^46 + x0^44 + 4*x0^43 + x0^42 + 3*x0^40 + 2*x0^39 + 3*x0^38 + x0^37 +
        3*x0^36 + 3*x0^35 + 3*x0^34 + x0^33 + 4*x0^32 + 3*x0^31 + 4*x0^29 + 4*x0^28 + x0^27 + x0^26 + 4*x0^24 + 2*x0^22 + 4*x0^19 +
        x0^18 + 4*x0^17 + 2*x0^16 + 2*x0^14 + 3*x0^13 + 4*x0^11 + 4*x0^10 + 3*x0^9 + 4*x0^8 + 2*x0^7 + x0^5 + x0^3 + 4*x0^2 + 4*x0
]
```

### Canonical and Minimal Degree Liftings of Edwards Curves

The file `lift_ed.m` has routines to compute the canonical and minimal
degree liftings of ordinary elliptic curves in Edwards form (see
[Canonical Liftings of Edwards Curves][caned] and [Minimal Degree
Liftings of Edwards Curves][mined]):

* `lift_ed(a0, n)` lifts the Edwards curve
  `x0^2 + y0^2 = 1 + a0*x0^2*y0^2` to length `n+1`.  It returns three
  vectors `va`, `vx` and `vy`: the lifting is
  `x^2 + y^2 = 1 + va*x^2*y^2`, and the lifting of points is
  `(x0, y0) -> (vx, vy)`, where the coordinates of `vx` are
  polynomials in `x0` only, and those of `vy` are polynomials in `y0`
  only.

* `lift_ted(a0, b0, n)` does the same for the twisted Edwards curve
  `b0^2*x0^2 + y0^2 = 1 + a0*x0^2*y0^2`.  It returns four vectors
  `va`, `vb`, `vx` and `vy`, where `vb = (b0, 0, 0, ...)`.

As with `lift`, we get the minimal degree liftings with the optional
argument `minimal:=true`, and we can choose the method for the Witt
vector computations with `choice`, `pols` and `bintab`.  (Also,
`verb:=true` prints the progress, and `timeit:=true` the time for
each step.)

For example, the canonical lifting of length 2 of the Edwards curve in
characteristic 5:
```
> load 'lift_ed.m';
Loading "lift_ed.m"
Loading "canlift_common.m"

> p:=5; F<a0>:=RationalFunctionField(GF(p));
> va, vx, vy := lift_ed(a0, 1);
> va;
[
    a0,
    (2*a0^7 + 3*a0^5)/(a0^2 + 4*a0 + 1)
]
> vx;
[
    x0,
    4*a0^2/(a0^2 + 4*a0 + 1)*x0^9 + (4*a0^2 + 4*a0)/(a0^2 + 4*a0 + 1)*x0^7 +
        (2*a0^2 + 3)/(a0^2 + 4*a0 + 1)*x0^5 + (a0 + 1)/(a0^2 + 4*a0 + 1)*x0^3 +
        1/(a0^2 + 4*a0 + 1)*x0
]
> vy;
[
    y0,
    4*a0^2/(a0^2 + 4*a0 + 1)*y0^9 + (4*a0^2 + 4*a0)/(a0^2 + 4*a0 + 1)*y0^7 +
        (2*a0^2 + 3)/(a0^2 + 4*a0 + 1)*y0^5 + (a0 + 1)/(a0^2 + 4*a0 + 1)*y0^3 +
        1/(a0^2 + 4*a0 + 1)*y0
]
```

For length 3, the canonical and minimal degree liftings give the same
curve, but the minimal degree lifting of points has smaller degree:
```
> va, vx, vy := lift_ed(a0, 2);
> vam, vxm, vym := lift_ed(a0, 2 : minimal:=true);
> va eq vam;
true
> [ Degree(f) : f in vx ];
[ 1, 9, 65 ]
> [ Degree(f) : f in vxm ];
[ 1, 9, 49 ]
```

For twisted Edwards curves:
```
> K<a0,b0>:=RationalFunctionField(GF(p),2);
> va, vb, vx, vy := lift_ted(a0, b0, 1);
> va;
[
    a0,
    (2*a0^7 + 3*a0^5*b0^4)/(a0^2 + 4*a0*b0^2 + b0^4)
]
> vb;
[
    b0,
    0
]
> vx;
[
    x0,
    4*a0^2*b0^4/(a0^2 + 4*a0*b0^2 + b0^4)*x0^9 + (4*a0^2*b0^2 + 4*a0*b0^4)/(a0^2
        + 4*a0*b0^2 + b0^4)*x0^7 + (2*a0^2 + 3*b0^4)/(a0^2 + 4*a0*b0^2 +
        b0^4)*x0^5 + (a0 + b0^2)/(a0^2 + 4*a0*b0^2 + b0^4)*x0^3 + 1/(a0^2 +
        4*a0*b0^2 + b0^4)*x0
]
> vy;
[
    y0,
    4*a0^2/(a0^2 + 4*a0*b0^2 + b0^4)*y0^9 + (4*a0^2 + 4*a0*b0^2)/(a0^2 +
        4*a0*b0^2 + b0^4)*y0^7 + (2*a0^2 + 3*b0^4)/(a0^2 + 4*a0*b0^2 +
        b0^4)*y0^5 + (a0*b0^2 + b0^4)/(a0^2 + 4*a0*b0^2 + b0^4)*y0^3 +
        b0^4/(a0^2 + 4*a0*b0^2 + b0^4)*y0
]
```

We can also lift curves over finite fields, which is much faster:
```
> F<w> := GF(7^2);
> va, vb, vx, vy := lift_ted(w, F!2, 2);
> va;
[ w, w^42, w^14 ]
> vb;
[ 2, 0, 0 ]
> vx[2];
w^7*x0^13 + x0^11 + w^34*x0^9 + w^27*x0^7 + w^25*x0^5 + w^6*x0^3 + w^28*x0
> [ Degree(f) : f in vx ];
[ 1, 13, 133 ]
```

The curve must be ordinary:
```
> lift_ted(F!2, F!1, 2);
Runtime error: The curve is not ordinary.
```

### Lifting the j-Invariant

The file `lift_j.m` has routines to compute the formulas for the
j-invariant of the canonical lifting as described in [Coordinates of the
j-Invariant of the Canonical Lifting][jinv].

To find the formulas in characteristic 5 for length 4:
```
> lift_j(5,3);
[
    j0,
    j0^4 + 3*j0^3,
    j0^24 + 3*j0^23 + j0^20 + j0^19 + 4*j0^18 + j0^17 + 4*j0^16 + 4*j0^15 + 4*j0^14 + 2*j0^13 + 2*j0^10 + 3*j0^5,
    (j0^149 + 3*j0^148 + j0^145 + j0^144 + 4*j0^143 + j0^142 + 3*j0^141 + 3*j0^140 + 4*j0^139 + j0^138 + 2*j0^137 + 4*j0^136 + j0^135
        + 2*j0^134 + j0^133 + j0^132 + 4*j0^130 + j0^129 + 4*j0^128 + 3*j0^126 + 3*j0^125 + 2*j0^123 + 2*j0^122 + j0^120 + 3*j0^119 +
        3*j0^118 + 4*j0^117 + j0^116 + 3*j0^114 + 2*j0^113 + 2*j0^112 + 3*j0^111 + j0^110 + 4*j0^109 + 3*j0^107 + 2*j0^106 + 4*j0^104
        + 4*j0^103 + 3*j0^102 + 4*j0^100 + 4*j0^99 + 3*j0^98 + j0^97 + j0^95 + 2*j0^94 + 2*j0^93 + 3*j0^92 + 4*j0^91 + 4*j0^90 +
        3*j0^89 + 2*j0^88 + 2*j0^87 + j0^85 + 3*j0^84 + 2*j0^83 + 3*j0^82 + 3*j0^80 + 2*j0^79 + j0^78 + 3*j0^77 + j0^76 + 3*j0^75 +
        2*j0^73 + j0^72 + 3*j0^70 + 2*j0^69 + 3*j0^68 + 3*j0^65 + 4*j0^63 + 4*j0^62 + j0^61 + j0^59 + 3*j0^58 + 3*j0^55 + 4*j0^50 +
        3*j0^45 + 4*j0^40 + j0^25 + 1)/j0^25
]
```

As it uses `GT`, you can again make a choice of method used with the
optional argument `choice` and pass along eta polynomials with `pols`
and binomials with `bintab`.
```
> bt:=BinTab(2,5);
> lift_j(2,5 : choice:=2, bintab:=bt);
[
    j0,
    0,
    0,
    0,
    j0^8,
    j0^24 + j0^16
]
```

One can also compute the j-invariant of the canonical lifting of
curves over finite fields, instead of the general the formulas above,
using `lift_j0`.  In this case, note it is necessary that the
j-invariant given, say `j0`, is not in `GF(p^2)`.  (In particular,
this guarantees that the elliptic curve is not supersingular!)

```
> p:=7; d:=5; F<a>:=GF(p^d);
> j0 := Random(F);
> (j0^(p^2) - j0) eq F!0;
false

> lift_j0(j0,4);
[ a^4843, a^1676, a^6953, a^597, a^9271 ]
```


Using information from [Coordinates of the j-Invariant of the
Canonical Lifting][jinv], we can also compute the formulas by
interpolation (using `lift_j0` sufficiently many times) with
`lift_j_int`.  This is generally much slower than `lift_j`, but it
uses *a lot* less memory.  Also, note that `lift_j_int` is only
implemented for characteristic 5 or more, which `lift_j` works for any
characteristic.
```
> lift_j_int(5,3);
[
    j0,
    j0^4 + 3*j0^3,
    j0^24 + 3*j0^23 + j0^20 + j0^19 + 4*j0^18 + j0^17 + 4*j0^16 + 4*j0^15 + 4*j0^14 + 2*j0^13 + 2*j0^10 + 3*j0^5,
    (j0^149 + 3*j0^148 + j0^145 + j0^144 + 4*j0^143 + j0^142 + 3*j0^141 + 3*j0^140 + 4*j0^139 + j0^138 + 2*j0^137 + 4*j0^136 + j0^135
        + 2*j0^134 + j0^133 + j0^132 + 4*j0^130 + j0^129 + 4*j0^128 + 3*j0^126 + 3*j0^125 + 2*j0^123 + 2*j0^122 + j0^120 + 3*j0^119 +
        3*j0^118 + 4*j0^117 + j0^116 + 3*j0^114 + 2*j0^113 + 2*j0^112 + 3*j0^111 + j0^110 + 4*j0^109 + 3*j0^107 + 2*j0^106 + 4*j0^104
        + 4*j0^103 + 3*j0^102 + 4*j0^100 + 4*j0^99 + 3*j0^98 + j0^97 + j0^95 + 2*j0^94 + 2*j0^93 + 3*j0^92 + 4*j0^91 + 4*j0^90 +
        3*j0^89 + 2*j0^88 + 2*j0^87 + j0^85 + 3*j0^84 + 2*j0^83 + 3*j0^82 + 3*j0^80 + 2*j0^79 + j0^78 + 3*j0^77 + j0^76 + 3*j0^75 +
        2*j0^73 + j0^72 + 3*j0^70 + 2*j0^69 + 3*j0^68 + 3*j0^65 + 4*j0^63 + 4*j0^62 + j0^61 + j0^59 + 3*j0^58 + 3*j0^55 + 4*j0^50 +
        3*j0^45 + 4*j0^40 + j0^25 + 1)/j0^25
]
```

Finally, the file `lift_j.m` also provides the function `jweier` which
gives formulas for the Weierstrass coefficients of the canonical
lifting of the curve `y0^2 = x0^3 + a0*x0 + b0` in terms of `a0` and
`b0`.  These are *not* universal (as defined in [Weierstrass
Coefficients of the Canonical Lifting][wcoef]), as it might contain
extra powers of `a0` and `b0` in the denominator.  (See also
[Denominators of the Weierstrass Coefficients of the Canonical
Lifting][delong] for more details.)

[delong]: http://luisfinotti.org/math/papers/delong.pdf

To use just give the prime and the index:
```
> jweier(5,2);
[
    [
        a0,
        (2*a0^12 + 3*a0^9*b0^2 + 3*a0^6*b0^4 + 3*a0^3*b0^6 + 3*b0^8)/(a0*b0^4),
        (3*a0^120 + 4*a0^105*b0^10 + 3*a0^96*b0^16 + 2*a0^93*b0^18 + a0^90*b0^20 + 4*a0^87*b0^22 + 4*a0^81*b0^26 + 4*a0^78*b0^28 + a0^75*b0^30 +
            4*a0^72*b0^32 + 3*a0^66*b0^36 + 4*a0^63*b0^38 + 4*a0^60*b0^40 + 4*a0^57*b0^42 + 2*a0^54*b0^44 + a0^51*b0^46 + 2*a0^45*b0^50 + 4*a0^36*b0^56
            + 4*a0^33*b0^58 + a0^30*b0^60 + 2*a0^27*b0^62 + 2*a0^24*b0^64 + a0^15*b0^70 + 3*b0^80)/(a0^35*b0^40)
    ],
    [
        b0,
        (2*a0^12*b0 + 3*a0^9*b0^3 + 3*a0^6*b0^5 + 3*a0^3*b0^7 + 3*b0^9)/a0^6,
        (3*a0^120 + 4*a0^105*b0^10 + 3*a0^96*b0^16 + 2*a0^93*b0^18 + a0^90*b0^20 + 4*a0^87*b0^22 + 4*a0^81*b0^26 + 4*a0^78*b0^28 + a0^75*b0^30 +
            4*a0^72*b0^32 + 3*a0^66*b0^36 + 4*a0^63*b0^38 + 4*a0^60*b0^40 + 4*a0^57*b0^42 + 2*a0^54*b0^44 + a0^51*b0^46 + 2*a0^45*b0^50 + 4*a0^36*b0^56
            + 4*a0^33*b0^58 + a0^30*b0^60 + 2*a0^27*b0^62 + 2*a0^24*b0^64 + a0^15*b0^70 + 3*b0^80)/(a0^60*b0^15)
    ]
]
```


## Use of Claude ##

* Last commit without Claude: `d193036` (2026-12-15), "Updates,
  before claude fix."  (This is the copy, in this repository, of
  commit `32aef0f` of [witt](https://github.com/lrfinotti/witt),
  from which this repository was split.)
* First commit with Claude (Claude Code, model Claude Opus 5.5):
  `020b1ce` (2026-12-15).  Commits made with Claude end with a
  `Co-Authored-By: Claude` line.

What Claude implemented:

* Split this repository from witt (keeping the history of its
  files), with witt as a submodule.
* Fixed error handling (non-ordinary curves, unsupported cases), and
  checks that the linear systems have unique solutions.
* Refactored `lift.m`, `lift_ed.m` and `lift_j.m` to remove
  duplicated code (results unchanged), with shared helpers in
  `canlift_common.m`.
* Added `testall.m`, with quick tests, including checks that the
  j-invariant of each computed canonical lifting is the lift of the
  j-invariant.
* Moved to witt 2.0.0, which is a MAGMA package (attached with
  `AttachSpec`).
