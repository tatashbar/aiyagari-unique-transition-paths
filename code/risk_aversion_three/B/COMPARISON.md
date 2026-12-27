## Independent moving comparison at curvature three

Compile and run from this directory, supplying the directory of the
certified band, threshold and weak-tail files as DATA.

```sh
g++ -std=c++17 -O3 -static -ftrapv -ffp-contract=off global_b.cpp -o global_b
./global_b DATA > global_b.txt
python3 coverage_b.py global_b.txt DATA
```

A third command-line word after DATA selects a single epoch. Combine
the seven outputs in order 0, 4, 8, 16, 32, 64, 96 before the coverage
test. The default uses two subdivisions in the reference stock
ratio and steps .01 in the difference v, with zero a grid edge. The
coverage verifier converts the recorded hexadecimal endpoints to
rationals, then checks the unions of closed rectangles and all
weight changes. The common initial scale and stock corridor imply
the rival ratio lies in [.944,1.343]. For each epoch the current
reference range contains every date through the next start inclusive.
Use the whole range for the next prices and the same threshold table
for both dates. After date 96 these bounds are uniform.

### Differences from the direct quadratic calculation

Use the curvature-three conditional power coefficients and slack
comparison. Take H=(1+.037b)^3, U=H'/H, V=1−.870c³/H. Take h=.999,
1.0015 or 1.006 according as the upper grid endpoint of v is below
.035, below .16, or larger. The current k starts at .005500 and rises
each date by 70, 55, 40, 26, 12, 6 and 0 millionths in the seven
epochs. Thus k is .007312 in the tail. Write K=k+Δk. The interval
for the current k includes each applicable value. Reserve .37 of the
Euler slack. If the upper reference cash bound is strictly below the
lower zero-asset threshold, subtraction of the inverse-cubed threshold
from the inverse-cubed cash bound yields a positive lower bound D for
the reference slack. Otherwise take D=0. Where D>0 and V>0 take θ=1
if v is nonnegative. For negative v take a downward bound for

    min(1, .37 D U r c³ / (h e V |v|)).

Use θ=0 in other cases. This pays for the subtraction of
θ h e H c^(-3) V v Z/r as in the slack comparison.

Let d=u/c, N=1+d+d², η=min(1,1/d) and χ=(1+2d+3d²)/(3N).
The identity

    c d³/N = c/3 + (u−c) χ

puts part of the linear tilt into the cross coefficient of the
quadratic. Put L=KUP and G=hecVηd³/N. In the coordinates
(ηy/v,ηX/v) the six coefficients, in order of the two squares,
cross term, linear terms and constant as indicated, are

    A = U+L
    B = r(h−U−2L)+(1−θ)heVvχ
    C = r [k (UP r−hT/r) + Δk UP r]
    D1 = −(U+2L)Mη + θG/r
    E = [2LrM+(1−θ)hecV/3]η
    F = LM²η²−θGMη/r.

The cross coefficient is B and the two square coefficients are A,C.
Use six subdivisions of the enclosed reference saving interval for
the successor ratio. At each of the two rival ratio endpoints 1 and
1.38, bound each of the three conditional coefficients below at the
two reference ratio endpoints. To bound P take the smaller of the
two weighted lower sums. T/r uses the components
(βR)^(1/3) times 1, (R/r)^(1/3), (R/r)^(2/3).
Weights are (1,d,d²)/N. Use d below one and its reciprocal above
one, reversing the coefficient order in the latter case.
For a quadratic ratio on [l,u], bound it by the extrema of the
endpoint ratios and the ratio of middle Bernstein coefficients.
For numerator a+bx+cx² the middle coefficient is
a+b(l+u)/2+clu. The denominator coefficients are positive.

Use the cash budget and the two affine lower bounds of Paper 2
with stationary-wage intercept pairs (.783,.969) and (.954,1.008).
Intersect these bounds with the two signs of X. Enclose the absolute
coordinates in a rectangle, lower each signed coefficient separately
and shift the second coordinate by its feasible lower endpoint.
A quadratic minimum on a rectangle lies on an edge or at a feasible
stationary point. On a flat direction a minimum extends to an edge.
On unbounded rectangles check positive definiteness, also proving the
homogeneous case v=0. Charge the negative part times HW/(η²heτS),
requiring zero loss in cells reaching the reciprocal endpoint zero.
An interval already below the largest charge for this asset needs
no subdivision. Otherwise bisect the two ratio domains up to depth
ten, retaining only the certified child bounds.

Reference wealth knots start at 0, .01 and .05, step .05 to 20, .15
through 40 and .40 thereafter with the last knot clipped to 160. For
each labor label, split its mass of one half at each distinct weak
tail of either comparison law on these knots. On each mass interval
the actual quantile lies between the comparison bin indices. Use
the maximum charge over that inclusive index range. Sum in integer
arithmetic before maximizing over price rectangles. A bound below
one at every date leaves a strictly positive clearing term for any
nonzero stock difference, so the shifted inequality precludes one.

### Arithmetic

Use binary64 with round-to-nearest, without fused operations or fast
math. Every elementary endpoint calculation is widened by
10^(-14)|x|+10^(-22), covering roundoff in the guard itself. A cube
root is used only after checked cubing brackets its operand. For
wages and secants the omitted binomial tails are respectively at most
.41^69/.59 and .52^88/.48. Sequential increments and subdivision
indices are integers. The dyadic ratio endpoints are exact.
Individual charges are rounded up to billionths, each below 10^16
integer units. The sum of the joint masses is 10^17 units, so the
128-bit accumulator is below 10^33. The returned log also checks
the slack, affine lines, conditional-coefficient and price bounds
through the separate coverage program.
