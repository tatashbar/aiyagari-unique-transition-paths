# Independent check of the 900-date centers

Run `python3 run.py`. The optional argument is a thread count
(default 4). Additional arguments select zero-based row indices, for
example `python3 run.py 2 0 3`. Only the default and thread-count
forms check the four paths. Each printed residual is an upper bound in
units of 10^(-12) for the square-summable norm of the capital discrepancy,
divided by stationary capital. The printed value of s is in the same
units, with a date-zero tolerance of one unit on either side.

## Stationary inputs

Four blocks of stationary policy proposals are generated once. This
program calls the stationary part of the independent integer checker
in aim3, with its consumption comparison, return bracket and 5,400
steps of propagation. The proposals do not supply any trial policy.
For a row v the capital ratio is exactly 1+v(t)/10^12 at dates 1 to 899,
and one thereafter. The initial scale for a TFP multiplier A is A^(-25/16).
The Python wrapper verifies that the date-zero deviation is within
10^(-12) of this value minus one by exact sixteenth-power tests. The four
stationary laws yield lower and upper initial comparisons after scaling.

## Backward induction

Use 15,000 increasing asset points from zero to approximately 145.
Their exact binary64 values define the grid. The exponential function
only selects points. Spacing and bounds are tested. For each state keep
a lower value at every grid asset and an upper affine function through
a proposed value there. The upper line dominates actual consumption
for all relevant assets, even away from that point.

At the stationary terminal date, subtract (Rhi−Rlo)b from the lower
consumption witness at Rhi and add it to the upper witness at Rlo.
This follows from monotonicity of saving in the return. Interpolate
the lower witness. For each desired upper slope d, evaluate the maximum
of the upper witness minus db at **every** witness knot. Use that maximum
as intercept. A hull calculation only proposes slopes.

Let H(l,h)=(p/l²+(1−p)/h²)^(-1/2). At each proposed saving y form
the Euler consumption threshold H divided by the square root of the
next discounted return. For a lower threshold use the two lower
successor values and the largest return. At cash y plus this threshold,
actual consumption is at least the threshold by monotonicity and
Euler complementarity. Use chords between adjacent such cash points,
consume all below the initial point, and extend by the last constant
beyond the last point. These steps use concavity and monotonicity
of actual consumption.

For an upper threshold use the two proposed upper values, their
supporting slopes, and the smallest return. The positive gradient of
the concave H gives a global upper line D+d(s−y) in proposed saving s.
Specifically, if l and h have slopes a and b, its slope is

    d = D (p a/l³+(1−p)b/h³)/(p/l²+(1−p)/h²).

Substitute s=M−c and solve the Euler inequality for c. Each candidate

    c <= D + [d/(1+d)] (M−y−D)

is an affine upper bound in current assets after replacing cash M
by its upper price bound. The budget is an additional upper line.
At each grid point the code retains one such line. It need not find
the tightest one.

The lower rule is valid even beyond the last proposed saving knot by
the constant continuation. Its upper saving comparison alone bounds
the support of the actual trajectory through date 900. Indeed the
upper distribution comparison below dominates every call payoff
(asset minus strike, truncated at zero). Hence actual wealth cannot
exceed its maximum support. The code checks that each projected
upper saving fits on the grid. The upper affine consumption rule
needs validity only on assets with successors staying within this
range. This holds on the actual support and below its conditional
maximum by monotonicity of optimal saving. The lower distribution
comparison has support there by the same call-payoff argument.

## Forward induction and norm

An upper asset distribution splits each outgoing asset between
neighboring grid points, rounding the mass at the higher point up.
A lower distribution pools outgoing assets by grid cell and successor
state at their conditional mean, rounded down. The upper law uses
the lower consumption bound at each grid point. The lower law uses
the upper affine consumption bound anchored at the left grid point
of each cell. Conditional masses sum to 10^17. After labor transitions,
round cumulative masses down for the upper law and up for the lower.
The order follows from convexity and monotonicity of actual saving,
Jensen's inequality and the chord bound. The stationary and terminal
laws need not live on the same grid.

At each date 1 through 900, enclose mean assets divided by stationary
capital by multiplying by (R−.92)/.5625. Take the largest absolute
endpoint of the resulting residual. Add in squares the norm bound
for the remaining tail from aim3. This uses 4.4 times the larger
of the two directional sums of statewise positive stop-loss gaps.
The sweep includes every atom location and zero and operates on
outward-rounded 10^(-16) coordinates with integer masses.

## Arithmetic

Compile with floating contraction off, IEEE binary64 round to nearest,
and without fast math. Only an independent maximum is vectorized in
the terminal support test. Write u=2^(-53). No decision requires the
accuracy of an exponential or logarithm library routine. The grid
is tested after generation. The price series for (1+v)^.36 through
degree 26 omits at most .2^27/.8. The 26 additions to a number
near one and term products on terms of magnitude at most .2^j
incur less than 8e-15 error. The product error is bounded by summing
9ju(.2)^j over j starting at 1.
The price intervals expand returns by 2e-14 in each direction and
cash by 2e-11, including wage error. At date zero expand returns by a
further 2e-13. The absolute derivatives of return and wage on this
range are below .12 and .45 respectively. Thus the price brackets cover
the initial scale uncertainty, including in the cash guard.

The consumption guards are 2e-11 each. On the stationary grid, inputs
move by less than 1e-13 under conversion and the tested slopes are at
most two. Terminal support maxima are over pointwise operations on
absolute terms below 200. At the next steps the two input consumption
levels are in (.5,10) and slopes are in [0,1.2). Positive sums of
inverse squares, the square root, and the mean derivative use fewer
than 60 relative roundoff units per expression, including the factors
entering the derivative twice. The ratio d/(1+d) is in [0,1],
so its absolute error is less than 100u. Multiplying by cash or
asset offsets below 200 still costs less than 3e-12. Upper slopes
used away from their anchor over distances below 146 have the same
error allowance. Lower chord weights use a denominator exceeding
1e-6 up to the tested 4e-11 tolerance. The possible magnification
in the interpolation fraction is canceled by the numerator increment
in threshold consumption, whose magnitude is at most the denominator
plus 4e-11. Rounding at a knot can use either neighboring segment
up to the guards. These estimates cover each backward step locally.
Errors carried from subsequent dates are already enclosed.

The upper mass split adds 2e-15 of the input mass before rounding
up by one integer unit, covering the integer conversions, positive
differences, division and multiplication. In a cell with k contributions
the weighted mean is reduced by (k+1) times 5e-13, which exceeds
146(k+12)u/(1−(k+12)u). It may also be bounded below by the exact
left grid point. The nonnegative mean sum has at most 30,000 terms
and computed mean below seven. The guard 1e-10 in normalized residual
units exceeds the cumulative summation and conversion error. The
final norm adds 1e-12 before rounding up to units of 10^(-12).


## Dynamic band and weak-tail comparison

Run `python3 ../B/dynamic_b.py DIRECTORY` where DIRECTORY has the band,
threshold and tail tables. The program checks the bracket
[1.039011022,1.039011024], which contains the stationary bracket
from the center verifier, for calculating all prices. The next
capital band is the full interval [1+L,1+U] from the data. In
u=x^(-.64), across x in [.85,1.20], the width is bounded by
.64(U−L)/.85², with u at least .8. The second derivative bounds
1.2(9/16)(25/16)/.8³ and (.96·.11902)²/(4·.99³)
give chord correction factors .60 and .002 times (U−L)².
Each stationary step uses a .038 consumption slope floor. In the
transition steps, the stated floor is tested at both endpoint returns.
Envelope comparisons include the next epoch's opening date. Laws
use the internal .001 lattice through 160 and compare every tenth
point against the supplied weak tails. To round scaled upper assets
up, a weak tail at a positive lattice index j uses the stationary
tail at 1+floor((j−1)/s_max). The lower tail uses ceil(j/s_min).

Price bounds use integer powers. Harmonic means use the product of the
two positive inputs divided by the square root of their probability-
weighted squares with reversed weights. Interpolation uses positive
integer distances from threshold knots. Cash is expanded by 1e-11,
interpolation and harmonic means each by 2e-11, and savings by 3e-11.
Each operation block has fewer than 100 effective binary64 roundings
on values below 400 in original units. The same relative error bound
applies to positive products and ratios, including the square root
and positive sums. Each 2e-11 guard exceeds 400 times 100u.

## Mesh verification

Run `python3 mesh_b.py MESHFILE 4` to check the 993 integer trial
centers from .86160 through 1.17904 in increments of .00032.
Additional arguments after the thread count restrict the test to
the specified zero-based rows. The input deviations are in 10^(-12)
units in each of 900 columns. These are exact centers. The date-zero
guards for the four individual trials are retained, which also
covers the exact initial ratio. The mesh checker uses the same
stationary solve with grid control 13,500, then 10,240 dynamic
knots instead of 15,000. It checks the largest residual against
.0002. Certification over the gaps between centers needs a separate
argument.

The same checker also accepts the 992 midway centers with scales
.86176 through 1.17888, spaced .00032 apart. Supply their separate
mesh file as the first argument. The checker verifies both starts
and spacings by integer comparisons. Use both runs for a combined
grid spacing of .00016.
