## Curvature three, moving comparison A

```sh
g++ -std=c++17 -O3 -ffp-contract=off -ftrapv -static global_a.cpp -o global_a
./global_a DATA > global_a.txt
python3 coverage_a.py global_a.txt DATA
```

DATA contains the separately certified band, threshold and weak joint tail tables. An optional epoch argument selects one block. Concatenate such logs in chronological order. The price checker reads the actual binary64 endpoints as rational numbers.

**Inputs and cells.** Use the curvature-three comparison of §6, with destination steady-wage units. The initial scale and stationary return bracket put Ramsey-normalized stocks above one initially. The separate corridor gives stocks in [1,1.42] thereafter, hence rival stocks in [.944,1.343] in stationary units. Paper 2 §20.7 gives the conditional spread and affine consumption bounds. Both paths clear. Take two equal subdivisions of the hull of the reference band from each epoch through the next start, including that start, frozen from 96. Use the entire hull for successor prices. Cover rival minus reference stock v by .01 cells, with zero a knot. Bound price secants at opposite corners by monotonicity. Choose h=.999 for v upper below .035, 1.0015 from .035 to below .16 and 1.006 thereafter. Choose one common bin per date, with π₀=1 and πₜ hₜ=.96πₜ₋₁.

Use reference-wealth knots 0,.01,.05 and then steps .05 to 20, .15 until reaching or crossing 40 and .40 thereafter, clipping at 160. Lower consumption uses threshold chords and the slope floor beyond the last knot. Upper consumption subtracts the maximum of zero, the last passed saving and the next knot's saving less (1−p) times the cash gap. Net saving has incremental slope at most (1−p)R−1. Bound the successor consumption ratio on five subdivisions of the saving enclosure. Use the same threshold file for both dates as it includes the next epoch start. Bound the three conditional coefficients separately at the reference ratio endpoints and the two common rival ratios 1 and 1.38. Apply §6 before minimizing the two weighted sums.

**Weights and slack.** Take m=.037, τ=.870. In millionths k₀=5500 and increments are 70,55,40,26,12,6,0 on epochs 0,4,8,16,32,64,96. Use current k multiplying hT and next k multiplying UP. This follows by weighting the conditional bound by next k before shifting it. Evaluate C as r[k(UP r−hT/r)+Δk UP r]. Shifts converge since .976 is below every h, using the bounded means and second-moment estimate of §5.

Reserve ρ=.37. Both paths have consumption u at least .783+.024 r a by slope and zero-wealth floor. The budget gives u≥.76+.024 a′/.976 since income is at most 1.34. For Z>0 with reference slack the reference saves zero and Z=a′. The inverse cube root of the continuation marginal, denoted d₀ here, is below 1.36 by next cash at zero. With t=.76/u, the slack-loss factor in §5 satisfies

$$
 (Z/u)(1+2d_0/(3u)+(d_0/u)^2/3)
 \le (.976/.024)(1-t)(1+1.2t+1.08t^2)
 \le (.976/.024)1.2.
$$

Exchange paths for negative Z. Multiplying by 1.04 and next k below .011 gives strictly less than 1−ρ.

If reference cash is strictly below the lower zero-saving threshold, certify reference slack D by subtracting the threshold's inverse cube from current marginal utility. Where D and V are positive, subtract θ h e H c⁻³ V v Z/r from the quadratic comparison before normalization. For v≥0 this lowers it since Z≥0, so θ=1 works. For v<0 use a certified fraction up to one satisfying θ h e V |v|≤ρ D U r c³. This spends at most the reserved slack because the rival saves strictly positively whenever Z>0. Otherwise θ=0. In the normalized coefficients remove θG from E, add θG/r to D and subtract θG Mη/r from F.

**Finite implication.** Subdivide d=u/c below one and its reciprocal above one, each from 0 to 1, to depth at most nine. Use §6's affine cuts with stationary intercept pairs (.783,.969) and (.954,1.008) and the rival budget lower asset bound. On sign orthants minimize the coefficientwise lower quadratic over the resulting absolute coordinate rectangle. Test edges and any feasible positive-definite stationary point. Require positive definiteness on unbounded rectangles and zero loss at reciprocal endpoint zero. The homogeneous v=0 case follows from those same unbounded-cell checks. Round each charge upward in billionths. Within each labor label split the mass interval at the weak tails of both bounding laws and take the largest cost from lower to upper quantile bin inclusive. Integer integration with denominator 10¹⁷ bounds the mean. The maximum over price pairs comes after integration. Strict mean bounds below one yield a positive aggregate charge for any date with v≠0, contradicting the shifted comparison unless stocks agree forever. Strict concavity identifies household choices.

**Arithmetic.** Require IEEE binary64 nearest, no contraction or fast math. Guarded operations pad by 5·10⁻¹⁵ times the absolute result plus 10⁻²³, exceeding rounding error including guard arithmetic. Sign changes, min/max, exact dyadic splits and integer tests need no guard. Cube-root proposals are checked by cubing bounds. Wage and secant binomial remainders are bounded by .41⁶¹/.59 and .60¹⁰⁵/.40. Signed 128-bit totals stay below 10³⁴ by the individual charge and mass bounds.
