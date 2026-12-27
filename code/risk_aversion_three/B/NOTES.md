## Curvature three, independent derivative certificate

All prices use the stationary wage as unit and $1.03734765\le R_*\le1.03734771$. Use $\beta=.96$, $r=.92+(R_*-.92)x^{-.64}$, $e=.64(r-.92)/x$, $e_* =.64(R_*-.92)$ and $M=.36\ell_i x^{-.64}-eb$. A dot means differentiation along the trial segment. Write $X=\dot b$, $Z=X'$, $v=\dot x$, $y=\dot c=rX-Z+Mv$. Along this segment linearize the Euler slack $c^{-3}-\beta r'\mathbb E_t(c'^{-3})$ and multiply by $H'Z$. The product is zero almost everywhere, since the slack vanishes locally at positive saving and $Z=0$ at zero saving wherever differentiable. As at curvature two, shift one date and telescope $PZ^2-KX^2$, where $P=\mathbb E_t K'$. Neither weight is differentiated.

Use $H=(1+.041b)^3$, $U=H'/H$, $W=3H/c^4$, $T=.32c(e-e_*c^3/H)$ and $K=Wk_{ti}(b)$. For every $t\ge1$ check
$$
 W[(\beta rX-UZ)y+TvX]+PZ^2-KX^2+\mu(b)v^2\ge0,
$$
$$
 \mu(b)=.14+.016b+.075(b-16)_+^2+.006(b-10)_+^2+.14(1-b/1.5)_+ .
$$
This removes $\beta e_*vX$ from the shifted expression, since $WT=W\beta ec/3-\beta e_*$. The weights are bounded by compact support, positive consumption floors and $0<k\le.25$.

**Successor coefficient.** At positive saving put $p=P_{iL}$, $\lambda=c'_H/c'_L$. Euler equality gives
$$
 \frac{P}{UW}
 =\frac{p\lambda^4 k'_L+(1-p)k'_H}
 {[\beta r'(1-p+p\lambda^3)]^{4/3}} .
$$
At zero saving the coefficient is immaterial since $Z=0$. For each successor wealth bin use the largest possible $r'$. Intersect $[1,1.5]$ from labor ordering and the deterministic income comparisons with the range for $\lambda$ from both successor consumption bounds. Use the minimizer $k'_H/k'_L$ clipped to this interval. Indeed the derivative in $\lambda$ has the sign of $\lambda k'_L-k'_H$. Take the minimum over all successor bins reachable under the saving bounds and denote this lower bound by $q$. This procedure only needs the separate certificate that successor assets stay within $[0,160]$.

**Quadratic test.** Divide by $W$, replace $P/(UW)$ by $q$ and complete the square in $Z$. With $s=(1+q)^{-1}$ the remaining cross coefficient and coefficient of $v^2$ are
$$
 J=T+rMs[\beta q-(U-\beta)/2],\qquad G=\mu/W-UM^2s/4 .
$$
Require $G>0$ and
$$
 k\le sr^2\left[\beta q-\frac{(U-\beta)^2}{4U}\right]-\frac{J^2}{4G}.
$$
If the entire cash interval lies strictly below the lower threshold at zero saving, set $Z=0$ and use $k\le\beta r^2-W(\beta rM+T)^2/(4\mu)$ instead.

**Finite coverage.** Use 32,000 bins of width $.005$ and both labor states. On cash intervals use lower consumption chords, the upper-threshold saving comparison and the slope floor $.036$ through date 62, then $.037$. Each date uses its latest available threshold epoch. Verify the frozen band from date 96 with a single vector of coefficients. Starting at $.25$, ordinary floating point proposes an updated vector by clipping each allowed value at $.25$ and subtracting $10^{-8}$. Acceptance requires outward verification of the inequalities for the proposed vector itself, with the very same vector at the next date. From date 95 down to 1, split each current stock band from the left in widths of $.008$ or less. Keep the entire successor band. Compute a common positive $k$ on each wealth bin and label by taking the minimum verified bound over these price cells, capped at $.25$ and reduced by $10^{-8}$.

The C++ checker uses IEEE binary64, nearest rounding and no fused operations. Pad elementary endpoints $z$ by $3\cdot10^{-15}(1+|z|)$. Bracket each proposal for $x^{.36}$ within $10^{-10}$ by comparing 25th powers against $x^9$. Check each upper cube-root proposal by cubing it. Positive denominators and the final inequalities are checked before acceptance.

**Charge at the initial date.** With $a$ the original stationary asset, initial cash is $m=.92sa+s^{.36}[(R_*-.92)a+\ell_i]$ and $A_0=\partial m/\partial s$. Since $P_0\ge0$ the initial term $-WU Z(A_0v_0-Z)+P_0Z^2$ is bounded below by $-3(1+.041b')^3 A_0^2v_0^2/(4c^4)$. Split $s$ and $a$ from the left in cells of width $.01$ or less. Use lower cash and the lower chords for $c$, upper cash less this lower bound for $b'$, and upper asset and return with lower scale for $A_0$. Integrate the running maximum by label against differences of upper stationary weak tails, then maximize over scale cells to obtain $B$. At future dates use upper weak tails and right endpoints for the increasing terms of $\mu$, lower tails and left endpoints for the decreasing term. These comparisons follow from stochastic ordering of assets rounded down to the $.01$ grid. The Python checker uses integers rounded outward in billionths, verifies powers by integer inequalities and checks $B<22$, $\mathbb E\mu<.285$ at all epochs, including the frozen tail.

Run the two programs against the directory containing the band, threshold and weak-tail files.

    g++ -O3 -std=c++17 -static -ffp-contract=off g3.cpp -o g3
    ./g3 TABLES
    python3 -B price.py TABLES
