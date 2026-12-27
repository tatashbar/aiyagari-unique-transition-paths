### Checking the price trials at curvature three

**Computer-assisted.** In stationary wage units set $S=.5625/(R_*-.92)$, $x_t=1+v_t$, $r_t=.92+(R_*-.92)x_t^{-.64}$ and $w_t=x_t^{.36}$. The trial rows give 700 deviations in units of $10^{-12}$, followed by zeros. For the direct checks only, replace the recorded $v_0$ by $A^{-25/16}-1$, checked within $10^{-12}$ by raising to integer powers. Take $s=1+v_0$ and multiply stationary incoming assets by $s$. For the resulting optimal individual assets $a_t$ bound the sequence norm of $x_t-\mathbb E a_t/S$ for $t\ge1$. No clearing or convergence conclusion follows from a small residual alone.

**Policy comparisons.** For saving $u$ the consumption threshold in state $i$ is
$$
 d_i(u)=[.96r'\textstyle\sum_jP_{ij}/C'_j(u)^3]^{-1/3}.
$$
At cash $M\le d_i(0)$ consume all. Otherwise solve $M=u+d_i(u)$. Cash consumption is increasing and concave, saving is increasing and convex. Use the lower current cash and upper next return for lower consumption, with the reverse for upper consumption.

For successor chord tables at adjacent knots let $(a,b)$ and $(A,B)$ be their two positive ordered-by-wealth consumption pairs. Use the threshold chord for a lower bound. For an upper bound add at both endpoints
$$
 \tfrac18 d_{\rm right}(A/a-B/b)^2 ,
$$
taking the larger of the incident adjustments at a shared knot. In unit interval coordinates the absolute second derivative of the power mean divided by $(.96r')^{1/3}$ is four times its level times the product of the two normalized inverse-cube weights times the squared difference of log derivatives. The product is at most $1/4$, and the absolute difference is largest on the left. The interpolation error is bounded by one eighth of the maximum absolute second derivative. Running maxima of adjusted thresholds preserve the comparison with the true increasing threshold.

Transform these bounds into current graphs through $((u+d-w\ell_i)/r,d)$, extending left by consuming all cash. For the stationary tables require the appropriate inequality against each graph at every knot of either function. For instance, if the minimum ratio of true consumption to a lower table were less than one, saving at a minimizer would exceed the graph saving. Strict increase of successor consumption and the ratio bound at the graph saving imply consumption strictly above the minimum ratio times the graph level, a contradiction. For an upper table use the maximum ratio and the Euler inequality in the other direction. At trial dates use chords of the lower graph on the new grid, justified by true consumption concavity. Raise both ends of each new upper chord by at least the maximum positive graph shortfall at intervening breakpoints and take running maxima. All comparisons then pass backward. Only coverage of the computational atoms is needed.

**Stationary prices and scaling.** Verify the two stationary return endpoints $L=1.0373476752$, $H=1.0373476780$ by checking excess supply signs. At each endpoint propagate both law bounds as below for 5,300 steps starting with equal label masses, lower assets zero and upper assets 100. Paper 2, Version 1.2, Section 20 gives the invariant support and the comparison in common units $\rho(r)=1+3(r-1.03733)$. The upper computed mean at $L$ minus demand is below $-10^{-6}$, the lower mean at $H$ minus demand above $1.3\cdot10^{-6}$. The numerical allowances are $5300(4\cdot10^{-11})$ in either direction. Uniqueness and continuity give $L<R_*<H$.

Write $m=\rho(H)/\rho(L)$. The stationary law at $R_*$ is bounded in increasing convex order by the lower law at $L$ with assets divided by $m$ and the upper law at $H$ with assets multiplied by $m$. Indeed, stationary savings are increasing in the return in these scaled units. At the start of the trial multiply both by $s$ as well. For terminal consumption at date 700 use the lower table at $H$ evaluated at $b/m$ less $(H-L)(b+3.6)$, and the upper table at $L$ evaluated at $mb$ plus that correction. To see this, compare at common scaled wealth $\rho(R_*)b$. Scaled current cash differs by $(r-R_*)[\rho(R_*)b+3\ell_i]$. The ordering of savings, division by $\rho(R_*)$ and monotonicity of consumption in assets imply the claimed bounds. For A the transformed table ends at or below 99.99. Use the wider common-unit comparison of Paper 2 §20 with upper asset 190 to justify all scaled evaluations.

**Law propagation and terminal bound.** For each labor label compare expectations of increasing convex functions. Composition with the true saving map and averaging over the next label preserve this order. Replace true saving at each computational atom by a bound using the opposite consumption comparison. Truncate lower saving at zero. For the upper law randomly split each resulting mass across neighboring grid points preserving its mean. For the lower law group nearby masses and replace each group within the new label by its conditional mean. Jensen's inequality gives both directions. The approximate saving maps need not themselves be convex.

Write $b_t^\pm$ for the two resulting means, $n=5300$, $\varepsilon=8\cdot10^{-11}$, and
$$
 d_t=\max\{0,x_t-(b_t^--(n+t)\varepsilon)(L-.92)/.5625,\ 
 (b_t^++(n+t)\varepsilon)(H-.92)/.5625-x_t\}+10^{-11}.
$$
For discrete laws $P,Q$ define
$$
 G(P,Q)=\sum_i\max_{k\ge0}\int(b-k)_+\,d(P_i-Q_i)(b)
$$
using joint masses by label. Check zero and all atom locations. With $\mu^\pm$ the proxies at $T=700$ and $\nu^\pm$ the scaled stationary proxies before multiplication by $s$, set
$$
 g=\max\{G(\mu^+,\nu^-),G(\nu^+,\mu^-)\}+(2n+T)\varepsilon+10^{-10}.
$$
Then $\sqrt{\sum_{t=1}^T d_t^2+(4.2g)^2}$ bounds the residual norm. In fact future expected wealth $j$ dates later in the stationary economy is increasing, convex and $.99862^j$-Lipschitz because $(.96H)^{1/3}<.99862$. Its intercepts cancel across true laws with the same labor marginal. The remainder in each label is a nonnegative mixture of $(b-k)_+$ with mass bounded by $.99862^j$ by integration of the right derivative. The terminal discrepancy in mean is thus at most $.99862^j g$ after $j$ dates. Dividing by $S$ and summing squares costs less than $(4.2g)^2$.

**Rounding in the primary calculation.** Use binary64 round-to-nearest, extended precision with at least 64 significand bits and contraction of floating operations disabled. Bracket the wage power by checking 25th powers against ninth powers. Verify cube-root candidates by cubing, with the relative error of the cubed threshold below $10^{-14}$ for the trial and $10^{-16}$ for the stationary check. The stationary graph check adds the factor $.12501$ instead of $.125$, widens the threshold by $10^{-13}$ in the required direction, and requires another $10^{-13}$ of slack. The directed trial construction uses $.1251$ and widens by $10^{-12}$ at thresholds and $2\cdot10^{-12}$ after interpolation. All consumption inputs are between $.75$ and 8. Knot prices and coordinates are below 101, and horizontal rounding error is below $10^{-13}$. The cash slope is at most one. Interpolation uses an endpoint plus the fraction of the local difference and the resulting consumption slopes are at most two in wealth. These bounds cover the arithmetic errors including near coincident knots. The terminal transformation adds $10^{-12}$ to its correction. The direct initial scaling has an allowance of $1.1\cdot10^{-12}$.

The trial slope calculation starts at $p_T=.037$ with $(1-p_T)^3 L^2>.96$. Backward use $B_t=p_{t+1}[(r_{t+1}^-)^2/.96]^{1/3}$ and $p_t=B_t/(1+B_t)$, rounding down by $10^{-13}$ at the root and the slope. Superadditivity of the power mean yields the threshold slope $B_t$, so $p_t$ bounds the cash consumption slope from below. Check
$$
 m\max(1,s)\prod_{t<T}\max(1,r_t^+(1-p_t))<1.5
$$
with an extra $2\cdot10^{-12}$ on the initial factor and $10^{-14}$ on each remaining factor. Thus the composed increasing convex test functions have slopes at most 1.5. Saving at zero assets is at most $1.2(1.07)$. On the computational grid the composed tests stay below $1.5(100+700\cdot1.2\cdot1.07)<2000$, with earlier stationary transitions preserving the wealth interval.

Mass and moment sums use fewer than 10,000 nonnegative summands per source label and destination. Their extended-precision relative accumulation error is below $6\cdot10^{-16}$. Binary64 splitting changes the split fraction by less than $10^{-15}$, and grouping uses positive first moments. Including the labor probabilities and conversion back to binary64 gives a mass and moment allowance below $10^{-14}$ times total incoming mass on tests bounded by one with slopes at most $.01$. The saving evaluation costs less than $10^{-12}$ in wealth by the interpolation and slope bounds. Each incoming label mass is checked below $.51$, and dropping masses below $10^{-29}$ costs less than $2\cdot10^{-24}$ per step. These bounds give the stated $\varepsilon$ for the composed tests, including the inherited stationary calculations. The stationary price signs alone need only half this allowance. Final extended-precision sums over the ordered atoms have the additional $10^{-11}$ and $10^{-10}$ margins displayed above.
