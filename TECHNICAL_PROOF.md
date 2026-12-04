# Identifiability from many averaged reduced-shear bins

## Scientific model and scope

Fix one image position and a single lens plane. Let `β∈[0,1]` be geometrical efficiency normalized to the fiducial distant source, and let `κ,γ` denote convergence and complex shear at that normalization. For `0≤κ<1` and `|γ|<1−κ`, the subcritical reduced shear for efficiency `β` is `γ wκ(β)`, where `wκ(β)=β/(1−κβ)`. If intrinsic complex ellipticities are conditionally rotationally symmetric, the population mean in bin `i` is `ḡᵢ=γ∫wκ dμᵢ` for its actual normalized, fixed effective source distribution `μᵢ`. See Seitz–Schneider equations (3.2), (3.3), (3.6), and (3.7), or Bradač–Lombardi–Schneider for the efficiency normalization. The fixed bin law can include weights that do not depend on the unknown lens parameters. Magnification-dependent selection, shape-dependent weights, intrinsic alignments and global consistency of the shear and convergence fields require separate modeling. No claim below concerns the full per-galaxy data, the full ellipticity distribution, or a specific observational survey. [Seitz–Schneider](https://arxiv.org/pdf/astro-ph/9601079) · [Bradač–Lombardi–Schneider](https://arxiv.org/abs/astro-ph/0405357) · [Later tomography interpretation](https://doi.org/10.1051/0004-6361/202659795)

## Arbitrarily many bins can have identical data at prescribed convergences

**Theorem.** Fix any `0≤a<b<1` and integer `m≥2`. There are `m` linearly independent probability densities that are smooth on the real line, supported on `[0,1]`, positive on `(0,1)`, and strictly ordered by first-order stochastic dominance at every interior threshold. For these fixed and known bin laws, there exist positive real shears `γₐ,γᵦ` with `γₐ<1−a` and `γᵦ<1−b` such that `(a,γₐ)` and `(b,γᵦ)` have identical nonzero means in every bin. The shears can be made arbitrarily small. An analogous construction fits any efficiency upper bound strictly between zero and one by rescaling efficiencies and the parameters in the kernels.

**Proof.** For `x>0`, the ratio `r(x)=w_b(x)/w_a(x)=(1−ax)/(1−bx)` is strictly increasing from 1. Pick `0<u<v<z<1` with `ρ=r(u)r(v)<r(z)`; this is possible by fixing `z` and taking `u,v` sufficiently close to zero. The contrast `h=w_b−ρw_a` satisfies
```text
h(u)=h(v)<0<h(z);
h′(x) = (r(x)²−ρ)/(1−ax)².
```
Indeed the secant slope ratio of `w_b` to `w_a` on `[u,v]` is exactly `ρ`. Because `r(u)<√ρ<r(v)`, the two negative level crossings have nonzero slopes of opposite signs.

Choose a common, nonnegative, smooth bump of integral one with narrow support around zero. Translate it to `u` and to a variable center near `v`. Their `h` moments vary continuously and approximate the atom moments. By taking a small bracket around `v` where `h` is strictly increasing, the bracketed moment near `v` falls on opposite sides of the moment near `u` for bumps of sufficiently small width. The primary bumps are separated throughout this bracket.

To make stochastic ordering strict at *every* interior threshold, choose a smooth probability density `g_0` supported on `[0,1]` and positive on `(0,1)`. Put `g_1(x)=g_0(x)(1+x−∫xg_0(x)dx)`. Both integrate to one. The CDF difference `G_1(t)−G_0(t)` is strictly negative for `0<t<1`. Before the mean it is a negative integral on the left. At or above the mean it is the negative of the positive tail integral. Add a small common fraction `η>0` of `g_0` to the lower bump and `g_1` to the upper bump. The bracketed inequalities survive for small enough `η`. The intermediate value theorem selects the upper center to restore equal, strictly negative `h` moments. These blended lower and upper densities are strictly ordered at all interior thresholds by the component CDF inequalities. Mix each with the same fraction in `(0,1)` of an upper bump near `z` with positive `h` moment. Choose that fraction to make their common moment exactly zero. Denote these densities by `f_0,f_1`.

Choose distinct increasing `t_i∈(0,1)` and first set `f_i^*=(1−t_i)f_0+t_i f_1`. To produce linear independence rather than a two-dimensional family, choose disjoint closed intervals `J_i` in the interior, with union in some fixed compact interval `J⊂(0,1)`. For each `i`, take a nonzero smooth `ψᵢ` supported in the interior of `J_i` with `∫ψᵢ=∫hψᵢ=0` by taking a kernel combination of three disjoint nonzero bumps. Let `f_i=f_i^*+εψᵢ`. For small enough common `ε>0`, positivity survives by the positive minimum of the finitely many `f_i^*` on `J`. CDF ordering survives by the positive minimum of the successive baseline CDF gaps there and the uniform bounds on the integrals of `ψᵢ`; outside `J` those integrals vanish. To see independence, reserve an open interval disjoint from `J` and all three original bump supports. There the restrictions of `f_0,f_1` are common nonzero multiples of `g_0,g_1`, which are independent since their ratio is strictly increasing. Any relation among the `f_i` therefore has zero baseline coefficients, and disjoint support and nonvanishing force each perturbation coefficient to vanish.

Finally `∫h f_i=0` for each `i`, so choose `γᵦ=γₐ/ρ` and take `γₐ>0` small. Since every density has positive mass at positive efficiency, each matched mean is nonzero. Both pairs can lie in any weak-lensing neighborhood that contains the two chosen convergences and a small shear interval. The ambiguity is exact at nonzero shears. The contrast and calibration are constructed together.

### Finite-field realization by nonnegative smooth mass

The collision can hold on a whole disk while satisfying the lens-potential relation between shear and convergence. Work in the same single thin-lens model with fixed bin laws across the field. Given any constant pair `(k,g)` from the theorem, start with a smooth, radial, compactly supported surface convergence equal to `k` on a slightly larger disk. Its potential is `k|z|²/2 + constant` inside the observed disk by radial symmetry and `Δψ=2κ`. Add a smooth annulus farther out with convergence `L(r)(1−(1/2)cos(2φ))`, where `L` is nonnegative, compactly supported in the annulus and normalized by `∫L(r)/r dr=2g`. Its interior potential is `g(x²−y²)/2 + constant`: in `ψ(z)=(1/π)∫κ(ζ)log|z−ζ|dA(ζ)`, the angular integral keeps only the constant and the second Fourier mode, whose coefficient is `(1/4)∫L(r)/r dr`. Thus the total potential has convergence `k` and positive real shear `g` on the disk. Both mass distributions are smooth, nonnegative and of finite total mass, including when `a=0`. Applying this to both pairs proves the ambiguity for averaged shape data throughout a finite observing field. Additional data on the annulus, per-galaxy efficiencies, higher moments or magnification are outside this conclusion.

## What additional bins can identify

Write `M_i(k)=∫w_k dμᵢ`. If bin 1 is informative, fixed known calibrations identify the parameters exactly for all nonzero shears on an interval iff the curve `k↦(M_i(k)/M_1(k))_{i>1}` is one-to-one. The restriction to arbitrarily small nonzero shears does not hide a self-intersection: choose the common positive amplitude sufficiently small at its two preimages.

At a pre-specified ambiguous pair `a,b`, normalize its direction using bin 1, so `ρ=M_1(b)/M_1(a)`. A new informative bin resolves *that pair* exactly iff its `h` moment is nonzero. Among unrestricted probability laws on `[0,1]` the resolving set is open and dense in the topology of weak convergence, because the contrast is continuous and nonzero, and one can perturb by an arbitrarily small mixture with a point whose contrast has nonzero value. This does not imply that one bin resolves all self-intersections. With fixed known finite efficiency supports, the full criterion is decidable by polynomial feasibility: seek `a<b` in the convergence interval and impose `M_i(a)M_1(b)=M_i(b)M_1(a)` for every `i>1`, clearing positive denominators.

Separated true-efficiency supports furnish a simple globally identifying design. If the positive efficiencies of bin `i` lie ≤`u`, those of bin `j` lie ≥`v` with `v>u`, and each bin is informative, then
```text
∂κ log(M_j/M_i)
   = E_{wκ μ_j/M_j} wκ − E_{wκ μ_i/M_i} wκ
   ≥ wκ(v)−wκ(u) ≥ v−u.
```
Thus the inverse for convergence is Lipschitz in the log ratio with constant at most `1/(v−u)`. A common fixed support-error envelope of radius `d<(v−u)/2` preserves this with gap `v−u−2d` for every fixed allowed calibration. This does not imply joint identification when the calibration itself is unknown.

Calibration by a monotone likelihood ratio also suffices and permits fully overlapping supports. Suppose `dμ_j/dμ_i=R` on positive efficiencies, with nondecreasing `R` that is nonconstant there almost surely. The `wκ`-tilted bin-`j` law is the bin-`i` tilted law tilted again by `R`. The log-ratio derivative above is then `Cov(wκ,R)/E R` under the bin-`i` tilted law. The independent-copy formula for covariance makes this strictly positive, since `wκ` is strictly increasing and `R` is nondecreasing and nonconstant. Thus stronger calibration order can distinguish convergence even where strict first-order stochastic dominance by itself cannot.

## Unknown calibration is a separate source of nonidentifiability

Suppose all measured means are nonzero and share a complex phase, and write `y_i=|ḡ_i|`. At each fixed `k`, assume independently admissible compact convex families of bin laws, so possible moments are full intervals `[L_i(k),U_i(k)]`. Then the exact feasible nonnegative convergence set is the set of `k` for which the following interval intersection is nonempty:
```text
(0,1−k) ∩ ⋂ᵢ [y_i/U_i(k), y_i/L_i(k)].
```
If any `U_i=0`, the intersection is empty. Use an unbounded upper endpoint when `L_i=0<U_i`. Necessity follows by dividing the means by a common shear magnitude. Sufficiency follows by independently choosing moments from the allowed intervals and taking the common shear phase. The `L_i,U_i` are continuous on compact convergence ranges inside `[0,1)` because `w_k` changes uniformly in `k` there. If all observed moments and the shear amplitude are strictly interior at a true point, a whole neighborhood of convergence values is feasible, even with many bins. Shared calibration nuisance parameters require a joint feasible set.

## Higher ellipticity moments give a known alternative, with an exact criterion

[Seitz–Schneider §5.1.2 and Appendix 3](https://arxiv.org/pdf/astro-ph/9601079#page=22) already proposed using the ratio of the second complex ellipticity moment to the square of the mean. They also found it impractical for realistic sample densities. The strictness criterion follows directly from their exact moment formula and is recorded here for interpretation, without claiming novelty for the method. For a single bin set `Q_j(k)=∫w_k^j dμ`. Conditional rotational symmetry and the subcritical Möbius ellipticity law give `E ε^j=γ^jQ_j` (up to the convention for shear sign). This follows by expanding the Möbius transform at zero intrinsic ellipticity and averaging over its uniform argument. The proposed ratio is exactly `Q₂/Q₁²`; its derivative is
```text
2(Q₃Q₁−Q₂²)/Q₁³
 = ∬ w_k(x)w_k(y)(w_k(x)−w_k(y))² dμ(x)dμ(y)/Q₁³.
```
It is strictly positive iff the distribution conditional on positive efficiency is not a point mass. A foreground atom at zero alone adds no leverage. If `μ([u₀,u₁])≥p>0` and `μ([v₀,v₁])≥q>0` with `0<u₀≤u₁<v₀≤v₁≤1`, the derivative on `0≤k≤K<1` is at least `2pq u₀v₀(v₀−u₁)²(1−K)³`. This follows by keeping the two ordered rectangle contributions and using `Q₁≤1/(1−K)`. This is noiseless population identifiability; the ratio of second complex ellipticity moments remains strongly susceptible to sampling errors, multiplicative calibration, and intrinsic alignments.

## Evidence and priority

`check_multibin_reduced_shear.py` replays rational discrete versions of the arbitrary-bin construction, verifies row rank and stochastic ordering, and checks the contrast and second-moment identities exactly, including arbitrarily small rational convergences. The smooth statement relies on the proof above. The earlier paid smooth-stability report established persistence of the original two-bin pair under small Wasserstein perturbations, while the new theorem permits arbitrary prescribed convergences and arbitrarily many independent smooth bins. Searches combining reduced shear, tomography, source distribution, stochastic ordering, and mass-sheet degeneracy surfaced the cited shape-inversion, higher-moment, and magnification analyses. No checked source gave this many-bin ordered-calibration construction. That does not establish historical priority or an empirically realized degeneracy.
