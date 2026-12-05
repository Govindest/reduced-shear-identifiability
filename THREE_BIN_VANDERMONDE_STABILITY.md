# Quantitative three-bin identifiability in a shared-shift reduced-shear model

This is a local mathematical result for the shared efficiency-shift model in the research derivation. It concerns noiseless ratios and exact bin laws. It does not claim observational photometric-redshift accuracy.

Let three probability measures be supported on successively ordered compact intervals in [0,Y], separated by gaps of at least Δ>0. Assume y+s>0 throughout the supports and |s|≤σ. Let 0≤k≤K<1 and put U=Y+σ, W_i(k,s)=∫(y+s)/(1+(1−k)(y+s)) dμ_i(y). Define d(k,s)=(W_2/W_1,W_3/W_1). For two admissible parameter pairs put ε=||d(k,s)−d(k',s')||∞ and

    H = 3 U (1+U)^2 max(1, 2Y, Y²) / Δ².

Then

    |k−k'| ≤ (2+2σ) H ε,
    |s−s'| ≤ (1+σ+3σ²) H ε.

The bound applies also to discrete laws and is uniform over all laws on the stated supports. A lower bound on the absolute first mean is separately needed to pass from observed absolute errors to ratio errors.

## Proof

Put a=1−k, a'=1−k' and C=W_1(k,s)/W_1(k',s')>0. Put η=a'−Ca. Subtracting the kernels with scale C gives the numerator polynomial

    P(y)=(y+s)−C(y+s')+η(y+s)(y+s')

over the positive denominator D(y)=(1+a(y+s))(1+a'(y+s')). For all three bins the absolute integral of P/D is at most Uε. In bin 1 it is zero by choice of C. In bins 2 and 3 it equals W_1(k,s) times the corresponding signed normalized difference, and W_1(k,s)≤U.

Divide the integral in each bin by ∫(1/D) dμ_i. The result lies between the minimum and maximum of P on the enclosing interval as this is a probability average. Continuity gives a point ξ_i in the interval realizing that average. Since D≤(1+U)^2, |P(ξ_i)|≤U(1+U)^2 ε. The three points are pairwise separated by at least Δ. Interpolate P in the three Lagrange basis polynomials. Their denominators have magnitude at least Δ² and the three numerator coefficients are bounded by max(1,2Y,Y²), so every coefficient of P has magnitude at most Hε.

The quadratic coefficient is η. The linear coefficient is 1−C+η(s+s'), giving |1−C|≤(1+2σ)Hε. Consequently |a'−a|≤|η|+a|1−C|≤(2+2σ)Hε. The constant coefficient is s−Cs'+ηss', and the triangle inequality gives the claimed shift bound. In particular ε=0 recovers exact identification.

See [Bradač, Lombardi and Schneider](https://arxiv.org/abs/astro-ph/0405357) for the primary lensing context. This artificial shared shift in y=β/(1−β) is a specific calibration model. Written proof and its priority are pending independent review.

## Independent verification and sharp dependence on bin separation

The independent mathematical review confirmed the displayed constants, obtained smaller unequal-gap constants with divided differences, and gave a three-point-mass construction proving that no uniform o(Δ⁻²) factor can replace Δ⁻² in the two-parameter problem. The point-mass construction stays away from vanishing kernel amplitude and parameter boundaries. The review also treats the nonnegative-shifted-coordinate boundary when the ratios are defined. Priority remains provisional.
