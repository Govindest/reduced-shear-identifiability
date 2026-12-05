# A bin-placement guarantee for the shared-shift model

Fix the common additive shift model in [the three-bin stability note](THREE_BIN_VANDERMONDE_STABILITY.md) and any finite number of clean bins. Write d_i=W_i/W_1, with bin 1 the first separated bin. Let E=U(1+U)^2 max_i |d_i-d_i'|. For any two subsequent bins i<j whose supports have certified gaps g_{1i},g_{ij}>0, the proof by polynomial interpolation needs only these two ratios. With

    T = (1/g_{1i}+1/(g_{1i}+g_{ij}))/g_{ij},

its parameter bounds are

    |k-k'| ≤ E[(1+2U)T + 1/g_{1i}],
    |s-s'| ≤ E[U²T + U/g_{1i}].

Indeed the normalized quadratic difference vanishes at a mean-value point ξ_1 of bin 1. Newton interpolation writes it as (y−ξ_1)[B+η(y−ξ_i)], with |B|≤E/g_{1i}, |η|≤ET. Matching the linear coefficient bounds the change in k; evaluating the polynomial at −s' gives the change in s exactly. All ξ's lie in their respective support intervals. Thus more bins can improve this bound by furnishing a better-separated triple, even though the estimator can use all bins. Minimizing T across available triples is a certificate design, rather than a proof of globally optimal placement under a given survey noise model.

The two-parameter Δ⁻² obstruction persists for any fixed number of bins clustered at comparable spacing. For point masses at b+θ_iΔ with θ_1=0, θ_2=1 and 0<θ_i≤H fixed for all later i, let x=b+s, B=ax, q=x(1+a(x+Δ)) and a=1−k. Direct subtraction of the two scalar kernels at b and b+θΔ gives

    d_i = 1 + θ_i Δ / [q+(θ_i−1)BΔ].

Take the two interior parameter sequences from the three-bin audit that preserve q exactly while their shifts and convergences stay a fixed distance apart. Then every normalized ratio changes by O(Δ²), with constant depending on the bounded θ-range. For deterministic ratio errors bounded by half the max-norm distance of the two vectors, their midpoint is a compatible observation under both settings. Any estimator therefore has error at least half the parameter distance for at least one setting. On clustered designs with minimum gap comparable to Δ this gives the same exponent as the interpolation upper bound. This proof concerns a deterministic model and adversarial measurement errors. It provides no population model, survey calibration law, or inference from actual astronomical data.
