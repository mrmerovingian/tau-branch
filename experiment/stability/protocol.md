# R2 · Sharp stability check on one ray

Base revision c495ac614ae9bbc6b9275ce6ed4a61244113d2115a7bc71470a3cea73280695e. Local plan recorded before the first run. No external registration. The scan tests the proposed sharpness construction. It does not estimate the rate from selected numerical hits.

Fix A = G/2 = ω² and a(z) = T(1−z)/2. Compare a with a* = A on [0,δ] and zero afterwards. Set E = ∫|a−a*|, I = ∫F² and D = b⁻²−I. The target is D/(c Eᵖ) → 1. For δ < 1 use p = 2 and c = (∫δ¹ F²)/(2A). For δ = 1 use p = 3 and c = F(1)²/(3A²).

- Cases (x,ω) are (1/2,1), (9/10,1), (2/5,1), (cos(1)/(cos(1)+sin(1)),1), (1/5,1) and (1/2,1/2). The fourth has Q(C)(1) = 0 identically. For each use ε = 2⁻ⁿ with n = 6,…,16. No randomisation or exclusions.
- Set f(0) = 1, f′(0) = v = ε⁴. Remove the last ε of the active interval. For δ < 1 insert an active interval [δ,δ+ℓ] with ε/2 ≤ ℓ ≤ 2ε. Bisect by the sign of W(1)−v, accepting the first enclosure strictly inside (v/2,3v/2). Stop at 100 trials. No adjustment based on D. Choose b⁻² = ∫ f² + v and K(0) = (1−J)/2 with K′ = r²−1.
- Use integer interval operations at 256 fractional bits, trigonometric enclosures on [0,1], exact linear or harmonic propagation and integrals. For an interior switch use 144 bisections to enclose δ. All profiles here are piecewise constant controls. The transfer formulas account for the whole subinterval. Smoothing is a separate step of the proof.
- Require positive radii at both ends of each subinterval, nonnegative durations, Q(f)(1) > 0, W(1) > 0, strict endpoint signs, 0 < b < 1/√I and the finite deficit bound. A failed inequality or an inconclusive enclosure must be reported, with no replacement sample. Publish every case. Check whether each last ratio is in (0.99,1.01). This last check is a diagnostic, not an admissibility condition.
- For a negative control, remove the left interval but add 2ε on the right in the interior cases. Expect a negative past tangent test. Compare against an overly strong bound proportional to E² at the endpoint by recording D/E². No assertion about a two-dimensional spacetime solver is tested here.
