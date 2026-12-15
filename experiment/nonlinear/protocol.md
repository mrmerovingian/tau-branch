# Two null directions · local test plan

Base fee813ab69ffdf19b543f1d1fa1fc5785b827b826055cd935d4290a21f5d9612. Recorded locally before the first run of the Lobatto solver. No external registration. Two spectral comparison values were already available.

Use the certified piecewise profiles half, endpoint, transition, weak and late at n = 6, 7, 8. Use v from −1/32 to +1/32, u from 0 to 1. At v = 0 take the target affine data, positive field derivative on the active layers and K(0) = (1−J)/2. At u = 0 set log c = 0 and φ_v = 1/4. Integrate the remaining null constraint exactly on that edge.

1. Three-node Lobatto integral update for r, log c, φ with both first derivatives. Split u panels at every switch. N = 32, 64, 128, 256, 512, 1024 per unit u, at least four cells per nonempty layer. N/8 transverse cells per half. Stop and report if convergence, radius or finite arithmetic fails.
2. Prepare the past edge at twice the resolution by solving backwards. Restrict its free derivatives and solve the u constraint again before the forward run. Evolve to v = 0 and then to +1/32. No replacement by the known target on the central ray. The inverse construction tests realisation and numerical recovery. It does not predict generic collapse.
3. Control with an exact Einstein static universe. Check signs, both constraint residuals, affine balance, cap error, central radius and D/(c E^p) against previous examples. x and G are input labels. Finite grids cannot certify strict signs or continuous maxima. Compare the off-axis endpoint for half and endpoint at n = 6 with an independent spectral solve starting at v = 0.
4. Retain every row. Flag any finest-grid central sign loss, cap error above 10⁻⁷, balance or integrated constraint residual above 10⁻⁷, relative ratio discrepancy above 1%, or error above 10⁻⁷ in the static control or final comparison of r, log c, φ. Retain coarse-grid sign losses. Test whether fixed positive transverse displacement loses a sign. This last outcome is a prediction, not a selection rule.
5. Scope is a local characteristic region. The smooth bounds, comparison at fixed transverse affine length and any Cauchy embedding are separate analytical arguments.
