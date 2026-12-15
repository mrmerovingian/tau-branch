"""Stack the two projected sectors and fit one nonnegative log-amplitude."""
import numpy as np

if __package__:
    from .check_controls import AMPS, GROUPS, IDS, PHASE, check_numbers, index, remove, sectors
else:
    from check_controls import AMPS, GROUPS, IDS, PHASE, check_numbers, index, remove, sectors


def winner(dots, energy):
    # Reduction in the sum of squared residuals, with coefficient >= 0.
    improvement = np.maximum(dots, 0.)**2 / energy[:, None]
    best = improvement.argmax(axis=0)
    gain = np.sqrt(improvement.max(axis=0))
    assert gain.min() > 0
    return best, gain, dots[best, np.arange(len(best))] / energy[best]


def check():
    joint = index("controls-joint", "group degree idx", 36)
    recovery = index("controls-recovery", "group degree amplitude", 48)
    samples = list(sectors())
    for degree in (0, 1):
        def stack(fun):
            return np.vstack([remove(t, fun(f, u, y), 0, degree) for t, f, u, y in samples])
        X = stack(lambda f, u, y: u)
        energy = (X*X).sum(axis=0)
        assert X.shape == (8237, 288) and energy.min() > 1
        baseline = {"flat": (np.zeros(288), 0.)}
        for group in GROUPS:
            Y = stack(lambda f, u, y: y[group])
            dots = X.T @ Y
            best, gain, fit = winner(dots, energy)
            threshold = max(gain[1:])
            for j, idx in enumerate(IDS):
                row = joint[group, str(degree), str(idx)]
                assert int(row["i"]) == best[j]
                assert int(row["rank"]) == 1 + sum(x > gain[j] for x in gain)
                check_numbers(row, "b score threshold", [fit[j], gain[j], threshold])
            baseline[group] = dots[:, 0], threshold
        for a in AMPS:
            # Direct linear flux injection, followed by log conversion.
            extra = stack(lambda f, u, y: np.log((f[:, None]*(1 + a*u))/f[:, None]))
            injected = X.T @ extra
            for group, (base, threshold) in baseline.items():
                row = recovery[group, str(degree), str(a)]
                dots = base[:, None] + injected
                best, gain, coeff = winner(dots, energy)
                estimate = np.exp(coeff)-1
                known = np.exp(dots.diagonal()/energy)-1
                offset = abs(PHASE[best] - PHASE)
                delay = np.minimum(offset, 86400-offset)
                above, timed = gain > threshold, delay <= 600
                accurate = (estimate >= .8*a) & (estimate <= 1.2*a)
                counts = tuple(np.count_nonzero(q) for q in (above, timed, accurate, above & timed & accurate))
                assert counts == tuple(int(row[k]) for k in ("above", "aligned", "accurate", "recovered"))
                check_numbers(row, "median_fit median_delay median_true",
                              [np.median(estimate), np.median(delay), np.median(known)])
                if group == "flat":
                    assert counts == (288,)*4
                if group == "fixed" and degree == 0 and a == .01:
                    assert counts == (288, 288, 158, 158)
                    print("1% injection, fixed controls, daily mean:", counts)
                    print("Below 0.8% and above 1.2%:", sum(estimate < .008), sum(estimate > .012))
                    print("Range in %, max circular delay, exact phase count:",
                          100*estimate.min(), 100*estimate.max(), max(delay), sum(delay == 0))
                    print("Accurate at known phase:", sum((known >= .008) & (known <= .012)))
    print("OK: 36 joint estimates and 48 x 288 phase recoveries.")


if __name__ == "__main__":
    check()
