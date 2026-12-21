"""Can a single fixed cone reproduce both loss moments at the same R?"""
import numpy as np
from scipy.optimize import brentq

from mirror_large_ratio import save, solve


def fit(xa, ratio, n):
    L = np.log(ratio)
    target = solve(L, xa, n=n)[1][:,-1]
    cache = {}
    def fixed(shift):
        if shift not in cache:
            cache[shift] = solve(L, xa, fixed=True, n=n, log_shift=shift)[1][:,-1]
        return cache[shift]
    def calibrate(i):
        return brentq(lambda shift: fixed(shift)[i]-target[i], 0., 2., xtol=2e-9)
    shift_P = calibrate(0)
    shift_W = calibrate(1)
    # Both moments decrease as the fixed cone narrows. The smallest maximum
    # relative error occurs where the two relative errors cancel.
    balanced = brentq(lambda shift: np.sum(fixed(shift)/target)-2,
                      min(shift_P, shift_W), max(shift_P, shift_W), xtol=2e-9)
    balanced_error = fixed(balanced)/target-1
    return dict(xa=xa, R=ratio, n=n, P=target[0], W=target[1],
                shift_P=shift_P, shift_W=shift_W,
                a_P=(1-xa**2)*np.exp(-shift_P), a_W=(1-xa**2)*np.exp(-shift_W),
                W_at_P=fixed(shift_P)[1], P_at_W=fixed(shift_W)[0],
                W_error_pp=100*(fixed(shift_P)[1]-target[1]),
                P_error_pp=100*(fixed(shift_W)[0]-target[0]),
                shift_balanced=balanced, P_balanced=fixed(balanced)[0],
                W_balanced=fixed(balanced)[1], max_relative_error=max(abs(balanced_error)),
                fit_residual=max(abs(fixed(shift_P)[0]-target[0]),
                                 abs(fixed(shift_W)[1]-target[1]), abs(balanced_error.sum())))


if __name__ == "__main__":
    rows = []
    for xa in (0.1, 0.3):
        for ratio in (5, 50):
            for n in (256, 512, 1024):
                result = fit(xa, ratio, n)
                rows.append(result)
                print(xa, ratio, n, result["W_error_pp"], result["P_error_pp"], flush=True)
    save("mirror_fixed_fit", rows)
