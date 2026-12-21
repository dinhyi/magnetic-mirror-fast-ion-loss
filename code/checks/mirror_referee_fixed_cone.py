"""Referee check. Freeze the spherical absorbing angle at its birth value.

Same initial particles, slowing clock, endpoint and energy weights as the
moving boundary. This is a conservative comparison, not a second device.
Use the NumPy / Numba environment specified in data/p1/README.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import cumulative_simpson, simpson
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))
from mirror_p1_modes import dt_path, spectrum


def freeze(xa, ratios, modes=128, steps=2048):
    ratios = np.array(ratios, dtype=float)
    d = xa**2
    b = np.sqrt(1 - (1-d)/ratios)
    pairs = spectrum(np.log(ratios/(1-d)), modes)
    x, ds, _ = dt_path(xa, 2., steps, moving=False)
    dt = np.pi/(2*steps)
    clock = cumulative_simpson(ds, dx=dt, initial=0.)
    measure = 2*x*(1-xa)*np.sin(np.linspace(0., np.pi, steps+1))
    result = []
    for ratio, edge, pair in zip(ratios, b, pairs):
        rates, weights = pair.T
        rest = 1. - weights.sum()
        assert rest >= 0 and min(weights) > 0 and min(np.diff(rates)) > 0
        survival = edge * (weights @ np.exp(-rates[:,None]*clock))
        # Missing positive survival lies between zero and the remaining mass
        # decaying at the last retained rate. The interval covers truncation
        # of the modes only. Check time quadrature separately by refinement.
        extra = edge * rest * np.exp(-rates[-1]*clock)
        upper = 1-d-simpson(survival*measure, dx=dt)
        lower = upper-simpson(extra*measure, dx=dt)
        result.append(dict(xa=xa, R=ratio, P_fixed=edge-survival[-1],
                           P_tail=extra[-1], K_fixed_lo=lower, K_fixed_hi=upper,
                           K_fixed=(upper+lower)/2))
    return pd.DataFrame(result)


def scan(ref, modes, steps):
    return pd.concat([freeze(xa, g.R, modes, steps)
                      for xa, g in ref.groupby('xa')], ignore_index=True)


def root(threshold, modes, steps):
    def discrepancy(r):
        return freeze(.1,[r],modes,steps).K_fixed.iloc[0] - threshold
    return brentq(discrepancy,2.,400.)


if __name__ == "__main__":
    source = pd.read_csv(ROOT/'data/p0/scan.csv')
    ref = source[source.model=='sphere'][['xa','R','P','W','terminal_kinetic']].rename(
        columns={'P':'P_moving','W':'W_moving','terminal_kinetic':'K_moving'})
    out = ROOT/'data/manuscript'
    out.mkdir(exist_ok=True,parents=True)
    result = ref.merge(scan(ref,128,2048),on=['xa','R'],validate='one_to_one')
    coarse = scan(ref,64,1024)
    result = result.merge(coarse[['xa','R','K_fixed']].rename(
        columns={'K_fixed':'K_fixed_coarse'}),on=['xa','R'],validate='one_to_one')
    assert len(result)==2337
    result['dK']=result.K_fixed-result.K_moving
    result['dP']=result.P_fixed-result.P_moving
    result['W_fixed']=result.K_fixed-(1-result.xa**2)*(1-np.sqrt(
        1-(1-result.xa**2)/result.R))+result.xa**2*result.P_fixed
    result['conditional_E_fixed_keV']=3500*result.W_fixed/result.P_fixed
    result['conditional_E_moving_keV']=3500*result.W_moving/result.P_moving
    result['changed_5pct']=(result.K_fixed>.05)!=(result.K_moving>.05)
    print(result[['dK','dP','P_tail']].describe().to_string())
    assert result.dK.min()>0 and result.dP.min()>0
    print("Max span, max grid change",max(result.K_fixed_hi-result.K_fixed_lo),
          max(abs(result.K_fixed_coarse-result.K_fixed)))
    for col in ['K_fixed_lo','K_fixed_hi','K_fixed_coarse','K_fixed']:
        print(col,((result[col]>.05)!=(result.K_moving>.05)).sum(),
              "minimum distance to threshold", min(abs(result[col]-.05)))
    print(result.query('xa==.1 and R in [5,40,50]').to_string(index=False))
    print(result.nlargest(1,'dK').to_string(index=False))
    for m,n in [(64,1024),(128,2048),(256,4096)]:
        print("R* for 5% and 3%", m,n,root(.05,m,n),root(.03,m,n))
    result.to_csv(out/'referee_fixed_cone.csv',index=False)
