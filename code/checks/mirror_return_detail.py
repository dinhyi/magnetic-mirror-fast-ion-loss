"""Locate the sign change in particle loss and refine the 5% energy crossings."""
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mirror_reopen import measure
from mirror_return_flux import _distribution, OUT, SPECTRA


def main():
    cases=[(40,800,a,8,1536) for a in (.095,.09125,.090,.08875,.0875,.085,.065)]
    cases+=[(40,1600,a,16,2048) for a in (.09125,.09,.08875)]
    cases+=[(r,1200,a,16,1536) for r in (40.2,40.4,41) for a in (.075,.05)]
    SPECTRA.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=8) as pool:
        with (OUT/"return_detail.csv").open("w",newline="",encoding="utf8") as fp:
            for j,(r,n,a,lev,groups) in enumerate(cases):
                xs,m,p,s=_distribution(r,n,a)
                path=SPECTRA/f"return_R{r:g}_n{n}_s{a:g}.npz"
                np.savez_compressed(path,x_hit=xs,masses=m,prompt=p)
                u=measure(pool,float(r),a,n,lev,groups,21250001+50000*j)
                assert abs(u['P_instant']-s['P_total'])<1.e-10
                assert abs(u['K_instant']-s['K'])<1.e-10
                u.update(flux_residual=s['residual'],flux_balance=s['balance'])
                if not j:
                    writer=csv.DictWriter(fp,fieldnames=list(u))
                    writer.writeheader()
                writer.writerow(u)
                fp.flush()


if __name__=="__main__":
    main()
