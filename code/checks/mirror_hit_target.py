"""Additional speed grids near the 5% threshold. Run after mirror_hit_flux.py."""
import csv
import numpy as np
from mirror_hit_flux import _distribution, OUT


def main():
    (OUT/"hit_flux").mkdir(exist_ok=True, parents=True)
    cases=[(40,1600),(40.1,1200),(40.2,1200),(40.35,1200),(40.45,1200),
           (40.1,800),(40.2,800),(40.35,800),(40.45,800)]
    rows=[]
    for r,n in cases:
        x,m,p,row=_distribution(r,n,1,1.2)
        path=OUT/"hit_flux"/f"hit_flux_R{r:g}_n{n}_D1.npz"
        np.savez_compressed(path,x_hit=x,masses=m,prompt=p)
        rows.append(row)
        print(r,n,row["P_total"],row["K"],flush=True)
    with (OUT/"hit_flux_target.csv").open("w",newline="",encoding="utf8") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main()
