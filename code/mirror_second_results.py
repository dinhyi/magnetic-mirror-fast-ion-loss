"""Rebuild figure 10 and audit the independent second-order calculations."""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from mirror_manuscript_results import DATA, panels, save, BLUE, TEAL, RED, GRAY

OUT = DATA / "flight"


def read(name):
    return pd.read_csv(OUT / ("second_" + name + ".csv"), float_precision="round_trip")


def fit(df, field, degree=2, min_R=16):
    d = df[df.R >= min_R]
    x = np.vander(16./d.R.to_numpy(), degree+1, increasing=True)
    sigma = d[field+"_se"].to_numpy()
    a = x / sigma[:, None]
    y = d[field].to_numpy()/sigma
    b = np.linalg.lstsq(a, y, rcond=None)[0]
    se = np.sqrt(np.linalg.inv(a.T@a)[0, 0])
    return b, se, np.sum((a@b-y)**2)


def local_rate(length, R, with_spatial, rtol):
    """Apply the frozen lifetime as a time-varying hazard, without prompt loss."""
    def rhs(s,y):
        w=.99-1.98*s
        if w<=0:
            return [0.,0.]
        z=w/(w+.01)
        denom=4*R*length + z*np.log(R)
        if with_spatial:
            denom+=z*(-np.log(z)+12*length**2/np.pi**2)
        rate=2*z/denom
        return [-rate*y[0],w*rate*y[0]]
    r=solve_ivp(rhs,(0.,.5),[1.,0.],method="DOP853",rtol=rtol,atol=1.e-3*rtol)
    assert r.success
    return r.y[1,-1]


def compare(df, lap):
    rows=[]
    for row in df.itertuples():
        l,r=row.length,row.R
        first=row.C/r
        second=first-lap.loc[l,"B"]/r**2
        loc,h4=[local_rate(l,r,k,1e-12) for k in (True,False)]
        assert abs(loc-local_rate(l,r,True,1e-10)) < 2e-12
        rows.append(dict(length=l,R=r,K_first=first,K_second=second,
                         K_loc=loc,K_h4=h4,K=row.K,K_se=row.K_se,
                         deficit_loc=r*r*(first-loc),deficit_h4=r*r*(first-h4),
                         deficit=row.deficit,deficit_se=row.deficit_se,B=lap.loc[l,'B']))
    tab=pd.DataFrame(rows)
    tab.to_csv(OUT/"second_compare.csv",index=False)
    print(tab[tab.length==.1].to_string(index=False))


def make():
    four = read("fourier").sort_values("q_max").groupby("length").last()
    lap = read("laplace").sort_values("legendre").groupby("length").last()
    compare(pd.concat([read("mc_fine").query("length<0.5"), read("mc_return_fine")]), lap)
    for col, other in [('C_energy','C'), ('B_number','P2'), ('B_energy','B'),
                       ('B_same','same_sign'), ('B_reverse','opposite_sign')]:
        print(col, np.max(np.abs(four[col]-lap[other])))
        np.testing.assert_allclose(four[col], lap[other], rtol=0, atol=2e-10)
    np.testing.assert_allclose(lap.loc[.6,"same_section"], lap.loc[.6,"B"], atol=1e-13)
    fig, a, b = panels()
    for ax in (a, b):
        ax.axhline(1, ls="--", color=GRAY, lw=1.2)
    rows=[]
    for name in ("mc", "mc_return", "mc_fine", "mc_return_fine", "mc_return_check"):
        for length, g in read(name).groupby("length"):
            if length == .60 and 'return' not in name:
                continue  # Rare return uses only the importance-sampled runs.
            assert list(g.R) == [16,32,64,128,256,512]
            np.testing.assert_allclose(g.pair-g.deficit, g.overlap, atol=1e-12)
            np.testing.assert_allclose((g.C/g.R-g.K)*g.R**2,g.deficit,atol=1e-11)
            np.testing.assert_allclose(g.same_sign+g.opposite_sign,g.pair,atol=1e-12)
            if length == .60:
                np.testing.assert_allclose(g.same_section,g.pair,atol=1e-12)
            theory = lap.loc[length, "B"]
            row = dict(source=name,length=length,paths=g.paths.iloc[0],dt=g.dt.iloc[0],
                       tilt=g.tilt.iloc[0],C=lap.loc[length,"C"],B=theory,
                       B_fourier=four.loc[length,"B_energy"],P2=lap.loc[length,"P2"])
            for field in ("deficit","pair","P_deficit","P_pair"):
                for deg, rmin in [(2,16),(1,64)]:
                    coeff,se,chi=fit(g,field,deg,rmin)
                    key = field+("_quad" if deg==2 else "_linear")
                    row.update({key:coeff[0],key+"_se":se,key+"_chi2":chi})
            rows.append(row)
            if name not in ("mc_fine","mc_return_fine"):
                continue
            color, mark = {.10:(TEAL,"o"),.25:(BLUE,"s"),.60:(RED,"^")}[length]
            x = np.linspace(0,1/16,200)
            coeff,se,_=fit(g,"deficit")
            a.plot(x,np.polynomial.polynomial.polyval(x*16,coeff)/theory,lw=1.4,color=color)
            a.errorbar(1/g.R,g.deficit/theory,yerr=2*g.deficit_se/theory,fmt=mark,color=color,
                       markersize=5,capsize=2,label=fr"$l={length:.2f}$")
            a.errorbar([0],[coeff[0]/theory],yerr=2*se/theory,fmt=mark,mfc="white",
                       markersize=6,capsize=2,color=color)
    table=pd.DataFrame(rows)
    table.to_csv(OUT/"second_summary.csv",index=False)
    print(table[['source','length','deficit_quad','deficit_quad_se','deficit_linear',
                 'deficit_linear_se','deficit_quad_chi2']].to_string(index=False))
    a.set_title("线性慢化　固定三个不同的端面间距",fontsize=13,pad=12)
    a.set(xlabel=r"镜比的倒数  $1/R$",ylabel=r"$R^2(C_l/R-K_{R,l})\,/\,B_l$",xlim=(-.003,.066))
    a.set_xticks([0,1/64,1/32,3/64,1/16],["0","1/64","1/32","3/64","1/16"])
    a.set_ylim(.77,1.325)
    a.legend(loc="upper left",handletextpad=.25,borderpad=.2,labelspacing=.22)
    dt=read('dt_fine')
    coarse=read("dt")
    for key,mark,color,label in [("pair","s",BLUE,"所有有序对"),("deficit","o",TEAL,"实际扣除量")]:
        err=key+"_se"
        print(key,"max refinement change in s.e.",np.max(abs(dt[key]-coarse[key])/np.hypot(dt[err],coarse[err])))
        print(np.c_[dt.R,dt[key]/dt.B_short,dt[err]/dt.B_short])
        b.errorbar(dt.R,dt[key]/dt.B_short,yerr=2*dt[err]/dt.B_short,fmt=mark+"-",
                   color=color,ms=5,lw=1.3,capsize=3,label=label)
    b.set_title("氘氚慢化　两端间距 10 米",fontsize=13,pad=12)
    b.set(xscale='log',xlabel=r"镜比  $R$",ylabel="相对于短镜长公式的比值",
          ylim=(.57,1.112),xlim=(7.3e7,1.37e10))
    b.legend(loc="lower right")
    save(fig,"second")
    near=read("laplace_small").sort_values("legendre").groupby("length").last()
    approx=read("small_length").query("model=='linear' and nodes==240").set_index("length")
    direct=8*approx.index**2*approx.B_short/near.B_amplitude+np.log(approx.index)
    np.testing.assert_allclose(direct,near.B_predicted_limit,atol=1e-8,rtol=0)
    print("finite part",direct.iloc[0],near.B_finite_part.iloc[0])
    print("short length relative error", (approx.B_short/near.B-1).to_list())


if __name__ == "__main__":
    make()
