"""Check the packaged data and local documentation without changing results."""
import base64
import csv
import re
from html import unescape
from pathlib import Path
from urllib.parse import unquote, urlsplit

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
DRAFT = ROOT / "report" / "有限势垒磁镜中的快离子损失与镜比收益_中文底稿"
ARTICLE = ROOT / "report" / "有限势垒磁镜中的快离子损失与镜比收益_中文主稿"


def check_links():
    count = 0
    broken = []
    paths = [ROOT / "README.md"]
    for folder in ("report", "data", "端点自相似定理"):
        paths.extend(p for p in (ROOT / folder).rglob("*")
                     if p.suffix in {".md", ".html"} and "code" not in p.parts)
    for page in paths:
        content = page.read_text(encoding="utf8")
        pattern = (r"\]\(([^()\n]+)\)" if page.suffix == ".md"
                   else r"""(?:href|src)=["']([^"']+)["']""")
        for ref in re.findall(pattern, content):
            if ref.startswith(("data:", "#", "http:", "https:", "mailto:")):
                continue
            raw = unquote(urlsplit(unescape(ref)).path)
            if not raw or "$" in raw or raw.startswith("{"):
                continue
            file = (page.parent / raw).resolve()
            if not file.is_relative_to(ROOT) or not file.exists():
                broken.append((str(page.relative_to(ROOT)), raw[:140]))
            count += 1
    assert not broken, broken
    print("Local document links:", count)


def check_data():
    with np.load(DATA / "p0/spectra.npz", allow_pickle=False) as records:
        assert records["xa"].shape == (41,) and records["R"].shape == (57,)
        assert len(records["models"]) == 4
        for key in ("dP", "dW", "dMt_s"):
            values = records[key]
            assert values.shape == (41, 57, 4, 128)
            assert np.isfinite(values).all()
    print("Spectra: 41 x 57 x 4 x 128")

    def read(name):
        with (DATA / "flight" / name).open(encoding="utf8", newline="") as f:
            return list(csv.DictReader(f))

    rows = [row for row in read("second_summary.csv")
            if row["source"] in {"mc_fine", "mc_return_fine"}]
    assert len(rows) == 3
    for row, length, ref in zip(sorted(rows, key=lambda r: float(r["length"])),
                                (.10, .25, .60), (2.69899860189, .113902007634, .000119882291)):
        assert float(row["length"]) == length
        assert abs(float(row["B"]) - ref) < 1e-9
        assert abs(float(row["B"]) - float(row["B_fourier"])) < 2e-10
    comparisons = read("second_compare.csv")
    assert len(comparisons) == 18
    for row in comparisons:
        observed = float(row["R"])**2 * (float(row["K_first"]) - float(row["K"]))
        assert abs(observed - float(row["deficit"])) < 1e-9
    print("Fixed-length comparison: 3 lengths, 6 mirror ratios")

    pairs = read("clock_pairs.csv")
    assert len(pairs) == 48
    for a, b in zip(pairs[:24], pairs[24:]):
        assert (a["length"],a["weight"]) == (b["length"],b["weight"])
        for row in (a,b):
            delta = float(row["B"])-float(row["B_regular"])
            scaled = -48*float(row["length"])*delta/float(row["D"])
            assert abs(scaled-float(row["scaled"])) < 1e-8
        assert abs(float(a["scaled"])-float(b["scaled"])) < 5e-7
        if float(b["length"]) == .000625:
            assert abs(scaled-1) < .001
    mc = read("clock_bridges.csv")
    fine = [r for r in mc if r["steps"]=="256" and float(r["x"])==.000625]
    assert len(mc)==45 and len(fine)==3
    assert all(abs(float(r["scaled"])-1)<4*float(r["se"]) for r in fine)
    dt = read("clock_dt.csv")
    assert len(dt)==3 and all(abs(float(r["relative"])+8.31606e-10)<1e-15 for r in dt)
    periodic = read("periodic_cone.csv")
    assert len(periodic)==11
    for r in periodic:
        eta = float(r["eta"])
        q = float(r["q"])
        hi = q-np.log(q)+2*np.euler_gamma-np.pi**2/(6*q)+5*1.202056903159594/(6*q*q)
        assert hi-19*np.pi**4/(2160*q**3) <= eta <= hi
        assert abs(float(r["direct7"])-eta)<1e-9
    print("Flight correction, bridge sampling, DT estimate and periodic cone: passed")

    raw = read("transition_mc.csv")
    assert len(raw) == len({(r["R"], r["length"], r["level"]) for r in raw}) == 72
    fine = {(float(r["R"]), float(r["length"])): r for r in raw if r["level"] == "2"}
    pred = read("transition_predictions.csv")
    assert len(fine) == 36 and len(pred) == 72
    for row in pred:
        R, ell = float(row["R"]), float(row["length"])
        w = row["weight"]
        assert abs(float(row["mc"]) - float(fine[R, ell][w])) < 1e-13
        C, B, Br, reg = (float(row[k]) for k in ("C", "B", "B_regular", "regular"))
        assert abs(reg - float(row["regular_coarse"])) < 1e-12
        assert abs(float(row["transition"]) - 4*R*ell/np.log(R)) < 1e-12
        assert abs(float(row["raw"]) - (C/R - B/R**2)) < 1e-11
        assert abs(float(row["pade"]) - C/(R+B/C)) < 1e-12
        denom = 1/reg + (B-Br)/C**2
        assert denom > 0 and abs(float(row["matched"]) - 1/denom) < 1e-12
    for w, negative, before, after in (("K",7,.082992,.038689), ("P",8,.080602,.039670)):
        rows = [r for r in pred if r["weight"] == w and .25 <= float(r["transition"]) <= 4]
        assert len(rows) == 22 and sum(float(r["raw"]) < 0 for r in rows) == negative
        e = np.array([[abs(float(r[k])/float(r["mc"])-1)*100 for k in ("regular","matched")]
                      for r in rows])
        assert np.count_nonzero(e[:,1] < e[:,0]) == 19
        assert np.allclose(e.mean(axis=0), [before,after], atol=1e-6, rtol=0)
    holdout = read("transition_long.csv")
    assert len(holdout) == 18
    for row in holdout:
        k = float(row["mc"])
        assert abs(float(row["matched"])-k) < abs(float(row["regular"])-k)
    print("Finite-R correction: 36 points, 22 in transition, 18 additional energy tests")

    files = ("zero", "one", "coarse", "check", "target")
    joint = [row for key in files for row in read("joint_"+key+".csv")]
    runs = {int(r["seed"]): r for r in joint}
    assert len(joint) == len(runs)
    for start, row in sorted(runs.items()):
        assert abs(float(row["tau_all"]) - .55137771985) < 1e-10
        assert int(row["paths"]) == int(row["groups"])*1024
        assert 0 < float(row["K_parallel"]) < float(row["K"]) < float(row["P"]) < 1
        if row["method"] == "restart":
            assert float(row["P"]) <= float(row["P_instant"])
            assert float(row["K"]) <= float(row["K_instant"])
    for a,b in zip(sorted(runs), sorted(runs)[1:]):
        assert a + int(runs[a]["groups"]) <= b
    for r in read("hit_flux_checks.csv") + read("hit_flux_target.csv"):
        assert abs(float(r["P_total"]) + float(r["stopped"]) - 1) < 1e-9
        assert float(r["residual"]) < 1e-9
        if int(r["diffusion"]) and float(r["xmax"]) == 1.2:
            path = f'hit_flux_R{float(r["R"]):g}_n{r["n"]}_D1.npz'
            with np.load(DATA / "flight" / "hit_flux" / path) as f:
                mass, x, p = f["masses"], f["x_hit"], float(f["prompt"].item())
                assert abs(mass.sum()+p-float(r["P_total"])) < 1e-10
                assert abs(mass@(x*x-.01)+.99*p-float(r["K"])) < 1e-10
    for row in read("joint_contrast.csv"):
        a,b,c,d = [float(row[k]) for k in ("instant_off","flight_off","instant_on","flight_on")]
        assert abs((d-c)-(b-a)-float(row["interaction"])) < 1e-12
        if float(row["R"]) == 40:
            if row["metric"] == "K":
                assert b < a < .05 < d < c
            else:
                assert c < b and .0009 < float(row["interaction"]) < .0011
    bands = read("joint_bands.csv")
    assert len(bands) == 4
    for row in bands:
        ref = runs[int(row["seed"])]
        for key in ("K", "P"):
            for suffix in ("", "_instant"):
                total = sum(float(row[key+"_"+part+suffix]) for part in ("low","high"))
                assert abs(total-float(ref[key+suffix])) < 1e-10
        assert (float(ref["K"]) > .05) == bool(int(row["diffusion"]))
    for lev in (8,24):
        off,on = sorted([r for r in bands if int(r["level"]) == lev], key=lambda r:r["diffusion"])
        assert float(off["P_low"])-float(on["P_low"]) > .008
        assert float(on["P_high"])-float(off["P_high"]) > .0019
        assert float(on["K_high"])-float(off["K_high"]) > .00032
    roots = read("joint_roots.csv")
    assert len(roots) == 4
    for row in roots:
        lo,hi,u,v,root = [float(row[k]) for k in ("R_lo","R_hi","K_lo","K_hi","R_linear")]
        assert u > .05 > v and lo < root < hi
        key = "K" if int(row["length_m"]) else "K_instant"
        for ratio, value in ((lo,u), (hi,v)):
            src = next(r for r in joint if float(r["R"]) == ratio and r["diffusion"] == row["diffusion"])
            assert abs(value - float(src[key])) < 1e-13
        assert abs(root-lo-(hi-lo)*(u-.05)/(u-v)) < 1e-10
    for r in read("joint_check.csv"):
        if r["method"] == "birth":
            ref = next(s for s in runs.values() if s["diffusion"] == r["diffusion"]
                       and float(s["R"]) == 40 and int(s["level"]) == 24)
            for k in ("K","P"):
                se = np.hypot(float(r[k+"_se"]),float(ref[k+"_se"]))
                assert abs(float(r[k])-float(ref[k])) < 4*se
    print("Joint speed diffusion and transit: flux, spectra, thresholds and birth tests passed")
    check_extension(read)


def check_extension(read):
    dt = read("dt_transition_mc.csv")
    assert len(dt) == 12
    refs = {float(r["R"]):r for r in dt if int(r["level"])==4}
    assert len(refs) == 6
    for r in read("dt_local.csv"):
        b = [float(r[k]) for k in ("bin1","bin4","bin16","bin64","local")]
        assert np.min(np.diff(b)) >= -1e-12
        assert abs(float(r["mc"]) - float(refs[float(r["R"])]["K"])) < 1e-13
    smooth = read("dt_smooth.csv")
    assert len(smooth) == 48
    for r in smooth:
        ref = refs[float(r["R"])]
        k,se = float(ref["K"]),float(ref["K_se"])
        assert abs((float(r["K"])-k)/se - float(r["z"])) < 1e-7
    fine = [r for r in smooth if int(r["nodes"])==3200 and float(r["power"])==3.5]
    for switch, expected in [(0,2.98842),(1,.193887)]:
        errors = [abs(float(r["rel_pct"])) for r in fine if int(r["periodic"])==switch]
        assert len(errors)==6 and abs(np.mean(errors)-expected)<1.e-4
    test = read("dt_holdout.csv")
    assert len(test)==24
    for key,err in [("P",.07741),("K",.19642)]:
        group = [r for r in test if r["weight"]==key and int(r["level"])==4]
        errors = [abs(float(r["model"])/float(r["mc"])-1)*100 for r in group]
        assert len(group)==6 and abs(np.mean(errors)-err)<1.e-4
        assert all(abs(float(r["model"])-float(r["mc"])) < 1.78*float(r["se"]) for r in group)
    linear = read("smooth_linear.csv")
    assert len(linear)==48
    smallest = [r for r in linear if float(r["length"])==.000625 and r["weight"]=="energy"]
    assert len(smallest)==2 and all(abs(float(r["gap_ratio"])-1)<.00051 for r in smallest)
    print("DT transition: local and history-dependent models, two lengths and kernel moments passed")

    flux = read("return_flux.csv")
    assert len(flux)==16
    for r in flux:
        assert abs(float(r["adj_minus_back_P"]))<1e-10
        assert abs(float(r["adj_minus_back_K"]))<1e-10
        assert abs(float(r["P_total"])+float(r["stopped"])-1)<1e-9
    bounds = read("return_bounds.csv")
    raw = {tag:read("return_"+tag+".csv") for tag in ("base","detail","fine","roots")}
    assert len(bounds)==sum(map(len,raw.values()))+3 == 35
    for r in bounds:
        k,g,ki,gi,lam = [float(r[col]) for col in ("K","P","K_instant","P_instant","lam")]
        assert abs(ki-k+lam*(gi-g)-float(r["joint_slack"])) < 1e-12
        assert float(r["joint_slack"])>0 and k < float(r["K_upper"])
        if r["source"]=="original":
            continue
        a,n,R = float(r["x_stop"]),int(r["grid"]),float(r["R"])
        src = next(u for u in raw[r["source"]] if int(u["grid"])==n
                   and float(u["x_stop"])==a and float(u["R"])==R)
        assert abs(float(src["K"])-k)+abs(float(src["P"])-g)<1.e-12
        path = DATA/"flight"/"return_flux"/f"return_R{R:g}_n{n}_s{a:g}.npz"
        with np.load(path) as ar:
            x,m,p=ar["x_hit"],ar["masses"],float(ar["prompt"].item())
            assert np.min(x)>.1 and abs(p+m.sum()-gi)<1e-10
            assert abs(.99*p+(x*x-.01)@m-ki)<1.e-10
        if R==40:
            assert k>.05
        if R>=41:
            assert float(r["K_upper"])<.05
    for r in read("return_check.csv"):
        v = next(u for u in raw["fine"] if u["x_stop"]==r["x_stop"] and int(u["grid"])==1200)
        for field in ("K","P"):
            assert abs(float(r[field])-float(v[field])) < 3*float(r[field+"_se"])
    crosses = read("return_brackets.csv")
    assert len(crosses)==6
    for r in crosses:
        x0,x1,y0,y1,t,z=[float(r[k]) for k in ("x0","x1","y0","y1","target","estimate")]
        assert x0<z<x1 and abs(y0+(y1-y0)*(z-x0)/(x1-x0)-t)<1e-12
        assert (28.85<z<28.96) if r["metric"]=="stop_keV_at_equal_P" else (40.2<z<40.4)
    print("Reopening: first-hit mass, continuation, upper bounds, 5% and count crossings passed")


    check_cone_and_transition(read)


def check_cone_and_transition(read):
    cone = read("cone_penalty.csv")
    assert len(cone)==10
    for row in cone:
        v = {k:float(t) for k,t in row.items()}
        assert v["Q_lower"]<=v["Q_ode"]<=v["Q_upper"]
        assert v["Q_ode_change"]<1.e-8
        for key,out in [("Q_lower","cone_keV"),("Q_ode","ode_keV")]:
            p=v[key]
            frac=(2*(p-1)/3-v["lambda_speed"]/(.01*v["R_min"]))/(p*v["J"])
            assert abs(v[out]-v["speed_keV"]*(1-frac))<1.e-10
        assert 0<v["ode_keV"]<=v["cone_keV"]<v["speed_keV"]
    curve=read("energy_frontier.csv")
    assert len(curve)==32
    for row in curve:
        v={k:float(t) for k,t in row.items()}
        assert v["K"]<v["upper_curve"]<=min(v["upper_linear"],v["upper_no_count"])+1.e-12
    phase=read("phase_bound.csv")
    assert len(phase)==60
    for r in phase:
        assert 0<float(r["K_phase"])<float(r["K_upper"])
        assert abs(float(r["K_upper"])-float(r["K_phase"])-float(r["reduction"]))<1.e-12
        if r["sdirk_minus_expm"]:
            assert abs(float(r["sdirk_minus_expm"]))<1.e-4*float(r["reduction"])
    short=read("short_flight.csv")
    assert len(short)==18
    errors=[]
    for r in short:
        assert float(r["residual"])<1.e-9
        err=[]
        for key in ("G","K","joint","parallel"):
            pred=float(r[key+"_coef"])*np.sqrt(float(r["length_m"]))
            assert abs(pred-float(r[key+"_pred"]))<1.e-12
            err.append(pred/float(r[key+"_obs"])-1.)
            assert abs(err[-1]-float(r[key+"_relative"]))<1.e-10
        if int(r["grid"])==1200:
            errors.append(err)
    assert len(errors)==6
    assert np.all(np.max(np.abs(errors),axis=0)<[.0144,.0085,.0078,.0453])
    assert np.min(np.asarray(errors)[:,3])>.0364
    scan=read("short_scan.csv")
    assert len(scan)==40
    coeff=next(r for r in short if float(r["R"])==40 and int(r["grid"])==1200
               and float(r["x_stop"])==.05)
    results={}
    for r in scan:
        length,level,key=float(r["length_m"]),int(r["level"]),r["metric"]
        z=float(r["observed"])/np.sqrt(length)/float(coeff[key+"_coef"])
        assert abs(z-float(r["ratio"]))<1.e-12
        assert float(r["ratio_se"])>0 and int(r["paths"])==1024*int(r["groups"])
        results[length,level,key]=z,float(r["ratio_se"])
    for l in [.01,.1,1.,10.,100.]:
        for key in ["G","K","parallel","joint"]:
            coarse,s0=results[l,8,key]
            fine,s1=results[l,16,key]
            assert abs(coarse-fine)<4*np.hypot(s0,s1)
    assert .998<results[.01,16,"parallel"][0]<1.001
    assert .884<results[100.,16,"parallel"][0]<.887
    print("Cone comparison: 10 slopes, 32 frontiers, 60 phase, 18 short-flight and 40 scan tests passed")

    logs=read("log_order.csv")
    assert len(logs)==56
    grid={}
    for r in logs:
        L=float(r["L"])
        f=float(r["full"])
        C=(f-float(r["A"])/L)*L**2-float(r["B"])*np.log(L)
        D=(f-float(r["off"]))*L**3
        assert abs(C-float(r["measured_C"]))<1.e-8
        assert abs(D-float(r["measured_D"]))<1.e-7
        assert abs(D/float(r["D"])-float(r["delta_ratio"]))<1.e-6
        if L==576:
            assert 1.<D/float(r["D"])<1.011
        grid[r["c"],L,r["weight"],int(r["nodes"])]=np.array([C,D])
    for c,L,key,n in grid:
        assert np.all(abs(grid[c,L,key,n]-grid[c,L,key,900])<[2.4e-5,1.3e-7])
    mc=read("linear_memory.csv")
    assert len(mc)==88
    for key,ref in [("P",.40257),("K",.6435)]:
        errors=[abs(float(r["full"])/float(r["mc"])-1)*100 for r in mc
                if r["weight"]==key and int(r["nodes"])==960]
        assert len(errors)==22 and abs(np.mean(errors)-ref)<.0002
    print("Transition orders: 56 coefficient checks and 22 independent flight points passed")


def check_embedded_figures(base, expected):
    text = base.with_suffix(".md").read_text(encoding="utf8")
    html = base.with_suffix(".html").read_text(encoding="utf8")
    files = re.findall(r"!\[.*?\]\(([^)]+\.png)\)", text)
    images = re.findall(r'src="data:image/png;base64,([^"]+)"', html)
    assert len(files) == len(images) == expected
    for name, data in zip(files, images):
        assert (base.parent / name).read_bytes() == base64.b64decode(data), name
    if base == ARTICLE:
        supplement = DRAFT.with_suffix(".html").read_text(encoding="utf8")
        refs = re.findall(r'href="[^"]+_中文底稿\.html#([^"]+)"', html)
        assert len(refs)==9
        for ref in refs:
            assert f'id="{unquote(ref)}"' in supplement, ref
        assert len(re.findall(r'^## [1-6]　', text, re.M))==6
    print("Embedded manuscript figures:", len(images))


if __name__ == "__main__":
    check_data()
    check_embedded_figures(DRAFT, 16)
    check_embedded_figures(ARTICLE, 3)
    check_links()
