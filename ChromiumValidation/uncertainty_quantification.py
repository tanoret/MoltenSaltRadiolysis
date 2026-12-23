"""
Monte Carlo uncertainty propagation and group-wise sensitivity for the model.

Every MC sample:
  1. draws kinetic / source inputs, integrates all 19 traces (stores C_e, C_Cl2 at exp times),
  2. draws optical inputs (eps_Cl2(400), l),
  3. RE-CALIBRATES eps_e(lambda) on the calibration set (closed-form LS), exactly as in the
     nominal analysis (calibration inside the loop), and
  4. predicts absorbance for all traces with the frozen eps_e.
Prediction bands therefore include the eps_e re-calibration response to each input; they are
uncertainties of the predicted ABSORBANCE conditional on the data used for calibration, not of
absolute concentrations (those are reported separately by analyze_uq.py).

Usage
-----
    python uncertainty_quantification.py joint N    [options]
    python uncertainty_quantification.py groups N   [options]
    python uncertainty_quantification.py onegroup N GROUP [options]

Revision 3 options. Every option defaults to the submitted-manuscript behaviour, so
`python uncertainty_quantification.py joint 600` reproduces the published joint run exactly
(same seeds, same random-number consumption).

  --corr               Draw each measured rate coefficient (R8, R9, R11, R12) jointly with the
                       background intercept of the SAME k_obs-vs-[Cr] regression (bivariate normal;
                       marginal means/SDs unchanged; correlation rho from esi_fits.json, subset "all").
                       Active only when both k_measured and background are sampled (joint run);
                       one-at-a-time group runs sample marginals, where rho has no effect.   [R2-7]
  --neg {clip,trunc}   Negative background draws: clip = set to 0 (original; median stays at the
                       nominal value); trunc = redraw (truncated normal; mean shifts upward). [R2-7]
  --cl2 {independent,ratio}
                       independent (original): eps(Cl2•-,340 nm) inside G and eps(Cl2•-,400 nm) are
                       drawn independently. ratio: eps(400) = eps(340) * r, with r the band-shape ratio
                       eps(400)/eps(340) = 3400/8000 * logN(0, --shape-sd). The aqueous eps(340) then
                       cancels in G*eps(400), which is what sets the Cl2•- absorbance at 400 nm.   [R2-4/7]
  --shape-sd S         sigma_ln of the band-shape ratio r (default 0.15, the original eps(400) spread)
  --cal400 {both,Cr3+,Cr2+}   series whose calibration traces fit eps_e at 400 nm (both = original) [R2-5]
  --cal700 {both,Cr3+,Cr2+}   same at 700 nm
  --tag NAME           output suffix: uq_joint_NAME.npz / uq_groups_NAME.npz (default: no suffix)
  --procs N            worker processes (default 2)
"""
import sys, json, copy, time, argparse, pathlib
import numpy as np
from multiprocessing import Pool
import run_cases as rc

rng_master = np.random.default_rng(20260924)

K_NOM = {"R1": 1e10, "R2": 1e10, "R3": 1e10, "R4": 1e10, "R5": 2.2e9, "R6": 1e4, "R7": 1e3,
         "R8": 7.2e9, "R9": 1.4e9, "R10": 1.7e10, "R11": 4.1e10, "R12": 6.1e10}
K_SD = {"R8": 0.3e9, "R9": 0.1e9, "R11": 0.2e10, "R12": 0.3e10}   # order = original draw order

UQ_INPUTS = {
    "dose":        "D ~ U(15, 30) Gy, shared by all traces (Iwamatsu 2026: 15-30 Gy per pulse)",
    "G_level":     "G(e_s-) = 2.8 x Gε reading (U +/-11%: half a 5e3 minor tick on a 20e3-major axis, read value 22.5e3) x eps(Cl2•-,340) (logN 20%: 8000 vs 8800 aq. + melt transfer)",
    "G_ratio":     "G(Cl2•-)/G(e_s-) ~ logN(median 1, 10%)",
    "k_measured":  "R8, R9, R11, R12 ~ N(reported value, reported 1 sigma), Iwamatsu 2026",
    "k_R5":        "R5 ~ logN(median 2.2e9, sigma_ln 0.78)  (reported 2.2 +/- 2.0e9)",
    "k_R10":       "R10 ~ log-U(1.7e10/3, 1.7e10*3)  (estimate, no sigma reported)",
    "k_closure":   "R1-R4, R6, R7 ~ log-U(k/10, k*10)  (order-of-magnitude estimates)",
    "background":  "k_bg ~ N(Table 1 value, regression SE); negative draws set to 0 (median = nominal)",
    "eps_Cl2_400": "eps(Cl2•-, 400 nm) ~ logN(median 3400, 15%)  (aqueous, Hug 1981)",
    "path_length": "l ~ N(0.5, 0.01) cm",
}
# Nominal background rates = the Table 1 values used everywhere else (rc.BACKGROUND);
# 1-sigma = standard error of the ESI intercept regressions.
BG_SD = {"Cr2+": {"e_s-": 4.0e6, "Cl2•-": 9.9e5},
         "Cr3+": {"e_s-": 1.6e7, "Cl2•-": 3.6e5}}
# (series, transient) -> rate coefficient from the slope of the same regression
PAIRS = {("Cr2+", "e_s-"): "R11", ("Cr2+", "Cl2•-"): "R8",
         ("Cr3+", "e_s-"): "R12", ("Cr3+", "Cl2•-"): "R9"}
KINETIC_GROUPS = ["dose", "G_level", "G_ratio", "k_measured", "k_R5", "k_R10", "k_closure", "background"]
OPTICAL_GROUPS = ["eps_Cl2_400", "path_length"]

DEFAULT_OPTS = dict(corr=False, neg="clip", cl2="independent", shape_sd=0.15,
                    cal={700: ("Cr2+", "Cr3+"), 400: ("Cr2+", "Cr3+")}, rho=None)

# ------------------------------------------------------------------ options I/O
def opts_to_json(o):
    d = dict(o)
    d["cal"] = {str(k): list(v) for k, v in o["cal"].items()}
    d["rho"] = None if o.get("rho") is None else {f"{m}|{s}": r for (m, s), r in o["rho"].items()}
    return json.dumps(d)

def opts_from_json(s):
    d = json.loads(s)
    d["cal"] = {int(k): tuple(v) for k, v in d["cal"].items()}
    if d.get("rho") is not None:
        d["rho"] = {tuple(k.split("|")): float(v) for k, v in d["rho"].items()}
    return {**DEFAULT_OPTS, **d}

def load_rho(path=None):
    p = pathlib.Path(path) if path else rc.HERE / "esi_fits.json"
    if not p.exists():
        raise SystemExit("--corr needs esi_fits.json: fill data/esi_kobs.csv and run esi_regression.py first.")
    fits = json.load(open(p))["all"]
    rho = {}
    for (m, s) in PAIRS:
        k = f"{m}|{s}"
        if k not in fits:
            raise SystemExit(f"esi_fits.json has no 'all' fit for {k}")
        rho[(m, s)] = float(fits[k]["rho"])
    return rho

# ------------------------------------------------------------------ sampling
def _truncnorm(rng, mu, sd, lo=0.0):
    while True:
        x = rng.normal(mu, sd)
        if x >= lo:
            return x

def _draw_bg(rng, mu, sd, neg):
    """Marginal background draw. Returns (value, clipped?)."""
    if neg == "clip":
        x = rng.normal(mu, sd)
        return max(0.0, x), bool(x < 0)
    return _truncnorm(rng, mu, sd, 0.0), False

def _draw_pair(rng, mu_k, sd_k, mu_b, sd_b, rho, neg):
    """(k, background) from a bivariate normal with correlation rho. Returns (k, bg, clipped?)."""
    s = np.sqrt(max(0.0, 1.0 - rho * rho))
    while True:
        z1, z2 = rng.standard_normal(2)
        kk = mu_k + sd_k * z1
        bb = mu_b + sd_b * (rho * z1 + s * z2)
        if kk < 0:
            continue
        if bb < 0:
            if neg == "clip":
                return float(kk), 0.0, True
            continue
        return float(kk), float(bb), False

def draw_kinetic(rng, groups, opts=None):
    """Return (base_cfg, background, params) for the requested groups; others nominal."""
    opts = opts or DEFAULT_OPTS
    D, G, ratio, f340 = 22.5, 2.8, 1.0, 1.0
    k = dict(K_NOM)
    bg = {m: dict(d) for m, d in rc.BACKGROUND.items()}
    joint = bool(opts["corr"]) and "k_measured" in groups and "background" in groups
    nclip = 0
    if "dose" in groups:
        D = rng.uniform(15, 30)
    if "G_level" in groups:
        u = rng.uniform(0.89, 1.11)          # Gε reading
        ln = rng.lognormal(0, 0.20)          # 8000/eps(Cl2•-,340): G = Gε / eps
        G = 2.8 * u * ln
        f340 = 1.0 / ln                      # implied multiplier on eps(Cl2•-, 340 nm)
    if "G_ratio" in groups:
        ratio = rng.lognormal(0, 0.10)
    if "k_measured" in groups and not joint:
        for t, sd in K_SD.items():
            k[t] = _truncnorm(rng, K_NOM[t], sd, 0.0)
    if "k_R5" in groups:
        k["R5"] = 2.2e9 * rng.lognormal(0, 0.78)   # sigma_ln matching a 91% relative SD
    if "k_R10" in groups:
        k["R10"] = 1.7e10 * 3 ** rng.uniform(-1, 1)
    if "k_closure" in groups:
        for t in ("R1", "R2", "R3", "R4", "R6", "R7"):
            k[t] = K_NOM[t] * 10 ** rng.uniform(-1, 1)
    if "background" in groups:
        if joint:
            for (m, s), t in PAIRS.items():
                k[t], bg[m][s], c = _draw_pair(rng, K_NOM[t], K_SD[t], rc.BACKGROUND[m][s],
                                               BG_SD[m][s], opts["rho"][(m, s)], opts["neg"])
                nclip += c
        else:
            # same iteration order as the original dict comprehension (Cr2+ e, Cr2+ Cl2, Cr3+ e, Cr3+ Cl2)
            for m in BG_SD:
                for s in BG_SD[m]:
                    bg[m][s], c = _draw_bg(rng, rc.BACKGROUND[m][s], BG_SD[m][s], opts["neg"])
                    nclip += c
    base = copy.deepcopy(rc.BASE)
    base["pulse_dose_Gy"] = D
    base["G_values_override"] = {"e_s-": G, "Cl2•-": G * ratio}
    base["rate_overrides"] = k
    return base, bg, dict(D=D, G=G, ratio=ratio, f340=f340, n_bg_clipped=int(nclip), **k)

def draw_optical(rng, groups, f340=1.0, opts=None):
    opts = opts or DEFAULT_OPTS
    if opts["cl2"] == "ratio":
        g = rng.lognormal(0, opts["shape_sd"]) if "eps_Cl2_400" in groups else 1.0
        eps_cl2 = 3400.0 * f340 * g          # eps(400) = eps(340) * band-shape ratio
    else:
        eps_cl2 = 3400 * rng.lognormal(0, 0.15) if "eps_Cl2_400" in groups else 3400.0
    l = rng.normal(0.5, 0.01) if "path_length" in groups else 0.5
    return eps_cl2, l

EXP = [rc.load_exp(f) for (_, _, _, _, f, _) in rc.CASES]

def simulate_all(args):
    base, bg = args
    ce_all, cc_all = [], []
    for (lab, lam, metal, c, f, role), (et, ea) in zip(rc.CASES, EXP):
        ce, cc, _ = rc.simulate_at(rc.case_config(metal, c, base, bg), et)   # 20,000 output points, as in run_cases
        ce_all.append(ce); cc_all.append(cc)
    return ce_all, cc_all

def calibrate_predict(ce_all, cc_all, eps_cl2_400, l, cal=None):
    """Closed-form eps_e per wavelength on the calibration traces of the series in cal[lam],
    then predict every trace."""
    cal = cal or DEFAULT_OPTS["cal"]
    epsc = {700: 0.0, 400: eps_cl2_400}
    eps_e = {}
    for lam in (700, 400):
        num = den = 0.0
        for i, (lab, lm, metal, c, f, role) in enumerate(rc.CASES):
            if lm == lam and role == "cal" and metal in cal[lam]:
                y = EXP[i][1] - l * epsc[lam] * cc_all[i]
                num += ce_all[i] @ y; den += l * (ce_all[i] @ ce_all[i])
        eps_e[lam] = max(0.0, num / den)   # physical constraint eps >= 0 (1-parameter NNLS)
    preds = [l * (eps_e[lm] * ce_all[i] + epsc[lm] * cc_all[i])
             for i, (lab, lm, *_ ) in enumerate(rc.CASES)]
    return eps_e, preds

def run_mc(groups, n, seed, procs=2, opts=None):
    opts = opts or DEFAULT_OPTS
    rng = np.random.default_rng(seed)
    kin_groups = [g for g in groups if g in KINETIC_GROUPS]
    draws = [draw_kinetic(rng, kin_groups, opts) for _ in range(n)]
    opt = [draw_optical(rng, groups, d[2]["f340"], opts) for d in draws]
    if kin_groups:
        with Pool(procs) as p:
            sims = p.map(simulate_all, [(b, bg) for b, bg, _ in draws], chunksize=4)
    else:
        b0, bg0, _ = draw_kinetic(rng, [], opts)
        nom = simulate_all((b0, bg0))
        sims = [nom] * n
    eps = np.zeros((n, 2)); P = [[] for _ in rc.CASES]
    for j, ((ce, cc), (ec, l)) in enumerate(zip(sims, opt)):
        e, preds = calibrate_predict(ce, cc, ec, l, opts["cal"])
        eps[j] = e[700], e[400]
        for i, p in enumerate(preds):
            P[i].append(p)
    P = [np.array(p) for p in P]
    params = [d[2] | {"eps_Cl2_400": o[0], "l": o[1]} for d, o in zip(draws, opt)]
    run_mc.last_sims = sims
    return eps, P, params

def make_opts(a):
    sel = {"both": ("Cr2+", "Cr3+"), "Cr3+": ("Cr3+",), "Cr2+": ("Cr2+",)}
    o = dict(DEFAULT_OPTS, corr=a.corr, neg=a.neg, cl2=a.cl2, shape_sd=a.shape_sd,
             cal={700: sel[a.cal700], 400: sel[a.cal400]})
    o["rho"] = load_rho() if a.corr else None
    return o

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["joint", "groups", "onegroup"])
    ap.add_argument("n", type=int)
    ap.add_argument("group", nargs="?")
    ap.add_argument("--corr", action="store_true")
    ap.add_argument("--neg", choices=["clip", "trunc"], default="clip")
    ap.add_argument("--cl2", choices=["independent", "ratio"], default="independent")
    ap.add_argument("--shape-sd", type=float, default=0.15)
    ap.add_argument("--cal400", choices=["both", "Cr3+", "Cr2+"], default="both")
    ap.add_argument("--cal700", choices=["both", "Cr3+", "Cr2+"], default="both")
    ap.add_argument("--tag", default="")
    ap.add_argument("--procs", type=int, default=2)
    a = ap.parse_args()
    opts = make_opts(a)
    sfx = f"_{a.tag}" if a.tag else ""
    ojs = opts_to_json(opts)
    print("options:", ojs, flush=True)
    t0 = time.time()
    if a.mode == "joint":
        eps, P, params = run_mc(KINETIC_GROUPS + OPTICAL_GROUPS, a.n, 1, a.procs, opts)
        CE = [np.array([s[0][i] for s in run_mc.last_sims]) for i in range(len(rc.CASES))]
        CC = [np.array([s[1][i] for s in run_mc.last_sims]) for i in range(len(rc.CASES))]
        np.savez(f"uq_joint{sfx}.npz", eps=eps, params=json.dumps(params), opts=ojs,
                 **{f"CE{i}": x for i, x in enumerate(CE)}, **{f"CC{i}": x for i, x in enumerate(CC)},
                 **{f"P{i}": p for i, p in enumerate(P)})
    elif a.mode == "onegroup":
        g = a.group; gi = (KINETIC_GROUPS + OPTICAL_GROUPS).index(g)
        eps, P, _ = run_mc([g], a.n, 100 + gi, a.procs, opts)
        f = pathlib.Path(f"uq_groups{sfx}.npz")
        old = dict(np.load(f)) if f.exists() else {}
        old[f"{g}__eps"] = eps
        for i, p in enumerate(P):
            old[f"{g}__P{i}"] = p
        old["opts"] = ojs
        np.savez(f, **old)
    elif a.mode == "groups":
        out = {"opts": ojs}
        for gi, g in enumerate(KINETIC_GROUPS + OPTICAL_GROUPS):
            eps, P, _ = run_mc([g], a.n, 100 + gi, a.procs, opts)
            out[f"{g}__eps"] = eps
            for i, p in enumerate(P):
                out[f"{g}__P{i}"] = p
            print(g, "done", round(time.time() - t0), "s", flush=True)
        np.savez(f"uq_groups{sfx}.npz", **out)
    print("finished", a.mode, a.n, round(time.time() - t0), "s")
