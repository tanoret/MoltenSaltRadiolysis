"""
Run all 19 Iwamatsu et al. (2026) traces with direct_integration.py and compare
predicted vs measured absorbance.

Observation model:  A(t) = l * [eps_e(lambda) * C_e(t) + eps_Cl2(lambda) * C_Cl2(t)]
  l = 0.5 cm; eps_Cl2(700) = 0; eps_Cl2(400) = 3400 M^-1 cm^-1 (fixed, aqueous, Hug 1981)
  eps_e(lambda) is the only optical parameter estimated from data.

Two estimation modes:
  per-trace : eps_e fitted to each trace separately (diagnostic only)
  global    : one eps_e per wavelength, fitted on the CALIBRATION set (Cr ~1, ~3, ~5 mM),
              frozen, then scored on the HELD-OUT set (~2, ~4 mM).
Since A is linear in eps_e, the least-squares estimate is closed form:
  eps_e = sum(C_e * (A - l*eps_Cl2*C_Cl2)) / (l * sum(C_e^2))

Revision 3 (response to ANUCENE-D-26-01632 reviews)
----------------------------------------------------
  * CASES file names match the data/ folder (700nm*/400nm* prefixes); legacy names are
    still accepted by load_exp() so older scripts (verification.py) run unchanged.
  * data/ path resolved relative to this file (scripts can be run from any directory).
  * simulate_cases() and score() are separated so eps_e can be re-calibrated on different
    subsets without re-integrating.
  * score(cal_metals=...) selects which sample series (Cr2+, Cr3+) calibrate eps_e at each
    wavelength (Reviewer 2, comment 5).
  * Pooled metrics are reported per sample series as well as combined (R2-5).
  * obs_sigma() (digitization-scatter estimate) lives here so all scripts share one copy.
Default behaviour of run() is unchanged: both series calibrate at both wavelengths.
"""
import json, copy, sys, pathlib, re
import numpy as np, pandas as pd
from scipy.interpolate import CubicSpline
import direct_integration as di

L_CM = 0.5
EPS_CL2 = {700: 0.0, 400: 3400.0}
HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data"
SERIES = ("Cr2+", "Cr3+")
CAL_BOTH = {700: SERIES, 400: SERIES}

BASE = {
    "kernel": "chloride",
    "temperature_K": 673.15,
    "radiation": "gamma",
    "pulse_dose_Gy": 22.5,          # midpoint of 15-30 Gy (Iwamatsu 2026)
    "density_g_cm3": 1.677,         # ESI Table S1, 400 C
    "pulse_width_s": 0.0,           # instantaneous pulse (see manuscript Sec. 3.3)
    "G_values_override": {"e_s-": 2.8, "Cl2•-": 2.8},
    "initial_concentrations": {"Cl-": 30.0},   # LiCl-KCl eutectic 58:42 mol% at 1.677 g/cm3
    "metals": {"chromium": {"Cr2+": 0.0, "Cr3+": 0.0, "Cr+": 0.0}},
}
# Background pseudo-first-order losses: intercepts of k_obs vs [Cr], ESI Tables S2-S4
BACKGROUND = {
    "Cr2+": {"e_s-": 2.2e7, "Cl2•-": 3.3e6},
    "Cr3+": {"e_s-": 0.0,   "Cl2•-": 1.9e6},
}

# (label, lambda, metal, [Cr] mM, file, role)
CASES = [
    ("700 Cr2+ 0.99", 700, "Cr2+", 0.99, "700nmAbsorbance1mMCr2.csv", "cal"),
    ("700 Cr2+ 2.09", 700, "Cr2+", 2.09, "700nmAbsorbance2mMCr2.csv", "hold"),
    ("700 Cr2+ 3.03", 700, "Cr2+", 3.03, "700nmAbsorbance3mMCr2.csv", "cal"),
    ("700 Cr2+ 4.00", 700, "Cr2+", 4.00, "700nmAbsorbance4mMCr2.csv", "hold"),
    ("700 Cr3+ 1.05", 700, "Cr3+", 1.05, "700nmAbsorbance1mMCr3.csv", "cal"),
    ("700 Cr3+ 2.02", 700, "Cr3+", 2.02, "700nmAbsorbance2mMCr3.csv", "hold"),
    ("700 Cr3+ 2.86", 700, "Cr3+", 2.86, "700nmAbsorbance3mMCr3.csv", "cal"),
    ("700 Cr3+ 3.81", 700, "Cr3+", 3.81, "700nmAbsorbance4mMCr3.csv", "hold"),
    ("700 Cr3+ 5.00", 700, "Cr3+", 5.00, "700nmAbsorbance5mMCr3.csv", "cal"),
    ("400 Cr2+ 0.99", 400, "Cr2+", 0.99, "400nmAbsorbance1mMCr2.csv", "cal"),
    ("400 Cr2+ 2.01", 400, "Cr2+", 2.01, "400nmAbsorbance2mMCr2.csv", "hold"),
    ("400 Cr2+ 3.01", 400, "Cr2+", 3.01, "400nmAbsorbance3mMCr2.csv", "cal"),
    ("400 Cr2+ 4.03", 400, "Cr2+", 4.03, "400nmAbsorbance4mMCr2.csv", "hold"),
    ("400 Cr2+ 4.99", 400, "Cr2+", 4.99, "400nmAbsorbance5mMCr2.csv", "cal"),
    ("400 Cr3+ 1.00", 400, "Cr3+", 1.00, "400nmAbsorbance1mMCr3.csv", "cal"),
    ("400 Cr3+ 2.02", 400, "Cr3+", 2.02, "400nmAbsorbance2mMCr3.csv", "hold"),
    ("400 Cr3+ 2.98", 400, "Cr3+", 2.98, "400nmAbsorbance3mMCr3.csv", "cal"),
    ("400 Cr3+ 3.91", 400, "Cr3+", 3.91, "400nmAbsorbance4mMCr3.csv", "hold"),
    ("400 Cr3+ 4.97", 400, "Cr3+", 4.97, "400nmAbsorbance5mMCr3.csv", "cal"),
]

def _legacy_name(f):
    """Map file names used by earlier revisions onto the current data/ names."""
    m = re.fullmatch(r"absorbance(\d)mMCr([23])\.csv", f)
    if m:
        return f"700nmAbsorbance{m.group(1)}mMCr{m.group(2)}.csv"
    m = re.fullmatch(r"Cl2Absorbance(\d)mMCr([23])\.csv", f)
    if m:
        return f"400nmAbsorbance{m.group(1)}mMCr{m.group(2)}.csv"
    return f

def load_exp(f):
    p = DATA / f
    if not p.exists():
        p = DATA / _legacy_name(f)
    d = pd.read_csv(p, skipinitialspace=True)
    x, y = d.iloc[:, 0].to_numpy(float), d.iloc[:, 1].to_numpy(float)
    o = np.argsort(x)          # same sort as earlier revisions (duplicate times keep their order)
    return x[o], y[o]

def obs_sigma(t, a):
    """Robust point-scatter estimate of a digitized trace: deviation of each interior point
    from the straight line through its two neighbours, MAD-scaled (1.4826) and corrected for
    the variance contributed by the two neighbours."""
    t, idx = np.unique(t, return_index=True); a = a[idx]
    w = (t[1:-1] - t[:-2]) / (t[2:] - t[:-2])
    d = a[1:-1] - ((1 - w) * a[:-2] + w * a[2:])
    return 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(1 + w**2 + (1 - w)**2).mean()

def case_config(metal, conc_mM, base=None, background=None):
    cfg = copy.deepcopy(base or BASE)
    cfg["metals"]["chromium"][metal] = conc_mM * 1e-3
    bg = (background or BACKGROUND)[metal]
    cfg["background_first_order_s^-1"] = dict(bg)
    return cfg

def simulate_at(cfg, exp_t_ns, n_out=20000):
    """Concentrations of e_s- and Cl2•- at experimental times. Exp t=0 is the end of the pulse."""
    sysm = di.build_system(cfg)
    tau_ns = cfg.get("pulse_width_s", 0.0) * 1e9
    t, Y, info = di.integrate_system(sysm, (exp_t_ns.max() + tau_ns + 1) * 1e-9, n_out=n_out)
    ts = t * 1e9 - tau_ns
    i = sysm.species_index
    ce = np.maximum(0, CubicSpline(ts, Y[:, i["e_s-"]])(exp_t_ns))
    cc = np.maximum(0, CubicSpline(ts, Y[:, i["Cl2•-"]])(exp_t_ns))
    return ce, cc, (t, Y, sysm, info)

def metrics(a, p):
    """bias = mean(predicted - measured): negative means the model under-predicts."""
    r = p - a
    cov = np.cov(a, p, ddof=0)[0, 1]
    return dict(n=len(a), RMSE=float(np.sqrt(np.mean(r**2))),
                R2=float(1 - np.sum(r**2) / np.sum((a - a.mean())**2)),
                r=float(np.corrcoef(a, p)[0, 1]),
                CCC=float(2 * cov / (a.var() + p.var() + (a.mean() - p.mean())**2)),
                bias=float(r.mean()))

def ls_eps(A, ce, cc, lam, eps_cl2=None, l=L_CM):
    ec = (eps_cl2 or EPS_CL2)[lam]
    y = A - l * ec * cc
    return float(ce @ y / (l * (ce @ ce)))

# ------------------------------------------------------------------ simulation / scoring
def simulate_cases(base=None, background=None):
    """Integrate every case once. Returns a list of dicts (one per CASES entry)."""
    sims = []
    for lab, lam, metal, c, f, role in CASES:
        et, ea = load_exp(f)
        ce, cc, _ = simulate_at(case_config(metal, c, base, background), et)
        sims.append(dict(label=lab, lam=lam, metal=metal, conc=c, role=role, file=f,
                         t=et, A=ea, ce=ce, cc=cc))
    return sims

def score(sims, cal_metals=None, eps_cl2=None, l=L_CM):
    """Calibrate one eps_e per wavelength on the calibration traces of the series in
    cal_metals[lam] (default: both series), freeze it, and score every trace.
    Returns (df, glob_eps, pooled, preds). pooled keys: (lam, role) and (lam, role, metal)."""
    cal_metals = cal_metals or CAL_BOTH
    eps_cl2 = eps_cl2 or EPS_CL2
    glob = {}
    for lam in (700, 400):
        cal = [s for s in sims if s["lam"] == lam and s["role"] == "cal" and s["metal"] in cal_metals[lam]]
        if not cal:
            raise ValueError(f"no calibration traces at {lam} nm for series {cal_metals[lam]}")
        A = np.concatenate([s["A"] for s in cal]); ce = np.concatenate([s["ce"] for s in cal])
        cc = np.concatenate([s["cc"] for s in cal])
        glob[lam] = ls_eps(A, ce, cc, lam, eps_cl2, l)
    rows, preds = [], []
    for s in sims:
        lam = s["lam"]
        e_own = ls_eps(s["A"], s["ce"], s["cc"], lam, eps_cl2, l)
        pred_g = l * (glob[lam] * s["ce"] + eps_cl2[lam] * s["cc"])
        pred_o = l * (e_own * s["ce"] + eps_cl2[lam] * s["cc"])
        mg, mo = metrics(s["A"], pred_g), metrics(s["A"], pred_o)
        preds.append(pred_g)
        in_fit = s["role"] == "cal" and s["metal"] in cal_metals[lam]
        rows.append(dict(case=s["label"], lam=lam, metal=s["metal"], role=s["role"], in_eps_fit=in_fit,
                         eps_own=round(e_own), R2_own=mo["R2"], eps_global=round(glob[lam]),
                         NRMSE_pct_global=100 * mg["RMSE"] / s["A"].max(),
                         **{f"{k}_global": v for k, v in mg.items()}))
    df = pd.DataFrame(rows)
    pooled = {}
    for lam in (700, 400):
        for role in ("cal", "hold"):
            for metal in (None,) + SERIES:
                ii = [i for i, s in enumerate(sims) if s["lam"] == lam and s["role"] == role
                      and (metal is None or s["metal"] == metal)]
                if not ii:
                    continue
                m = metrics(np.concatenate([sims[i]["A"] for i in ii]), np.concatenate([preds[i] for i in ii]))
                m["n_traces"] = len(ii)
                m["NRMSE_mean_pct"] = float(np.mean([100 * np.sqrt(np.mean((preds[i] - sims[i]["A"])**2))
                                                     / sims[i]["A"].max() for i in ii]))
                pooled[(lam, role) if metal is None else (lam, role, metal)] = m
    return df, glob, pooled, preds

def run(base=None, background=None, verbose=True, cal_metals=None):
    sims = simulate_cases(base, background)
    df, glob, pooled, preds = score(sims, cal_metals)
    for s, p in zip(sims, preds):
        s["pred_global"] = p
    if verbose:
        pd.set_option("display.width", 220)
        print(df.to_string(float_format=lambda x: f"{x:.4g}"))
        print("\nGlobal eps_e:", {k: round(v) for k, v in glob.items()})
        for k, v in pooled.items():
            print("pooled", k, {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()})
    return df, glob, pooled, sims

if __name__ == "__main__":
    df, glob, pooled, sims = run()
    df.to_csv("results_revision3.csv", index=False)
