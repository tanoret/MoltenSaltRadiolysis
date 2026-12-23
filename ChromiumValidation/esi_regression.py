"""
Linear regressions of observed pseudo-first-order rate coefficients vs [Cr]
(Iwamatsu et al. 2026, ESI Tables S2-S4), at 400 C.

    python esi_regression.py              # unweighted (as in the manuscript)
    python esi_regression.py --weighted   # weights 1/kobs_err^2 where kobs_err is given

Input: data/esi_kobs.csv, one row per tabulated k_obs value:
    series     Cr2+ or Cr3+    sample series (chromium salt added)
    transient  e or Cl2        e = solvated electron (700 nm decay), Cl2 = Cl2•- (400 nm decay)
    T_C        temperature, °C (only rows with T_C == 400 are used)
    conc_mM    chromium concentration, mM (0 allowed for a neat-salt row)
    kobs       observed pseudo-first-order rate coefficient, s^-1
    kobs_err   optional reported 1-sigma, s^-1
Lines beginning with # are ignored.

Each (series, transient) regression k_obs = intercept + slope*[Cr] gives
    slope     -> second-order k:  Cr2+/e -> R11, Cr3+/e -> R12, Cr2+/Cl2 -> R8, Cr3+/Cl2 -> R9
    intercept -> background pseudo-first-order rate (Table 1)
Two subsets are fitted:
    all : every concentration (what the manuscript used)
    cal : every concentration EXCEPT the held-out samples (those whose rounded value is 2 or 4 mM)
The slope-intercept correlation rho depends only on the concentrations (design matrix),
so it is defined even for a 2-point fit; standard errors need >= 3 points.

Output: esi_fits.json  (used by revision_analyses.py and by uncertainty_quantification.py --corr)
"""
import json, sys, pathlib
import numpy as np, pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "data" / "esi_kobs.csv"
OUT = HERE / "esi_fits.json"

COMBOS = {("Cr2+", "e_s-"): "R11", ("Cr3+", "e_s-"): "R12",
          ("Cr2+", "Cl2•-"): "R8", ("Cr3+", "Cl2•-"): "R9"}
HELD_OUT_ROUNDED = {2, 4}

# Values in the submitted manuscript (Table 1 / Table 7, uncertainty_quantification.BG_SD)
MANUSCRIPT = {("Cr2+", "e_s-"):  dict(k=4.1e10, k_sd=0.2e10, bg=2.2e7, bg_sd=4.0e6),
              ("Cr3+", "e_s-"):  dict(k=6.1e10, k_sd=0.3e10, bg=0.0,   bg_sd=1.6e7),
              ("Cr2+", "Cl2•-"): dict(k=7.2e9,  k_sd=0.3e9,  bg=3.3e6, bg_sd=9.9e5),
              ("Cr3+", "Cl2•-"): dict(k=1.4e9,  k_sd=0.1e9,  bg=1.9e6, bg_sd=3.6e5)}

def key(series, transient):
    return f"{series}|{transient}"

def _transient(v):
    v = str(v).strip()
    if v.lower().startswith("e"):
        return "e_s-"
    if v.lower().startswith("cl2"):
        return "Cl2•-"
    raise ValueError(f"unknown transient '{v}' (use e or Cl2)")

def linfit(conc_mM, kobs, err=None):
    """Least squares k_obs = b0 + b1*[Cr] with [Cr] in M. Returns dict."""
    x = np.asarray(conc_mM, float) * 1e-3
    y = np.asarray(kobs, float)
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    if err is not None:
        w = 1.0 / np.asarray(err, float) ** 2
        XtWX = X.T @ (w[:, None] * X)
        beta = np.linalg.solve(XtWX, X.T @ (w * y))
        cov_unit = np.linalg.inv(XtWX)          # absolute sigmas: cov = (X'WX)^-1
        s2 = 1.0
    else:
        XtX = X.T @ X
        beta = np.linalg.solve(XtX, X.T @ y)
        cov_unit = np.linalg.inv(XtX)
        dof = n - 2
        s2 = float(np.sum((y - X @ beta) ** 2) / dof) if dof > 0 else np.nan
    cov = s2 * cov_unit
    rho = float(cov_unit[0, 1] / np.sqrt(cov_unit[0, 0] * cov_unit[1, 1]))
    return dict(slope=float(beta[1]), intercept=float(beta[0]),
                se_slope=float(np.sqrt(cov[1, 1])) if np.isfinite(s2) else None,
                se_intercept=float(np.sqrt(cov[0, 0])) if np.isfinite(s2) else None,
                rho=rho, n=n, conc_mM=[float(c) for c in conc_mM],
                weighted=err is not None)

def fit_all(df, weighted=False):
    out = {"all": {}, "cal": {}}
    for (series, tr), rxn in COMBOS.items():
        d = df[(df.series == series) & (df.transient == tr)]
        if len(d) < 2:
            print(f"  ! {series}/{tr}: fewer than 2 rows, skipped (published values will be used)")
            continue
        for subset in ("all", "cal"):
            dd = d if subset == "all" else d[~np.round(d.conc_mM).astype(int).isin(HELD_OUT_ROUNDED)]
            if len(dd) < 2:
                print(f"  ! {series}/{tr} [{subset}]: fewer than 2 rows, skipped")
                continue
            err = dd.kobs_err.to_numpy(float) if (weighted and "kobs_err" in dd and dd.kobs_err.notna().all()) else None
            f = linfit(dd.conc_mM, dd.kobs, err)
            f["reaction"] = rxn
            out[subset][key(series, tr)] = f
    return out

def main():
    weighted = "--weighted" in sys.argv
    if not SRC.exists():
        sys.exit(f"Missing {SRC}. Use the pre-filled data/esi_kobs.csv and enter the "
                 f"k_obs values from Iwamatsu et al. (2026) ESI Tables S2-S4.")
    df = pd.read_csv(SRC, comment="#", skipinitialspace=True)
    df["series"] = df.series.str.strip()
    df["transient"] = df.transient.map(_transient)
    df = df[np.isclose(df.T_C.astype(float), 400.0)]
    df["kobs"] = pd.to_numeric(df.kobs, errors="coerce")
    if "kobs_err" in df:
        df["kobs_err"] = pd.to_numeric(df.kobs_err, errors="coerce")
    blank = df.kobs.isna()
    if blank.any():
        print(f"  ! {int(blank.sum())} row(s) at 400 C have no kobs and are ignored:")
        print(df[blank][["series", "transient", "conc_mM"]].to_string(index=False))
        df = df[~blank]
    fits = fit_all(df, weighted)
    json.dump(fits, open(OUT, "w"), indent=2)
    print(f"wrote {OUT}\n")
    print(f"{'combo':14s} {'subset':5s} {'n':>2s} {'slope (M-1 s-1)':>22s} {'manuscript k':>14s} "
          f"{'intercept (s-1)':>22s} {'manuscript bg':>16s} {'rho':>6s}")
    for (series, tr), rxn in COMBOS.items():
        ms = MANUSCRIPT[(series, tr)]
        for subset in ("all", "cal"):
            f = fits[subset].get(key(series, tr))
            if f is None:
                continue
            se_s = f"±{f['se_slope']:.2g}" if f["se_slope"] is not None else "±n/a"
            se_b = f"±{f['se_intercept']:.2g}" if f["se_intercept"] is not None else "±n/a"
            print(f"{series+'/'+tr:14s} {subset:5s} {f['n']:2d} {f['slope']:12.3e}{se_s:>10s} "
                  f"{ms['k']:9.2e}±{ms['k_sd']:.1g} {f['intercept']:12.3e}{se_b:>10s} "
                  f"{ms['bg']:9.2e}±{ms['bg_sd']:.1g} {f['rho']:6.2f}")
    print("\nCheck: the 'all' intercepts and their SEs should reproduce Table 1 / BG_SD. If they do not,"
          "\nthe CSV transcription (or the weighting) differs from what was used for the manuscript.")

if __name__ == "__main__":
    main()
