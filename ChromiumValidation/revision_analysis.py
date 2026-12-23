"""
Deterministic (no Monte Carlo) analyses for the response to reviewers, ANUCENE-D-26-01632.

    python revision_analyses.py

Writes to ./revision_out/ :
  rev_windows.csv                   R2-8  time window / point count of every digitized trace, and
                                          the analyses that use it (all use the full trace)
  rev_calibration_variants.csv      R2-5  eps_e and pooled metrics, per sample series, for each choice
                                          of calibration series (published = both series)
  rev_trace_metrics_by_variant.csv  R2-5  per-trace metrics for each calibration choice
  rev_noise_floor.csv               R2-6  per-trace and pooled RMSE vs digitization scatter; R2 a
                                          perfect model would reach given that scatter (R2_ceiling)
  rev_heldout_leakage.csv           R2-6  held-out metrics when R8/R9/R11/R12 and backgrounds are
                                          re-derived WITHOUT the held-out concentrations
                                          (needs esi_fits.json from esi_regression.py; skipped otherwise)
  rev_heldout_leakage_params.csv    R2-6  the parameter sets used in that test
"""
import json, copy, pathlib
import numpy as np, pandas as pd
import run_cases as rc

OUT = pathlib.Path("revision_out"); OUT.mkdir(exist_ok=True)
BOTH = ("Cr2+", "Cr3+")
VARIANTS = {
    "A_published_both":       {700: BOTH,      400: BOTH},
    "B_Cr3only_400":          {700: BOTH,      400: ("Cr3+",)},
    "C_Cr3only_both":         {700: ("Cr3+",), 400: ("Cr3+",)},
    "D_Cr2only_400_diag":     {700: BOTH,      400: ("Cr2+",)},
}
pd.set_option("display.width", 240)
fmt = lambda x: f"{x:.4g}"

# --------------------------------------------------------------------------- R2-8 windows
def windows():
    rows = []
    for lab, lam, metal, c, f, role in rc.CASES:
        t, A = rc.load_exp(f)
        rows.append(dict(case=lab, file=f, role=role, n_points=len(t), t_first_ns=t.min(), t_last_ns=t.max(),
                         A_max=A.max(), used_for="calibration, metrics, UQ, plotting (full digitized trace)"))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "rev_windows.csv", index=False)
    print("\n=== R2-8: digitized time windows ===")
    print(df.drop(columns=["used_for"]).to_string(float_format=fmt))
    g = df.assign(lam=df.case.str[:3], series=df.case.str[4:8]).groupby(["lam", "series"])
    print(g.agg(t_first_min=("t_first_ns", "min"), t_last_max=("t_last_ns", "max"),
                points=("n_points", "sum")).to_string(float_format=fmt))

# --------------------------------------------------------------------------- R2-5 calibration variants
def pooled_rows(tag, glob, pooled):
    rows = []
    for k, m in pooled.items():
        lam, role = k[0], k[1]
        series = k[2] if len(k) == 3 else "both"
        rows.append(dict(variant=tag, wavelength=lam, set=role, series=series, eps_e=round(glob[lam]),
                         n_traces=m["n_traces"], n_points=m["n"], R2=m["R2"], CCC=m["CCC"], RMSE=m["RMSE"],
                         NRMSE_mean_pct=m["NRMSE_mean_pct"], bias=m["bias"]))
    return rows

def calibration_variants(sims):
    allrows, trace = [], []
    print("\n=== R2-5: calibration-series variants ===")
    for tag, cal in VARIANTS.items():
        df, glob, pooled, preds = rc.score(sims, cal_metals=cal)
        allrows += pooled_rows(tag, glob, pooled)
        trace.append(df.assign(variant=tag))
        print(f"{tag:24s} eps_e(700) = {glob[700]:7.0f}   eps_e(400) = {glob[400]:7.0f}   "
              f"ratio 400/700 = {glob[400] / glob[700]:.3f}")
    res = pd.DataFrame(allrows).sort_values(["variant", "wavelength", "set", "series"],
                                            ascending=[True, False, True, True])
    res.to_csv(OUT / "rev_calibration_variants.csv", index=False)
    pd.concat(trace).to_csv(OUT / "rev_trace_metrics_by_variant.csv", index=False)
    print(res.to_string(index=False, float_format=fmt))
    print("(ratio 400/700 can be compared with the e_s- band shape of the early-time spectrum, [4] Fig. 1A)")

# --------------------------------------------------------------------------- R2-6 noise floor
def noise_floor(sims):
    rows, prow = [], []
    for tag in ("A_published_both", "B_Cr3only_400"):
        df, glob, pooled, preds = rc.score(sims, cal_metals=VARIANTS[tag])
        per = []
        for s, p in zip(sims, preds):
            A, t = s["A"], s["t"]
            so = rc.obs_sigma(t, A)
            r = A - p
            sst = np.sum((A - A.mean())**2)
            m = rc.metrics(A, p)
            per.append(dict(variant=tag, case=s["label"], wavelength=s["lam"], series=s["metal"], role=s["role"],
                            n=len(A), sigma_obs=so, RMSE=m["RMSE"], RMSE_over_sigma=m["RMSE"] / so,
                            chi2_obs_only=float(np.mean((r / so)**2)), R2=m["R2"],
                            R2_ceiling=1 - len(A) * so**2 / sst, bias_over_sigma=m["bias"] / so,
                            _A=A, _r=r))
        rows += per
        for lam in (700, 400):
            for role in ("cal", "hold"):
                for series in ("both",) + BOTH:
                    sel = [x for x in per if x["wavelength"] == lam and x["role"] == role
                           and (series == "both" or x["series"] == series)]
                    if not sel:
                        continue
                    A = np.concatenate([x["_A"] for x in sel]); r = np.concatenate([x["_r"] for x in sel])
                    noise = sum(x["n"] * x["sigma_obs"]**2 for x in sel)
                    sst = np.sum((A - A.mean())**2)
                    prow.append(dict(variant=tag, case="POOLED", wavelength=lam, series=series, role=role,
                                     n=len(A), sigma_obs=np.sqrt(noise / len(A)), RMSE=np.sqrt(np.mean(r**2)),
                                     RMSE_over_sigma=np.sqrt(np.mean(r**2)) / np.sqrt(noise / len(A)),
                                     R2=1 - np.sum(r**2) / sst, R2_ceiling=1 - noise / sst))
    df = pd.DataFrame([{k: v for k, v in x.items() if not k.startswith("_")} for x in rows] + prow)
    df.to_csv(OUT / "rev_noise_floor.csv", index=False)
    print("\n=== R2-6: residuals vs digitization scatter (RMSE/sigma ~ 1 and R2 ~ R2_ceiling => at noise floor) ===")
    print(df.to_string(index=False, float_format=fmt))

# --------------------------------------------------------------------------- R2-6 held-out leakage
PAIRS = {("Cr2+", "e_s-"): "R11", ("Cr3+", "e_s-"): "R12", ("Cr2+", "Cl2•-"): "R8", ("Cr3+", "Cl2•-"): "R9"}

def param_set(fits, subset):
    """rate_overrides and background built from the esi_fits subset; missing combos keep published values.
    Negative intercepts are set to 0 (as for the published Cr3+ e_s- background)."""
    k = {}; bg = copy.deepcopy(rc.BACKGROUND); log = []
    for (m, s), rxn in PAIRS.items():
        f = fits.get(subset, {}).get(f"{m}|{s}")
        if f is None:
            log.append(dict(subset=subset, combo=f"{m}|{s}", reaction=rxn, k=None, bg=None, note="published (no fit)"))
            continue
        k[rxn] = f["slope"]; bg[m][s] = max(0.0, f["intercept"])
        log.append(dict(subset=subset, combo=f"{m}|{s}", reaction=rxn, k=f["slope"], bg_raw=f["intercept"],
                        bg=bg[m][s], n=f["n"], conc_mM=" ".join(f"{c:g}" for c in f["conc_mM"])))
    base = copy.deepcopy(rc.BASE); base["rate_overrides"] = k
    return base, bg, log

def heldout_leakage():
    p = rc.HERE / "esi_fits.json"
    if not p.exists():
        print("\n=== R2-6 held-out leakage test SKIPPED: run esi_regression.py first (needs data/esi_kobs.csv) ===")
        return
    fits = json.load(open(p))
    configs = {"P_published": (None, None, [])}
    for subset in ("all", "cal"):
        configs[f"OLS_{subset}"] = param_set(fits, subset)
    rows, logs = [], []
    for cname, (base, bg, log) in configs.items():
        logs += [dict(config=cname, **x) for x in log]
        sims = rc.simulate_cases(base, bg)
        for vtag in ("A_published_both", "B_Cr3only_400"):
            df, glob, pooled, preds = rc.score(sims, cal_metals=VARIANTS[vtag])
            for r in pooled_rows(vtag, glob, pooled):
                rows.append(dict(config=cname, **r))
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "rev_heldout_leakage.csv", index=False)
    pd.DataFrame(logs).to_csv(OUT / "rev_heldout_leakage_params.csv", index=False)
    print("\n=== R2-6: held-out metrics with k/background from all (OLS_all) vs calibration-only (OLS_cal) concentrations ===")
    print(pd.DataFrame(logs).to_string(index=False, float_format=fmt))
    h = res[res.set == "hold"].pivot_table(index=["variant", "wavelength", "series"], columns="config",
                                           values=["R2", "NRMSE_mean_pct"])
    print(h.to_string(float_format=fmt))
    print("OLS_all vs OLS_cal isolates the effect of the held-out concentrations on k and background;"
          "\nP_published vs OLS_all shows the effect of using Iwamatsu's reported k instead of our own regression.")

if __name__ == "__main__":
    windows()
    sims = rc.simulate_cases()
    calibration_variants(sims)
    noise_floor(sims)
    heldout_leakage()
    print(f"\nOutputs in {OUT.resolve()}")
