"""Post-process MC results: bands, residual metrics, source contributions, concentration
uncertainty, figures.

    python analyze_uq.py                # reads uq_joint.npz (+ uq_groups.npz if present)
    python analyze_uq.py --tag rev      # reads uq_joint_rev.npz (+ uq_groups_rev.npz if present)

Sampling/calibration options are read from the npz (written by uncertainty_quantification.py);
npz files from the submitted version carry none and are treated as the original defaults.
All outputs carry the same suffix (e.g. uq_trace_metrics_rev.csv, fig_700nm_pred_vs_meas_rev.png).

Revision 3 additions
  * Two band definitions, both reported with their empirical coverage:            [R2-7]
      model band       = 2.5-97.5 percentiles of the MC predictions (parametric only)
      predictive band  = nominal ± 1.96*sqrt(sd_model^2 + sigma_obs^2) (parametric + data scatter)
    Figures now draw both.
  * Pooled metrics per sample series (Cr2+, Cr3+) as well as combined.            [R2-5]
  * Digitization-scatter floor per trace: RMSE/sigma_obs and R2_ceiling, the R2 a
    perfect model would reach given the point scatter (1 - n*sigma_obs^2/SST).     [R2-6]
  * Unexplained (model-form) discrepancy, separated from propagated parametric SD:
      modelform_sd = sqrt(max(0, mean(res^2) - mean(sd_model^2) - sigma_obs^2))   [R2-7]
  * SD of absolute concentrations (e_s-, Cl2•-) next to SD of absorbance.          [R2-7]
  * Fraction of background draws clipped at zero.                                 [R2-7]
  * Larger fonts in all figures.                                                  [R2-10]
"""
import json, argparse, pathlib
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches
import run_cases as rc
import uncertainty_quantification as uq

ap = argparse.ArgumentParser()
ap.add_argument("--tag", default="")
args = ap.parse_args()
SFX = f"_{args.tag}" if args.tag else ""

INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
MODEL = "#2a78d6"           # categorical slot 1
CL2 = "#eb6834"             # slot 2 (Cl2•- contribution, 400 nm only)
FS = 12
plt.rcParams.update({"font.size": FS, "axes.titlesize": FS, "axes.labelsize": FS,
                     "xtick.labelsize": FS - 1, "ytick.labelsize": FS - 1,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "font.family": "DejaVu Sans"})
obs_sigma = rc.obs_sigma

J = np.load(f"uq_joint{SFX}.npz")
opts = uq.opts_from_json(str(J["opts"])) if "opts" in J.files else dict(uq.DEFAULT_OPTS)
print("options:", uq.opts_to_json(opts))

nom_eps, nom_P, _ = uq.run_mc([], 1, 0, opts=opts)
nom_P = [p[0] for p in nom_P]
nom_CE, nom_CC = uq.run_mc.last_sims[0]
eps_j = J["eps"]
Pj = [J[f"P{i}"] for i in range(len(rc.CASES))]
CEj = [J[f"CE{i}"] for i in range(len(rc.CASES))]
CCj = [J[f"CC{i}"] for i in range(len(rc.CASES))]
params = json.loads(str(J["params"]))
gpath = pathlib.Path(f"uq_groups{SFX}.npz")
G = np.load(gpath) if gpath.exists() else None
groups = uq.KINETIC_GROUPS + uq.OPTICAL_GROUPS

# ---------------- per-trace metrics and bands
rows, bands = [], []
for i, (lab, lam, metal, c, f, role) in enumerate(rc.CASES):
    t, A = uq.EXP[i]
    pn = nom_P[i]
    Amax = A.max()
    lo, hi = np.percentile(Pj[i], [2.5, 97.5], axis=0)
    sd_model = Pj[i].std(axis=0)
    s_obs = obs_sigma(t, A)
    sd_pred = np.sqrt(sd_model**2 + s_obs**2)
    res = A - pn
    m = rc.metrics(A, pn)
    sst = np.sum((A - A.mean())**2)
    mf2 = np.mean(res**2) - np.mean(sd_model**2) - s_obs**2
    rows.append(dict(case=lab, wavelength=lam, series=metal, role=role,
                     in_eps_fit=bool(role == "cal" and metal in opts["cal"][lam]),
                     n=m["n"], t_min_ns=float(t.min()), t_max_ns=float(t.max()),
                     RMSE=m["RMSE"], NRMSE_pct=100 * m["RMSE"] / Amax, R2=m["R2"], CCC=m["CCC"],
                     bias=m["bias"], bias_pct=100 * m["bias"] / Amax,
                     sigma_obs=s_obs, RMSE_over_sigma_obs=m["RMSE"] / s_obs,
                     R2_ceiling=1 - len(A) * s_obs**2 / sst,
                     mean_model_sd_pct=100 * sd_model.mean() / Amax,
                     rms_model_sd_pct=100 * np.sqrt(np.mean(sd_model**2)) / Amax,
                     modelform_sd_pct=100 * np.sqrt(max(0.0, mf2)) / Amax,
                     chi2_red=float(np.mean((res / sd_pred) ** 2)),
                     coverage95=float(np.mean(np.abs(res) <= 1.96 * sd_pred)),        # predictive band
                     coverage95_model=float(np.mean((A >= lo) & (A <= hi)))))         # model-only band
    bands.append((t, A, pn, lo, hi, sd_pred, res, s_obs, sd_model))
met = pd.DataFrame(rows)
met.to_csv(f"uq_trace_metrics{SFX}.csv", index=False)

pooled = []
for lam in (700, 400):
    for role in ("cal", "hold"):
        for series in ("both", "Cr2+", "Cr3+"):
            ii = [i for i, cse in enumerate(rc.CASES) if cse[1] == lam and cse[5] == role
                  and (series == "both" or cse[2] == series)]
            if not ii:
                continue
            A = np.concatenate([bands[i][1] for i in ii]); P = np.concatenate([bands[i][2] for i in ii])
            sd = np.concatenate([bands[i][5] for i in ii])
            lo = np.concatenate([bands[i][3] for i in ii]); hi = np.concatenate([bands[i][4] for i in ii])
            m = rc.metrics(A, P)
            sst = np.sum((A - A.mean())**2)
            noise = sum(len(bands[i][1]) * bands[i][7]**2 for i in ii)
            pooled.append(dict(wavelength=lam, set=role, series=series, n_traces=len(ii), **m,
                               R2_ceiling=1 - noise / sst,
                               sigma_obs_rms=float(np.sqrt(noise / len(A))),
                               coverage95=float(np.mean(np.abs(A - P) <= 1.96 * sd)),
                               coverage95_model=float(np.mean((A >= lo) & (A <= hi)))))
pooled = pd.DataFrame(pooled)
pooled.to_csv(f"uq_pooled_metrics{SFX}.csv", index=False)

# ---------------- absolute-concentration vs absorbance uncertainty (joint run)
conc_rows = []
for i, (lab, lam, metal, c, f, role) in enumerate(rc.CASES):
    Amax = uq.EXP[i][1].max()
    row = dict(case=lab, wavelength=lam, series=metal, role=role,
               abs_sd_rms_pct=100 * np.sqrt(np.mean(Pj[i].var(axis=0))) / Amax)
    for sp, arr, nom in (("e", CEj[i], nom_CE[i]), ("Cl2", CCj[i], nom_CC[i])):
        pk = nom.max()
        row[f"{sp}_peak_nominal_M"] = float(pk)
        row[f"{sp}_conc_sd_rms_pct"] = 100 * np.sqrt(np.mean(arr.var(axis=0))) / pk if pk > 0 else np.nan
        row[f"{sp}_conc_sd_at_first_point_pct"] = 100 * arr[:, 0].std() / nom[0] if nom[0] > 0 else np.nan
    conc_rows.append(row)
conc = pd.DataFrame(conc_rows)
conc.to_csv(f"uq_conc_uncertainty{SFX}.csv", index=False)

# ---------------- source contributions (group-wise OAT MC, if available) + joint
contrib = []
for lam in (700, 400):
    ii = [i for i, cse in enumerate(rc.CASES) if cse[1] == lam]
    Amax = {i: uq.EXP[i][1].max() for i in ii}
    if G is not None:
        for g in groups:
            if f"{g}__eps" not in G.files:
                continue
            V = np.concatenate([(G[f"{g}__P{i}"] / Amax[i]).var(axis=0) for i in ii])
            e = G[f"{g}__eps"][:, 0 if lam == 700 else 1]
            contrib.append(dict(wavelength=lam, group=g, rel_sd_pred_pct=100 * np.sqrt(V.mean()),
                                eps_e_sd_pct=100 * e.std() / e.mean()))
    Vj = np.concatenate([(Pj[i] / Amax[i]).var(axis=0) for i in ii])
    e = eps_j[:, 0 if lam == 700 else 1]
    contrib.append(dict(wavelength=lam, group="JOINT", rel_sd_pred_pct=100 * np.sqrt(Vj.mean()),
                        eps_e_sd_pct=100 * e.std() / e.mean()))
contrib = pd.DataFrame(contrib)
for lam in (700, 400):
    sub = contrib[(contrib.wavelength == lam) & (contrib.group != "JOINT")]
    if len(sub):
        tot = (sub.rel_sd_pred_pct ** 2).sum()
        contrib.loc[sub.index, "variance_share_pct"] = 100 * sub.rel_sd_pred_pct ** 2 / tot
contrib.to_csv(f"uq_source_contributions{SFX}.csv", index=False)

eps_summary = {lam: dict(nominal=float(nom_eps[0][k]), mean=float(eps_j[:, k].mean()),
                         sd=float(eps_j[:, k].std()),
                         p2_5=float(np.percentile(eps_j[:, k], 2.5)),
                         p97_5=float(np.percentile(eps_j[:, k], 97.5)))
               for k, lam in enumerate((700, 400))}
GD = np.array([p["G"] * p["D"] for p in params])
Gv = np.array([p["G"] for p in params])
eps_summary["G*eps_700"] = dict(mean=float((Gv * eps_j[:, 0]).mean()), sd=float((Gv * eps_j[:, 0]).std()))
eps_summary["corr(eps700, G*D)"] = float(np.corrcoef(eps_j[:, 0], GD)[0, 1])
eps_summary["corr(eps400, G*D)"] = float(np.corrcoef(eps_j[:, 1], GD)[0, 1])
# G(Cl2•-) * D * eps(Cl2•-, 400) sets the absolute Cl2•- absorbance at 400 nm (R2-4): report its spread
GDe_cl2 = np.array([p["G"] * p["ratio"] * p["D"] * p["eps_Cl2_400"] for p in params])
eps_summary["G(Cl2)*D*eps_Cl2(400) rel SD"] = float(GDe_cl2.std() / GDe_cl2.mean())
if all("n_bg_clipped" in p for p in params):
    eps_summary["bg_draws_clipped_fraction"] = float(sum(p["n_bg_clipped"] for p in params) / (4 * len(params)))
json.dump(eps_summary, open(f"uq_eps_summary{SFX}.json", "w"), indent=2)

# ---------------- one-file summary for comparing variants (compare_uq_variants.py)
def _pool_conc(lam, col):
    v = conc[conc.wavelength == lam][col].dropna()
    return float(np.sqrt(np.mean(v**2))) if len(v) else None
summary = dict(tag=args.tag, opts=json.loads(uq.opts_to_json(opts)), n_mc=int(len(params)),
               joint_pred_sd_pct={str(l): float(contrib[(contrib.wavelength == l) & (contrib.group == "JOINT")]
                                                .rel_sd_pred_pct.iloc[0]) for l in (700, 400)},
               eps=eps_summary,
               conc_sd_rms_pct={str(l): dict(e=_pool_conc(l, "e_conc_sd_rms_pct"),
                                             Cl2=_pool_conc(l, "Cl2_conc_sd_rms_pct")) for l in (700, 400)},
               pooled=pooled.to_dict(orient="records"))
json.dump(summary, open(f"uq_summary{SFX}.json", "w"), indent=2)

# ---------------- figures: predicted vs measured absorbance + residuals, one figure per wavelength
def _series_txt(s):
    return s.replace("+", "⁺").replace("2", "²").replace("3", "³")

def trace_grid(lam, fname):
    series = ["Cr2+", "Cr3+"]
    ii = {s: [i for i, cse in enumerate(rc.CASES) if cse[1] == lam and cse[2] == s] for s in series}
    ncol = max(len(v) for v in ii.values())
    fig = plt.figure(figsize=(3.1 * ncol, 8.6))
    outer = fig.add_gridspec(2, ncol, hspace=0.50, wspace=0.30)
    ymax = max(max(bands[i][1].max(), bands[i][2].max()) for v in ii.values() for i in v) * 1.08
    rmax = max(np.abs(bands[i][6]).max() for v in ii.values() for i in v) * 1.15
    for r, s in enumerate(series):
        for cidx, i in enumerate(ii[s]):
            lab, _, _, conc_mM, _, role = rc.CASES[i]
            t, A, pn, lo, hi, sdp, res, s_obs, sdm = bands[i]
            sub = outer[r, cidx].subgridspec(2, 1, height_ratios=[3, 1.2], hspace=0.18)
            ax = fig.add_subplot(sub[0]); axr = fig.add_subplot(sub[1], sharex=ax)
            ax.fill_between(t, pn - 1.96 * sdp, pn + 1.96 * sdp, color=MODEL, alpha=0.10, lw=0,
                            label="95% predictive band (model + data scatter)")
            ax.fill_between(t, lo, hi, color=MODEL, alpha=0.30, lw=0, label="95% model band (parameters only)")
            ax.plot(t, pn, color=MODEL, lw=2, label="model (frozen ε)")
            ax.plot(t, A, "o", ms=3.6, mfc="white", mec=INK, mew=0.9, label="measured")
            if lam == 400:
                ax.plot(t, rc.L_CM * rc.EPS_CL2[400] * nom_CC[i], color=CL2, lw=1.4, ls="--", label="Cl₂•⁻ part")
            ax.set_ylim(0, ymax); ax.grid(axis="y", color=GRID, lw=0.6)
            mrow = met.iloc[i]
            in_fit = s in opts["cal"][lam]
            tag = ("held-out" if role == "hold" else "calibration") if in_fit else "not in fit"
            ax.set_title(f"{conc_mM:.2f} mM {_series_txt(s)} · {tag}", fontsize=FS - 1, color=INK)
            ax.text(0.97, 0.95, f"R² {mrow.R2:.3f}\nNRMSE {mrow.NRMSE_pct:.1f}%", transform=ax.transAxes,
                    ha="right", va="top", fontsize=FS - 2, color=INK2)
            plt.setp(ax.get_xticklabels(), visible=False)
            axr.axhspan(-1.96 * s_obs, 1.96 * s_obs, color=MUTED, alpha=0.18, lw=0)
            axr.axhline(0, color=MUTED, lw=0.8)
            axr.plot(t, res, "o", ms=2.8, color=INK)
            axr.set_ylim(-rmax, rmax); axr.set_xlabel("Time after pulse (ns)")
            if cidx == 0:
                ax.set_ylabel("Absorbance"); axr.set_ylabel("Resid.")
            else:
                plt.setp(ax.get_yticklabels(), visible=False); plt.setp(axr.get_yticklabels(), visible=False)
            if r == 0 and cidx == 0:
                h, lbl = ax.get_legend_handles_labels()
    h.append(matplotlib.patches.Patch(color=MUTED, alpha=0.3))
    lbl.append("residual band: ±1.96σ data scatter")
    fig.legend(h, lbl, loc="upper center", ncol=3, frameon=False, fontsize=FS - 1, bbox_to_anchor=(0.5, 1.06))
    ep = eps_summary[lam]
    caltxt = " + ".join(_series_txt(s) for s in opts["cal"][lam])
    fig.suptitle(f"{lam} nm: ε(eₛ⁻) = {ep['nominal']:.0f} M⁻¹cm⁻¹ (one value, calibrated on ~1/3/5 mM {caltxt}, frozen)",
                 y=1.10, fontsize=FS + 1, color=INK)
    fig.savefig(fname, dpi=200, bbox_inches="tight"); plt.close(fig)

trace_grid(700, f"fig_700nm_pred_vs_meas{SFX}.png")
trace_grid(400, f"fig_400nm_pred_vs_meas{SFX}.png")

# ---------------- source-contribution figure (needs the group-wise run)
if G is not None and (contrib.group != "JOINT").any():
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    names = {"dose": "Pulse dose (15–30 Gy)", "G_level": "G-value (Gε reading + ε transfer)",
             "G_ratio": "G(Cl₂•⁻)/G(eₛ⁻) ratio", "k_measured": "Measured k (R8, R9, R11, R12)",
             "k_R5": "k R5 (Cl₂•⁻ disproportionation)", "k_R10": "k R10 (comproportionation)",
             "k_closure": "Estimated k (R1–R4, R6, R7)", "background": "Background decay rates",
             "eps_Cl2_400": ("ε(Cl₂•⁻) band shape 400/340 nm" if opts["cl2"] == "ratio" else "ε(Cl₂•⁻, 400 nm)"),
             "path_length": "Path length"}
    order = [g for g in groups if g in set(contrib.group)]
    for ax, lam in zip(axes, (700, 400)):
        sub = contrib[(contrib.wavelength == lam) & (contrib.group != "JOINT")].set_index("group").loc[order]
        y = np.arange(len(order))[::-1]
        ax.barh(y, sub.rel_sd_pred_pct, color=MODEL, height=0.6)
        for yy, v in zip(y, sub.rel_sd_pred_pct):
            ax.text(v + 0.05, yy, f"{v:.2f}", va="center", fontsize=FS - 2, color=INK2)
        ax.set_yticks(y); ax.set_yticklabels([names[g] for g in order])
        jt = contrib[(contrib.wavelength == lam) & (contrib.group == "JOINT")].rel_sd_pred_pct.iloc[0]
        ax.set_title(f"{lam} nm  (all sources jointly: {jt:.2f}%)", fontsize=FS, color=INK)
        ax.set_xlabel("Prediction SD, % of trace peak"); ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_xlim(0, contrib.rel_sd_pred_pct.max() * 1.25)
    fig.tight_layout(); fig.savefig(f"fig_uq_sources{SFX}.png", dpi=200, bbox_inches="tight"); plt.close(fig)
else:
    print(f"(no {gpath.name}: source-contribution figure skipped)")

pd.set_option("display.width", 240)
print(met.to_string(float_format=lambda x: f"{x:.4g}"))
print(pooled.to_string(float_format=lambda x: f"{x:.4g}"))
print(conc.to_string(float_format=lambda x: f"{x:.4g}"))
print(contrib.to_string(float_format=lambda x: f"{x:.3g}"))
print(json.dumps(eps_summary, indent=1))
