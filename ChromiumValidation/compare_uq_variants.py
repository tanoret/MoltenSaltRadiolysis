"""
Side-by-side comparison of Monte Carlo variants (reads uq_summary*.json written by analyze_uq.py).

    python compare_uq_variants.py                 # every uq_summary*.json in this directory
    python compare_uq_variants.py "" corr ratio   # specific tags ("" = original, untagged run)
Writes uq_variant_comparison.csv.
"""
import json, sys, pathlib
import pandas as pd

if len(sys.argv) > 1:
    files = [pathlib.Path(f"uq_summary{'_' + t if t else ''}.json") for t in sys.argv[1:]]
else:
    files = sorted(pathlib.Path(".").glob("uq_summary*.json"))

rows = []
for f in files:
    s = json.load(open(f))
    o = s["opts"]
    row = dict(tag=s["tag"] or "(original)", n_mc=s["n_mc"], corr=o["corr"], neg=o["neg"], cl2=o["cl2"],
               shape_sd=o["shape_sd"], cal700="+".join(o["cal"]["700"]), cal400="+".join(o["cal"]["400"]),
               pred_sd_700_pct=s["joint_pred_sd_pct"]["700"], pred_sd_400_pct=s["joint_pred_sd_pct"]["400"],
               eps700_nom=s["eps"]["700"]["nominal"], eps700_sd_pct=100 * s["eps"]["700"]["sd"] / s["eps"]["700"]["mean"],
               eps400_nom=s["eps"]["400"]["nominal"], eps400_sd_pct=100 * s["eps"]["400"]["sd"] / s["eps"]["400"]["mean"],
               conc_e_sd_700_pct=s["conc_sd_rms_pct"]["700"]["e"], conc_Cl2_sd_400_pct=s["conc_sd_rms_pct"]["400"]["Cl2"],
               GDeps_Cl2_400_relsd_pct=100 * s["eps"].get("G(Cl2)*D*eps_Cl2(400) rel SD", float("nan")),
               bg_clipped_frac=s["eps"].get("bg_draws_clipped_fraction"))
    for p in s["pooled"]:
        k = f"{p['wavelength']}_{p['set']}_{p['series']}"
        row[f"cov_pred_{k}"] = p["coverage95"]
        row[f"cov_model_{k}"] = p["coverage95_model"]
    rows.append(row)

df = pd.DataFrame(rows)
df.to_csv("uq_variant_comparison.csv", index=False)
pd.set_option("display.width", 240); pd.set_option("display.max_columns", 200)
print(df.T.to_string())
