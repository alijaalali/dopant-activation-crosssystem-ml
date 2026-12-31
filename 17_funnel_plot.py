import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import DATA, FIG
from models import logit_act

h = json.load(open(DATA / "hierarchical_results.json"))
resid_sd = h["main"]["sd"]["residual"]["mean"]

db = pd.read_csv(DATA / "database.csv")
al = db[(db.system == "SiC") & (db.dopant == "Al")].copy()
al["log_time"] = np.log10(al.anneal_time_min)
al["log_conc"] = np.log10(al.implanted_conc_cm3)
al = al.dropna(subset=["activation_pct", "anneal_temp_C", "anneal_time_min", "implant_temp_C", "implanted_conc_cm3"])
al = al[(al.definition_class != "approximate") & (~al.two_step_anneal.fillna(False).astype(bool))].reset_index(drop=True)
al["y"] = logit_act(al.activation_pct)

grand_mean = al.y.mean()
rows = []
for s, g in al.groupby("source_id"):
    n = len(g)
    se = resid_sd / np.sqrt(n)
    rows.append({"source": s, "n": n, "mean_logit": g.y.mean(), "effect": g.y.mean() - grand_mean, "se": se})
rows = sorted(rows, key=lambda r: r["n"])
out = {"grand_mean_logit": float(grand_mean), "residual_sd_logit": float(resid_sd), "sources": rows}
json.dump(out, open(DATA / "funnel_results.json", "w"), indent=2)
for r in rows:
    print(r["source"], "n=", r["n"], "effect=", round(r["effect"], 2), "se=", round(r["se"], 2))

se_grid = np.linspace(0.05, max(r["se"] for r in rows) * 1.15, 100)
fig, ax = plt.subplots(figsize=(4.6, 4.0))
ax.plot(1.96 * se_grid, se_grid, color="gray", linestyle="--", linewidth=1)
ax.plot(-1.96 * se_grid, se_grid, color="gray", linestyle="--", linewidth=1)
ax.axvline(0, color="k", linewidth=0.8)
offsets = {"Saks2001_JAP": (4, -8), "Saks2004": (4, 8)}
for r in rows:
    ax.scatter(r["effect"], r["se"], color="black", s=40, zorder=3)
    ax.annotate(r["source"], (r["effect"], r["se"]), fontsize=6.5,
                xytext=offsets.get(r["source"], (4, 2)), textcoords="offset points")
ax.invert_yaxis()
ax.set_xlabel("Source effect (logit activation $-$ grand mean)")
ax.set_ylabel("Standard error (precision proxy, 1/$\\sqrt{n}$ scaled)")
ax.set_title(f"Funnel plot, {al.source_id.nunique()} sources of the\nhierarchical model (exploratory)", fontsize=9)
plt.tight_layout()
plt.savefig(FIG / "funnel_plot.png", dpi=150)
plt.savefig(FIG / "funnel_plot.pdf")
print("DONE")
