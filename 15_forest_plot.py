import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import DATA, FIG

h = json.load(open(DATA / "hierarchical_results.json"))
TERMS = [
    ("intercept", "Intercept"),
    ("implant_temp_C", "Implant temperature"),
    ("anneal_temp_C", "Anneal temperature"),
    ("log_time", "$\\log_{10}$ anneal time"),
    ("log_conc", "$\\log_{10}$ concentration"),
]

main = h["main"]["coef"]
no_lab = h["sensitivity"]["no_lab_effect"]

fig, ax = plt.subplots(figsize=(6.0, 3.2))
y = np.arange(len(TERMS))[::-1]
for i, (key, label) in enumerate(TERMS):
    c = main[key]
    mean, lo, hi = c["mean"], c["ci95"][0], c["ci95"][1]
    ax.errorbar(mean, y[i] + 0.12, xerr=[[mean - lo], [hi - mean]], fmt="o", color="#1b9e77",
                capsize=3, markersize=5, label="Source and laboratory" if i == 0 else None)
    if key == "implant_temp_C":
        m2 = no_lab["implant_T"]
        ax.errorbar(m2["mean"], y[i] - 0.12, xerr=[[m2["mean"] - m2["ci95"][0]], [m2["ci95"][1] - m2["mean"]]],
                     fmt="s", color="#d95f02", capsize=3, markersize=5, label="Source only (primary)")
ax.axvline(0, color="k", linestyle="--", linewidth=0.8)
ax.set_yticks(y)
ax.set_yticklabels([lab for _, lab in TERMS])
ax.set_xlabel("Coefficient, logit scale (per SD of covariate, 95% credible interval)")
ax.set_title(f"Hierarchical model coefficients ({h['main']['n_rows']} rows, {h['main']['n_sources']} sources)", fontsize=9)
fig.legend(loc="lower center", fontsize=8, ncol=2, frameon=False)
plt.tight_layout(rect=[0, 0.1, 1, 1])
plt.savefig(FIG / "forest_plot_hierarchical.png", dpi=150)
plt.savefig(FIG / "forest_plot_hierarchical.pdf")
print("DONE")
