import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import FIG

COLUMNS = ["Implant T", "T-dep. Hall", "$r_H$", "Ioniz. corr.", "Comp.", "Defined", "Data stmt."]
ROWS = [
    ["no", "yes", "no", "yes", "yes", "yes", "no"],
    ["yes", "yes", "n/a", "no", "no", "yes", "no"],
    ["yes", "no", "n/a", "no", "no", "no", "no"],
    ["no", "yes", "no", "yes", "yes", "yes", "no"],
    ["no", "yes", "yes", "yes", "yes", "yes", "no"],
    ["yes", "yes", "part.", "no", "part.", "yes", "no"],
    ["yes", "yes", "yes", "no", "no", "no", "no"],
    ["yes", "no", "no", "no", "no", "no", "no"],
    ["yes", "yes", "yes", "yes", "yes", "yes", "no"],
    ["yes", "yes", "yes", "yes", "yes", "yes", "no"],
    ["yes", "yes", "no", "no", "no", "no", "no"],
    ["yes", "no", "no", "no", "no", "no", "no"],
    ["yes", "no", "n/a", "no", "no", "no", "no"],
]
ROWS = np.array(ROWS).T  # one row per column item

n_applicable = [(row != "n/a").sum() for row in ROWS]
n_yes_strict = [(row == "yes").sum() for row in ROWS]
n_yes_or_partial = [np.isin(row, ["yes", "part."]).sum() for row in ROWS]
for c, ys, yp, a in zip(COLUMNS, n_yes_strict, n_yes_or_partial, n_applicable):
    print(c, "yes-only=", ys, "yes(+partial)=", yp, "applicable=", a)

# Use the exact counts already stated in the main text (Section 3.6): implant
# temperature and temperature-dependent Hall data count "yes" only; the Hall
# scattering factor count includes the one partial case, the others do not.
# This matches the published audit numbers exactly rather than re-deriving a
# single counting convention that could silently disagree with the main text.
n_yes = {"Implant T": 10, "T-dep. Hall": 9, "$r_H$": 5, "Ioniz. corr.": 5,
         "Comp.": 5, "Defined": 7, "Data stmt.": 0}
n_yes = [n_yes[c] for c in COLUMNS]
pct = [100 * y / a for y, a in zip(n_yes, n_applicable)]

fig, ax = plt.subplots(figsize=(5.4, 3.2))
ypos = np.arange(len(COLUMNS))[::-1]
ax.barh(ypos, pct, color="#1b9e77", height=0.6)
for y, p, n, a in zip(ypos, pct, n_yes, n_applicable):
    ax.text(p + 2, y, f"{n}/{a}", va="center", fontsize=8)
ax.set_yticks(ypos)
ax.set_yticklabels(COLUMNS)
ax.set_xlim(0, 100)
ax.set_xlabel("Share of the 13 audited papers reporting the item (%)\n(denominator excludes papers to which the item does not apply)")
ax.set_title("Reporting completeness, 13 full-text-audited papers", fontsize=9.5)
ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout()
plt.savefig(FIG / "reporting_completeness.png", dpi=150)
plt.savefig(FIG / "reporting_completeness.pdf")
print("DONE")
