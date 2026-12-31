import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

from common import FIG


def box(ax, x, y, w, h, text, fc="#f2f2f2", fs=8.4, bold=False):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.12",
                                 fc=fc, ec="#444444", lw=1.0))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal", linespacing=1.3)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", lw=1.0, color="#444444", shrinkA=0, shrinkB=0))


fig, ax = plt.subplots(figsize=(6.5, 6.6))
ax.set_xlim(0, 10)
ax.set_ylim(0, 11)
ax.axis("off")

box(ax, 4.8, 10.3, 7.0, 0.8, "62 candidate papers examined at the extraction stage (all 6 systems)", fc="#dce9f5", bold=True)

arrow(ax, 4.8, 9.9, 4.8, 9.3)
box(ax, 1.4, 8.6, 2.6, 1.0, "Full text read\n20 papers")
box(ax, 4.2, 8.6, 2.5, 1.0, "Abstract only\n7 papers")
box(ax, 6.9, 8.6, 2.3, 1.0, "Judged not\nrelevant\n4 papers")
box(ax, 8.8, 8.6, 1.8, 1.5, "Full text not\naccessible\n31 papers\n(not read)", fc="#f5e6e6", fs=7.8)
arrow(ax, 4.0, 9.9, 1.4, 9.1)
arrow(ax, 4.5, 9.9, 4.2, 9.1)
arrow(ax, 5.1, 9.9, 6.9, 9.1)
arrow(ax, 5.6, 9.9, 8.8, 9.35)

arrow(ax, 1.4, 8.1, 1.4, 7.3)
box(ax, 1.4, 6.5, 2.7, 1.3, "13 of these full-text\npapers extend the\nAl/4H-SiC compilation\n(the papers of Table S14)", fc="#dce9f5", fs=7.6)

arrow(ax, 1.4, 5.8, 1.4, 5.0)
box(ax, 0.75, 4.2, 2.3, 1.1, "Yielded usable\nrows\n11 papers\n(70 verified rows)", fc="#d9ead3", fs=7.6)
box(ax, 2.95, 4.0, 2.4, 1.4, "Yielded no usable\nrow\n2 papers (values only\nin a figure; one\nstructural study)", fc="#f5e6e6", fs=7.3)
arrow(ax, 1.1, 5.8, 0.75, 4.75)
arrow(ax, 1.75, 5.8, 2.9, 4.7)

arrow(ax, 0.75, 3.65, 0.75, 2.9)
box(ax, 0.9, 2.1, 2.9, 1.1, "Database: 137 rows,\n51 sources (97 SiC\nrows, 21 sources)", fc="#dce9f5", bold=True, fs=7.8)

box(ax, 7.8, 6.0, 3.9, 2.9,
    "Separate coverage audit (not a\nscreening funnel): a structured search\non 3 Nov 2026 repeated over Semantic\nScholar and OpenAlex, six queries,\n599 results (408 unique records).\nRetrieved 38 of the 51 database\nsources (75%); 370 records outside\nthe database, of which 156 concerned\nimplanted acceptors and 99 mention\nactivation with anneal conditions\n(not extracted).",
    fc="#fff2cc", fs=7.4)

ax.text(4.8, 0.3, "This is not a systematic review (Section 2.4 of the main text): the initial\ncompilation and the 13 SiC full-text papers were found by semantic and web search\nwithout a registered protocol; the coverage audit (right) documents how much of a\nlater, structured search the resulting database would have captured.",
        ha="center", va="center", fontsize=7.2, style="italic", wrap=True)

plt.tight_layout()
plt.savefig(FIG / "search_extraction_flow.png", dpi=150)
plt.savefig(FIG / "search_extraction_flow.pdf")
print("DONE")
