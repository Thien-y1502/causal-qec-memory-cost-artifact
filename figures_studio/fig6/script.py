from pathlib import Path
import csv
import sys
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent
PAPER_DIR = OUT.parent.parent
for cand in [OUT.parent, PAPER_DIR.parent / "_SHARED_Q1_STUDIO_V2"]:
    if (cand / "q1_figure_kit.py").exists():
        sys.path.insert(0, str(cand))
        break
from q1_figure_kit import OI, apply_style, style_axes, add_clean_lateral_callout, export_figure, place_top_legend

apply_style(preset="ieee_journal", base_font=9.5, title_font=10.5, tick_font=9.0, legend_font=9.0)

csv_path = OUT / "plot_data.csv"
rows = list(csv.DictReader(csv_path.open(encoding="utf-8")))
m = np.array([int(r["m"]) for r in rows])
f_q2 = np.array([float(r["q2_Fopt"]) for r in rows])
f_q3 = np.array([float(r["q3_Fopt"]) for r in rows])

fig, ax = plt.subplots(figsize=(7.16, 2.95), constrained_layout=True)
ax.axhline(1.0, color=OI["slate"], linestyle=":", linewidth=1.1)
ax.plot(m, f_q2, marker="o", markersize=6.2, markerfacecolor="white", markeredgewidth=1.6, linewidth=2.1, color=OI["blue"], label=r"$q = 2$")
ax.plot(m, f_q3, marker="s", markersize=6.0, markerfacecolor="white", markeredgewidth=1.6, linewidth=2.0, linestyle="--", color=OI["vermilion"], label=r"$q = 3$")

add_clean_lateral_callout(
    ax,
    xy=(4, f_q3[4]),
    xytext=(5.5, 0.0022),
    text=r"$F_{\mathrm{opt}} = q^{m-n}$ (integer $m$ only)",
    color=OI["slate"],
    side="right",
    ha="center",
    shrinkB=6.0,
    fontsize=9.0,
    bold=False,
)

ax.set_yscale("log")
ax.set_xticks(m)
ax.set_xlim(-0.25, 8.25)
ax.set_ylim(1e-4, 1.45)
ax.set_xlabel(r"Coherently retained syndrome qudits $m$ ($n = 8$)", fontsize=9.5)
ax.set_ylabel(r"Exact optimal fidelity $F_{\mathrm{opt}}$", fontsize=9.5)
ax.set_title("Prior-Art Clock\u2013Shift Memory Benchmark (" + r"$n=8$, $D=q^m$)", fontsize=10.2, pad=6)
style_axes(ax, grid="major")
ax.xaxis.grid(False)

place_top_legend(fig, ncol=2, y=1.01, fontsize=9.0)
export_figure(
    fig,
    OUT,
    "fig6",
    overleaf_pdf=PAPER_DIR / "overleaf_package" / "fig6.pdf",
    source_csvs=[csv_path],
    preset="ieee_journal",
    notes="Prior-art Weyl/clock-shift optimal fidelity scaling F_opt = q^(m-n) for n=8, q=2,3",
)
