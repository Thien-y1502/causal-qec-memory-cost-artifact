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
from q1_figure_kit import OI, apply_style, style_axes, ortho_callout, export_figure, place_top_legend

apply_style(preset="ieee_journal", base_font=9.5, title_font=10.5, tick_font=9.0, legend_font=9.0)

csv_path = OUT / "plot_data.csv"
rows = list(csv.DictReader(csv_path.open(encoding="utf-8")))
vals = np.array([float(r["s_min"]) for r in rows])
med = float(np.median(vals))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.16, 3.30))

# Panel (a): Histogram
bins = np.linspace(0.0, 1.40, 29)
ax1.hist(vals, bins=bins, color=OI["blue"], edgecolor="white", linewidth=0.65, alpha=0.92)
ax1.axvline(0.0, color=OI["vermilion"], linestyle=":", linewidth=1.8, label=r"Repetition control ($s_{\min}=0$)")
ax1.axvline(med, color=OI["black"], linestyle="--", linewidth=1.4, label=f"Sample median ({med:.4f})")
ortho_callout(
    ax1,
    f"Median = {med:.4f}\nmin = {vals.min():.4f}",
    xy=(med, 102),
    xytext=(1.05, 118),
    color=OI["slate"],
    mode="vh",
    fontsize=9.0,
    bold=False,
)
ax1.set_xlim(-0.04, 1.42)
ax1.set_ylim(0, 198)
ax1.set_xlabel(r"Least singular value $s_{\min}(T_V)$", fontsize=9.5)
ax1.set_ylabel("Haar isometries per bin", fontsize=9.5)
ax1.set_title("(a) Stored Haar sample (N = 2,000)", fontsize=10.0, pad=6)
style_axes(ax1, grid="major")
ax1.xaxis.grid(False)

# Panel (b): ECDF
s_sorted = np.sort(vals)
ecdf = np.arange(1, len(s_sorted) + 1) / len(s_sorted)
ax2.plot(s_sorted, ecdf, color=OI["green"], linewidth=2.1)
ax2.axvline(med, color=OI["black"], linestyle="--", linewidth=1.2)
ax2.scatter([med], [0.50], color=OI["vermilion"], edgecolor=OI["black"], s=52, zorder=5)
ortho_callout(
    ax2,
    f"50th pct = {med:.4f}",
    xy=(med, 0.50),
    xytext=(0.96, 0.34),
    color=OI["vermilion"],
    mode="vh",
    fontsize=9.0,
)
ax2.set_xlim(0.0, 1.42)
ax2.set_ylim(0.0, 1.04)
ax2.set_xlabel(r"Least singular value $s_{\min}(T_V)$", fontsize=9.5)
ax2.set_ylabel("Empirical cumulative fraction", fontsize=9.5)
ax2.set_title(r"(b) Empirical distribution of $s_{\min}$", fontsize=10.0, pad=6)
style_axes(ax2, grid="major")
ax2.xaxis.grid(False)

fig.tight_layout(w_pad=1.8)
place_top_legend(fig, ncol=2, y=1.01, fontsize=9.0)
export_figure(
    fig,
    OUT,
    "fig5",
    overleaf_pdf=PAPER_DIR / "overleaf_package" / "fig5.pdf",
    source_csvs=[csv_path],
    preset="ieee_journal",
    notes="2000 Haar isometries (seed 20261102) least singular value histogram and ECDF",
)
