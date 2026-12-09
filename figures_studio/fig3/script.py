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
from q1_figure_kit import OI, apply_style, style_axes, export_figure, place_panel_top_legend

apply_style(preset="ieee_journal", base_font=9.5, title_font=10.5, tick_font=9.0, legend_font=9.0)

csv_path = OUT / "plot_data.csv"
rows = list(csv.DictReader(csv_path.open(encoding="utf-8")))
th_pts = np.array([float(r["theta"]) for r in rows])
r_pts = np.array([float(r["R_min_grid"]) for r in rows])
s3_pts = np.array([float(r["s3_analytic"]) for r in rows])

th = np.linspace(0.0, np.pi / 2.0, 400)
r_curve = (np.sin(th) ** 2) / np.sqrt(2.0)
s1_curve = np.sqrt(2.0) * np.sin(th)
s3_curve = np.sqrt(2.0) * (np.sin(th) ** 2)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.16, 3.25), constrained_layout=True)

# Panel (a)
ax1.plot(th, r_curve, color=OI["blue"], linewidth=2.1, label=r"$\sin^2\theta / \sqrt{2}$")
ax1.scatter(th_pts, r_pts, marker="s", s=46, color=OI["vermilion"], edgecolor=OI["black"], linewidth=0.6, zorder=5, label="Stored numerical checks")
ax1.set_xlim(0.0, np.pi / 2.0)
ax1.set_ylim(0.0, 0.76)
ax1.set_xticks([0.0, np.pi / 4.0, np.pi / 2.0])
ax1.set_xticklabels(["0", r"$\pi/4$", r"$\pi/2$"], fontsize=9.0)
ax1.set_yticks([0.0, 0.15, 0.30, 0.45, 0.60, 0.75])
ax1.set_xlabel(r"Encoding angle $\theta$ (rad)", fontsize=9.5)
ax1.set_ylabel("Minimum KL residual (Frobenius)", fontsize=9.5)
ax1.set_title("(a) Obstruction to classical recovery", fontsize=10.0, pad=6)
style_axes(ax1, grid="major")
ax1.xaxis.grid(False)

# Panel (b)
ax2.plot(th, s1_curve, color=OI["blue"], linewidth=2.1, label=r"$s_1 = s_2 = \sqrt{2}\sin\theta$")
ax2.plot(th, s3_curve, color=OI["green"], linestyle="--", linewidth=2.1, label=r"$s_3 = \sqrt{2}\sin^2\theta$")
ax2.scatter(th_pts, s3_pts, marker="o", s=46, color=OI["vermilion"], edgecolor=OI["black"], linewidth=0.6, zorder=5, label=r"Recorded $s_3$")
ax2.set_xlim(0.0, np.pi / 2.0)
ax2.set_ylim(0.0, 1.52)
ax2.set_xticks([0.0, np.pi / 4.0, np.pi / 2.0])
ax2.set_xticklabels(["0", r"$\pi/4$", r"$\pi/2$"], fontsize=9.0)
ax2.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4])
ax2.set_xlabel(r"Encoding angle $\theta$ (rad)", fontsize=9.5)
ax2.set_ylabel(r"Singular values of $T_{V_\theta}$", fontsize=9.5)
ax2.set_title("(b) Exact rank-certificate spectrum", fontsize=10.0, pad=6)
style_axes(ax2, grid="major")
ax2.xaxis.grid(False)

place_panel_top_legend(ax1, ncol=2, fontsize=8.4, title_above=False)
place_panel_top_legend(ax2, ncol=2, fontsize=8.2, title_above=False)
export_figure(
    fig,
    OUT,
    "fig3",
    overleaf_pdf=PAPER_DIR / "overleaf_package" / "fig3.pdf",
    source_csvs=[csv_path],
    preset="ieee_journal",
    notes="Streamed-isometry minimum KL residual and singular-value spectrum (fixed T_Vtheta y-label)",
)
