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
from q1_figure_kit import OI, apply_style, export_figure

apply_style(preset="ieee_journal", base_font=9.5, title_font=10.5, tick_font=9.0, legend_font=9.0)

csv_path = OUT / "plot_data.csv"
rows = list(csv.DictReader(csv_path.open(encoding="utf-8")))
r_theta = rows[1]
s1 = float(r_theta["s1"])
s2 = float(r_theta["s2"])
s3 = float(r_theta["s3"])

fig = plt.figure(figsize=(7.16, 3.05))

# Sphere mesh
u = np.linspace(0, 2 * np.pi, 48)
v = np.linspace(0, np.pi, 24)
xs = np.outer(np.cos(u), np.sin(v))
ys = np.outer(np.sin(u), np.sin(v))
zs = np.outer(np.ones_like(u), np.cos(v))

# Panel (a): Bloch sphere with equatorial kernel ring & n_z axis
ax1 = fig.add_subplot(1, 2, 1, projection="3d")
ax1.plot_wireframe(xs, ys, zs, rstride=3, cstride=4, color="#94A3B8", linewidth=0.45, alpha=0.55)
phi = np.linspace(0, 2 * np.pi, 200)
ax1.plot(np.cos(phi), np.sin(phi), np.zeros_like(phi), color=OI["vermilion"], linewidth=2.6, zorder=5)
ax1.plot([0, 0], [0, 0], [-1.30, 1.30], color=OI["slate"], linewidth=1.6, zorder=4)
ax1.plot([-1.25, 1.25], [0, 0], [0, 0], color="#CBD5E1", linewidth=0.7)
ax1.plot([0, 0], [-1.25, 1.25], [0, 0], color="#CBD5E1", linewidth=0.7)
ax1.text(0, 0, 1.38, r"$n_z$", ha="center", va="bottom", fontsize=9.5, color=OI["black"])
ax1.text(1.30, 0, -0.04, r"$n_x$", ha="left", va="center", fontsize=9.0, color=OI["slate"])
ax1.text(0, 1.30, -0.04, r"$n_y$", ha="center", va="bottom", fontsize=9.0, color=OI["slate"])
ax1.text2D(0.84, 0.76, r"$\ker(T_V)\cap\mathbb{S}^2$", transform=ax1.transAxes, ha="center", va="center", fontsize=8.8, fontweight="bold", color=OI["vermilion"])
ax1.set_xlim(-1.15, 1.15)
ax1.set_ylim(-1.15, 1.15)
ax1.set_zlim(-1.15, 1.15)
ax1.set_box_aspect((1, 1, 1))
ax1.view_init(elev=18, azim=35)
ax1.set_axis_off()
ax1.set_title(r"(a) Rank-deficient: $\ker(T_V)\cap \mathbb{S}^2 \neq \varnothing$", fontsize=10.0, pad=6)
ax1.text2D(0.5, -0.06, r"$V_{\mathrm{rep}}:\ \mathrm{rank}(T_V)=1,\ d_{\min}=1$",
           transform=ax1.transAxes, ha="center", va="top", fontsize=9.5, color=OI["blue"])

# Panel (b): SVD image ellipsoid T_{V_theta}(S^2)
ax2 = fig.add_subplot(1, 2, 2, projection="3d")
xe = s1 * xs
ye = s2 * ys
ze = s3 * zs
ax2.plot_surface(xe, ye, ze, rstride=2, cstride=2, color=OI["sky"], alpha=0.35, edgecolor=OI["blue"], linewidth=0.25)
ax2.scatter([0], [0], [0], color=OI["vermilion"], s=32, zorder=6)
ax2.plot([0, 0], [0, 0], [0, s3], color=OI["vermilion"], linewidth=2.2, zorder=6)
ax2.text(0.08, 0.08, s3 * 0.55, r"$s_{\min}$", ha="left", va="center", fontsize=9.2, fontweight="bold", color=OI["vermilion"])
ax2.text(-0.12, -0.12, -0.10, r"$0$", ha="right", va="top", fontsize=9.0, color=OI["slate"])
ax2.plot([-1.15, 1.15], [0, 0], [0, 0], color="#CBD5E1", linewidth=0.7)
ax2.plot([0, 0], [-1.15, 1.15], [0, 0], color="#CBD5E1", linewidth=0.7)
ax2.text(1.20, 0, -0.04, r"$n_x$", ha="left", va="center", fontsize=9.0, color=OI["slate"])
ax2.text(0, 1.20, -0.04, r"$n_y$", ha="center", va="bottom", fontsize=9.0, color=OI["slate"])
ax2.set_xlim(-1.05, 1.05)
ax2.set_ylim(-1.05, 1.05)
ax2.set_zlim(-1.05, 1.05)
ax2.set_box_aspect((1, 1, 1))
ax2.view_init(elev=18, azim=35)
ax2.set_axis_off()
ax2.set_title(r"(b) Full rank: $T_{V_\theta}(\mathbb{S}^2)$", fontsize=10.0, pad=6)
ax2.text2D(0.5, -0.06, rf"$\theta=0.7,\ s_{{\min}}={s3:.4f},\ d_{{\min}}=2$",
           transform=ax2.transAxes, ha="center", va="top", fontsize=9.5, color=OI["blue"])

fig.subplots_adjust(left=0.03, right=0.97, top=0.90, bottom=0.10, wspace=0.08)
export_figure(
    fig,
    OUT,
    "fig2",
    overleaf_pdf=PAPER_DIR / "overleaf_package" / "fig2.pdf",
    source_csvs=[csv_path],
    preset="ieee_journal",
    notes="Bloch domain rank-deficient kernel ring vs full-rank SVD image ellipsoid",
)
