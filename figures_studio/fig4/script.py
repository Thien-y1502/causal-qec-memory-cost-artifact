from pathlib import Path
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

th = np.linspace(0.0, np.pi / 2.0, 120)
nz = np.linspace(-1.0, 1.0, 120)
TH, NZ = np.meshgrid(th, nz)
R = np.sqrt((np.sin(TH) ** 2) * (1.0 - NZ ** 2) + (np.sin(TH) ** 4) * (NZ ** 2)) / np.sqrt(2.0)

fig = plt.figure(figsize=(7.25, 3.15))

# Panel (a): 3D exact residual surface
ax1 = fig.add_subplot(1, 2, 1, projection="3d")
ax1.plot_surface(TH, NZ, R, cmap="viridis", edgecolor="none", alpha=0.92, antialiased=True)
r_bnd = (np.sin(th) ** 2) / np.sqrt(2.0)
ax1.plot(th, np.ones_like(th), r_bnd, color=OI["vermilion"], linewidth=2.0, zorder=6)
ax1.plot(th, -np.ones_like(th), r_bnd, color=OI["vermilion"], linewidth=2.0, zorder=6)
ax1.set_xticks([0.0, np.pi / 4.0, np.pi / 2.0])
ax1.set_xticklabels(["0", r"$\pi/4$", r"$\pi/2$"], fontsize=9.0)
ax1.set_yticks([-1.0, 0.0, 1.0])
ax1.set_yticklabels(["-1", "0", "1"], fontsize=9.0)
ax1.set_zticks([0.0, 0.35, 0.70])
ax1.set_zticklabels(["0.00", "0.35", "0.70"], fontsize=9.0)
ax1.set_xlabel(r"$\theta$ (rad)", fontsize=9.5, labelpad=4)
ax1.set_ylabel(r"$n_z$", fontsize=9.5, labelpad=4)
ax1.set_zlabel(r"$\mathscr{R}(\theta,n_z)$", fontsize=9.5, labelpad=4)
ax1.view_init(elev=25, azim=-55)
ax1.set_title("(a) Exact residual surface", fontsize=10.0, pad=6)

# Panel (b): Contours
ax2 = fig.add_subplot(1, 2, 2)
levels = np.linspace(0.0, 0.72, 17)
cf = ax2.contourf(TH, NZ, R, levels=levels, cmap="viridis")
ax2.contour(TH, NZ, R, levels=levels[::2], colors="#E2E8F0", linewidths=0.55, alpha=0.8)
ax2.axhline(1.0, color=OI["vermilion"], linewidth=2.0, label=r"Boundary $n_z = \pm 1$")
ax2.axhline(-1.0, color=OI["vermilion"], linewidth=2.0)
ax2.text(0.18, 0.88, r"Boundary $n_z = +1$", ha="left", va="top", fontsize=8.8, fontweight="bold", color="white",
         bbox=dict(boxstyle="round,pad=0.2", facecolor="#1E293B", edgecolor=OI["vermilion"], alpha=0.82))
ax2.text(0.18, -0.88, r"Boundary $n_z = -1$", ha="left", va="bottom", fontsize=8.8, fontweight="bold", color="white",
         bbox=dict(boxstyle="round,pad=0.2", facecolor="#1E293B", edgecolor=OI["vermilion"], alpha=0.82))
ax2.set_xticks([0.0, np.pi / 4.0, np.pi / 2.0])
ax2.set_xticklabels(["0", r"$\pi/4$", r"$\pi/2$"], fontsize=9.0)
ax2.set_yticks([-1.0, 0.0, 1.0])
ax2.set_yticklabels(["-1", "0", "1"], fontsize=9.0)
ax2.set_xlabel(r"Encoding angle $\theta$ (rad)", fontsize=9.5)
ax2.set_ylabel(r"Bloch coordinate $n_z$", fontsize=9.5)
ax2.set_title("(b) Parameter-domain contours", fontsize=10.0, pad=6)
cbar = fig.colorbar(cf, ax=ax2, fraction=0.048, pad=0.04)
cbar.set_ticks([0.0, 0.2, 0.4, 0.6])
cbar.set_label(r"$\mathscr{R}(\theta, n_z)$", fontsize=9.5)
cbar.ax.tick_params(labelsize=9.0)

fig.tight_layout(w_pad=1.8)
export_figure(
    fig,
    OUT,
    "fig4",
    overleaf_pdf=PAPER_DIR / "overleaf_package" / "fig4.pdf",
    source_csvs=[csv_path],
    preset="ieee_journal",
    notes="Exact 3D KL residual surface and parameter-domain contour plot",
)
