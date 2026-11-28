"""Schematic side-by-side animation: cylinder rolling down vs. double cone rolling up.

Left panel : a solid cylinder released from rest on a slope, rolling downward.
Right panel: a double cone on diverging V-rails, rolling toward the high end
             (centre of mass goes down the whole time).

Physics
-------
Cylinder  : solid cylinder, I = (1/2) m R²  → a = g sin θ / (1 + 1/2) = 2/3 g sin θ
Double-cone: speed from energy model in double_cone.py (Setup.v and rk4).

Output
------
figures/comparison.gif  (pillow writer)
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import Circle, FancyArrow

ROOT = Path(__file__).parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(exist_ok=True)

# Import physics from double_cone (no side effects when imported – main() is guarded)
sys.path.insert(0, str(ROOT))
from double_cone import Setup, rk4, G

# ── Style ──────────────────────────────────────────────────────────────────────
BG   = "#FAF7F0"
GRID = "#D8D0C0"
FG   = "#1F1D1A"
MUTED= "#6B6459"
BLUE = "#3A4F7A"
GREEN= "#1F6F6B"
ORANGE="#C0492F"
YELLOW="#B98900"

plt.rcParams.update({
    "font.family": "DejaVu Serif", "mathtext.fontset": "dejavuserif",
    "axes.titleweight": "bold", "font.size": 12,
})

# ── Simulation parameters ──────────────────────────────────────────────────────
FPS       = 20
N_FRAMES  = 80          # animation frames
HOLD      = 20          # extra frames at the end (cone/cylinder at rest at finish)
TOTAL     = N_FRAMES + HOLD

# ── Cylinder physics ───────────────────────────────────────────────────────────
SLOPE_DEG  = 15.0
SLOPE_RAD  = np.deg2rad(SLOPE_DEG)
CYL_R      = 1.5        # cm (visual only)
RAMP_LEN   = 30.0       # cm along the slope
# a = 2/3 g sin(theta),  x(t) = 1/2 a t², v(t) = a t
CYL_ACCEL  = 2.0 / 3.0 * G * np.sin(SLOPE_RAD)   # cm/s²
T_TOTAL_CYL = np.sqrt(2.0 * RAMP_LEN / CYL_ACCEL)

# ── Double-cone physics ────────────────────────────────────────────────────────
CONE_ANGLE = 44
cone = Setup(CONE_ANGLE)
X_END_CONE = 18.0       # cm from release (< x_tip = 26 cm)
t_rk4, x_rk4, v_rk4 = rk4(cone, X_END_CONE)
T_TOTAL_CONE = t_rk4[-1]

# Use the same simulated duration for both panels
T_SIM = min(T_TOTAL_CYL, T_TOTAL_CONE)

# Sample frames
frame_times = np.linspace(0, T_SIM, N_FRAMES)

# Cylinder: position along slope (cm from top)
cyl_s   = 0.5 * CYL_ACCEL * frame_times**2        # distance along ramp
cyl_phi = cyl_s / CYL_R                            # rolling angle

# Cone: position x from release
cone_x  = np.interp(frame_times, t_rk4, x_rk4)
cone_phi = np.interp(cone_x, x_rk4,
                     np.concatenate([[0],
                        np.cumsum(np.diff(x_rk4) / cone.r(x_rk4[:-1]))]))

# ── Figure layout ──────────────────────────────────────────────────────────────
fig, (ax_cyl, ax_cone) = plt.subplots(
    1, 2, figsize=(12, 6), dpi=100, facecolor=BG
)
fig.subplots_adjust(left=0.04, right=0.97, top=0.88, bottom=0.08, wspace=0.14)

fig.text(
    0.5, 0.96,
    "Drop something on a ramp — it goes down.  This object goes up.",
    ha="center", va="top", color=FG, fontsize=13, fontweight="bold",
)

# helper: style an axis
def _style(ax, title):
    ax.set_facecolor(BG)
    for sp in ax.spines.values():
        sp.set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.set_title(title, color=FG, fontsize=11, fontweight="bold", loc="center", pad=6)
    ax.set_xticks([])
    ax.set_yticks([])

# ═══════════════════════════════════════════════════════════════════════════════
# LEFT PANEL – Cylinder rolling DOWN
# ═══════════════════════════════════════════════════════════════════════════════
# Coordinate system: horizontal x, vertical y; ramp goes from upper-left to lower-right.
RAMP_DX = RAMP_LEN * np.cos(SLOPE_RAD)
RAMP_DY = RAMP_LEN * np.sin(SLOPE_RAD)

ax_cyl.set_xlim(-3, RAMP_DX + 3)
ax_cyl.set_ylim(-RAMP_DY - 3, 4)
ax_cyl.set_aspect("equal")
_style(ax_cyl, "Cylinder on a slope → rolls DOWN")

# Draw ramp surface
rx = np.array([0, RAMP_DX])
ry = np.array([0, -RAMP_DY])
ax_cyl.fill_between(rx, ry, ry - 3, color=ORANGE, alpha=0.18)
ax_cyl.plot(rx, ry, color=ORANGE, lw=3)

# Cylinder graphics
def cyl_centre(s):
    """Centre of cylinder when it has rolled distance s along the slope."""
    cx = s * np.cos(SLOPE_RAD) + CYL_R * np.sin(SLOPE_RAD)
    cy = -s * np.sin(SLOPE_RAD) + CYL_R * np.cos(SLOPE_RAD)
    return cx, cy

cx0, cy0 = cyl_centre(0)
cyl_body = Circle((cx0, cy0), CYL_R, fc=BLUE, ec="#B7C3D8", lw=1.5, alpha=0.9, zorder=4)
ax_cyl.add_patch(cyl_body)
spokes_cyl = [ax_cyl.plot([], [], color=BG, lw=1.5, zorder=5)[0] for _ in range(4)]
trail_cyl, = ax_cyl.plot([], [], color=GREEN, lw=2, zorder=3, alpha=0.7)
arrow_cyl = ax_cyl.annotate(
    "", xy=(cx0 + 2, cy0), xytext=(cx0, cy0),
    arrowprops=dict(arrowstyle="->", color=GREEN, lw=2),
    zorder=6,
)

# CM path (straight line along slope for cylinder)
label_cyl = ax_cyl.text(
    0.5, 0.05, "CM goes DOWN ↓", transform=ax_cyl.transAxes,
    ha="center", color=ORANGE, fontsize=10, fontweight="bold",
)

# ═══════════════════════════════════════════════════════════════════════════════
# RIGHT PANEL – Double cone rolling UP
# ═══════════════════════════════════════════════════════════════════════════════
# Side view: cone moves to the right, rails slope up gently.
X_VIEW = X_END_CONE + 4
H_MIN  = cone.H1 - 0.5
H_MAX  = cone.h(0) + cone.R + 1.5

ax_cone.set_xlim(-2, X_VIEW)
ax_cone.set_ylim(H_MIN, H_MAX)
ax_cone.set_aspect("equal")
_style(ax_cone, "Double cone on V-rails → rolls UP")

# Draw rails (side view: single line)
xr = np.array([0, X_END_CONE + 2])
ax_cone.fill_between(xr, H_MIN, cone.H(xr), color=ORANGE, alpha=0.15)
ax_cone.plot(xr, cone.H(xr), color=ORANGE, lw=3, label="rails")

# Dashed CM-height reference at start
ax_cone.axhline(cone.h(0), color=GREEN, lw=0.9, ls=":", alpha=0.5)

# Cone graphics (circle cross-section at contact height)
R0 = cone.R
cone_body = Circle((0, cone.h(0)), R0, fc=YELLOW, ec="#EBD48A", lw=1.5, alpha=0.88, zorder=4)
ax_cone.add_patch(cone_body)
spokes_cone = [ax_cone.plot([], [], color=BG, lw=1.5, zorder=5)[0] for _ in range(4)]
trail_cone, = ax_cone.plot([], [], color=GREEN, lw=2, zorder=3, alpha=0.7)

label_cone = ax_cone.text(
    0.02, 0.95, "CM goes DOWN ↓   ·   cone goes RIGHT →",
    transform=ax_cone.transAxes,
    ha="left", va="top", color=GREEN, fontsize=9.5, fontweight="bold",
)

# ── Arrow annotations (static) ─────────────────────────────────────────────────
ax_cyl.annotate(
    "HIGH", xy=(0.5, cy0 + 0.3), xytext=(0.5, cy0 + 0.3),
    color=MUTED, fontsize=8,
)
ax_cyl.annotate(
    "LOW", xy=(RAMP_DX - 1, -RAMP_DY + CYL_R + 0.5),
    xytext=(RAMP_DX - 1, -RAMP_DY + CYL_R + 0.5),
    color=MUTED, fontsize=8,
)

ax_cone.text(-1.8, cone.H(0) - 0.35, "LOW", color=MUTED, fontsize=8)
ax_cone.text(X_END_CONE + 0.3, cone.H(X_END_CONE) + 0.45, "HIGH", color=MUTED, fontsize=8)


# ── Draw function ──────────────────────────────────────────────────────────────
def draw(frame):
    i = min(frame, N_FRAMES - 1)

    # --- cylinder ---
    s   = cyl_s[i]
    phi = cyl_phi[i]
    cx, cy = cyl_centre(s)
    cyl_body.center = (cx, cy)
    # spokes
    for n, sp in enumerate(spokes_cyl):
        angle = phi + n * np.pi / 4
        sp.set_data(
            [cx - CYL_R * np.cos(angle), cx + CYL_R * np.cos(angle)],
            [cy - CYL_R * np.sin(angle), cy + CYL_R * np.sin(angle)],
        )
    # trail: CM path along slope
    ss = cyl_s[:i+1]
    tx = ss * np.cos(SLOPE_RAD) + CYL_R * np.sin(SLOPE_RAD)
    ty = -ss * np.sin(SLOPE_RAD) + CYL_R * np.cos(SLOPE_RAD)
    trail_cyl.set_data(tx, ty)

    # --- cone ---
    xc   = cone_x[i]
    phi_c= cone_phi[i]
    hc   = cone.h(xc)
    rc   = cone.r(xc)
    cone_body.center = (xc, hc)
    cone_body.set_radius(rc)
    for n, sp in enumerate(spokes_cone):
        angle = phi_c + n * np.pi / 4
        sp.set_data(
            [xc - rc * np.cos(angle), xc + rc * np.cos(angle)],
            [hc - rc * np.sin(angle), hc + rc * np.sin(angle)],
        )
    trail_cone.set_data(cone_x[:i+1], [cone.h(xx) for xx in cone_x[:i+1]])

    return []


# ── Save ───────────────────────────────────────────────────────────────────────
anim = FuncAnimation(fig, draw, frames=TOTAL, blit=False, interval=1000 // FPS)
out = FIG_DIR / "comparison.gif"
anim.save(str(out), writer=PillowWriter(fps=FPS))
plt.close(fig)

n_frames = TOTAL
print(f"Saved {out}  ({n_frames} frames, {FPS} fps, ~{n_frames/FPS:.1f} s)")
print("Left panel : cylinder rolling DOWN a 15° slope (blue circle, CM descends).")
print("Right panel: double cone rolling UP diverging rails (yellow circle, CM also descends).")
