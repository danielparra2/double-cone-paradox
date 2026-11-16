"""Double-cone paradox: energy model, RK4 integration and comparison with video data.

A double cone placed on two diverging, upward-sloping rails rolls "uphill".
Its centre of mass (CM) actually goes down: as the rails open, the contact
points move towards the tips of the cone and the cone sinks between the rails
faster than the rails rise.

Units: cm, s. The mass cancels out of every equation.

Run:
    python double_cone.py      # prints the checks and writes figures/*
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import Circle, Polygon
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).parent
FIG_DIR = ROOT / "figures"
DATA_DIR = ROOT / "data"

G = 980.0                 # cm/s^2
K_SOLID = 3.0 / 10.0      # I = (3/10) m R^2 for a solid double cone about its axis

# Palette (GitHub dark)
BG, GRID, FG, MUTED = "#0d1117", "#21262d", "#c9d1d9", "#8b949e"
GREEN, ORANGE, BLUE, YELLOW, PINK = "#39D353", "#F0883E", "#58A6FF", "#E3B341", "#F778BA"


# --------------------------------------------------------------------------
# Physics
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class Setup:
    """Large wooden cone and rails used in the experiment (cm, degrees)."""

    alpha_deg: float          # full opening angle between the rails
    R: float = 4.7            # radius of the cone at its equator
    Lc: float = 10.5          # height of each of the two cones (equator to tip)
    Lp: float = 55.0          # length of each rail
    H1: float = 4.0           # rail height at the vertex (low end)
    H2: float = 7.0           # rail height at the far end
    k: float = K_SOLID        # I / (m R^2)

    @property
    def half(self) -> float:
        return np.deg2rad(self.alpha_deg / 2.0)

    @property
    def rail_slope(self) -> float:
        """dH/dx: rise of the rails per unit distance along the bisector."""
        return (self.H2 - self.H1) / (self.Lp * np.cos(self.half))

    @property
    def sink_slope(self) -> float:
        """-dr/dx: how fast the rolling radius shrinks as the rails open."""
        return self.R / self.Lc * np.tan(self.half)

    @property
    def x_tip(self) -> float:
        """Distance at which the contact reaches the tips (r = 0)."""
        return self.Lc / np.tan(self.half)

    def r(self, x):
        """Rolling radius: distance from the axis to the contact points."""
        return self.R - self.sink_slope * x

    def H(self, x):
        """Height of the rails (and of the contact points)."""
        return self.H1 + self.rail_slope * x

    def h(self, x):
        """Height of the centre of mass."""
        return self.H(x) + self.r(x)

    def drop(self, x):
        """How far the CM has gone down since x = 0."""
        return (self.sink_slope - self.rail_slope) * x

    def inertia_factor(self, x):
        """1 + I / (m r^2): rotation takes a growing share as r shrinks."""
        return 1.0 + self.k * (self.R / self.r(x)) ** 2

    def v(self, x):
        """CM speed from energy conservation, starting at rest at x = 0."""
        return np.sqrt(np.clip(2.0 * G * self.drop(x), 0.0, None) / self.inertia_factor(x))

    def accel(self, x, v):
        """Equation of motion from dE/dt = 0 with E = g h + (1/2) F(x) v^2:

            x'' = [ g (sink - rail) - (1/2) F'(x) v^2 ] / F(x)
        """
        r = self.r(x)
        F = 1.0 + self.k * (self.R / r) ** 2
        dF = 2.0 * self.k * self.R**2 * self.sink_slope / r**3
        return (G * (self.sink_slope - self.rail_slope) - 0.5 * dF * v**2) / F

    def energy(self, x, v):
        """Mechanical energy per unit mass."""
        return G * self.h(x) + 0.5 * self.inertia_factor(x) * v**2


def rk4(setup: Setup, x_end: float, dt: float = 1e-4):
    """Classic fourth-order Runge-Kutta for (x, v), from rest until x = x_end."""

    def rhs(y):
        return np.array([y[1], setup.accel(y[0], y[1])])

    t, y = 0.0, np.array([0.0, 0.0])
    ts, ys = [t], [y]
    while y[0] < x_end:
        k1 = rhs(y)
        k2 = rhs(y + 0.5 * dt * k1)
        k3 = rhs(y + 0.5 * dt * k2)
        k4 = rhs(y + dt * k3)
        y = y + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        t += dt
        ts.append(t)
        ys.append(y)
    ys = np.array(ys)
    return np.array(ts), ys[:, 0], ys[:, 1]


# --------------------------------------------------------------------------
# Data
# --------------------------------------------------------------------------
def load_runs(angle: int) -> list[pd.DataFrame]:
    """Tracker runs of the large wooden cone; x is measured from the release point."""
    df = pd.read_csv(DATA_DIR / "velocity_runs.csv")
    df = df[(df.cone == "large_wood") & (df.angle_deg == angle)]
    runs = []
    for _, run in df.groupby("video"):
        run = run.assign(x=run.x_cm - run.x_cm.iloc[0]).dropna(subset=["v_cm_s"])
        runs.append(run[["t_s", "x", "v_cm_s"]].rename(columns={"v_cm_s": "v"}))
    return runs


def load_com() -> list[pd.DataFrame]:
    """Tracked CM paths, as displacement from the first tracked point."""
    df = pd.read_csv(DATA_DIR / "com_tracks.csv")
    tracks = []
    for _, tr in df.groupby("video"):
        tr = tr[tr.h_cm > 4.2]          # drop the frames after the cone leaves the rails
        tracks.append(pd.DataFrame({"x": tr.x_cm - tr.x_cm.iloc[0], "dh": tr.h_cm - tr.h_cm.iloc[0]}))
    return tracks


FIT_WINDOW = (0.3, 0.75)   # cm from the start, fraction of x_tip


def compare(angle: int) -> dict:
    """RMS error of the ideal model and a one-parameter fit of k = I/(m R^2)."""
    ideal = Setup(angle)
    runs = pd.concat(load_runs(angle))
    m = (runs.x > FIT_WINDOW[0]) & (runs.x < FIT_WINDOW[1] * ideal.x_tip)
    x, v = runs.x[m].to_numpy(), runs.v[m].to_numpy()

    def rmse(k):
        return float(np.sqrt(np.mean((Setup(angle, k=k).v(x) - v) ** 2)))

    fit = minimize_scalar(rmse, bounds=(0.05, 3.0), method="bounded")
    return dict(angle=angle, n=int(m.sum()), rmse_ideal=rmse(K_SOLID), k_fit=float(fit.x), rmse_fit=float(fit.fun))


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------
def style(ax, xlabel=None, ylabel=None, title=None):
    ax.set_facecolor(BG)
    for s in ax.spines.values():
        s.set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.grid(color=GRID, lw=0.6)
    if xlabel:
        ax.set_xlabel(xlabel, color=FG, fontsize=10)
    if ylabel:
        ax.set_ylabel(ylabel, color=FG, fontsize=10)
    if title:
        ax.set_title(title, color=FG, fontsize=11, loc="left", fontweight="bold")


def fig_velocity(results: list[dict]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), facecolor=BG)
    for ax, res in zip(axes.flat, results):
        angle = res["angle"]
        ideal, fit = Setup(angle), Setup(angle, k=res["k_fit"])
        for i, run in enumerate(load_runs(angle)):
            ax.plot(run.x, run.v, "o", ms=3, color=YELLOW, alpha=0.55, mew=0,
                    label="Tracker, 5 videos" if i == 0 else None)
        x = np.linspace(0, 0.97 * ideal.x_tip, 400)
        ax.plot(x, ideal.v(x), color=BLUE, lw=2, label="ideal model, I = (3/10) m R²")
        ax.plot(x, fit.v(x), color=PINK, lw=1.4, ls="--", label=f"fit, I = {res['k_fit']:.2f} m R²")
        ax.axvspan(FIT_WINDOW[0], FIT_WINDOW[1] * ideal.x_tip, color=FG, alpha=0.04, lw=0)
        style(ax, "distance from release x (cm)", "CM speed (cm/s)",
              f"opening angle {angle}°   ·   RMS error {res['rmse_ideal']:.1f} cm/s")
        ax.set_xlim(0, ideal.x_tip)
        ax.set_ylim(0, 62)
        ax.legend(fontsize=8, facecolor=BG, edgecolor=GRID, labelcolor=FG, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "velocity_vs_angle.png", dpi=150, facecolor=BG)
    plt.close(fig)


def fig_com() -> None:
    s = Setup(44)
    fig, ax = plt.subplots(figsize=(8, 4.6), facecolor=BG)
    x = np.linspace(0, 14, 50)
    ax.plot(x, s.rail_slope * x, color=ORANGE, lw=2, label="rails (model): going up")
    ax.plot(x, -s.drop(x), color=GREEN, lw=2, label="centre of mass (model): going down")
    slopes = []
    for i, tr in enumerate(load_com()):
        ax.plot(tr.x, tr.dh, "o", ms=3.5, color=YELLOW, alpha=0.7, mew=0,
                label="centre of mass, Tracker (4 videos)" if i == 0 else None)
        slopes.append(np.polyfit(tr.x, tr.dh, 1)[0])
    ax.axhline(0, color=MUTED, lw=0.8, ls=":")
    style(ax, "horizontal displacement (cm)", "change in height (cm)",
          "The rails go up, the centre of mass goes down")
    ax.legend(fontsize=9, facecolor=BG, edgecolor=GRID, labelcolor=FG, loc="lower left")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "com_descent.png", dpi=150, facecolor=BG)
    plt.close(fig)
    return slopes


def fig_paradox_map() -> None:
    s0 = Setup(44)
    alpha = np.linspace(0, 90, 300)
    critical = s0.R / s0.Lc * np.tan(np.deg2rad(alpha / 2))
    fig, ax = plt.subplots(figsize=(8, 4.6), facecolor=BG)
    ax.fill_between(alpha, 0, critical, color=GREEN, alpha=0.18, lw=0)
    ax.fill_between(alpha, critical, 0.4, color=ORANGE, alpha=0.12, lw=0)
    ax.plot(alpha, critical, color=FG, lw=1.8)
    for a in (34, 44, 54, 64):
        ax.plot(a, Setup(a).rail_slope, "o", color=YELLOW, ms=8, mec=BG)
        ax.annotate(f"{a}°", (a, Setup(a).rail_slope), textcoords="offset points", xytext=(0, 9),
                    ha="center", color=YELLOW, fontsize=9)
    ax.text(76, 0.15, "cone rolls “uphill”\n(CM goes down)", color=GREEN, fontsize=11, ha="center")
    ax.text(22, 0.27, "cone rolls back\nto the vertex", color=ORANGE, fontsize=11, ha="center")
    ax.text(49, 0.225, "slope = (R / Lc) tan(α/2)", color=FG, fontsize=9, rotation=27)
    ax.set_xlim(0, 90)
    ax.set_ylim(0, 0.4)
    style(ax, "opening angle of the rails α (degrees)", "slope of the rails  dH/dx",
          "When does the paradox happen?  (this cone: R/Lc = 0.45)")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "paradox_map.png", dpi=150, facecolor=BG)
    plt.close(fig)


# --------------------------------------------------------------------------
# Animation
# --------------------------------------------------------------------------
def animate(angle: int = 44, k_fit: float | None = None, x_end: float = 20.0,
            n_move: int = 110, n_hold: int = 40, fps: int = 25) -> None:
    s = Setup(angle)
    t, x, v = rk4(s, x_end)
    frames_t = np.linspace(0, t[-1], n_move)
    X = np.interp(frames_t, t, x)
    V = np.interp(frames_t, t, v)
    # rolling without slipping: d(phi) = dx / r(x)
    PHI = np.interp(X, x, np.concatenate([[0], np.cumsum(np.diff(x) / s.r(x[:-1]))]))
    slow = (n_move / fps) / t[-1]

    runs, tracks = load_runs(angle), load_com()
    xs = np.linspace(0, x_end, 300)

    fig = plt.figure(figsize=(12, 7.5), dpi=80, facecolor=BG)
    gs = fig.add_gridspec(3, 2, width_ratios=[1.3, 1], height_ratios=[1.0, 1.5, 0.11],
                          left=0.045, right=0.985, top=0.865, bottom=0.08, hspace=0.3, wspace=0.14)
    ax_side = fig.add_subplot(gs[0, 0])
    ax_top = fig.add_subplot(gs[1, 0])
    ax_bar = fig.add_subplot(gs[2, 0])
    gs_r = gs[:, 1].subgridspec(2, 1, hspace=0.42)
    ax_v = fig.add_subplot(gs_r[0])
    ax_h = fig.add_subplot(gs_r[1])

    fig.text(0.045, 0.95, "THE DOUBLE-CONE PARADOX", color=FG, fontsize=19, fontweight="bold")
    fig.text(0.045, 0.912, f"model vs. video tracking  ·  rails opening at {angle}°  ·  slow motion ×{slow:.1f}",
             color=MUTED, fontsize=10.5)
    punch = fig.text(0.985, 0.93, "", color=GREEN, fontsize=14, fontweight="bold", ha="right")

    # --- side view -------------------------------------------------------
    xlim = (-s.R - 1.5, x_end + s.R + 1.5)
    ax_side.set_xlim(*xlim)
    ax_side.set_ylim(1.5, s.H1 + 2 * s.R + 1.2)
    ax_side.set_aspect("equal")
    style(ax_side, title="Side view: the cone climbs the rails")
    ax_side.grid(False)
    ax_side.set_yticks([])
    ax_side.tick_params(labelbottom=False, length=0)
    xr = np.array([0, xlim[1]])
    ax_side.fill_between(xr, 1.5, s.H(xr), color=ORANGE, alpha=0.13, lw=0, zorder=3)
    ax_side.plot(xr, s.H(xr), color=ORANGE, lw=3, zorder=5, solid_capstyle="round")
    ax_side.axhline(s.h(0), color=GREEN, lw=0.9, ls=":", alpha=0.7, xmin=0.02, xmax=0.98)
    ax_side.axhline(s.H1, color=ORANGE, lw=0.9, ls=":", alpha=0.7, xmin=0.02, xmax=0.98)
    body = Circle((0, s.h(0)), s.R, fc="#d9b98a", ec="#f3dfbf", lw=1.5, alpha=0.9, zorder=2)
    roll = Circle((0, s.h(0)), s.R, fc="none", ec=BG, lw=1.1, ls=(0, (3, 2)), zorder=4)
    ax_side.add_patch(body)
    ax_side.add_patch(roll)
    spokes = [ax_side.plot([], [], color="#8a6a3c", lw=1.2, zorder=3)[0] for _ in range(3)]
    trail_cm, = ax_side.plot([], [], color=GREEN, lw=2.6, zorder=7)
    dot_cm, = ax_side.plot([], [], "o", color=GREEN, ms=9, mec="white", mew=1.2, zorder=8)
    dot_ct, = ax_side.plot([], [], "o", color=ORANGE, ms=7, mec="white", mew=1, zorder=8)
    txt_cm = ax_side.text(xlim[0] + 0.6, s.H1 + 2 * s.R + 0.2, "", color=GREEN, fontsize=11, fontweight="bold", va="top")
    txt_rl = ax_side.text(xlim[0] + 0.6, 2.0, "", color=ORANGE, fontsize=11, fontweight="bold")

    # --- top view --------------------------------------------------------
    ax_top.set_xlim(*xlim)
    ax_top.set_ylim(-s.Lc - 0.8, s.Lc + 0.8)
    ax_top.set_aspect("equal")
    style(ax_top, title="Top view: the contact points slide towards the tips")
    ax_top.grid(False)
    ax_top.set_yticks([])
    ax_top.tick_params(labelbottom=False, length=0)
    for sign in (1, -1):
        ax_top.plot(xr, sign * xr * np.tan(s.half), color=ORANGE, lw=3, zorder=3, solid_capstyle="round")
    rhomb = Polygon(np.zeros((4, 2)), closed=True, fc="#d9b98a", ec="#f3dfbf", lw=1.5, alpha=0.9, zorder=2)
    ax_top.add_patch(rhomb)
    axis_ln, = ax_top.plot([], [], color="#8a6a3c", lw=1, ls="--", zorder=2)
    contacts, = ax_top.plot([], [], "o", color=ORANGE, ms=8, mec="white", mew=1, zorder=5)
    cm_top, = ax_top.plot([], [], "o", color=GREEN, ms=8, mec="white", mew=1.2, zorder=6)
    txt_r = ax_top.text(xlim[0] + 0.6, s.Lc + 0.2, "", color=FG, fontsize=10.5, va="top")

    # --- energy bar ------------------------------------------------------
    e_total = G * s.drop(x_end)
    ax_bar.set_xlim(0, 1)
    ax_bar.set_ylim(0, 1)
    ax_bar.set_facecolor(GRID)
    ax_bar.set_xticks([])
    ax_bar.set_yticks([])
    for sp in ax_bar.spines.values():
        sp.set_visible(False)
    bar_tr = ax_bar.barh(0.5, 0, height=1, color=BLUE)[0]
    bar_rot = ax_bar.barh(0.5, 0, height=1, color=PINK)[0]
    kw = dict(transform=ax_bar.transAxes, fontsize=10, va="bottom")
    ax_bar.text(0.0, 1.25, "Released potential energy becomes", color=FG, **kw)
    ax_bar.text(0.455, 1.25, "translation", color=BLUE, fontweight="bold", **kw)
    ax_bar.text(0.605, 1.25, "+ rotation", color=PINK, fontweight="bold", **kw)

    # --- speed vs position ----------------------------------------------
    style(ax_v, "distance from release x (cm)", "CM speed (cm/s)", "Speed of the centre of mass")
    ax_v.set_xlim(0, x_end + 3)
    ax_v.set_ylim(0, 46)
    ax_v.plot(xs, s.v(xs), color=BLUE, lw=1, alpha=0.3)
    line_v, = ax_v.plot([], [], color=BLUE, lw=2.4, label="ideal model, I = (3/10) m R²")
    if k_fit:
        ax_v.plot(xs, Setup(angle, k=k_fit).v(xs), color=PINK, lw=1.3, ls="--", label=f"fit, I = {k_fit:.2f} m R²")
    pts_v, = ax_v.plot([], [], "o", ms=3.5, color=YELLOW, alpha=0.75, mew=0, label="Tracker, 5 videos")
    head_v, = ax_v.plot([], [], "o", color=BLUE, ms=7, mec="white", mew=1)
    ax_v.legend(fontsize=8.5, facecolor=BG, edgecolor=GRID, labelcolor=FG, loc="lower center", ncols=1)
    run_x = np.concatenate([r.x.to_numpy() for r in runs])
    run_v = np.concatenate([r.v.to_numpy() for r in runs])

    # --- heights ---------------------------------------------------------
    style(ax_h, "distance from release x (cm)", "change in height (cm)", "Rails up, centre of mass down")
    ax_h.set_xlim(0, x_end + 3)
    ax_h.set_ylim(-2.9, 1.7)
    ax_h.axhline(0, color=MUTED, lw=0.8, ls=":")
    ax_h.plot(xs, s.rail_slope * xs, color=ORANGE, lw=1, alpha=0.3)
    ax_h.plot(xs, -s.drop(xs), color=GREEN, lw=1, alpha=0.3)
    line_rail, = ax_h.plot([], [], color=ORANGE, lw=2.4, label="rails (model)")
    line_cm, = ax_h.plot([], [], color=GREEN, lw=2.4, label="centre of mass (model)")
    pts_h, = ax_h.plot([], [], "o", ms=3.5, color=YELLOW, alpha=0.75, mew=0, label="centre of mass, Tracker")
    ax_h.legend(fontsize=8.5, facecolor=BG, edgecolor=GRID, labelcolor=FG, loc="lower left")
    tr_x = np.concatenate([tr.x.to_numpy() for tr in tracks])
    tr_h = np.concatenate([tr.dh.to_numpy() for tr in tracks])

    def draw(i):
        j = min(i, n_move - 1)
        xc, vc, phi = X[j], V[j], PHI[j]
        hc, rc, Hc = s.h(xc), s.r(xc), s.H(xc)

        body.center = roll.center = (xc, hc)
        roll.set_radius(rc)
        for n, sp in enumerate(spokes):
            a = -phi + n * np.pi / 3
            sp.set_data([xc - s.R * np.cos(a), xc + s.R * np.cos(a)], [hc - s.R * np.sin(a), hc + s.R * np.sin(a)])
        trail_cm.set_data(X[: j + 1], s.h(X[: j + 1]))
        dot_cm.set_data([xc], [hc])
        dot_ct.set_data([xc], [Hc])
        txt_cm.set_text(f"centre of mass  {-s.drop(xc):+.2f} cm")
        txt_rl.set_text(f"rails  {s.rail_slope * xc:+.2f} cm")

        rhomb.set_xy([(xc - s.R, 0), (xc, s.Lc), (xc + s.R, 0), (xc, -s.Lc)])
        axis_ln.set_data([xc, xc], [-s.Lc, s.Lc])
        yc = xc * np.tan(s.half)
        contacts.set_data([xc, xc], [yc, -yc])
        cm_top.set_data([xc], [0])
        txt_r.set_text(f"rolling radius\nr = {rc:.2f} cm\n(R = {s.R} cm)")

        tr = 0.5 * vc**2 / e_total
        rot = 0.5 * (s.inertia_factor(xc) - 1) * vc**2 / e_total
        bar_tr.set_width(tr)
        bar_rot.set_x(tr)
        bar_rot.set_width(rot)

        m = xs <= xc
        line_v.set_data(xs[m], s.v(xs[m]))
        head_v.set_data([xc], [vc])
        mv = run_x <= xc
        pts_v.set_data(run_x[mv], run_v[mv])
        line_rail.set_data(xs[m], s.rail_slope * xs[m])
        line_cm.set_data(xs[m], -s.drop(xs[m]))
        mh = tr_x <= xc
        pts_h.set_data(tr_x[mh], tr_h[mh])

        punch.set_text("The cone goes up.\nIts centre of mass goes down." if i >= n_move else "")
        return []

    anim = FuncAnimation(fig, draw, frames=n_move + n_hold, blit=False)
    anim.save(FIG_DIR / "double_cone.gif", writer=PillowWriter(fps=fps))
    plt.close(fig)


# --------------------------------------------------------------------------
def main() -> None:
    FIG_DIR.mkdir(exist_ok=True)

    print("Paradox condition: (R/Lc) tan(alpha/2) > rail slope")
    for a in (34, 44, 54, 64):
        s = Setup(a)
        print(f"  alpha = {a} deg   sink = {s.sink_slope:.4f}   rail = {s.rail_slope:.4f}   "
              f"dh/dx = {-(s.sink_slope - s.rail_slope):+.4f}   x_tip = {s.x_tip:.1f} cm")

    s = Setup(44)
    t, x, v = rk4(s, 20.0)
    dE = np.abs(s.energy(x, v) - s.energy(0, 0)).max() / (G * s.drop(20.0))
    dv = np.abs(v[1:] - s.v(x[1:])).max()
    print("\nRK4 check, alpha = 44 deg, x from 0 to 20 cm")
    print(f"  time = {t[-1]:.3f} s   max |dE| / released energy = {dE:.1e}   max |v_RK4 - v_energy| = {dv:.1e} cm/s")

    print("\nModel vs Tracker (large wooden cone, 5 videos per angle)")
    results = [compare(a) for a in (34, 44, 54, 64)]
    for r in results:
        print(f"  alpha = {r['angle']} deg   n = {r['n']:3d}   RMS error, I = 0.30 m R^2: {r['rmse_ideal']:5.2f} cm/s"
              f"   |   best-fit I = {r['k_fit']:.2f} m R^2: {r['rmse_fit']:5.2f} cm/s")

    slopes = fig_com()
    print("\nCentre-of-mass path, dh/dx")
    print(f"  model (44 deg): {-(s.sink_slope - s.rail_slope):+.3f}   Tracker, 4 videos: "
          + "  ".join(f"{m:+.3f}" for m in slopes))

    fig_velocity(results)
    fig_paradox_map()
    animate(44, k_fit=results[1]["k_fit"])
    print(f"\nFigures written to {FIG_DIR}/")


if __name__ == "__main__":
    main()
