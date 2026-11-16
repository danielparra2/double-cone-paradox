# The double-cone paradox

### A cone that rolls uphill, and the centre of mass that proves it doesn't

[![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-SciPy-013243?logo=numpy&logoColor=white)](https://numpy.org/)
[![Matplotlib](https://img.shields.io/badge/Matplotlib-animation-11557c)](https://matplotlib.org/)
[![LaTeX](https://img.shields.io/badge/LaTeX-model%20notes-008080?logo=latex&logoColor=white)](docs/model.pdf)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

<p align="center">
  <img src="figures/double_cone.gif" alt="Animation of a double cone rolling up two diverging rails while its centre of mass goes down, next to the measured speed and height" width="100%">
</p>

<sub>Left: the model, integrated in time. Right: the model drawn on top of real measurements, obtained by
tracking videos of a wooden double cone frame by frame.</sub>

---

## The paradox

Put a double cone at the **low** end of two rails that open in a V and slope upwards. Let go. The cone
rolls towards the **high** end.

Nothing is violated. As the rails open, the contact points move from the wide middle of the cone
towards its thin tips, so the cone sinks between the rails. If it sinks faster than the rails rise, its
centre of mass goes **down** the whole time, like any other object rolling downhill.

<p align="center">
  <img src="figures/cones.jpg" alt="The three double cones used in the experiment: small wood, plastic, large wood" width="38%">
  &nbsp;
  <img src="figures/tracker.jpg" alt="Tracker screenshot: the tracked height of the cone axis decreases as the cone advances" width="58%">
</p>

<sub>Left: the cones built for the experiment (the analysis here uses the large wooden one, on the right).
Right: video analysis in Tracker; the plot is the height of the cone's axis, going down as it advances.</sub>

## The model

Rails opening at a full angle $\alpha$, rising from $H_1$ to $H_2$ over a rail length $L_p$. Cone with
equatorial radius $R$ and half-length $L_c$. With $x$ the horizontal distance from the vertex:

```math
r(x) = R - \frac{R}{L_c}\tan\frac{\alpha}{2}\,x
\qquad
H(x) = H_1 + \frac{H_2 - H_1}{L_p\cos(\alpha/2)}\,x
\qquad
h(x) = H(x) + r(x)
```

$r$ is the rolling radius (axis to contact point), $H$ the height of the rails and $h$ the height of the
centre of mass. The paradox happens when $h$ decreases:

```math
\frac{R}{L_c}\tan\frac{\alpha}{2} \;>\; \frac{H_2 - H_1}{L_p\cos(\alpha/2)}
```

<p align="center">
  <img src="figures/paradox_map.png" alt="Map of rail slope against opening angle showing where the cone rolls uphill" width="70%">
</p>

Energy conservation with rolling without slipping ($\omega = v/r$) and $I = \tfrac{3}{10} m R^2$ for a
solid double cone gives the speed of the centre of mass:

```math
v(x) = \sqrt{\frac{2g\,[\,h(0) - h(x)\,]}{1 + I/(m\,r(x)^2)}}
```

The mass cancels. One consequence is less obvious than the paradox itself: the speed rises, peaks, and
then **drops** while the cone is still going down. As $r \to 0$ the cone has to spin faster and faster
to advance, and rotation takes almost all the energy (the pink bar in the animation).

The full derivation, including the equation of motion that the code integrates, is in
**[docs/model.pdf](docs/model.pdf)** (LaTeX source in `docs/model.tex`).

## Model against experiment

Large wooden cone ($R = 4.7$ cm, $L_c = 10.5$ cm) on rails with $L_p = 55$ cm, $H_1 = 4$ cm,
$H_2 = 7$ cm, at four opening angles. Five videos per angle, tracked with
[Tracker](https://physlets.org/tracker/). Every tracked frame is plotted; nothing is averaged or removed.

<p align="center">
  <img src="figures/velocity_vs_angle.png" alt="Measured speed against position for four opening angles, with the ideal model and a one-parameter fit" width="92%">
</p>

| Opening angle | Points | RMS error, ideal model | Fitted $I/(mR^2)$ | RMS error, fitted |
|---|---|---|---|---|
| 34° | 324 | 4.3 cm/s | 0.39 | 4.0 cm/s |
| 44° | 238 | 5.3 cm/s | 0.54 | 2.5 cm/s |
| 54° | 165 | 10.5 cm/s | 0.59 | 8.5 cm/s |
| 64° | 66 | 12.2 cm/s | 1.10 | 4.8 cm/s |

**What the ideal model gets right.** With no adjustable parameter it reproduces the shape of the
curves: the fast start, a maximum of 30–40 cm/s, and the slowing down before the cone falls between
the rails.

**Where it fails.** It is too fast near the maximum, by about 20 % at 44°. Fitting the moment of
inertia improves the agreement, but the fitted value is different at every angle (0.39 to 1.10), so
"a larger effective inertia" is not the explanation. The fit only measures the size of the mismatch.

**The centre of mass does go down.** Four more videos tracked the height of the cone's axis directly.
In all four it drops, by 0.5 to 1.2 cm over 13 cm of travel:

<p align="center">
  <img src="figures/com_descent.png" alt="Tracked height of the centre of mass decreasing with distance, compared with the model" width="70%">
</p>

The measured slopes ($-0.04$ to $-0.09$) are smaller than the model's $-0.12$ for 44°. The opening
angle of these four videos was not recorded with the data, so this comparison is only indicative.

### Scope

- **Simplified contact geometry.** The model puts the contact points directly below the axis. The exact
  geometry (Gandhi & Efthimiou, 2005) is not implemented.
- **No losses.** Rolling resistance and slipping are ignored, and slipping was not checked.
- **Parameters without uncertainties.** The dimensions come from the 2022 lab notes. The model depends
  on a small difference between two slopes, so it is sensitive to them.
- **Release point.** The model assumes the cone starts at the vertex of the rails; the real distance was
  not measured.
- **Noisy data at wide angles.** At 54° and 64° the runs last 15–40 frames and the videos disagree
  with each other.
- The other two cones (plastic and small wood) are in `data/` but are not modelled: their dimensions
  were not kept.

## Numerical method

The equation of motion is integrated with a hand-written fourth-order Runge–Kutta scheme. The result is
checked against the closed-form $v(x)$ above:

```
RK4 check, alpha = 44 deg, x from 0 to 20 cm
  time = 0.775 s   max |dE| / released energy = 1.3e-14   max |v_RK4 - v_energy| = 2.0e-13 cm/s
```

## Run it

```bash
pip install -r requirements.txt
python double_cone.py
```

This prints the checks and the table above, and regenerates everything in `figures/`.

## Files

```
double_cone.py    # model, RK4, comparison with data, figures and animation
prepare_data.py   # reshapes the original Tracker spreadsheets into the CSV files
data/             # velocity_runs.csv (30 videos), com_tracks.csv (4 videos)
docs/             # model.tex, model.pdf: derivation and discussion
figures/          # animation, plots and photos
```

## References

- S. C. Gandhi and C. J. Efthimiou, "The ascending double-cone: a closer look at a familiar
  demonstration", *Eur. J. Phys.* **26**, 681 (2005), [arXiv:physics/0501135](https://arxiv.org/abs/physics/0501135).
- N. Balta, "New versions of the rolling double cone", *Phys. Teach.* **40**, 156 (2002).
- A. Agliolo Gallitto and E. Fiordilino, "The double cone: a mechanical paradox or a geometrical
  constraint?", *Phys. Educ.* **46**, 682 (2011).

---

*Experimental data recorded in a Physics I lab project, Universidad Industrial de Santander, 2022.
Model, code and analysis: Daniel Parra Parra, 2026. Code: MIT.*
