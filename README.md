# The double-cone paradox

[![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-SciPy-013243?logo=numpy&logoColor=white)](https://numpy.org/)
[![Matplotlib](https://img.shields.io/badge/Matplotlib-animation-11557c)](https://matplotlib.org/)
[![LaTeX](https://img.shields.io/badge/LaTeX-model%20notes-008080?logo=latex&logoColor=white)](docs/model.pdf)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

## Motivation

**Everything on a ramp rolls down. This cone rolls up — and it is not a paradox.**

<p align="center">
  <img src="figures/comparison.gif" alt="Left: cylinder rolling down a slope. Right: double cone rolling up diverging V-rails." width="90%">
</p>

<sub>Left: a cylinder released on a slope rolls downward, as expected.
Right: a double cone placed at the low end of two diverging rails rolls toward the high end.</sub>

It looks like a paradox, but it is not. As the rails open in a V, the contact points slide from the wide equator of the cone toward its thin tips — the cone sinks between the rails. If it sinks faster than the rails rise, the centre of mass goes **down** the whole time. No energy violation; the cone rolls downhill like everything else.

<p align="center">
  <img src="figures/double_cone.gif" alt="Animated model of the double cone: side view, top view, speed and height over time, with tracked video data overlaid." width="100%">
</p>

<sub>Full animation: side view, top view, energy bar, speed and height compared against five tracked videos per angle.</sub>

---

## The physics

Rails open at full angle $\alpha$, rising from $H_1$ to $H_2$ over rail length $L_p$. Cone with equatorial radius $R$ and half-length $L_c$. With $x$ measured from the vertex:

```math
r(x) = R - \frac{R}{L_c}\tan\frac{\alpha}{2}\,x
\qquad
H(x) = H_1 + \frac{H_2-H_1}{L_p\cos(\alpha/2)}\,x
\qquad
h(x) = H(x) + r(x)
```

$r$ is the rolling radius, $H$ the height of the rails, $h$ the height of the centre of mass. The paradox requires $h$ to decrease:

```math
\frac{R}{L_c}\tan\frac{\alpha}{2} \;>\; \frac{H_2-H_1}{L_p\cos(\alpha/2)}
```

For a solid double cone, $I = \tfrac{3}{10}mR^2$. Energy conservation with rolling without slipping ($\omega = v/r$) gives:

```math
v(x) = \sqrt{\frac{2g\,[h(0)-h(x)]}{1 + I/(m\,r(x)^2)}}
```

The mass cancels. As $r \to 0$ near the tips, rotation absorbs an increasing fraction of the energy and the cone slows down even while still descending.

<p align="center">
  <img src="figures/cones.jpg" alt="Three double cones: small wood, plastic, large wood" width="38%">
  &nbsp;
  <img src="figures/tracker.jpg" alt="Tracker screenshot showing the cone axis height decreasing as the cone advances" width="58%">
</p>

<sub>Left: the cones built for the experiment (analysis uses the large wooden one).
Right: frame-by-frame tracking in Tracker; the axis height falls as the cone advances.</sub>

Full derivation and equation of motion: **[docs/model.pdf](docs/model.pdf)**.

---

## Experiment vs model

Large wooden cone ($R = 4.7$ cm, $L_c = 10.5$ cm), rails $L_p = 55$ cm, $H_1 = 4$ cm, $H_2 = 7$ cm, four opening angles. Five videos per angle tracked frame by frame with [Tracker](https://physlets.org/tracker/).

<p align="center">
  <img src="figures/velocity_vs_angle.png" alt="Measured CM speed vs position for four opening angles, compared with the ideal model" width="92%">
</p>

Values from `python3 double_cone.py`:

| Angle (°) | Points | RMS error (cm/s) |
|:---------:|:------:|:----------------:|
| 34        | 324    | 4.3              |
| 44        | 238    | 5.3              |
| 54        | 165    | 10.5             |
| 64        |  66    | 12.2             |

The model reproduces the shape of the curves — fast start, a maximum near 30–40 cm/s, then slowing — but overestimates the peak speed. The error grows with opening angle, where runs are shorter and noisier.

---

## Scope and limitations

- **Simplified contact model.** The model places contact points directly below the axis; exact geometry (Gandhi & Efthimiou, 2005) is not implemented.
- **No energy losses.** Rolling resistance and slipping are ignored.
- **Parameters without uncertainties.** Dimensions from 2022 lab notes; the model is sensitive to the difference between two small slopes.

---

## Run it

```bash
pip install -r requirements.txt
python3 double_cone.py
python3 comparison.py
```

`double_cone.py` prints the checks and the table above, and regenerates everything in `figures/`.  
`comparison.py` generates `figures/comparison.gif`.

---

## References

- S. C. Gandhi and C. J. Efthimiou, "The ascending double-cone: a closer look at a familiar demonstration", *Eur. J. Phys.* **26**, 681 (2005), [arXiv:physics/0501135](https://arxiv.org/abs/physics/0501135).
- N. Balta, "New versions of the rolling double cone", *Phys. Teach.* **40**, 156 (2002).
- A. Agliolo Gallitto and E. Fiordilino, "The double cone: a mechanical paradox or a geometrical constraint?", *Phys. Educ.* **46**, 682 (2011).

---

## License

MIT. Experimental data: Physics I lab project, 2022. Model, code and analysis: Daniel Parra Parra, 2026.
