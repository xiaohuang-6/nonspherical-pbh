# PC-004944: Exact Closed-Form Reduction, Sign/Moment Bounds, and Ensemble Audit of the Ellipsoidal & Non-Adiabatic Pressure Threshold Toy Model

Partial, machine-verified mathematical-physics contribution to Physics Commons problem **`PC-004944`** (*Collapse threshold of nonspherical remnants of a supercooled phase transition*).

> **Scope Statement:** This contribution analyzes and audits the reduced dimensionless probabilistic threshold model implemented in `data/solve.cpp.gz` and the `32,768`-row output archive `data/results_0.json.gz`–`data/results_3.json.gz`. It does **not** solve the full nonlinear general-relativistic, bubble-wall, and non-adiabatic multi-fluid collapse problem posed in `PC-004944`, which remains **open**.

---

## 1. Model Definition (from `solve.cpp`)

For each task index $t \in \{0, 1, 2, 3\}$, the ellipticity scale parameter is
$$a = 0.25 + 0.25 t \in \{0.25, 0.50, 0.75, 1.00\}.$$
For each draw $i \in \{0, \dots, 8191\}$, two i.i.d. uniform variates $u, v \sim \mathrm{Unif}[0, 1)$ determine:
- spherical base threshold: $\theta = 0.40 + 0.13 v \in [0.40, 0.53]$,
- Gaussian fluctuation width: $\sigma = 0.04 + 0.12 u \in [0.04, 0.16]$,
- non-adiabatic pressure shift: $\Delta_p = 0.08(u - 0.5) \in [-0.04, +0.04]$,
- effective threshold under a Rayleigh-distributed ellipticity parameter $e$ with scale $s_e = 0.3 a$ (so $y = e^2 / (2 s_e^2) \sim \mathrm{Exp}(1)$):
  $$T(y) = \theta\bigl(1 + 2 (0.3 a)^2 y\bigr) + \Delta_p = T_0 + c y, \qquad y \sim \mathrm{Exp}(1),$$
  where
  $$T_0 = \theta + \Delta_p \in [0.36, 0.57] > 0, \qquad c = 2\theta(0.3 a)^2 = 0.18\,\theta\,a^2 > 0.$$

The four output quantities for each $(u, v, a)$ are:
1. **`reference` ($r$):** $r = \bar{\Phi}(\theta/\sigma) = \frac{1}{2}\operatorname{erfc}\!\left(\frac{\theta}{\sigma\sqrt{2}}\right)$.
2. **`modified` ($s_1$):** $s_1 = \int_0^\infty e^{-y}\,\bar{\Phi}\!\left(\frac{T_0 + cy}{\sigma}\right) dy$.
3. **`weighted` ($M$):** $M = \int_0^\infty e^{-y}\,\bar{\Phi}\!\left(\frac{T_0 + cy}{\sigma}\right)\left(\frac{\sigma^2}{T_0 + cy}\right)^\gamma dy$, with critical-collapse exponent $\gamma = 0.36$ (Choptuik / radiation-fluid scaling; cf. Niemeyer & Jedamzik 1998).
4. **`diagnostic` ($H$):** $H = \int_0^\infty e^{-y}\,(T_0 + cy)\,dy = \mathbb{E}[T(Y)]$.

In `solve.cpp`, the integrals are approximated by the $N = 65{,}536$-point midpoint rule on $[0, Y]$ with $Y = 35$ ($\Delta y = 35/65536 \approx 5.3406 \times 10^{-4}$).

---

## 2. Exact Analytical Results

### Theorem 1 (Exact Closed Forms for $H$ and $s_1$)

For every $T_0 > 0$, $c > 0$, and $\sigma > 0$, let $\alpha = T_0/\sigma > 0$ and $\beta = c/\sigma > 0$. Then:

1. **Mean effective threshold:**
   $$H = \mathbb{E}[T(Y)] = T_0 + c = \theta(1 + 0.18 a^2) + 0.08(u - 0.5).$$
2. **Marginal collapse probability:**
   $$s_1 = \bar{\Phi}(\alpha) - \exp\!\left(\frac{\alpha}{\beta} + \frac{1}{2\beta^2}\right)\bar{\Phi}\!\left(\alpha + \frac{1}{\beta}\right) = \bar{\Phi}(\alpha) - \frac{1}{2}\exp\!\left(-\frac{\alpha^2}{2}\right)\operatorname{erfcx}\!\left(\frac{\alpha + 1/\beta}{\sqrt{2}}\right),$$
   where $\operatorname{erfcx}(x) = e^{x^2}\operatorname{erfc}(x)$ is the scaled complementary error function.

*Proof.* (1) follows from $\int_0^\infty e^{-y}\,dy = \int_0^\infty y e^{-y}\,dy = 1$. For (2), integrate by parts using $u(y) = \bar{\Phi}(\alpha + \beta y)$ and $dv = e^{-y}\,dy$ (with $v = -e^{-y}$):
$$s_1 = \bigl[-e^{-y}\bar{\Phi}(\alpha + \beta y)\bigr]_0^\infty - \int_0^\infty e^{-y}\frac{\beta}{\sqrt{2\pi}} e^{-(\alpha+\beta y)^2/2}\,dy.$$
The boundary term gives $\bar{\Phi}(\alpha)$. Completing the square in the exponent,
$$y + \frac{(\alpha + \beta y)^2}{2} = \frac{1}{2}\!\left(\alpha + \beta y + \frac{1}{\beta}\right)^2 - \frac{\alpha}{\beta} - \frac{1}{2\beta^2}.$$
Substituting $z = \alpha + \beta y + 1/\beta$ ($dz = \beta\,dy$, lower limit $z_0 = \alpha + 1/\beta$) yields
$$s_1 = \bar{\Phi}(\alpha) - \exp\!\left(\frac{\alpha}{\beta} + \frac{1}{2\beta^2}\right)\bar{\Phi}\!\left(\alpha + \frac{1}{\beta}\right).$$
Rewriting $\exp(\alpha/\beta + 1/(2\beta^2))\,\frac{1}{2}\operatorname{erfc}(z_0/\sqrt{2}) = \frac{1}{2}\exp(-\alpha^2/2)\,\operatorname{erfcx}(z_0/\sqrt{2})$ establishes the overflow-free form. $\square$

*Remark (Quadrature error).* For $\exp(-y)$ on $[0, Y]$ with uniform midpoint spacing $\Delta y$, the exact relative midpoint error is $\frac{\Delta y/2}{\sinh(\Delta y/2)} - 1 = -\frac{(\Delta y)^2}{24} + O((\Delta y)^4) \approx -1.188 \times 10^{-8}$, with tail truncation $(T_0 + c(Y+1))e^{-Y} \sim 10^{-15}$.

### Theorem 2 (Strict Ellipticity Suppression, Sign Competition, and Uniform Threshold Shift)

1. **Strict ellipticity penalty:** For all $T_0, c, \sigma > 0$,
   $$0 < s_1 < \bar{\Phi}\!\left(\frac{T_0}{\sigma}\right).$$
2. **Sufficient condition for suppression relative to spherical reference:** Whenever $u \ge 0.5$ ($\Delta_p \ge 0$), we have $T_0 \ge \theta$, hence $s_1 < \bar{\Phi}(T_0/\sigma) \le \bar{\Phi}(\theta/\sigma) = r$. Thus enhancement ($s_1 > r$) can occur **only** when $u < 0.5$ ($\Delta_p < 0$).
3. **Exact uniform regime threshold for $H > \theta$:** Over all $(u, v) \in [0, 1)^2$,
   $$H - \theta = 0.18\,a^2\,\theta + 0.08(u - 0.5) > 0 \quad \forall (u, v) \in [0, 1)^2 \iff a^2 > \frac{0.04}{0.18 \times 0.40} = \frac{5}{9} \iff a > \frac{\sqrt{5}}{3} \approx 0.745356.$$

*Proof.* (1) follows immediately from Theorem 1(2) because $\exp(-\alpha^2/2)\operatorname{erfcx}(z_0/\sqrt{2}) > 0$ strictly, while the integrand is strictly positive. (2) follows from monotonicity of $\bar{\Phi}$. (3) follows from minimizing $H - \theta$ over $\theta \in [0.40, 0.53]$ and $u \in [0, 1)$, giving $\min(H - \theta) = 0.072 a^2 - 0.04$. $\square$

### Theorem 3 (Two-Sided Sandwich for the Critical-Collapse Mass-Weighted Integral)

Define the collapse-conditioned mean threshold $\mathbb{E}_{\mathrm{coll}}[T] = s_1^{-1}\int_0^\infty T(y)\,e^{-y}\,\bar{\Phi}(T(y)/\sigma)\,dy$. For every $\gamma > 0$ (in particular $\gamma = 0.36$) and all $T_0, c, \sigma > 0$,
$$\left(\frac{\sigma^2}{H}\right)^{\gamma} < \frac{M}{s_1} < \left(\frac{\sigma^2}{T_0}\right)^{\gamma}.$$

*Proof.* **Upper bound:** Since $T(y) = T_0 + cy > T_0 > 0$ for all $y > 0$ and $t \mapsto (\sigma^2/t)^\gamma$ is strictly decreasing on $(0, \infty)$, $(\sigma^2/T(y))^\gamma < (\sigma^2/T_0)^\gamma$ for all $y > 0$; integrating against the positive density $s_1^{-1} e^{-y}\bar{\Phi}(T(y)/\sigma)$ yields $M/s_1 < (\sigma^2/T_0)^\gamma$.

**Lower bound:** Because $y \mapsto \bar{\Phi}(T(y)/\sigma)$ is strictly decreasing and $y \mapsto T(y)$ is strictly increasing, Chebyshev's integral (FKG) association inequality gives $\mathbb{E}[T(Y)\bar{\Phi}(T(Y)/\sigma)] < \mathbb{E}[T(Y)]\,\mathbb{E}[\bar{\Phi}(T(Y)/\sigma)]$, i.e., $\mathbb{E}_{\mathrm{coll}}[T] < H$. Since $t \mapsto (\sigma^2/t)^\gamma$ is strictly convex and strictly decreasing on $(0, \infty)$, Jensen's inequality gives
$$\frac{M}{s_1} = \mathbb{E}_{\mathrm{coll}}\!\left[\left(\frac{\sigma^2}{T}\right)^\gamma\right] > \left(\frac{\sigma^2}{\mathbb{E}_{\mathrm{coll}}[T]}\right)^\gamma > \left(\frac{\sigma^2}{H}\right)^\gamma. \quad \square$$

---

## 3. Full Audit of the `32,768`-Row Archive

All 6 compressed artifacts in `data/manifest.json` passed SHA-256 and byte-length verification, and all `32,768` rows (`4` tasks × `8,192` draws) passed every analytical check with **0 schema errors, 0 range errors, and 0 bound violations**:

| Task | Scale $a$ | Suppressed ($s_1 < r$) | Enhanced ($s_1 > r$) | Enhanced given $u < 0.5$ | $\langle s_1 \rangle / \langle r \rangle$ | $\min(H-\theta)$ | $\max(H-\theta)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.25 | 4,591 (56.04%) | 3,601 (43.96%) | 3,601 / 4,089 (88.07%) | 0.444268 | -0.035398 | +0.045690 |
| 1 | 0.50 | 5,365 (65.49%) | 2,827 (34.51%) | 2,827 / 4,122 (68.58%) | 0.335660 | -0.021198 | +0.063360 |
| 2 | 0.75 | 5,997 (73.21%) | 2,195 (26.79%) | 2,195 / 4,116 (53.33%) | 0.236712 | +0.000676 | +0.093496 |
| 3 | 1.00 | 6,332 (77.29%) | 1,860 (22.71%) | 1,860 / 4,128 (45.06%) | 0.168985 | +0.032892 | +0.134426 |

**Maximum residuals across all `32,768` rows:**
- Reference tail: $\max |r - \bar{\Phi}(\theta/\sigma)| / r = 1.231 \times 10^{-9}$ (consistent with 11-significant-digit JSON output).
- Mean threshold: $\max |H - (T_0 + c)| / H = 1.165 \times 10^{-8}$ (matches the exact theoretical midpoint-rule error $1.188 \times 10^{-8}$).
- Marginal collapse probability: $\max |s_1 - s_1^{\mathrm{exact}}| = 7.837 \times 10^{-11}$, and $\max |s_1 - s_1^{\mathrm{exact}}| / s_1 = 7.773 \times 10^{-6}$ (for $s_1 > 10^{-30}$).
- **Independent worst-case replay (`task = 3`):** At $u = 0.004877$, $v = 0.705248$ ($\beta = c/\sigma = 2.1807$), replaying the $N = 65{,}536$ midpoint rule matches the archived row to `1.568e-10` relative error, while the difference between the midpoint rule and exact closed form is `7.772e-06`.

---

## 4. Explicit Limitations & Open Part of `PC-004944`

1. **Deterministic $\Delta_p$–$\sigma$ coupling in `solve.cpp`:** The single uniform draw $u$ enters both $\sigma = 0.04 + 0.12 u$ and $\Delta_p = 0.08(u - 0.5)$, enforcing the exact linear relation $\Delta_p = \frac{2}{3}(\sigma - 0.10)$. This strongly amplifies the ensemble suppression ratio $\langle s_1 \rangle / \langle r \rangle$ (e.g., `0.444268` at $a = 0.25$ even though `43.96%` of individual draws have $s_1 > r$), because the largest-$r$ draws occur at high $u$ where $\Delta_p > 0$.
2. **Reduced toy model only:** No nonlinear general-relativistic evolution, bubble-wall stress-energy, coupled scalar–radiation dynamics, or gauge-invariant comoving density contrast is simulated here.
3. **Open question unchanged:** Determining how nonspherical patch shape and non-adiabatic pressure shift the collapse threshold in a fixed convention relative to the profile-dependent spherical adiabatic criterion in full nonlinear GR (cf. Ning et al. 2026; Wang et al. 2026) remains open.

---

## 5. Literature References (Verified)

1. G. Franciolini, Y. Gouttenoire, and R. Jinno, *Curvature Perturbations from First-Order Phase Transitions: Implications to Black Holes and Gravitational Waves*, Phys. Rev. Lett. (2026), [arXiv:2503.01962](https://arxiv.org/abs/2503.01962), [doi:10.1103/tfcx-kzqx](https://doi.org/10.1103/tfcx-kzqx).
2. Z. Ning, X.-X. Zeng, R.-G. Cai, and S.-J. Wang, *Numerical simulations of primordial black hole formation via delayed first-order phase transitions*, JCAP 07 (2026) 073, [arXiv:2601.21878](https://arxiv.org/abs/2601.21878).
3. X. Wang, C. Balázs, R. Ding, and C. Tian, *How large are curvature perturbations from slow first-order phase transitions? A gauge-invariant analysis*, Phys. Rev. D (2026), [arXiv:2601.14412](https://arxiv.org/abs/2601.14412).
4. B. Dutta, C. Hauptmann, P. Huang, and A. Thompson, *PBH formation and Gravitational Waves as Multi-messenger Signals of First-order Phase Transitions*, [arXiv:2607.15479](https://arxiv.org/abs/2607.15479).
5. J. C. Niemeyer and K. Jedamzik, *Near-Critical Gravitational Collapse and the Initial Mass Function of Primordial Black Holes*, Phys. Rev. Lett. **80**, 5481 (1998) (critical-collapse scaling exponent $\gamma \approx 0.36$ for radiation fluids).
