# PC-004944: Exact Closed-Form Reduction, Sign/Moment Bounds, and Ensemble Audit of the Ellipsoidal & Non-Adiabatic Pressure Threshold Model

Partial, machine-verified mathematical-physics contribution to Physics Commons problem **`PC-004944`** (*Collapse threshold of nonspherical remnants of a supercooled phase transition*).

## Summary of Verified Results

1. **Theorem 1 (Exact closed forms for $H$ and $s_1$):**
   - For $T(y) = T_0 + c y$ with $y \sim \mathrm{Exp}(1)$, $T_0 = \theta + 0.08(u - 0.5) > 0$, $c = 0.18\,\theta\,a^2 > 0$, $\alpha = T_0/\sigma$, $\beta = c/\sigma$:
     - $H = \mathbb{E}[T(Y)] = T_0 + c = \theta(1 + 0.18 a^2) + 0.08(u - 0.5)$.
     - $s_1 = \bar{\Phi}(\alpha) - \frac{1}{2}\exp(-\alpha^2/2)\operatorname{erfcx}\!\left(\frac{\alpha + 1/\beta}{\sqrt{2}}\right)$.
2. **Theorem 2 (Strict ellipticity penalty, sign competition, and uniform threshold transition):**
   - $0 < s_1 < \bar{\Phi}(T_0/\sigma)$ everywhere; whenever $u \ge 0.5$ ($\Delta_p \ge 0$), $s_1 < r$ strictly (`100%` suppression).
   - $H > \theta$ uniformly over all $(u, v) \in [0, 1)^2$ iff $a > \sqrt{5}/3 \approx 0.745356$.
3. **Theorem 3 (Two-sided FKG/Chebyshev + Jensen sandwich on $M/s_1$):**
   - For $\gamma = 0.36$ and all $T_0, c, \sigma > 0$: $(\sigma^2/H)^{0.36} < M/s_1 < (\sigma^2/T_0)^{0.36}$.
4. **Full `32,768`-row audit (`data/results_0.json.gz`–`data/results_3.json.gz`):**
   - Verified SHA-256 digests and byte lengths for all `6/6` compressed source artifacts in `data/manifest.json`.
   - Checked all `32,768` rows (`0` errors, `0` bound violations): $\max |r - \bar{\Phi}(\theta/\sigma)|/r = 1.231 \times 10^{-9}$, $\max |H - (T_0+c)|/H = 1.165 \times 10^{-8}$ (matches theoretical midpoint error $1.188 \times 10^{-8}$), $\max |s_1 - s_1^{\mathrm{exact}}| = 7.837 \times 10^{-11}$, $\max |s_1 - s_1^{\mathrm{exact}}|/s_1 = 7.773 \times 10^{-6}$.
   - Explicit modeling audit note: `solve.cpp` shares the single uniform draw $u$ between $\sigma = 0.04 + 0.12 u$ and $\Delta_p = 0.08(u - 0.5)$, imposing $\Delta_p = \frac{2}{3}(\sigma - 0.10)$ and strongly suppressing $\langle s_1 \rangle / \langle r \rangle$ (`0.444268` at $a = 0.25$ down to `0.168985` at $a = 1.00$). Full nonlinear GR bubble-wall collapse remains open.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `0d867b5ce36b1daf7b44ae5190af13ed68f0dedb423006553db3045d7afda660`

## Repository Contents

- `proof.md` — full analytical derivations, proofs, audited summary table, scope limits, and verified literature citations
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + `12/12` fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`, `mtime=0`) source artifacts and `data/manifest.json`
