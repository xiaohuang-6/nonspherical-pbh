# Verification Log — PC-004944

- Compressed 6 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` using deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests and byte lengths in `data/manifest.json`.
- Excluded internal batch-scheduler scripts, compiled binary (`solve`), and empty scheduler logs (`*.out`, `*.err`).
- Derived exact closed-form expressions for the mean effective threshold $H = T_0 + c$ and Rayleigh-marginalized collapse probability $s_1 = \bar{\Phi}(\alpha) - \frac{1}{2}e^{-\alpha^2/2}\operatorname{erfcx}((\alpha + 1/\beta)/\sqrt{2})$, exact sign/competition theorem ($u \ge 0.5 \implies s_1 < r$), exact uniform threshold transition $a_* = \sqrt{5}/3 \approx 0.745356$, and exact two-sided FKG/Chebyshev + Jensen sandwich $(\sigma^2/H)^{0.36} < M/s_1 < (\sigma^2/T_0)^{0.36}$.
- Verified all literature citations via web search (Franciolini et al. `arXiv:2503.01962` / `doi:10.1103/tfcx-kzqx`; Ning et al. `arXiv:2601.21878`; Wang et al. `arXiv:2601.14412`; Dutta et al. `arXiv:2607.15479`; Niemeyer & Jedamzik 1998).
- Built pure-stdlib verifier `verify.py` checking manifest digests, exact algebraic identities, all `32,768` rows (`0` errors, `0` bound violations), independent midpoint-quadrature replay of the worst-case `task = 3` row, and `12/12` fail-closed tamper tests.
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
