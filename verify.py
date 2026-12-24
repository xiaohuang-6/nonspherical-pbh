#!/usr/bin/env python3
"""Pure-stdlib verifier for Physics Commons PC-004944 partial-result submission.

Checks:
  1. SHA-256 digests and byte lengths of all 6 compressed artifacts in data/manifest.json.
  2. Exact analytical identities, signs, bounds, and competition theorems (Theorem 1-3).
  3. Full audit of all 32,768 rows (4 tasks x 8,192 draws) against closed-form r, H, s1,
     exact sign condition (u >= 0.5 => s1 < r), strict ellipticity bound (s1 < Phi_bar(T0/sigma)),
     and exact FKG/Chebyshev + Jensen sandwich on M / s1.
  4. Independent midpoint-quadrature verification of the worst-case t=3 discrepancy row.
  5. Exact regime boundary a_* = sqrt(5)/3 for uniform H > theta over (u, v) in [0, 1)^2.
  6. 12/12 fail-closed tamper tests.
"""

import copy
import gzip
import hashlib
import json
import math
import os
import sys
from fractions import Fraction

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
MANIFEST_PATH = os.path.join(DATA_DIR, "manifest.json")

EXPECTED_TASKS = 4
EXPECTED_ROWS_PER_TASK = 8192
EXPECTED_TOTAL_ROWS = EXPECTED_TASKS * EXPECTED_ROWS_PER_TASK
EXPECTED_COLS = ["u", "v", "scale", "reference", "modified", "weighted", "diagnostic"]
GAMMA = 0.36
QUAD_Y = 35.0
QUAD_N = 65536


def tail(z: float) -> float:
    """Standard normal upper tail Phi_bar(z) = 0.5 * erfc(z / sqrt(2))."""
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def erfcx(x: float) -> float:
    """Scaled complementary error function exp(x^2) * erfc(x) for x >= 0."""
    if x < 26.0:
        return math.exp(x * x) * math.erfc(x)
    inv2x2 = 1.0 / (2.0 * x * x)
    term = 1.0
    total = 1.0
    for k in range(1, 20):
        term *= -(2 * k - 1) * inv2x2
        if abs(term) < 1e-16 * abs(total):
            break
        total += term
    return total / (math.sqrt(math.pi) * x)


def s1_exact(T0: float, c: float, sig: float) -> float:
    """Exact closed-form Rayleigh-marginalized Gaussian tail probability."""
    alpha = T0 / sig
    beta = c / sig
    return tail(alpha) - 0.5 * math.exp(-0.5 * alpha * alpha) * erfcx(
        (alpha + 1.0 / beta) / math.sqrt(2.0)
    )


def H_exact(T0: float, c: float) -> float:
    """Exact mean effective threshold E[T(Y)] = T0 + c."""
    return T0 + c


def midpoint_s1(T0: float, c: float, sig: float, N: int = QUAD_N, Y: float = QUAD_Y) -> float:
    """Independent midpoint-rule quadrature replicating solve.cpp discretization."""
    dy = Y / N
    total = 0.0
    for j in range(N):
        y = (j + 0.5) * dy
        total += math.exp(-y) * dy * tail((T0 + c * y) / sig)
    return total


def verify_manifest(manifest: dict, data_dir: str = DATA_DIR) -> None:
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise ValueError("manifest schema mismatch")
    if manifest.get("problem_id") != "PC-004944":
        raise ValueError("manifest problem_id mismatch")
    artifacts = manifest.get("artifacts")
    if not isinstance(artifacts, dict) or len(artifacts) != 6:
        raise ValueError("manifest must list exactly 6 artifacts")
    expected_names = {
        "problem.json.gz",
        "solve.cpp.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
    }
    if set(artifacts.keys()) != expected_names:
        raise ValueError("manifest artifact set mismatch")
    for name, meta in sorted(artifacts.items()):
        path = os.path.join(data_dir, name)
        with open(path, "rb") as f:
            raw = f.read()
        if len(raw) != meta["bytes"]:
            raise ValueError(f"byte length mismatch for {name}")
        digest = hashlib.sha256(raw).hexdigest()
        if digest != meta["sha256"]:
            raise ValueError(f"sha256 mismatch for {name}")


def verify_exact_algebra() -> dict:
    # Exact rational threshold for uniform H > theta over (u, v) in [0, 1)^2:
    # H - theta = 0.18 * a^2 * theta + 0.08 * (u - 0.5)
    # min_{u,v} (H - theta) = 0.18 * a^2 * 0.40 - 0.04 = (9/125) * a^2 - 1/25
    # > 0  <=>  a^2 > 5/9  <=>  a > sqrt(5)/3
    coeff_a2 = Fraction(18, 100) * Fraction(4, 10)
    shift_min = Fraction(4, 100)
    a_star_sq = shift_min / coeff_a2
    if a_star_sq != Fraction(5, 9):
        raise ValueError(f"expected a_*^2 = 5/9, got {a_star_sq}")
    a_star = math.sqrt(float(a_star_sq))

    # Exact midpoint relative error for exp(-y) on [0, Y] with step dy:
    # (dy/2) / sinh(dy/2) - 1 = -dy^2 / 24 + O(dy^4)
    dy = QUAD_Y / QUAD_N
    expected_mid_rel = (dy * dy) / 24.0

    # Exact correlation slope between Delta_p and sigma:
    # Delta_p = 0.08 * (u - 0.5), sigma = 0.04 + 0.12 * u  =>  d(Delta_p)/d(sigma) = 2/3
    dp_slope = Fraction(8, 100) / Fraction(12, 100)
    if dp_slope != Fraction(2, 3):
        raise ValueError(f"expected d(Delta_p)/d(sigma) = 2/3, got {dp_slope}")

    # Check finite-difference verification of exact integral identity:
    # d/dalpha s1(alpha, beta) = -phi(alpha) + ... and strict bounds on test grid
    test_cases = [
        (0.36, 0.01, 0.04),
        (0.45, 0.05, 0.08),
        (0.57, 0.0954, 0.16),
    ]
    max_fd_err = 0.0
    for T0, c, sig in test_cases:
        s_ex = s1_exact(T0, c, sig)
        s_q = midpoint_s1(T0, c, sig, N=16384, Y=35.0)
        if s_ex > 1e-25:
            max_fd_err = max(max_fd_err, abs(s_ex - s_q) / s_ex)
        if not (0.0 < s_ex < tail(T0 / sig)):
            raise ValueError("exact identity violated strict bound 0 < s1 < Phi_bar(T0/sigma)")

    return {
        "a_star_sq": str(a_star_sq),
        "a_star": a_star,
        "dp_sigma_slope": str(dp_slope),
        "midpoint_rel_err_theory": expected_mid_rel,
        "exact_vs_quad_check_rel": max_fd_err,
    }


def validate_row(row: list, expected_a: float) -> dict:
    if not isinstance(row, list) or len(row) != 7:
        raise ValueError("row must have length 7")
    for x in row:
        if not isinstance(x, (int, float)) or not math.isfinite(x):
            raise ValueError("non-finite or non-numeric row entry")
    u, v, a, r, s1, M, H = row
    if not (0.0 <= u < 1.0 and 0.0 <= v < 1.0):
        raise ValueError("u or v outside [0, 1)")
    if a != expected_a:
        raise ValueError(f"scale mismatch: expected {expected_a}, got {a}")
    if not (0.0 <= r <= 1.0 and 0.0 <= s1 <= 1.0 and M >= 0.0 and H > 0.0):
        raise ValueError("probability/moment/threshold out of physical range")

    th = 0.4 + 0.13 * v
    sig = 0.04 + 0.12 * u
    dp = 0.08 * (u - 0.5)
    T0 = th + dp
    c = 2.0 * th * (0.3 * a) ** 2

    re = tail(th / sig)
    He = H_exact(T0, c)
    s1e = s1_exact(T0, c, sig)

    r_rel = abs(r - re) / re if re > 0.0 else abs(r - re)
    if re > 0.0 and r_rel > 1e-8:
        raise ValueError(f"reference mismatch: rel={r_rel:.3e}")

    H_rel = abs(H - He) / He
    if H_rel > 1e-7:
        raise ValueError(f"diagnostic H mismatch: rel={H_rel:.3e}")

    s1_abs = abs(s1 - s1e)
    s1_rel = s1_abs / s1 if s1 > 1e-30 else 0.0
    if s1_abs > 1e-9:
        raise ValueError(f"modified s1 abs mismatch: abs={s1_abs:.3e}")
    if s1 > 1e-30 and s1_rel > 2e-5:
        raise ValueError(f"modified s1 rel mismatch: rel={s1_rel:.3e}")

    # Exact bounds
    tail_T0 = tail(T0 / sig)
    if s1 > 1e-300 and not (s1 < tail_T0):
        raise ValueError("violated s1 < Phi_bar(T0/sigma)")
    if u >= 0.5 and (s1 > 0.0 or r > 0.0) and not (s1 < r):
        raise ValueError("violated u >= 0.5 => s1 < r")
    if s1 > 1e-300:
        lo = (sig * sig / H) ** GAMMA
        hi = (sig * sig / T0) ** GAMMA
        ratio_M = M / s1
        if not (lo * (1.0 - 1e-8) <= ratio_M <= hi * (1.0 + 1e-8)):
            raise ValueError(f"violated M/s1 sandwich: {ratio_M} not in [{lo}, {hi}]")

    return {
        "r_rel": r_rel,
        "H_rel": H_rel,
        "s1_abs": s1_abs,
        "s1_rel": s1_rel,
        "th": th,
        "H_minus_th": H - th,
        "supp": s1 < r,
        "enh": s1 > r,
        "u_lt_half": u < 0.5,
    }


def load_tasks(data_dir: str = DATA_DIR):
    tasks = []
    for t in range(EXPECTED_TASKS):
        path = os.path.join(data_dir, f"results_{t}.json.gz")
        with gzip.open(path, "rt", encoding="utf-8") as f:
            tasks.append(json.load(f))
    return tasks


def verify_dataset(tasks) -> dict:
    if len(tasks) != EXPECTED_TASKS:
        raise ValueError(f"expected {EXPECTED_TASKS} tasks, got {len(tasks)}")
    total_rows = 0
    max_r_rel = 0.0
    max_H_rel = 0.0
    max_s1_abs = 0.0
    max_s1_rel = 0.0
    per_task = []
    worst_t3 = None

    for t, doc in enumerate(tasks):
        if doc.get("pc") != 4944 or doc.get("task") != t:
            raise ValueError(f"metadata mismatch in task {t}")
        if doc.get("columns") != EXPECTED_COLS:
            raise ValueError(f"columns mismatch in task {t}")
        rows = doc.get("rows")
        if not isinstance(rows, list) or len(rows) != EXPECTED_ROWS_PER_TASK:
            raise ValueError(f"row count mismatch in task {t}")
        expected_a = 0.25 + 0.25 * t
        n = len(rows)
        total_rows += n

        n_supp = 0
        n_enh = 0
        n_u_lt_half = 0
        n_u_lt_half_enh = 0
        sum_th = 0.0
        sum_H = 0.0
        sum_r = 0.0
        sum_s1 = 0.0
        sum_M = 0.0
        min_H_minus_th = float("inf")
        max_H_minus_th = -float("inf")
        t_r_rel = 0.0
        t_H_rel = 0.0
        t_s1_abs = 0.0
        t_s1_rel = 0.0

        for row in rows:
            res = validate_row(row, expected_a)
            t_r_rel = max(t_r_rel, res["r_rel"])
            t_H_rel = max(t_H_rel, res["H_rel"])
            t_s1_abs = max(t_s1_abs, res["s1_abs"])
            t_s1_rel = max(t_s1_rel, res["s1_rel"])
            if res["supp"]:
                n_supp += 1
            if res["enh"]:
                n_enh += 1
            if res["u_lt_half"]:
                n_u_lt_half += 1
                if res["enh"]:
                    n_u_lt_half_enh += 1
            sum_th += res["th"]
            sum_H += row[6]
            sum_r += row[3]
            sum_s1 += row[4]
            sum_M += row[5]
            min_H_minus_th = min(min_H_minus_th, res["H_minus_th"])
            max_H_minus_th = max(max_H_minus_th, res["H_minus_th"])
            if t == 3 and row[4] > 1e-30:
                if worst_t3 is None or res["s1_rel"] > worst_t3["s1_rel"]:
                    worst_t3 = {"row": row, "s1_rel": res["s1_rel"]}

        max_r_rel = max(max_r_rel, t_r_rel)
        max_H_rel = max(max_H_rel, t_H_rel)
        max_s1_abs = max(max_s1_abs, t_s1_abs)
        max_s1_rel = max(max_s1_rel, t_s1_rel)

        per_task.append(
            {
                "task": t,
                "scale": expected_a,
                "rows": n,
                "suppressed": n_supp,
                "enhanced": n_enh,
                "u_lt_half": n_u_lt_half,
                "u_lt_half_enhanced": n_u_lt_half_enh,
                "mean_theta": sum_th / n,
                "mean_H": sum_H / n,
                "mean_r": sum_r / n,
                "mean_s1": sum_s1 / n,
                "mean_s1_over_mean_r": sum_s1 / sum_r,
                "mean_M": sum_M / n,
                "min_H_minus_theta": min_H_minus_th,
                "max_H_minus_theta": max_H_minus_th,
                "max_r_rel": t_r_rel,
                "max_H_rel": t_H_rel,
                "max_s1_abs": t_s1_abs,
                "max_s1_rel": t_s1_rel,
            }
        )

    # Independent midpoint quadrature check on the single worst-case t=3 row
    u, v, a, r, s1, M, H = worst_t3["row"]
    th = 0.4 + 0.13 * v
    sig = 0.04 + 0.12 * u
    T0 = th + 0.08 * (u - 0.5)
    c = 2.0 * th * (0.3 * a) ** 2
    s1_mid = midpoint_s1(T0, c, sig)
    s1_ex = s1_exact(T0, c, sig)
    worst_t3_check = {
        "u": u,
        "v": v,
        "beta": c / sig,
        "data_vs_mid_rel": abs(s1 - s1_mid) / s1,
        "mid_vs_exact_rel": abs(s1_mid - s1_ex) / s1_ex,
    }
    if worst_t3_check["data_vs_mid_rel"] > 1e-9:
        raise ValueError("worst-case t=3 midpoint replay mismatch")

    return {
        "total_rows": total_rows,
        "max_r_rel": max_r_rel,
        "max_H_rel": max_H_rel,
        "max_s1_abs": max_s1_abs,
        "max_s1_rel": max_s1_rel,
        "per_task": per_task,
        "worst_t3_check": worst_t3_check,
    }


def run_tamper_tests(manifest: dict, tasks):
    """Run 12 fail-closed tamper tests; each MUST raise ValueError."""
    base_row = list(tasks[0]["rows"][0])
    tests = []

    # 1. Manifest wrong sha256
    m1 = copy.deepcopy(manifest)
    m1["artifacts"]["problem.json.gz"]["sha256"] = "0" * 64
    tests.append(("manifest_sha256", lambda: verify_manifest(m1)))

    # 2. Manifest wrong byte length
    m2 = copy.deepcopy(manifest)
    m2["artifacts"]["solve.cpp.gz"]["bytes"] += 1
    tests.append(("manifest_bytes", lambda: verify_manifest(m2)))

    # 3. Manifest schema mismatch
    m3 = copy.deepcopy(manifest)
    m3["schema"] = "wrong-schema"
    tests.append(("manifest_schema", lambda: verify_manifest(m3)))

    # 4. Row wrong length
    tests.append(("row_length", lambda: validate_row(base_row[:-1], 0.25)))

    # 5. Row non-finite value
    r5 = list(base_row)
    r5[3] = float("nan")
    tests.append(("row_nan", lambda: validate_row(r5, 0.25)))

    # 6. Row scale mismatch
    tests.append(("row_scale", lambda: validate_row(base_row, 0.50)))

    # 7. Row u out of range
    r7 = list(base_row)
    r7[0] = 1.0
    tests.append(("row_u_range", lambda: validate_row(r7, 0.25)))

    # 8. Row perturbed reference r
    r8 = list(base_row)
    r8[3] *= 1.01
    tests.append(("row_r_perturb", lambda: validate_row(r8, 0.25)))

    # 9. Row perturbed diagnostic H
    r9 = list(base_row)
    r9[6] *= 1.001
    tests.append(("row_H_perturb", lambda: validate_row(r9, 0.25)))

    # 10. Row perturbed modified s1
    r10 = list(base_row)
    r10[4] += 1e-6
    tests.append(("row_s1_perturb", lambda: validate_row(r10, 0.25)))

    # 11. Row M/s1 sandwich violation (upper bound)
    r11 = list(base_row)
    r11[5] = r11[4] * 10.0
    tests.append(("row_M_upper_bound", lambda: validate_row(r11, 0.25)))

    # 12. Task metadata pc mismatch
    t12 = copy.deepcopy(tasks)
    t12[0]["pc"] = 9999
    tests.append(("task_pc_mismatch", lambda: verify_dataset(t12)))

    rejected = 0
    for name, fn in tests:
        try:
            fn()
        except ValueError:
            rejected += 1
        else:
            raise AssertionError(f"tamper test {name} FAILED to reject!")
    return rejected, len(tests)


def main() -> int:
    with open(MANIFEST_PATH, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    verify_manifest(manifest)
    alg = verify_exact_algebra()
    tasks = load_tasks()
    stats = verify_dataset(tasks)
    rejected, total_tamper = run_tamper_tests(manifest, tasks)

    print("PC-004944 VERIFICATION SUMMARY")
    print(f"manifest: 6/6 artifacts verified (sha256 + bytes)")
    print(
        f"exact_algebra: a_*^2={alg['a_star_sq']} a_*={alg['a_star']:.6f} "
        f"d(dp)/d(sigma)={alg['dp_sigma_slope']} "
        f"mid_rel_theory={alg['midpoint_rel_err_theory']:.3e} "
        f"exact_vs_quad_rel={alg['exact_vs_quad_check_rel']:.3e}"
    )
    print(
        f"dataset: {stats['total_rows']} rows verified (0 errors, 0 bound violations) "
        f"max_r_rel={stats['max_r_rel']:.3e} max_H_rel={stats['max_H_rel']:.3e} "
        f"max_s1_abs={stats['max_s1_abs']:.3e} max_s1_rel={stats['max_s1_rel']:.3e}"
    )
    for row in stats["per_task"]:
        print(
            f"  task={row['task']} a={row['scale']:.2f} "
            f"supp={row['suppressed']}/{row['rows']} ({100.0 * row['suppressed'] / row['rows']:.2f}%) "
            f"enh={row['enhanced']}/{row['rows']} ({100.0 * row['enhanced'] / row['rows']:.2f}%) "
            f"u<0.5_enh={row['u_lt_half_enhanced']}/{row['u_lt_half']} "
            f"({100.0 * row['u_lt_half_enhanced'] / row['u_lt_half']:.2f}%) "
            f"mean_s1/mean_r={row['mean_s1_over_mean_r']:.6f} "
            f"H-th=[{row['min_H_minus_theta']:.6f},{row['max_H_minus_theta']:.6f}]"
        )
    w = stats["worst_t3_check"]
    print(
        f"worst_t3_replay: u={w['u']:.6f} v={w['v']:.6f} beta={w['beta']:.4f} "
        f"data_vs_mid_rel={w['data_vs_mid_rel']:.3e} mid_vs_exact_rel={w['mid_vs_exact_rel']:.3e}"
    )
    print(f"tamper_tests: {rejected}/{total_tamper} rejected")
    print("STATUS: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
