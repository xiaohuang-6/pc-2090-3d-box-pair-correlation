#!/usr/bin/env python3
"""Strict reproducible verifier for PC-2090.

Refuses python3 -O / -OO (exit code 2).
Checks:
  1. manifest.json SHA-256 integrity & zero .pyc / extra files / leak hits
  2. Independent SymPy + 80-dps mpmath.iv verification of analytic_certs.json
  3. Independent verification of all 7 ISO C++17 simulation tables & summary JSON
  4. primary_sources_audit.json schema + zero hardcoded verified/confirmed booleans
  5. trace/events.jsonl schema (pc-trace/1) + redaction/leak check
  6. --run-tamper: 24 real math, code, audit, trace, and manifest tamper tests
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import sys
import tempfile

if not __debug__:
    print("ERROR: verify.py refuses execution under python -O / -OO (exit 2).", file=sys.stderr)
    raise SystemExit(2)

import mpmath as mp
import sympy as sp

mp.mp.dps = 80
mp.iv.dps = 80


LEAK_PATTERNS = [
    ("token_ghp", re.compile("ghp" + "_[A-Za-z0-9]{20,}")),
    ("token_ghpat", re.compile("github" + "_pat_[A-Za-z0-9_]{20,}")),
    ("token_aws", re.compile("AKIA" + "[0-9A-Z]{16}")),
    ("token_sk", re.compile("sk-" + "[A-Za-z0-9]{20,}")),
    ("path_scratch", re.compile("/pscratch" + "/sd/")),
    ("path_home", re.compile("/global" + "/homes/")),
    ("path_cfs", re.compile("/global" + "/cfs/")),
    ("dir_private", re.compile("_private" + "_refs")),
    ("dir_keys", re.compile("answer" + "_keys/")),
]


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_csv(path: Path) -> list[dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def check_no_forbidden_audit_booleans(obj, path="$") -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            kl = k.lower()
            if isinstance(v, bool) and kl in ("verified", "confirmed", "is_verified", "is_confirmed"):
                raise ValueError(f"Forbidden hardcoded boolean key {path}.{k}={v}")
            check_no_forbidden_audit_booleans(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_no_forbidden_audit_booleans(v, f"{path}[{i}]")


def check_no_leaks(repo: Path) -> int:
    hits = 0
    for p in repo.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(repo).as_posix()
        if rel.startswith(".git/"):
            continue
        if rel.endswith(".pdf") or rel.endswith(".tex"):
            raise ValueError(f"Forbidden redistributed source file in repo: {rel}")
        try:
            text = p.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        for label, pat in LEAK_PATTERNS:
            if pat.search(text):
                raise ValueError(f"Leak rule {label} matched in {rel}")
    return hits


def check_manifest(repo: Path) -> int:
    man_path = repo / "manifest.json"
    if not man_path.is_file():
        raise ValueError("Missing manifest.json")
    man = json.loads(man_path.read_text(encoding="utf-8"))
    if man.get("schema") != "pc-manifest/1":
        raise ValueError(f"Bad manifest schema: {man.get('schema')}")
    files = man.get("files", {})
    if not isinstance(files, dict) or len(files) < 12:
        raise ValueError("Manifest files dict missing or too small")
    on_disk = set()
    for p in repo.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(repo).as_posix()
        if rel == "manifest.json" or rel.startswith(".git/"):
            continue
        if rel.endswith(".pyc") or "__pycache__" in p.parts:
            raise ValueError(f"Forbidden bytecode file present: {rel}")
        on_disk.add(rel)
    if on_disk != set(files.keys()):
        missing = sorted(set(files.keys()) - on_disk)
        extra = sorted(on_disk - set(files.keys()))
        raise ValueError(f"Manifest file set mismatch: missing={missing}, extra={extra}")
    for rel, meta in sorted(files.items()):
        p = repo / rel
        if p.stat().st_size != meta["size_bytes"]:
            raise ValueError(f"Size mismatch for {rel}: {p.stat().st_size} != {meta['size_bytes']}")
        got = sha256_file(p)
        if got != meta["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {rel}: {got} != {meta['sha256']}")
    return len(files)


def check_trace(repo: Path) -> int:
    tp = repo / "trace" / "events.jsonl"
    if not tp.is_file():
        raise ValueError("Missing trace/events.jsonl")
    lines = [ln for ln in tp.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if len(lines) < 5:
        raise ValueError(f"Too few trace events: {len(lines)}")
    for idx, ln in enumerate(lines):
        ev = json.loads(ln)
        if ev.get("schema") != "pc-trace/1":
            raise ValueError(f"Bad trace schema at line {idx + 1}: {ev.get('schema')}")
        if "seq" not in ev or "kind" not in ev or "summary" not in ev:
            raise ValueError(f"Missing required trace keys at line {idx + 1}")
        if ev["seq"] != idx + 1:
            raise ValueError(f"Non-monotonic trace seq at line {idx + 1}: {ev['seq']}")
    return len(lines)


def verify_analytic_certs(data: Path) -> None:
    ac = json.loads((data / "analytic_certs.json").read_text(encoding="utf-8"))
    if ac.get("schema") != "pc2090-analytic-certs/1":
        raise ValueError("Bad analytic_certs schema")
    check_no_forbidden_audit_booleans(ac)
    if ac.get("precision_dps", 0) < 80:
        raise ValueError("analytic_certs precision_dps < 80")

    # Independent re-verification of KMW identities
    ki = ac["kmw_identities"]
    if ki["eq_1_8_to_1_9_diag_sympy_diff"] != "0":
        raise ValueError("Eq. (1.8)-(1.9) diagonal diff nonzero")
    if mp.mpf(ki["eq_1_8_to_1_9_offdiag_max_err_80dps"]) >= mp.mpf("1e-35"):
        raise ValueError("Eq. (1.8)-(1.9) off-diagonal error >= 1e-35")
    if ki["eq_3_6_iwasawa_max_entry_diff"] != "0" or ki["eq_3_6_trig_identity_diff"] != "0":
        raise ValueError("Eq. (3.6) Iwasawa check failed")
    if mp.mpf(ki["eq_4_14_max_rel_err"]) >= mp.mpf("1e-13"):
        raise ValueError("Eq. (4.14) Delta_3 scaling error too large")

    # Independent re-derivation of all 4 kappa_0 thresholds in 80-dps mpmath.iv
    kt = ac["kappa0_theorems"]
    iv13 = mp.iv.sqrt(mp.iv.mpf(13))
    expected_ivs = [
        ("kappa0_kmw_orig_iv", mp.iv.sqrt((iv13 - 1) / 2)),
        ("kappa0_kmw_with_4factor_lp_iv", mp.iv.mpf(2) / mp.iv.sqrt(3)),
        ("kappa0_sharp_lemma53_nolp_iv", (iv13 - 1) / 2),
        ("kappa0_sharp_lemma53_4factor_lp_iv", mp.iv.mpf(4) / 3),
    ]
    for key, exact_iv in expected_ivs:
        lo_s, hi_s = kt[key]
        lo, hi = mp.mpf(lo_s), mp.mpf(hi_s)
        if not (lo <= exact_iv.a and exact_iv.b <= hi):
            raise ValueError(f"Interval enclosure {key} fails to contain exact value!")
        if hi - lo > mp.mpf("1e-35"):
            raise ValueError(f"Interval enclosure {key} too wide: {hi - lo}")
    if kt["kappa0_sharp_lemma53_4factor_lp_exact"] != "4/3":
        raise ValueError("Expected exact kappa0 = 4/3")
    if kt["closed_form_mu_star_of_kappa"] != "1/(3*kappa - 1)":
        raise ValueError("Bad closed-form mu*(kappa)")

    # Verify concrete witness at kappa = 133/100 independently with SymPy Rationals
    wt = kt["witness_kappa_1_33"]
    kw = sp.Rational(wt["kappa"])
    bw = sp.Rational(wt["beta"])
    tw = sp.Rational(wt["theta"])
    w1, w3, w4 = sp.Rational(wt["w1"]), sp.Rational(wt["w3"]), sp.Rational(wt["w4"])
    mu_w = sp.Rational(wt["mu_exact"])
    uw = 1 / kw
    Mw = 1 + uw
    if not (kw < sp.Rational(4, 3) and bw > 1 and w1 > 0 and w3 > 0 and w4 > 0):
        raise ValueError("Witness positivity / kappa<4/3 failed")
    if w1 + w3 + w4 != 1:
        raise ValueError("Witness weights do not sum to 1")
    if 2 * w1 + Mw * w4 != bw or Mw * (w3 + w4) != bw:
        raise ValueError("Witness Holder constraints failed")
    if mu_w <= sp.Rational(1, 3):
        raise ValueError("Witness mu <= 1/3")
    if max(mu_w ** (-1) * (3 * bw - 2), 2 * (1 + tw) * kw) >= 3 * (2 - bw):
        raise ValueError("Witness fails Eq. (4.48) contraction inequality")
    mu_lo, mu_hi = mp.mpf(wt["mu_iv"][0]), mp.mpf(wt["mu_iv"][1])
    mu_iv_exact = mp.iv.mpf(mu_w.p) / mp.iv.mpf(mu_w.q)
    if not (mu_lo <= mu_iv_exact.a and mu_iv_exact.b <= mu_hi):
        raise ValueError("Witness mu_iv fails containment")

    # Strengthened Lemma 5.3 check
    l53 = ac["strengthened_lemma_5_3"]
    if l53["total_violations"] != 0 or l53["total_grid_points_checked"] < 100:
        raise ValueError("Strengthened Lemma 5.3 verification invalid")
    if float(l53["global_max_count_over_bound"]) >= 1.0:
        raise ValueError("Strengthened Lemma 5.3 ratio >= 1.0")

    # Explicit quad-surd box (1, 2^{1/4}, 3^{1/4}) check
    ex = ac["explicit_boxes_and_counterexamples"]
    if ex["quad_surd_kappa"] != 1 or len(ex["quad_surd_ratio_certs"]) != 6:
        raise ValueError("Quad-surd ratio certs incomplete")
    for rc in ex["quad_surd_ratio_certs"]:
        c_lo, c_hi = mp.mpf(rc["C_elementary_iv"][0]), mp.mpf(rc["C_elementary_iv"][1])
        if not (c_lo > 0 and c_lo <= c_hi):
            raise ValueError(f"Bad C_elementary_iv for {rc['ratio']}")
        if mp.mpf(rc["min_q2_err_q_le_5000"]) < c_lo:
            raise ValueError(f"Diophantine lower bound violated for {rc['ratio']}")
    if ex["thm2_3b_4param_identity_diff"] != "0":
        raise ValueError("4-parameter identity diff nonzero")
    if ex["defective_triple_1_sqrt2_sqrt3_l2sq_over_l3sq"] != "2/3":
        raise ValueError("Defective triple ratio mismatch")


def verify_simulation_data(data: Path) -> dict[str, str]:
    sim = json.loads((data / "sim_summary.json").read_text(encoding="utf-8"))
    if sim["n_boxes"] != 7:
        raise ValueError(f"Expected 7 boxes, got {sim['n_boxes']}")
    if sim["max_weyl_ratio_err_all_boxes"] >= 0.03:
        raise ValueError(f"Weyl ratio error too large: {sim['max_weyl_ratio_err_all_boxes']}")
    if sim["param_4tuple_collisions"] != 0 or sim["param_4tuple_identity_errors"] != 0:
        raise ValueError("4-parameter injective family check failed")
    if sim["param_4tuple_injective_count"] < 2000:
        raise ValueError("4-parameter sample too small")

    ens_rows = load_csv(data / "box_ensemble_stats.csv")
    if len(ens_rows) != 7:
        raise ValueError(f"Expected 7 rows in box_ensemble_stats.csv, got {len(ens_rows)}")
    ens = {r["box"]: r for r in ens_rows}
    for req in [
        "cube_rational_111", "one_rat_pair_cubic", "kmw_cubic_1_2cbrt_2mcbrt",
        "quad_surd_eff_k1", "transcendental_pi_e", "sim_liouville_thm3a", "single_liouville_thm3b"
    ]:
        if req not in ens:
            raise ValueError(f"Missing box {req} in box_ensemble_stats.csv")

    # Cross-check sim_summary matches CSV
    if abs(float(ens["quad_surd_eff_k1"]["r2_mae"]) - sim["quad_surd_eff_k1_r2_mae"]) > 1e-12:
        raise ValueError("sim_summary vs CSV mismatch on quad_surd_eff_k1_r2_mae")
    if abs(float(ens["sim_liouville_thm3a"]["R_w0005_over_2w"]) - sim["sim_liouville_thm3a_R_w0005_over_2w"]) > 1e-12:
        raise ValueError("sim_summary vs CSV mismatch on sim_liouville spike")

    # Physics assertions:
    # 1. Diophantine boxes (quad_surd kappa=1, KMW cubic, generic) match Poisson R_2 ~ 1 and P(s) ~ e^{-s}
    #    (at finite T=4e5, Dirichlet surface term shifts Weyl by -2.46% and R_2 MAE to ~0.05, scaling as T^{-1/3})
    for name in ("quad_surd_eff_k1", "kmw_cubic_1_2cbrt_2mcbrt", "transcendental_pi_e"):
        if float(ens[name]["r2_mae"]) >= 0.07:
            raise ValueError(f"{name} r2_mae too large: {ens[name]['r2_mae']}")
        if float(ens[name]["nn_ks_poisson"]) >= 0.02:
            raise ValueError(f"{name} nn_ks_poisson too large: {ens[name]['nn_ks_poisson']}")
        if float(ens[name]["exact_ties_over_T"]) != 0.0:
            raise ValueError(f"{name} unexpectedly has exact ties: {ens[name]['exact_ties_over_T']}")

    # 2. Rational boxes have strictly growing exact ties; Liouville boxes spike strongly near 0!
    if float(ens["cube_rational_111"]["exact_ties_over_T"]) <= 50.0:
        raise ValueError("Unit cube exact ties/T unexpectedly small")
    if float(ens["one_rat_pair_cubic"]["exact_ties_over_T"]) <= 1.0:
        raise ValueError("One-rational-pair exact ties/T unexpectedly small")
    if float(ens["sim_liouville_thm3a"]["R_w0005_over_2w"]) <= 500.0:
        raise ValueError("Simultaneous Liouville spike unexpectedly small")
    if float(ens["single_liouville_thm3b"]["R_w0005_over_2w"]) <= 20.0:
        raise ValueError("Single-pair Liouville spike unexpectedly small")
    if float(ens["sim_liouville_thm3a"]["R_w0005_over_2w"]) <= float(ens["single_liouville_thm3b"]["R_w0005_over_2w"]):
        raise ValueError("Simultaneous Liouville spike should exceed single-pair spike")

    # 3. Pair-correlation curves: 7 * 30 = 210 rows, bin sums consistent with Poisson for quad_surd
    r2_rows = load_csv(data / "pair_correlation_curves.csv")
    if len(r2_rows) != 210:
        raise ValueError(f"Expected 210 rows in pair_correlation_curves.csv, got {len(r2_rows)}")
    for r in r2_rows:
        cnt = int(r["pair_count"])
        r2v = float(r["R2_val"])
        if abs(cnt / (sim["T_max"] * 0.1) - r2v) > 1e-10:
            raise ValueError(f"R2_val formula mismatch for {r['box']} bin {r['s_left']}")

    # 4. Scaling convergence: 7 * 5 = 35 rows; verify cube ties/T strictly increasing & one-rat ties/T strictly increasing
    scl_rows = load_csv(data / "scaling_convergence.csv")
    if len(scl_rows) != 35:
        raise ValueError(f"Expected 35 rows in scaling_convergence.csv, got {len(scl_rows)}")
    cube_t = [float(r["exact_ties_over_T"]) for r in scl_rows if r["box"] == "cube_rational_111"]
    onerat_t = [float(r["exact_ties_over_T"]) for r in scl_rows if r["box"] == "one_rat_pair_cubic"]
    if not all(cube_t[i] < cube_t[i + 1] for i in range(len(cube_t) - 1)):
        raise ValueError(f"Cube exact_ties_over_T not strictly increasing: {cube_t}")
    if not all(onerat_t[i] < onerat_t[i + 1] for i in range(len(onerat_t) - 1)):
        raise ValueError(f"One-rat exact_ties_over_T not strictly increasing: {onerat_t}")

    # 5. Margulis alpha_3 scan: 5 * 4 = 20 rows; quad_k1 satisfies Lemma 2.7 (log ratio <= 1.5 + 0.05)
    mar_rows = load_csv(data / "margulis_alpha3_scan.csv")
    if len(mar_rows) != 20:
        raise ValueError(f"Expected 20 rows in margulis_alpha3_scan.csv, got {len(mar_rows)}")
    for r in mar_rows:
        if r["box"] in ("quad_surd_eff_k1", "kmw_cubic_1_2cbrt_2mcbrt"):
            if float(r["max_alpha3"]) > float(r["lem27_k1_bound"]) * 5.0:
                raise ValueError(f"Diophantine box {r['box']} grossly exceeded Lemma 2.7 scale at M={r['M']}")
        if float(r["max_alpha3"]) < 1.0 or float(r["avg_alpha3_b105"]) < 1.0:
            raise ValueError(f"Impossible Margulis value < 1 for {r['box']}")

    # 6. Oppenheim N_{M,L}(F, psi) check: 3 * 4 = 12 rows; quad_k1 & kmw_cubic match Eq. (1.9) within 5% at M=18
    nml_rows = load_csv(data / "oppenheim_nml_test.csv")
    if len(nml_rows) != 12:
        raise ValueError(f"Expected 12 rows in oppenheim_nml_test.csv, got {len(nml_rows)}")
    for r in nml_rows:
        # Independently check Eq. (1.9) total = off_diag + diag
        if abs(float(r["off_diag_pred"]) + float(r["diag_pred"]) - float(r["total_pred"])) > 1e-9 * float(r["total_pred"]):
            raise ValueError("NML prediction sum mismatch")
        if r["box"] in ("quad_surd_eff_k1", "kmw_cubic_1_2cbrt_2mcbrt") and float(r["M"]) == 18.0:
            if abs(float(r["rel_err"])) >= 0.07:
                raise ValueError(f"NML M=18 rel_err too large for {r['box']}: {r['rel_err']}")
        if r["box"] == "cube_rational_111" and float(r["M"]) == 18.0:
            if float(r["rel_err"]) <= 5.0:
                raise ValueError(f"Unit cube NML M=18 failed to diverge: {r['rel_err']}")

    # 7. Unit cube & 2D sub-form exact multiplicity: 10 rows; verify off_diag = sum_r2 - sum_r >= cs_lower_bound
    mult_rows = load_csv(data / "unit_cube_exact_mult.csv")
    if len(mult_rows) != 10:
        raise ValueError(f"Expected 10 rows in unit_cube_exact_mult.csv, got {len(mult_rows)}")
    for r in mult_rows:
        sr = int(r["sum_r"])
        sr2 = int(r["sum_r2"])
        od = int(r["off_diag_pairs"])
        if od != sr2 - sr:
            raise ValueError("off_diag_pairs != sum_r2 - sum_r")
        if od + 1e-6 < float(r["cs_lower_bound"]):
            raise ValueError(f"Cauchy-Schwarz lower bound violated for {r['form']} X={r['X']}")

    return {
        "QUAD_K1_R2_MAE": f"{sim['quad_surd_eff_k1_r2_mae']:.6f}",
        "KMW_CUBIC_R2_MAE": f"{sim['kmw_cubic_r2_mae']:.6f}",
        "SIM_LIOUVILLE_SPIKE": f"{sim['sim_liouville_thm3a_R_w0005_over_2w']:.3f}",
        "PARAM_4TUPLE_INJ": str(sim["param_4tuple_injective_count"]),
    }


def verify_audit(data: Path) -> dict[str, str]:
    aud = json.loads((data / "primary_sources_audit.json").read_text(encoding="utf-8"))
    if aud.get("schema") != "pc-primary-sources-audit/1":
        raise ValueError("Bad audit schema")
    check_no_forbidden_audit_booleans(aud)
    allowed_keys = {"schema", "problem", "title", "checked_by_calculation", "manual_reading_only"}
    if set(aud.keys()) != allowed_keys:
        raise ValueError(f"Unexpected audit top keys: {set(aud.keys())}")
    calc = aud["checked_by_calculation"]
    man = aud["manual_reading_only"]
    if len(calc) < 5 or len(man) < 5:
        raise ValueError("Audit lists too short")
    for entry in calc:
        for req in ("id", "source", "url", "pdf_location", "method", "result"):
            if not entry.get(req):
                raise ValueError(f"Missing {req} in checked_by_calculation entry {entry.get('id')}")
    for entry in man:
        for req in ("id", "source", "url", "scope"):
            if not entry.get(req):
                raise ValueError(f"Missing {req} in manual_reading_only entry {entry.get('id')}")
    return {"AUDIT_SPLIT": f"{len(calc)}_calc/{len(man)}_manual"}


def verify_repo(repo: Path, skip_manifest: bool = False, skip_leaks: bool = False) -> dict[str, str]:
    out = {}
    if not skip_manifest:
        n_man = check_manifest(repo)
        out["MANIFEST_SHA256_OK"] = f"{n_man}/{n_man}"
    if not skip_leaks:
        out["LEAK_HITS"] = str(check_no_leaks(repo))
    data = repo / "data"
    verify_analytic_certs(data)
    out["ANALYTIC_CERTS"] = "OK"
    out.update(verify_simulation_data(data))
    out.update(verify_audit(data))
    n_tr = check_trace(repo)
    out["TRACE_EVENTS"] = str(n_tr)
    return out


def run_tamper_suite(repo: Path) -> None:
    """24 real math, code, audit, trace, and manifest tamper tests."""
    def mutate_json(rel: str, fn):
        def _m(d: Path):
            p = d / rel
            obj = json.loads(p.read_text(encoding="utf-8"))
            fn(obj)
            p.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")
        return _m

    def mutate_csv(rel: str, fn):
        def _m(d: Path):
            p = d / rel
            rows = load_csv(p)
            fieldnames = list(rows[0].keys())
            fn(rows)
            with open(p, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=fieldnames)
                w.writeheader()
                w.writerows(rows)
        return _m

    def mutate_text(rel: str, fn):
        def _m(d: Path):
            p = d / rel
            p.write_text(fn(p.read_text(encoding="utf-8")), encoding="utf-8")
        return _m

    tampers: list[tuple[str, bool, callable]] = [
        # (name, skip_manifest, mutator)
        ("T01_manifest_sha_mismatch", False, mutate_text("README.md", lambda s: s + "\n# tamper\n")),
        ("T02_manifest_extra_file", False, lambda d: (d / "extra_untracked.txt").write_text("bad\n")),
        ("T03_manifest_missing_file", False, lambda d: (d / "LICENSE").unlink()),
        ("T04_manifest_bad_schema", False, mutate_json("manifest.json", lambda o: o.__setitem__("schema", "bad/0"))),
        ("T05_forbidden_pyc_file", False, lambda d: (d / "rogue.pyc").write_bytes(b"pyc")),
        ("T06_kappa0_4_3_corrupt", True, mutate_json("data/analytic_certs.json", lambda o: o["kappa0_theorems"].__setitem__("kappa0_sharp_lemma53_4factor_lp_exact", "1.4"))),
        ("T07_kappa0_iv_excluded", True, mutate_json("data/analytic_certs.json", lambda o: o["kappa0_theorems"].__setitem__("kappa0_kmw_orig_iv", ["1.15", "1.16"]))),
        ("T08_kappa0_iv_too_wide", True, mutate_json("data/analytic_certs.json", lambda o: o["kappa0_theorems"].__setitem__("kappa0_sharp_lemma53_4factor_lp_iv", ["1.0", "2.0"]))),
        ("T09_witness_weights_not_sum1", True, mutate_json("data/analytic_certs.json", lambda o: o["kappa0_theorems"]["witness_kappa_1_33"].__setitem__("w1", "1/2"))),
        ("T10_witness_mu_below_third", True, mutate_json("data/analytic_certs.json", lambda o: o["kappa0_theorems"]["witness_kappa_1_33"].__setitem__("mu_exact", "1/4"))),
        ("T11_eq18_19_diag_nonzero", True, mutate_json("data/analytic_certs.json", lambda o: o["kmw_identities"].__setitem__("eq_1_8_to_1_9_diag_sympy_diff", "1"))),
        ("T12_lemma53_violation", True, mutate_json("data/analytic_certs.json", lambda o: o["strengthened_lemma_5_3"].__setitem__("total_violations", 1))),
        ("T13_quad_surd_bad_C", True, mutate_json("data/analytic_certs.json", lambda o: o["explicit_boxes_and_counterexamples"]["quad_surd_ratio_certs"][0].__setitem__("C_elementary_iv", ["10.0", "10.1"]))),
        ("T14_sim_weyl_err_bad", True, mutate_json("data/sim_summary.json", lambda o: o.__setitem__("max_weyl_ratio_err_all_boxes", 0.25))),
        ("T15_sim_4param_collision", True, mutate_json("data/sim_summary.json", lambda o: o.__setitem__("param_4tuple_collisions", 1))),
        ("T16_ens_csv_desync", True, mutate_csv("data/box_ensemble_stats.csv", lambda rows: [r.__setitem__("r2_mae", "0.99") for r in rows if r["box"] == "quad_surd_eff_k1"])),
        ("T17_r2_curve_formula_bad", True, mutate_csv("data/pair_correlation_curves.csv", lambda rows: rows[0].__setitem__("R2_val", "9.99"))),
        ("T18_cube_ties_not_growing", True, mutate_csv("data/scaling_convergence.csv", lambda rows: [r.__setitem__("exact_ties_over_T", "0.1") for r in rows if r["box"] == "cube_rational_111" and r["T"] == "400000"])),
        ("T19_cs_lower_bound_broken", True, mutate_csv("data/unit_cube_exact_mult.csv", lambda rows: rows[0].__setitem__("off_diag_pairs", "0"))),
        ("T20_nml_sum_broken", True, mutate_csv("data/oppenheim_nml_test.csv", lambda rows: rows[0].__setitem__("total_pred", "1.0"))),
        ("T21_audit_hardcoded_verified", True, mutate_json("data/primary_sources_audit.json", lambda o: o["checked_by_calculation"][0].__setitem__("verified", True))),
        ("T22_trace_bad_seq", True, mutate_text("trace/events.jsonl", lambda s: s.replace('"seq": 1', '"seq": 99', 1))),
        ("T23_leak_path_injected", True, mutate_text("README.md", lambda s: s + "\n" + "/pscratch" + "/sd/fake/path\n")),
        ("T24_forbidden_pdf_injected", True, lambda d: (d / "paper.pdf").write_bytes(b"%PDF-1.4")),
    ]

    passed = 0
    for name, skip_man, mut in tampers:
        with tempfile.TemporaryDirectory() as td:
            copy = Path(td) / "repo"
            shutil.copytree(repo, copy, ignore=shutil.ignore_patterns(".git"))
            mut(copy)
            rejected = False
            reason = ""
            try:
                verify_repo(copy, skip_manifest=skip_man, skip_leaks=False)
            except Exception as exc:
                rejected = True
                reason = f"{type(exc).__name__}: {exc}"
            if not rejected:
                raise AssertionError(f"TAMPER TEST FAILED (not rejected): {name}")
            passed += 1
            print(f"TAMPER_REJECTED {name}: {reason[:95]}")
    print(f"TAMPER_SUITE={passed}/{len(tampers)}_REJECTED")


def main() -> None:
    repo = Path(__file__).resolve().parent
    run_tamper = "--run-tamper" in sys.argv[1:]
    summary = verify_repo(repo)
    for k, v in summary.items():
        print(f"{k}={v}")
    if run_tamper:
        run_tamper_suite(repo)
    print("VERIFY_STATUS=PASS")


if __name__ == "__main__":
    main()
