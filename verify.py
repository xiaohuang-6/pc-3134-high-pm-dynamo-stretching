#!/usr/bin/env python3
"""Deterministic pure-stdlib verification suite for PC-3134."""
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import statistics
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
EXPECTED_FAM00_SHA = "098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gz_json(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def check_data_manifest(data_dir):
    man_path = os.path.join(data_dir, "manifest.json")
    with open(man_path, "r") as f:
        man = json.load(f)
    entries = man["files"]
    if len(entries) < 20:
        raise AssertionError("too few files in data/manifest.json")
    for e in entries:
        p = os.path.join(data_dir, e["name"])
        if not os.path.isfile(p):
            raise AssertionError("missing data file: %s" % e["name"])
        sz = os.path.getsize(p)
        if sz != e["bytes"]:
            raise AssertionError("byte mismatch for %s: %d != %d" % (e["name"], sz, e["bytes"]))
        dig = sha256_file(p)
        if dig != e["sha256"]:
            raise AssertionError("sha256 mismatch for %s" % e["name"])
    with gzip.open(os.path.join(data_dir, "solve.cpp.gz"), "rb") as f:
        raw_sha = hashlib.sha256(f.read()).hexdigest()
    if raw_sha != EXPECTED_FAM00_SHA:
        raise AssertionError("solve.cpp.gz hash mismatch: %s" % raw_sha)
    return len(entries), raw_sha


def check_selftest(data_dir):
    with open(os.path.join(data_dir, "selftest_output.txt"), "r") as f:
        txt = f.read()
    def grab(pat):
        m = re.search(pat, txt)
        if not m:
            raise AssertionError("missing selftest pattern: %s" % pat)
        return float(m.group(1))
    order_rat = grab(r"ideal_mhd_order_ratio=([0-9.eE+-]+)")
    pu = grab(r"parseval_u=([0-9.eE+-]+)")
    pb = grab(r"parseval_b=([0-9.eE+-]+)")
    pw = grab(r"parseval_work=([0-9.eE+-]+)")
    herm = grab(r"parseval_u=.*herm=([0-9.eE+-]+)")
    divu = grab(r"div_u=([0-9.eE+-]+)")
    divb = grab(r"div_b=([0-9.eE+-]+)")
    d_ek = grab(r"fe_vs_rk3_dEk=([0-9.eE+-]+)")
    d_eb = grab(r"dEb=([0-9.eE+-]+)")
    g_fd48 = grab(r"interp n=48 .*rel_grad_fd_trilin=([0-9.eE+-]+)")
    g_cu48 = grab(r"interp n=48 .*rel_grad_cubic=([0-9.eE+-]+)")
    if not (7.9 <= order_rat <= 8.1):
        raise AssertionError("ideal MHD order ratio out of range: %g" % order_rat)
    if max(pu, pb, pw) >= 1e-13:
        raise AssertionError("Parseval selftest error too large")
    if max(herm, divu, divb) >= 1e-15:
        raise AssertionError("symmetry/divergence selftest error too large")
    if d_ek != 0.0 or d_eb != 0.0:
        raise AssertionError("FE vs RK3 state trajectory diverged")
    if g_fd48 / g_cu48 < 4.0:
        raise AssertionError("cubic grad interpolation advantage < 4x at n=48")
    return order_rat, pu, pb, pw, g_fd48 / g_cu48


def check_orig_ensemble(data_dir, summary):
    total = failed = unreached = 0
    max_div = max_bud = 0.0
    groups = {}
    for i in range(4):
        obj = load_gz_json(os.path.join(data_dir, "orig_results_%d.json.gz" % i))
        failed += obj["failed"]
        for c in obj["cases"]:
            total += 1
            if c.get("failed"):
                continue
            if not c["reached_target"]:
                unreached += 1
            groups.setdefault((c["case"], c["n"]), []).append(c)
            for s in c["samples"]:
                max_div = max(max_div, s["div_max"])
                max_bud = max(max_bud, abs(s["budget_error"]))
    if total != 512 or failed != 0 or unreached != 0:
        raise AssertionError("orig count mismatch: total=%d failed=%d unreached=%d" % (total, failed, unreached))
    if max_div >= 1e-14:
        raise AssertionError("orig max_div too high: %e" % max_div)
    # Cross-check summary.json group stats and verify 0/16 resolved at resistive scale
    sum_map = {(g["case"], g["n"]): g for g in summary["orig_ensemble"]["groups"]}
    if len(sum_map) != 16:
        raise AssertionError("expected 16 orig groups")
    resolved_b = 0
    min_bin_u = 1e9
    max_bin_u = 0.0
    for (ci, n), cs in sorted(groups.items()):
        sg = sum_map[(ci, n)]
        kmax = n // 3 - 1
        pm = 4 << (ci % 4)
        nu = cs[0]["nu"]
        kkb_vals = []
        ebek_vals = []
        pilow_vals = []
        binu_vals = []
        for c in cs:
            ss = c["samples"]
            dt_tot = ss[27]["t"] - ss[14]["t"]
            dvis = (ss[27]["viscous"] - ss[14]["viscous"]) / dt_tot
            wk = []
            we = []
            wp = []
            wbu = []
            for s in ss[14:]:
                eu_k = s["Eu_k"]
                epu = 2.0 * nu * sum(k * k * eu_k[k] for k in range(len(eu_k)))
                ke = (epu / nu ** 3) ** 0.25
                wk.append(kmax / (ke * math.sqrt(pm)))
                we.append(s["Eb"] / s["Ek"])
                wp.append(s["Pi_below_forcing"])
                wbu.append(epu)
            kkb_vals.append(statistics.mean(wk))
            ebek_vals.append(statistics.mean(we))
            pilow_vals.append(statistics.mean(wp))
            binu_vals.append(statistics.mean(wbu) / dvis)
        m_kkb = statistics.mean(kkb_vals)
        m_ebek = statistics.mean(ebek_vals)
        m_pi = statistics.mean(pilow_vals)
        m_bu = statistics.mean(binu_vals)
        if abs(m_kkb - sg["kmax_over_ketab"]["mean"]) > 1e-4:
            raise AssertionError("orig kmax/ketab mismatch (%d,%d)" % (ci, n))
        if abs(m_ebek - sg["Eb_over_Ek"]["mean"]) > 1e-4:
            raise AssertionError("orig Eb/Ek mismatch (%d,%d)" % (ci, n))
        if abs(m_pi - sg["Pi_below_forcing"]["mean"]) > 1e-4:
            raise AssertionError("orig Pi_below_forcing mismatch (%d,%d)" % (ci, n))
        if m_pi >= 0.0:
            raise AssertionError("expected negative Pi_below_forcing for (%d,%d)" % (ci, n))
        if m_kkb >= 1.2:
            resolved_b += 1
        min_bin_u = min(min_bin_u, m_bu)
        max_bin_u = max(max_bin_u, m_bu)
    if resolved_b != 0:
        raise AssertionError("expected 0/16 orig groups with kmax/ketab >= 1.2, got %d" % resolved_b)
    if abs(max_bud - summary["orig_ensemble"]["max_budget_error"]) > 1e-9:
        raise AssertionError("orig max_budget_error mismatch")
    return total, max_div, max_bud, resolved_b, min_bin_u, max_bin_u


def check_diffs(data_dir, summary):
    def get_last(name):
        c = load_gz_json(os.path.join(data_dir, name))["cases"][0]
        return c, c["samples"][-1]
    fe_errs = []
    rk_errs = []
    for dtag in ("002", "001", "0005"):
        _, sf = get_last("diff_det_fe_%s.json.gz" % dtag)
        _, sr = get_last("diff_det_rk3_%s.json.gz" % dtag)
        fe_errs.append(abs(sf["budget_error"]))
        rk_errs.append(abs(sr["budget_error"]))
    fe_r1, fe_r2 = fe_errs[0] / fe_errs[1], fe_errs[1] / fe_errs[2]
    rk_r1, rk_r2 = rk_errs[0] / rk_errs[1], rk_errs[1] / rk_errs[2]
    if not (1.9 <= fe_r1 <= 2.1 and 1.9 <= fe_r2 <= 2.1):
        raise AssertionError("FE order ratios unexpected: %.3f, %.3f" % (fe_r1, fe_r2))
    if not (7.9 <= rk_r1 <= 8.1 and 7.9 <= rk_r2 <= 8.1):
        raise AssertionError("RK3 order ratios unexpected: %.3f, %.3f" % (rk_r1, rk_r2))
    imp_0005 = fe_errs[2] / rk_errs[2]
    if imp_0005 < 1000.0:
        raise AssertionError("RK3 improvement at dt=0.005 < 1000x: %.1f" % imp_0005)
    # Forced cancellation trap check
    ff = [abs(get_last("diff_forced_fe_%s.json.gz" % d)[1]["budget_error"]) for d in ("002", "001", "0005")]
    fr = [abs(get_last("diff_forced_rk3_%s.json.gz" % d)[1]["budget_error"]) for d in ("002", "001", "0005")]
    if not (ff[2] > ff[1]):
        raise AssertionError("expected non-monotonic FE forced cancellation check")
    if not (6.5 <= fr[0] / fr[1] <= 10.5 and 6.5 <= fr[1] / fr[2] <= 10.5):
        raise AssertionError("forced RK3 ratios unexpected")
    # n=48 deterministic paired FE vs RK3
    _, s48f = get_last("diff_det_n48_fe.json.gz")
    _, s48r = get_last("diff_det_n48_rk3.json.gz")
    if s48f["Ek"] != s48r["Ek"] or s48f["Eb"] != s48r["Eb"]:
        raise AssertionError("n=48 FE vs RK3 state mismatch")
    if abs(s48r["sum_TL"] + s48r["work_x"]) >= 1e-13:
        raise AssertionError("n=48 sum_TL + work_x mismatch")
    rat48 = abs(s48f["budget_error"] / s48r["budget_error"])
    if abs(rat48 - summary["differential_checks"]["n48_det"]["ratio_tot"]) > 1e-6:
        raise AssertionError("summary n48_det ratio mismatch")
    return fe_r1, fe_r2, rk_r1, rk_r2, imp_0005, rat48


def check_fixed_ensemble(data_dir, summary):
    all_cases = []
    for fn in ("resolved_n64.json.gz", "resolved_n96_a.json.gz", "resolved_n96_bc.json.gz"):
        obj = load_gz_json(os.path.join(data_dir, fn))
        if obj["failed"] != 0:
            raise AssertionError("%s has failed=%d" % (fn, obj["failed"]))
        all_cases.extend(obj["cases"])
    if len(all_cases) != 100:
        raise AssertionError("expected 100 fixed runs, got %d" % len(all_cases))
    max_herm = max_divu = max_divb = max_pu = max_pb = max_pw = 0.0
    max_tl_err = max_lyap_sum = max_zeta_err = max_detF = max_bud_res = 0.0
    groups = {}
    for c in all_cases:
        if not c["reached_target"]:
            raise AssertionError("fixed run did not reach target: case=%d rep=%d" % (c["case"], c["rep"]))
        groups.setdefault((c["case"], c["n"]), []).append(c)
        max_herm = max(max_herm, c["max_herm_err"])
        max_divu = max(max_divu, c["max_div_u"])
        max_divb = max(max_divb, c["max_div_b"])
        max_pu = max(max_pu, c["max_parseval_u"])
        max_pb = max(max_pb, c["max_parseval_b"])
        max_pw = max(max_pw, c["max_parseval_work"])
        max_detF = max(max_detF, c["max_detF_err"])
        max_lyap_sum = max(max_lyap_sum, abs(sum(c["lyap_mean"])))
        for s in c["samples"]:
            if not c["kinematic"]:
                max_tl_err = max(max_tl_err, abs(s["sum_TL"] + s["work_x"]))
            max_zeta_err = max(max_zeta_err, s["zeta_id_err"])
            if c["case"] not in (16, 34, 40, 41, 44):
                max_bud_res = max(max_bud_res, abs(s["budget_error"]))
    if max_herm >= 1e-14 or max_divu >= 1e-14 or max_divb >= 1e-14:
        raise AssertionError("fixed symmetry/divergence violation")
    if max(max_pu, max_pb, max_pw) >= 1e-12:
        raise AssertionError("fixed Parseval violation: %.2e %.2e %.2e" % (max_pu, max_pb, max_pw))
    if max_tl_err >= 1e-11:
        raise AssertionError("fixed TL conservation violation: %.2e" % max_tl_err)
    if max_lyap_sum >= 1e-5:
        raise AssertionError("fixed Lyapunov sum violation: %.2e" % max_lyap_sum)
    if max_zeta_err >= 1e-12:
        raise AssertionError("fixed zeta_id_err violation: %.2e" % max_zeta_err)
    if max_detF >= 1e-3:
        raise AssertionError("fixed detF error violation: %.2e" % max_detF)
    if max_bud_res >= 2e-4:
        raise AssertionError("resolved budget error too high: %.2e" % max_bud_res)

    # Cross-check summary.json values and core scientific claims
    smap = {(g["case"], g["n"]): g for g in summary["fixed_ensemble"]["groups"]}
    if len(smap) != len(groups):
        raise AssertionError("fixed group count mismatch")
    resolved_sat_ids = [(10, 64), (11, 64), (12, 64), (20, 96), (22, 96), (30, 64), (31, 64), (32, 96), (42, 96)]
    for key in resolved_sat_ids:
        cs = groups[key]
        sg = smap[key]
        tcut = 3.99 if cs[0]["t_end"] <= 15.0 else 5.99
        ebek = statistics.mean([statistics.mean([s["Eb_over_Ek"] for s in c["samples"] if s["t"] >= tcut]) for c in cs])
        kkb = statistics.mean([statistics.mean([s["kmax_over_ketab"] for s in c["samples"] if s["t"] >= tcut]) for c in cs])
        l1te = statistics.mean([c["lyap_mean"][0] * statistics.mean([s["tau_eta"] for s in c["samples"] if s["t"] >= tcut]) for c in cs])
        zbwte = statistics.mean([statistics.mean([s["zeta_B_w"] * s["tau_eta"] for s in c["samples"] if s["t"] >= tcut]) for c in cs])
        if kkb < 1.35:
            raise AssertionError("resolved claim violated for %s: kmax/ketab=%.3f" % (key, kkb))
        if abs(ebek - sg["Eb_over_Ek"]["mean"]) > 1e-4:
            raise AssertionError("summary Eb_over_Ek mismatch for %s" % (key,))
        if abs(l1te - sg["lyap1_tau_eta"]["mean"]) > 1e-4:
            raise AssertionError("summary lyap1_tau_eta mismatch for %s" % (key,))
        if abs(zbwte - sg["zeta_B_w_tau_eta"]["mean"]) > 1e-4:
            raise AssertionError("summary zeta_B_w_tau_eta mismatch for %s" % (key,))

    # Verify lock-in zeta_B_w / lyap1 -> 1 at Pm=8, 16 (n=96) vs ~1.5 kinematic
    r_kin_23 = smap[(23, 96)]["zeta_B_w_over_lyap1"]["mean"]
    r_sat_22 = smap[(22, 96)]["zeta_B_w_over_lyap1"]["mean"]
    r_sat_32 = smap[(32, 96)]["zeta_B_w_over_lyap1"]["mean"]
    if not (1.40 <= r_kin_23 <= 1.60):
        raise AssertionError("unexpected kinematic zBw/lyap1: %.4f" % r_kin_23)
    if not (0.95 <= r_sat_22 <= 1.06 and 0.94 <= r_sat_32 <= 1.06):
        raise AssertionError("unexpected saturated high-Pm zBw/lyap1: %.4f %.4f" % (r_sat_22, r_sat_32))
    return (len(all_cases), max_herm, max_divu, max_divb, max_pu, max_pb, max_pw,
            max_tl_err, max_lyap_sum, max_zeta_err, max_detF, max_bud_res,
            r_kin_23, r_sat_22, r_sat_32)


def run_tamper_tests(summary):
    passed = 0

    def expect_fail(label, fn):
        nonlocal passed
        try:
            fn()
        except Exception:
            passed += 1
            return
        raise AssertionError("tamper test DID NOT FAIL: %s" % label)

    # 1. Corrupted byte in data/manifest.json
    td = tempfile.mkdtemp(prefix="pc3134_t1_")
    try:
        shutil.copy2(os.path.join(DATA, "manifest.json"), os.path.join(td, "manifest.json"))
        shutil.copy2(os.path.join(DATA, "solve.cpp.gz"), os.path.join(td, "solve.cpp.gz"))
        with open(os.path.join(td, "manifest.json"), "r") as f:
            m = json.load(f)
        m["files"][0]["sha256"] = "0" * 64
        with open(os.path.join(td, "manifest.json"), "w") as f:
            json.dump(m, f)
        expect_fail("corrupted_manifest_sha256", lambda: check_data_manifest(td))
    finally:
        shutil.rmtree(td)

    # 2. Tampered selftest order ratio
    td = tempfile.mkdtemp(prefix="pc3134_t2_")
    try:
        with open(os.path.join(DATA, "selftest_output.txt"), "r") as f:
            txt = f.read().replace("ideal_mhd_order_ratio=7.965734e+00", "ideal_mhd_order_ratio=2.000000e+00")
        with open(os.path.join(td, "selftest_output.txt"), "w") as f:
            f.write(txt)
        expect_fail("tampered_selftest_order", lambda: check_selftest(td))
    finally:
        shutil.rmtree(td)

    # 3. Flipped reached_target in fixed_ensemble
    td = tempfile.mkdtemp(prefix="pc3134_t3_")
    try:
        for fn in ("resolved_n64.json.gz", "resolved_n96_a.json.gz", "resolved_n96_bc.json.gz"):
            obj = load_gz_json(os.path.join(DATA, fn))
            if fn == "resolved_n96_a.json.gz":
                obj["cases"][0]["reached_target"] = False
            with gzip.open(os.path.join(td, fn), "wt") as f:
                json.dump(obj, f)
        expect_fail("flipped_reached_target", lambda: check_fixed_ensemble(td, summary))
    finally:
        shutil.rmtree(td)

    # 4. Broken sum_TL + work_x identity
    td = tempfile.mkdtemp(prefix="pc3134_t4_")
    try:
        for fn in ("resolved_n64.json.gz", "resolved_n96_a.json.gz", "resolved_n96_bc.json.gz"):
            obj = load_gz_json(os.path.join(DATA, fn))
            if fn == "resolved_n96_a.json.gz":
                obj["cases"][0]["samples"][-1]["sum_TL"] += 1e-3
            with gzip.open(os.path.join(td, fn), "wt") as f:
                json.dump(obj, f)
        expect_fail("broken_lorentz_work_sum", lambda: check_fixed_ensemble(td, summary))
    finally:
        shutil.rmtree(td)

    # 5. Broken Lyapunov trace (sum != 0)
    td = tempfile.mkdtemp(prefix="pc3134_t5_")
    try:
        for fn in ("resolved_n64.json.gz", "resolved_n96_a.json.gz", "resolved_n96_bc.json.gz"):
            obj = load_gz_json(os.path.join(DATA, fn))
            if fn == "resolved_n96_a.json.gz":
                obj["cases"][0]["lyap_mean"][0] += 0.01
            with gzip.open(os.path.join(td, fn), "wt") as f:
                json.dump(obj, f)
        expect_fail("broken_lyapunov_trace", lambda: check_fixed_ensemble(td, summary))
    finally:
        shutil.rmtree(td)

    # 6. Violated zeta_id_err
    td = tempfile.mkdtemp(prefix="pc3134_t6_")
    try:
        for fn in ("resolved_n64.json.gz", "resolved_n96_a.json.gz", "resolved_n96_bc.json.gz"):
            obj = load_gz_json(os.path.join(DATA, fn))
            if fn == "resolved_n96_bc.json.gz":
                obj["cases"][0]["samples"][-1]["zeta_id_err"] = 1e-4
            with gzip.open(os.path.join(td, fn), "wt") as f:
                json.dump(obj, f)
        expect_fail("violated_zeta_identity", lambda: check_fixed_ensemble(td, summary))
    finally:
        shutil.rmtree(td)

    # 7. Corrupted summary.json Eb_over_Ek claim
    bad_sum = json.loads(json.dumps(summary))
    for g in bad_sum["fixed_ensemble"]["groups"]:
        if g["case"] == 32 and g["n"] == 96:
            g["Eb_over_Ek"]["mean"] += 0.05
    expect_fail("corrupted_summary_EbEk", lambda: check_fixed_ensemble(DATA, bad_sum))

    # 8. Broken differential RK3 ratio
    td = tempfile.mkdtemp(prefix="pc3134_t8_")
    try:
        for fn in os.listdir(DATA):
            if fn.startswith("diff_"):
                shutil.copy2(os.path.join(DATA, fn), os.path.join(td, fn))
        obj = load_gz_json(os.path.join(td, "diff_det_rk3_0005.json.gz"))
        obj["cases"][0]["samples"][-1]["budget_error"] = 1e-3
        with gzip.open(os.path.join(td, "diff_det_rk3_0005.json.gz"), "wt") as f:
            json.dump(obj, f)
        expect_fail("broken_rk3_diff_ratio", lambda: check_diffs(td, summary))
    finally:
        shutil.rmtree(td)

    return passed


def main():
    with open(os.path.join(HERE, "summary.json"), "r") as f:
        summary = json.load(f)
    n_files, fam_sha = check_data_manifest(DATA)
    order_rat, pu, pb, pw, g_adv = check_selftest(DATA)
    o_tot, o_div, o_bud, o_res, o_bu_min, o_bu_max = check_orig_ensemble(DATA, summary)
    fe_r1, fe_r2, rk_r1, rk_r2, imp_0005, rat48 = check_diffs(DATA, summary)
    (f_tot, f_herm, f_divu, f_divb, f_pu, f_pb, f_pw,
     f_tl, f_lsum, f_zerr, f_detF, f_bud, r_kin, r_pm8, r_pm16) = check_fixed_ensemble(DATA, summary)
    n_tamper = run_tamper_tests(summary)

    print("PC-3134 VERIFICATION SUITE: PASS")
    print("manifest_files=%d fam00_solve_sha256=%s" % (n_files, fam_sha))
    print("selftest: ideal_order=%.6f parseval_u=%.2e parseval_b=%.2e parseval_work=%.2e cubic_grad_gain_n48=%.2fx"
          % (order_rat, pu, pb, pw, g_adv))
    print("orig_512: total=%d failed=0 unreached=0 div_max=%.3e max_budget_err=%.3e resolved_ketab_ge_1.2=%d/16 binU_over_dvis=[%.5f,%.5f]"
          % (o_tot, o_div, o_bud, o_res, o_bu_min, o_bu_max))
    print("diff_checks: det_fe_ratios=(%.3f,%.3f) det_rk3_ratios=(%.3f,%.3f) rk3_gain_dt0005=%.1fx n48_det_gain=%.2fx"
          % (fe_r1, fe_r2, rk_r1, rk_r2, imp_0005, rat48))
    print("fixed_100: total=%d failed=0 unreached=0 herm=%.2e div_u=%.2e div_b=%.2e parseval=(%.2e,%.2e,%.2e) tl_err=%.2e lyap_sum=%.2e zeta_err=%.2e detF=%.2e max_bud_res=%.2e"
          % (f_tot, f_herm, f_divu, f_divb, f_pu, f_pb, f_pw, f_tl, f_lsum, f_zerr, f_detF, f_bud))
    print("lock_in: kin_pm8_zBw_over_lyap1=%.4f sat_pm8_zBw_over_lyap1=%.4f sat_pm16_zBw_over_lyap1=%.4f"
          % (r_kin, r_pm8, r_pm16))
    print("tamper_tests: %d/8 FAIL-CLOSED PASS" % n_tamper)


if __name__ == "__main__":
    main()
