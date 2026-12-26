#!/usr/bin/env python3
"""Deterministic pure-stdlib verification suite for PC-3134 (rev-2)."""
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import statistics
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
EXPECTED_FAM00_SHA = "098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698"
PRIMARY_9 = [(10, 64), (11, 64), (12, 64), (20, 96), (22, 96), (30, 64), (31, 64), (32, 96), (42, 96)]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gz_json(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def lin_slope(xs, ys):
    xm = statistics.mean(xs)
    ym = statistics.mean(ys)
    num = sum((x - xm) * (y - ym) for x, y in zip(xs, ys))
    den = sum((x - xm) ** 2 for x in xs)
    return num / den if den > 0 else 0.0


def check_data_manifest(data_dir):
    man_path = os.path.join(data_dir, "manifest.json")
    with open(man_path, "r") as f:
        man = json.load(f)
    entries = man["files"]
    if len(entries) < 34:
        raise AssertionError("too few files in data/manifest.json: %d" % len(entries))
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
    ff = [abs(get_last("diff_forced_fe_%s.json.gz" % d)[1]["budget_error"]) for d in ("002", "001", "0005")]
    fr = [abs(get_last("diff_forced_rk3_%s.json.gz" % d)[1]["budget_error"]) for d in ("002", "001", "0005")]
    if not (ff[2] > ff[1]):
        raise AssertionError("expected non-monotonic FE forced cancellation check")
    if not (6.5 <= fr[0] / fr[1] <= 10.5 and 6.5 <= fr[1] / fr[2] <= 10.5):
        raise AssertionError("forced RK3 ratios unexpected")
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


def _group_window_stats(cs, cut, lyap_mode="cum"):
    h1s, h2s, ebek_l, cl1_l, czb_l, zw_l1_l, w_ee_l = [], [], [], [], [], [], []
    dec = 0
    for c in cs:
        ws = [s for s in c["samples"] if s["t"] >= cut]
        m = len(ws) // 2
        h1 = statistics.mean(s["Eb_over_Ek"] for s in ws[:m])
        h2 = statistics.mean(s["Eb_over_Ek"] for s in ws[m:])
        if h2 < h1:
            dec += 1
        h1s.append(h1)
        h2s.append(h2)
        em_c = statistics.mean(s["Eb_over_Ek"] for s in ws)
        ek_c = statistics.mean(s["Ek"] for s in ws)
        ee_c = statistics.mean(s["eps_eta"] for s in ws)
        wx_c = statistics.mean(s["work_x"] for s in ws)
        zw_c = statistics.mean(s["zeta_B_w"] for s in ws)
        l1_c = c["lyap_mean"][0] if lyap_mode == "cum" else statistics.mean(s["ben_mean"][0] for s in ws)
        ebek_l.append(em_c)
        cl1_l.append(ee_c / (2.0 * ek_c * l1_c))
        czb_l.append(ee_c / (2.0 * ek_c * zw_c))
        zw_l1_l.append(zw_c / l1_c)
        w_ee_l.append(wx_c / ee_c)
    em = statistics.mean(ebek_l)
    d_grp = (statistics.mean(h2s) - statistics.mean(h1s)) / statistics.mean(h1s) * 100.0
    cl1_err = (statistics.mean(cl1_l) - em) / em * 100.0
    czb_err = (statistics.mean(czb_l) - em) / em * 100.0
    return dec, len(cs), em, d_grp, cl1_err, czb_err, statistics.mean(zw_l1_l), statistics.mean(w_ee_l)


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

    smap = {(g["case"], g["n"]): g for g in summary["fixed_ensemble"]["groups"]}
    amap = {(r["case"], r["n"]): r for r in summary["stationarity_audit"]["primary_9"]}
    if len(smap) != len(groups) or len(amap) != len(PRIMARY_9):
        raise AssertionError("fixed group or primary_9 count mismatch")

    total_dec = total_runs = 0
    for key in PRIMARY_9:
        cs = groups[key]
        sg = smap[key]
        ag = amap[key]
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

        # Verify archived window drift + all-9 balance consistency check errors
        dec, ntot, em_i, d_grp, cl1_err, czb_err, zrl_i, _ = _group_window_stats(cs, tcut, "cum")
        ai = ag["archived_window"]
        if dec != ai["declining_runs"] or ntot != ai["total_runs"]:
            raise AssertionError("declining_runs mismatch for %s" % (key,))
        if abs(d_grp - ai["drift_h2_vs_h1_grp_pct"]) > 0.05:
            raise AssertionError("drift_h2_vs_h1_grp_pct mismatch for %s: %.2f vs %.2f" % (key, d_grp, ai["drift_h2_vs_h1_grp_pct"]))
        if abs(cl1_err - ai["balance_check_lyap1_err_ratio_pct"]) > 0.05:
            raise AssertionError("balance_check_lyap1_err_ratio_pct mismatch for %s: %.2f vs %.2f" % (key, cl1_err, ai["balance_check_lyap1_err_ratio_pct"]))
        if abs(czb_err - ai["balance_check_zbw_err_ratio_pct"]) > 0.05:
            raise AssertionError("balance_check_zbw_err_ratio_pct mismatch for %s" % (key,))
        if abs(zrl_i - ai["zeta_B_w_over_lyap1"]["mean"]) > 1e-4:
            raise AssertionError("zBw/l1 mismatch for %s" % (key,))
        total_dec += dec
        total_runs += ntot

        # Verify matched Lyapunov endpoint window (t > t_stat)
        _, _, _, _, cl1_m, _, zrl_m, wee_m = _group_window_stats(cs, tcut + 0.5, "cum")
        am = ag["matched_lyap_endpoints"]
        if abs(zrl_m - am["zeta_B_w_over_lyap1"]["mean"]) > 1e-4:
            raise AssertionError("matched zBw/l1 mismatch for %s: %.4f vs %.4f" % (key, zrl_m, am["zeta_B_w_over_lyap1"]["mean"]))
        if abs(wee_m - am["W_over_eps_eta"]["mean"]) > 1e-4:
            raise AssertionError("matched W/eps_eta mismatch for %s" % (key,))
        if abs(cl1_m - am["balance_check_lyap1_err_ratio_pct"]) > 0.05:
            raise AssertionError("matched balance_check_lyap1_err mismatch for %s" % (key,))

    if total_dec != summary["stationarity_audit"]["declining_runs_total"] or total_runs != 48:
        raise AssertionError("total declining_runs mismatch: %d/%d vs %d" % (total_dec, total_runs, summary["stationarity_audit"]["declining_runs_total"]))

    # Verify kinematic growth rates (including subcritical case 13, Pm=1)
    kmap = {(r["case"], r["n"]): r for r in summary["stationarity_audit"]["kinematic_growth_rates"]}
    for key, kr in kmap.items():
        cs = groups[key]
        tcut = 3.99 if cs[0]["t_end"] <= 15.0 else 5.99
        gs = [lin_slope([s["t"] for s in c["samples"] if s["t"] >= tcut],
                        [math.log(max(s["Eb"], 1e-300)) for s in c["samples"] if s["t"] >= tcut]) for c in cs]
        gm = statistics.mean(gs)
        neg = sum(g < 0 for g in gs)
        if abs(gm - kr["gamma_Eb"]["mean"]) > 1e-4 or neg != kr["negative_runs"]:
            raise AssertionError("kinematic gamma_Eb mismatch for %s" % (key,))
    if kmap[(13, 64)]["gamma_Eb"]["mean"] >= 0.0 or kmap[(13, 64)]["negative_runs"] != 4:
        raise AssertionError("expected subcritical negative gamma_Eb on case 13 (Pm=1)")

    r_kin_23 = smap[(23, 96)]["zeta_B_w_over_lyap1"]["mean"]
    r_sat_22_inc = amap[(22, 96)]["archived_window"]["zeta_B_w_over_lyap1"]["mean"]
    r_sat_32_inc = amap[(32, 96)]["archived_window"]["zeta_B_w_over_lyap1"]["mean"]
    r_sat_22_exc = amap[(22, 96)]["matched_lyap_endpoints"]["zeta_B_w_over_lyap1"]["mean"]
    r_sat_32_exc = amap[(32, 96)]["matched_lyap_endpoints"]["zeta_B_w_over_lyap1"]["mean"]
    return (len(all_cases), max_herm, max_divu, max_divb, max_pu, max_pb, max_pw,
            max_tl_err, max_lyap_sum, max_zeta_err, max_detF, max_bud_res,
            total_dec, total_runs, kmap[(13, 64)]["gamma_Eb"]["mean"],
            r_kin_23, r_sat_22_inc, r_sat_32_inc, r_sat_22_exc, r_sat_32_exc)


def check_extended_stationarity(data_dir, summary):
    ext = summary["extended_stationarity"]
    all_cases = []
    for fn in ext["files"]:
        obj = load_gz_json(os.path.join(data_dir, fn))
        if obj["failed"] != 0:
            raise AssertionError("%s has failed=%d" % (fn, obj["failed"]))
        all_cases.extend(obj["cases"])
    if len(all_cases) != 60 or len(all_cases) != ext["total"]:
        raise AssertionError("expected 60 extended runs, got %d" % len(all_cases))
    max_herm = max_divu = max_divb = max_pu = max_pb = max_pw = 0.0
    max_tl_err = max_lyap_sum = max_zeta_err = max_detF = max_bud = max_bud_n96 = 0.0
    groups = {}
    for c in all_cases:
        if not c["reached_target"]:
            raise AssertionError("extended run did not reach target: case=%d rep=%d" % (c["case"], c["rep"]))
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
            max_tl_err = max(max_tl_err, abs(s["sum_TL"] + s["work_x"]))
            max_zeta_err = max(max_zeta_err, s["zeta_id_err"])
            max_bud = max(max_bud, abs(s["budget_error"]))
            if c["n"] == 96:
                max_bud_n96 = max(max_bud_n96, abs(s["budget_error"]))
    if max_herm >= 1e-14 or max_divu >= 1e-14 or max_divb >= 1e-14:
        raise AssertionError("extended symmetry/divergence violation")
    if max(max_pu, max_pb, max_pw) >= 1e-12:
        raise AssertionError("extended Parseval violation")
    if max_tl_err >= 1e-11:
        raise AssertionError("extended TL conservation violation")
    if max_lyap_sum >= 1e-5:
        raise AssertionError("extended Lyapunov sum violation")
    if max_zeta_err >= 1e-12:
        raise AssertionError("extended zeta_id_err violation")
    if max_detF >= 1e-3:
        raise AssertionError("extended detF violation")
    if max_bud >= 3e-4 or max_bud_n96 >= 1e-4:
        raise AssertionError("extended budget error too high: %.2e / %.2e" % (max_bud, max_bud_n96))

    emap = {(g["case"], g["n"]): g for g in ext["groups"]}
    if len(emap) != 12 or len(groups) != 12:
        raise AssertionError("expected 12 extended groups")
    for key, eg in emap.items():
        cs = groups[key]
        late_cut = 29.99 if cs[0]["n"] == 64 else 15.99
        dec, ntot, em, d_grp, cl1_err, czb_err, zrl, wee = _group_window_stats(cs, late_cut, "ben_window")
        lw = eg["late_window"]
        if dec != lw["declining_runs"] or ntot != lw["total_runs"]:
            raise AssertionError("ext declining_runs mismatch for %s" % (key,))
        if abs(em - lw["Eb_over_Ek"]["mean"]) > 1e-4:
            raise AssertionError("ext late Eb_over_Ek mismatch for %s" % (key,))
        if abs(d_grp - lw["drift_h2_vs_h1_grp_pct"]) > 0.05:
            raise AssertionError("ext late drift mismatch for %s" % (key,))
        if abs(cl1_err - lw["balance_check_lyap1_err_ratio_pct"]) > 0.05:
            raise AssertionError("ext late cl1_err mismatch for %s" % (key,))
        if abs(czb_err - lw["balance_check_zbw_err_ratio_pct"]) > 0.05:
            raise AssertionError("ext late czb_err mismatch for %s" % (key,))
        if abs(zrl - lw["zeta_B_w_over_lyap1"]["mean"]) > 1e-4:
            raise AssertionError("ext late zBw/l1 mismatch for %s" % (key,))
        if abs(wee - lw["W_over_eps_eta"]["mean"]) > 1e-4:
            raise AssertionError("ext late W/ee mismatch for %s" % (key,))
        # Verify final snapshot
        fin = statistics.mean(c["samples"][-1]["Eb_over_Ek"] for c in cs)
        if abs(fin - eg["Eb_over_Ek_final"]) > 1e-4:
            raise AssertionError("ext final Eb_over_Ek mismatch for %s" % (key,))

    # Cross-check exact bit-for-bit match of case 10 rep 0 up to t=20 against resolved_n64.json.gz
    r64 = load_gz_json(os.path.join(data_dir, "resolved_n64.json.gz"))["cases"]
    r10 = [c for c in r64 if c["case"] == 10 and c["rep"] == 0][0]
    e10 = [c for c in groups[(10, 64)] if c["rep"] == 0][0]
    for i in range(10):
        if r10["samples"][i]["Ek"] != e10["samples"][i]["Ek"] or r10["samples"][i]["Eb"] != e10["samples"][i]["Eb"]:
            raise AssertionError("ext case 10 rep 0 diverged from archive at sample %d" % i)

    return (len(all_cases), max_herm, max_divu, max_divb, max_pu, max_pb, max_pw,
            max_tl_err, max_lyap_sum, max_zeta_err, max_detF, max_bud, max_bud_n96,
            emap[(31, 64)]["Eb_over_Ek_final"], emap[(131, 64)]["Eb_over_Ek_final"],
            emap[(22, 96)]["late_window"]["zeta_B_w_over_lyap1"]["mean"])


def check_stretching_and_ftle(data_dir, summary):
    def wm(cs, cut, fn):
        return statistics.mean(statistics.mean(fn(s) for s in c["samples"] if s["t"] >= cut) for c in cs)

    res = (load_gz_json(os.path.join(data_dir, "resolved_n64.json.gz"))["cases"]
           + load_gz_json(os.path.join(data_dir, "resolved_n96_a.json.gz"))["cases"]
           + load_gz_json(os.path.join(data_dir, "resolved_n96_bc.json.gz"))["cases"])
    ext = (load_gz_json(os.path.join(data_dir, "ext_n64.json.gz"))["cases"]
           + load_gz_json(os.path.join(data_dir, "ext_n96_a.json.gz"))["cases"]
           + load_gz_json(os.path.join(data_dir, "ext_n96_c.json.gz"))["cases"])
    rg, eg = {}, {}
    for c in res:
        rg.setdefault((c["case"], c["n"]), []).append(c)
    for c in ext:
        eg.setdefault((c["case"], c["n"]), []).append(c)

    # 1. Verify Point 1 dimensionless stretching decomposition (5 paired groups)
    dec = summary["stretching_decomposition_rev2"]
    s1_te_vals = []
    sh_al_vals = []
    for row in dec["paired_5_archived"]:
        kc = rg[(row["kin_case"], row["n"])]
        mc = rg[(row["mag_case"], row["n"])]
        cut = 5.99 if row["n"] == 64 else 3.99
        sk = [wm(kc, cut, lambda s, i=i: s["s_B"][i] * s["tau_eta"]) for i in range(3)]
        sm = [wm(mc, cut, lambda s, i=i: s["s_B"][i] * s["tau_eta"]) for i in range(3)]
        ak = [wm(kc, cut, lambda s, i=i: s["align_e_B"][i]) for i in range(3)]
        am = [wm(mc, cut, lambda s, i=i: s["align_e_B"][i]) for i in range(3)]
        zw_k = wm(kc, cut, lambda s: s["zeta_B_w"] * s["tau_eta"])
        zw_m = wm(mc, cut, lambda s: s["zeta_B_w"] * s["tau_eta"])
        s1_pct = (sm[0] - sk[0]) / sk[0] * 100.0
        zw_pct = (zw_m - zw_k) / zw_k * 100.0
        base = sum(sk[i] * ak[i] for i in range(3))
        only_a = sum(sk[i] * am[i] for i in range(3))
        only_s = sum(sm[i] * ak[i] for i in range(3))
        both = sum(sm[i] * am[i] for i in range(3))
        sh_a = 0.5 * ((only_a - base) + (both - only_s)) / (both - base) * 100.0
        if abs(s1_pct - row["s1_B_tau_eta_change_pct"]) > 0.05:
            raise AssertionError("s1_B_tau_eta_change_pct mismatch for c%d" % row["mag_case"])
        if abs(zw_pct - row["zeta_B_w_tau_eta_change_pct"]) > 0.05:
            raise AssertionError("zeta_B_w_tau_eta_change_pct mismatch for c%d" % row["mag_case"])
        if abs(sh_a - row["shapley_align_pct"]) > 0.05:
            raise AssertionError("shapley_align_pct mismatch for c%d" % row["mag_case"])
        s1_te_vals.append(s1_pct)
        sh_al_vals.append(sh_a)

    # 2. Verify Point 2 non-proportional relaxation on case 20 (archived vs extended late)
    r20 = [r for r in dec["extended_vs_archived_relaxation"] if r["case"] == 20][0]
    ebek_a = wm(rg[(20, 96)], 3.99, lambda s: s["Eb_over_Ek"])
    ebek_l = wm(eg[(20, 96)], 15.99, lambda s: s["Eb_over_Ek"])
    s1_k = wm(rg[(21, 96)], 3.99, lambda s: s["s_B"][0])
    s1_l = wm(eg[(20, 96)], 15.99, lambda s: s["s_B"][0])
    if abs((ebek_l - ebek_a) / ebek_a * 100.0 - r20["Eb_Ek_change_pct"]) > 0.05:
        raise AssertionError("case 20 Eb/Ek relaxation mismatch")
    if abs((s1_l - s1_k) / s1_k * 100.0 - r20["d_s1_B_late_pct"]) > 0.05:
        raise AssertionError("case 20 d_s1_B_late mismatch")

    # 3. Verify 84 new matched-interval kinematic FTLE runs and invariants
    ftle = summary["ftle_matched_comparison"]
    fm_cases = []
    for fn in ftle["files"]:
        obj = load_gz_json(os.path.join(data_dir, fn))
        if obj["failed"] != 0:
            raise AssertionError("%s has failed=%d" % (fn, obj["failed"]))
        fm_cases.extend(obj["cases"])
    if len(fm_cases) != 84 or len(fm_cases) != ftle["total"]:
        raise AssertionError("expected 84 matched FTLE runs, got %d" % len(fm_cases))
    max_herm = max_divu = max_divb = max_pu = max_pb = max_pw = 0.0
    max_lsum = max_zerr = max_detF = max_bud = 0.0
    fg = {}
    for c in fm_cases:
        if not c["reached_target"]:
            raise AssertionError("matched FTLE run did not reach target: case=%d rep=%d" % (c["case"], c["rep"]))
        fg.setdefault((c["case"], c["n"]), []).append(c)
        max_herm = max(max_herm, c["max_herm_err"])
        max_divu = max(max_divu, c["max_div_u"])
        max_divb = max(max_divb, c["max_div_b"])
        max_pu = max(max_pu, c["max_parseval_u"])
        max_pb = max(max_pb, c["max_parseval_b"])
        max_pw = max(max_pw, c["max_parseval_work"])
        max_detF = max(max_detF, c["max_detF_err"])
        max_lsum = max(max_lsum, abs(sum(c["lyap_mean"])))
        for s in c["samples"]:
            max_zerr = max(max_zerr, s["zeta_id_err"])
            max_bud = max(max_bud, abs(s["budget_error"]))
    if max_herm >= 1e-14 or max_divu >= 1e-14 or max_divb >= 1e-14:
        raise AssertionError("matched FTLE symmetry/divergence violation")
    if max(max_pu, max_pb, max_pw) >= 1e-12:
        raise AssertionError("matched FTLE Parseval violation")
    if max_lsum >= 1e-5 or max_zerr >= 1e-12 or max_detF >= 1e-3 or max_bud >= 1e-4:
        raise AssertionError("matched FTLE numerical invariant violation")

    # Recompute kinematic curve points & verify archived 9 matched comparison
    kcurves = {}
    for p in ftle["kinematic_curve_19"]:
        src = fg if p["source"] == "matched_run" else rg
        cs = src[(p["case"], p["n"])]
        cut = p["t_cut"]
        dtt = wm(cs, cut, lambda s: s["dt_samp"] / s["tau_eta"])
        l1m = wm(cs, cut, lambda s: s["ftle_mean"][0] * s["tau_eta"])
        l1s = wm(cs, cut, lambda s: s["ftle_L1_std"] * s["tau_eta"])
        l2m = wm(cs, cut, lambda s: s["ftle_mean"][1] * s["tau_eta"])
        if abs(dtt - p["dt_over_tau_eta"]) > 1e-4 or abs(l1m - p["L1_mean_te"]) > 1e-4 or abs(l1s - p["L1_std_te"]) > 1e-4 or abs(l2m - p["L2_mean_te"]) > 1e-4:
            raise AssertionError("kinematic curve mismatch for case %d" % p["case"])
        kcurves.setdefault((p["n"], round(p["nu"], 4)), []).append((dtt, l1m, l1s, l2m))

    def itp(pts, x, idx):
        pts = sorted(pts, key=lambda t: t[0])
        if x <= pts[0][0]:
            p0, p1 = pts[0], pts[1]
        elif x >= pts[-1][0]:
            p0, p1 = pts[-2], pts[-1]
        else:
            for i in range(len(pts) - 1):
                if pts[i][0] <= x <= pts[i + 1][0]:
                    p0, p1 = pts[i], pts[i + 1]
                    break
        t = (math.log(x) - math.log(p0[0])) / (math.log(p1[0]) - math.log(p0[0]))
        return p0[idx] + t * (p1[idx] - p0[idx])

    l1_pcts, l1s_pcts, l2_pcts = [], [], []
    for row in ftle["archived_9_matched"]:
        cs = rg[(row["case"], row["n"])]
        cut = 5.99 if row["n"] == 64 else 3.99
        dtt = wm(cs, cut, lambda s: s["dt_samp"] / s["tau_eta"])
        l1m = wm(cs, cut, lambda s: s["ftle_mean"][0] * s["tau_eta"])
        l1s = wm(cs, cut, lambda s: s["ftle_L1_std"] * s["tau_eta"])
        l2m = wm(cs, cut, lambda s: s["ftle_mean"][1] * s["tau_eta"])
        pts = kcurves[(row["n"], round(row["nu"], 4))]
        p1 = (l1m - itp(pts, dtt, 1)) / itp(pts, dtt, 1) * 100.0
        ps = (l1s - itp(pts, dtt, 2)) / itp(pts, dtt, 2) * 100.0
        p2 = (l2m - itp(pts, dtt, 3)) / itp(pts, dtt, 3) * 100.0
        if abs(p1 - row["L1_pct_vs_interp"]) > 0.05 or abs(ps - row["L1_std_pct_vs_interp"]) > 0.05 or abs(p2 - row["L2_pct_vs_interp"]) > 0.05:
            raise AssertionError("matched FTLE pct mismatch for c%d" % row["case"])
        l1_pcts.append(p1)
        l1s_pcts.append(ps)
        l2_pcts.append(p2)

    return (min(s1_te_vals), max(s1_te_vals), min(sh_al_vals), max(sh_al_vals),
            len(fm_cases), max_herm, max_divu, max_pu, max_lsum, max_detF, max_bud,
            min(l1_pcts), max(l1_pcts), min(l1s_pcts), max(l1s_pcts), min(l2_pcts), max(l2_pcts))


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

    # 9. Tampered declining_runs count in stationarity_audit
    bad_sum = json.loads(json.dumps(summary))
    bad_sum["stationarity_audit"]["declining_runs_total"] = 10
    expect_fail("tampered_declining_runs_total", lambda: check_fixed_ensemble(DATA, bad_sum))

    # 10. Tampered drift percentage for case 10 (Pm=1)
    bad_sum = json.loads(json.dumps(summary))
    for r in bad_sum["stationarity_audit"]["primary_9"]:
        if r["case"] == 10:
            r["archived_window"]["drift_h2_vs_h1_grp_pct"] = 0.0
    expect_fail("tampered_drift_pct_case10", lambda: check_fixed_ensemble(DATA, bad_sum))

    # 11. Tampered balance consistency-check error for case 30 (Pm=4, nu=0.045)
    bad_sum = json.loads(json.dumps(summary))
    for r in bad_sum["stationarity_audit"]["primary_9"]:
        if r["case"] == 30:
            r["archived_window"]["balance_check_lyap1_err_ratio_pct"] = 1.0
    expect_fail("tampered_balance_err_case30", lambda: check_fixed_ensemble(DATA, bad_sum))

    # 12. Tampered matched-endpoint zBw/l1 for case 32 (Pm=16, t>4)
    bad_sum = json.loads(json.dumps(summary))
    for r in bad_sum["stationarity_audit"]["primary_9"]:
        if r["case"] == 32:
            r["matched_lyap_endpoints"]["zeta_B_w_over_lyap1"]["mean"] = 1.000
    expect_fail("tampered_matched_zbw_case32", lambda: check_fixed_ensemble(DATA, bad_sum))

    # 13. Tampered kinematic gamma_Eb for subcritical case 13
    bad_sum = json.loads(json.dumps(summary))
    for r in bad_sum["stationarity_audit"]["kinematic_growth_rates"]:
        if r["case"] == 13:
            r["gamma_Eb"]["mean"] = 0.05
    expect_fail("tampered_kin_gamma_case13", lambda: check_fixed_ensemble(DATA, bad_sum))

    # 14. Tampered extended_stationarity late-window Eb/Ek or case 10 reproducibility
    bad_sum = json.loads(json.dumps(summary))
    for g in bad_sum["extended_stationarity"]["groups"]:
        if g["case"] == 31:
            g["late_window"]["Eb_over_Ek"]["mean"] = 0.479
    expect_fail("tampered_ext_late_EbEk_case31", lambda: check_extended_stationarity(DATA, bad_sum))

    # 15. Tampered s1_B_tau_eta_change_pct in stretching_decomposition_rev2
    bad_sum = json.loads(json.dumps(summary))
    for r in bad_sum["stretching_decomposition_rev2"]["paired_5_archived"]:
        if r["mag_case"] == 32:
            r["s1_B_tau_eta_change_pct"] = -17.56
    expect_fail("tampered_s1_B_tau_eta_c32", lambda: check_stretching_and_ftle(DATA, bad_sum))

    # 16. Tampered matched FTLE L2 percentage for case 32
    bad_sum = json.loads(json.dumps(summary))
    for r in bad_sum["ftle_matched_comparison"]["archived_9_matched"]:
        if r["case"] == 32:
            r["L2_pct_vs_interp"] = 0.0
    expect_fail("tampered_ftle_L2_pct_c32", lambda: check_stretching_and_ftle(DATA, bad_sum))

    return passed


def main():
    with open(os.path.join(HERE, "summary.json"), "r") as f:
        summary = json.load(f)
    n_files, fam_sha = check_data_manifest(DATA)
    order_rat, pu, pb, pw, g_adv = check_selftest(DATA)
    o_tot, o_div, o_bud, o_res, o_bu_min, o_bu_max = check_orig_ensemble(DATA, summary)
    fe_r1, fe_r2, rk_r1, rk_r2, imp_0005, rat48 = check_diffs(DATA, summary)
    (f_tot, f_herm, f_divu, f_divb, f_pu, f_pb, f_pw,
     f_tl, f_lsum, f_zerr, f_detF, f_bud,
     tot_dec, tot_runs, g13,
     r_kin, r_pm8_i, r_pm16_i, r_pm8_e, r_pm16_e) = check_fixed_ensemble(DATA, summary)
    (e_tot, e_herm, e_divu, e_divb, e_pu, e_pb, e_pw,
     e_tl, e_lsum, e_zerr, e_detF, e_bud, e_bud96,
     c31_fin, c131_fin, c22_zwl_lat) = check_extended_stationarity(DATA, summary)
    (s1_min, s1_max, sha_min, sha_max,
     ft_tot, ft_herm, ft_divu, ft_pu, ft_lsum, ft_detF, ft_bud,
     fl1_min, fl1_max, fl1s_min, fl1s_max, fl2_min, fl2_max) = check_stretching_and_ftle(DATA, summary)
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
    print("stationarity_audit: declining_h2_lt_h1=%d/%d kin_case13_Pm1_gamma_Eb=%.4f zBw_over_l1_inc=(kin23:%.4f,c22:%.4f,c32:%.4f) zBw_over_l1_matched=(c22:%.4f,c32:%.4f)"
          % (tot_dec, tot_runs, g13, r_kin, r_pm8_i, r_pm16_i, r_pm8_e, r_pm16_e))
    print("extended_60: total=%d failed=0 unreached=0 herm=%.2e div_u=%.2e div_b=%.2e parseval=(%.2e,%.2e,%.2e) tl_err=%.2e lyap_sum=%.2e zeta_err=%.2e detF=%.2e max_bud=(%.2e,n96:%.2e) c31_vs_c131_t46=(%.4f,%.4f) c22_late_zBw_over_l1=%.4f"
          % (e_tot, e_herm, e_divu, e_divb, e_pu, e_pb, e_pw, e_tl, e_lsum, e_zerr, e_detF, e_bud, e_bud96, c31_fin, c131_fin, c22_zwl_lat))
    print("rev2_decomp: s1_B_tau_eta_pct=[%+.2f%%,%+.2f%%] shapley_align_pct=[%.1f%%,%.1f%%]"
          % (s1_min, s1_max, sha_min, sha_max))
    print("ftle_matched_84: total=%d failed=0 unreached=0 herm=%.2e div_u=%.2e parseval_u=%.2e lyap_sum=%.2e detF=%.2e max_bud=%.2e arch9_L1_pct=[%+.1f%%,%+.1f%%] arch9_L1std_pct=[%+.1f%%,%+.1f%%] arch9_L2_pct=[%+.1f%%,%+.1f%%]"
          % (ft_tot, ft_herm, ft_divu, ft_pu, ft_lsum, ft_detF, ft_bud, fl1_min, fl1_max, fl1s_min, fl1s_max, fl2_min, fl2_max))
    print("tamper_tests: %d/16 FAIL-CLOSED PASS" % n_tamper)


if __name__ == "__main__":
    main()
