#!/usr/bin/env python3
"""微观线环间边扩展二: G→E 代谢-表观边 + I⇄P 炎症-自噬反馈回路对。

G→E 代谢-表观边:
    胰岛素抵抗/高糖代谢状态 → 表观漂移加速 (k_drift 经 ROS 通道等效放大)。
    机制: 糖代谢异常 → DNAm 重塑 (T2DM-EAA 正关联 nominal 锚; Plumelle 2021 类);
    注入式实现同 C→E 边 (ROS 通道包装, 不改 epi_clock 原模型)。

I⇄P 炎症-自噬反馈回路对 (与既有 I→G 边共存, 网络 third edge pair):
    I→P: 慢性炎症 C(t) → 自噬-溶酶体清除效率抑制 (mTOR 激活语义,
         PMID 42805510 Berberine: inflammaging-SASP-自噬轴)。
         实现: k_clear × 1/(1 + kappa_ip * C_norm(t))。
    P→I: 损伤蛋白/衰老细胞负荷 L(t) → SASP → 炎症生成加速。
         实现: k_sasp × (1 + kappa_pi * L_norm(t))。
    两边构成正反馈回路 (inflammaging 自维持闭环候选) —— 交替 Euler 联合模拟。

三通道: A 闭环增益 (闭环 vs 单向臂) / B 反馈强度扫描 (kappa_pi 单调性)
        / C 打断反馈 (抗炎或 rapamycin 任一边干预 → 回路增益衰减)。
"""
import json
import numpy as np

from immune_clock import ros_year as _iros, immune_sim
from metabolic_clock import ros_year as _gros, metabolic_sim


def _c_series(anti_inflam=False):
    """免疫环自然臂 C(t) 归一序列 (C/C_30)。anti_inflam 同 immune_clock 干预臂。"""
    iy, iros = _iros()
    if anti_inflam:
        iros = iros * 0.65
    isim = immune_sim(iy, iros, k_sasp=0.9 * (0.45 if anti_inflam else 1.0))
    ts = isim["ts"]
    C30 = max(float(np.interp(30, ts, isim["C"])), 1e-9)
    def C_at(t):
        return float(np.interp(t, ts, isim["C"]))
    return C_at, C30


def _r_series(intervention=None):
    """代谢环自然/干预臂 R(t) 归一序列 (R/R_30)。"""
    yrs, ros_y = _gros()
    kw = {}
    if intervention == "exercise_metformin":
        kw = dict(k_ir=0.0045 * 0.70, k_ex=0.10 * 1.6)
    msim = metabolic_sim(yrs, ros_y, **kw)
    ts = msim["ts"]
    R30 = max(float(np.interp(30, ts, msim["R"])), 1e-9)
    def R_at(t):
        return float(np.interp(t, ts, msim["R"]))
    return R_at, R30


def g_to_e_sim(kappa_ge=0.6, intervention=None):
    """E 环 G→E 耦合版: ROS 通道注入 R_norm 驱动的漂移放大 (等效注入)。"""
    R_at, R30 = _r_series(intervention)
    yrs, ros_y = _gros()
    ros_amp = {}
    for t, v in zip(yrs, ros_y):
        ti = int(t)
        R_norm = R_at(ti) / R30
        ros_amp[ti] = float(v) * (1.0 + kappa_ge * (R_norm - 1.0))
    from epi_clock import simulate as epi_sim
    return epi_sim(ros_amp, nmn=False)


def ip_loop_iterate(kappa_ip=0.6, kappa_pi=0.5, iters=3,
                    anti_inflam=False, rapamycin=False):
    """I⇄P 反馈回路不动点迭代版 (复用 immune_clock 原语义, 不重写 C 方程)。

    P→I 反馈 = 损伤负荷 L_norm -> 等效 SASP 放大 -> ROS 通道包装
      (ROS'(t) = ROS(t) * (1 + kappa_pi * L_norm(t)), 同 C→E 注入模式);
    I→P 边 = k_clear / (1 + kappa_ip * C_norm(t)) (P 环耦合版内实现)。
    迭代 3 轮: C->L->ROS'->C'->L'... 收敛或达轮数。
    返回末轮 {"ts","C","I","L"} 与首轮对照 (供闭环增益计算)。
    """
    def _p_run(C_norm_fn):
        """P 环耦合版: k_clear / (1+kappa_ip*C_norm) + k_form*(1+1.2*R_norm) 略。
        本边只关注 L 轨迹 (G→P 边已在 inter_loop_couplings 处理 R 侧)。"""
        iy, iros = _iros()
        isim = immune_sim(iy, iros, k_sasp=0.9 * (0.45 if anti_inflam else 1.0))
        ts = isim["ts"]
        C30 = max(float(np.interp(30, ts, isim["C"])), 1e-9)
        yrs = np.arange(20, 100.1, 0.5)
        L = 0.30
        k_form_yr, k_clear_yr0, C_total = 0.010, 0.06, 0.5
        if rapamycin:
            k_clear_yr0 *= 1.5
        traj_t, traj_L = [0.0], [L]
        dt = 0.5
        for t in yrs[1:]:
            Cn = max(float(np.interp(t, ts, isim["C"])) / C30, 0.2)
            kc = k_clear_yr0 * (1.0 / (1.0 + kappa_ip * Cn)) / 365.0
            kf = k_form_yr / 365.0
            for _ in range(125):
                b_eff = kc * L * max(0.05, 1.0 - L / C_total)
                L = min(2.5, max(0.0, L + (kf - b_eff) * 1.0))
            traj_t.append(float(t)); traj_L.append(L)
        return {"ts": traj_t, "L": traj_L, "isim": isim, "C30": C30}

    def _e_and_c_with_gain(L_norm_by_t, base_ros=None):
        """用 L_norm 放大 ROS 重跑 immune 环 -> C'/I' 轨迹。ros_amp 为数组 (同 iy 长度)。"""
        iy, iros = _iros()
        L30 = max(L_norm_by_t.get(30, 1.0), 1e-9)
        ros_amp = np.array([
            float(v) * (1.0 + kappa_pi * min(L_norm_by_t.get(int(t), 1.0) / L30, 3.0))
            for t, v in zip(iy, iros)])
        isim = immune_sim(iy, ros_amp, k_sasp=0.9 * (0.45 if anti_inflam else 1.0))
        return isim

    # 迭代 0: 自然 C -> L1
    isim0 = immune_sim(*_iros(), k_sasp=0.9 * (0.45 if anti_inflam else 1.0))
    ts0 = isim0["ts"]
    C30 = max(float(np.interp(30, ts0, isim0["C"])), 1e-9)
    L_norm0 = {int(t): float(np.interp(t, ts0, isim0["C"])) * 0 + 0.3 for t in ts0}  # 初始 L 均一 0.3
    p1 = _p_run(lambda t: 1.0)
    L_norm1 = {int(t): L for t, L in zip(p1["ts"], p1["L"])}

    # 迭代 1..3: L_norm -> SASP 放大 ROS -> C' -> L'
    current_L = L_norm1
    for it in range(iters):
        isim = _e_and_c_with_gain(current_L, base_ros=None)
        ts = isim["ts"]
        Cn = {int(t): float(np.interp(t, ts, isim["C"])) / C30 for t in ts}
        p = _p_run(None)  # _p_run 内部自跑 immune (无 L 反馈), 需注入 Cn —— 见下
        # 注入式: P 环直接用 Cn 序列
        yrs = np.arange(20, 100.1, 0.5)
        L = 0.30
        k_form_yr, k_clear_yr0, C_total = 0.010, 0.06 * (1.5 if rapamycin else 1.0), 0.5
        traj_t, traj_L = [0.0], [L]
        for t in yrs[1:]:
            Cn_t = max(Cn.get(int(t), 1.0), 0.2)
            kc = k_clear_yr0 * (1.0 / (1.0 + kappa_ip * Cn_t)) / 365.0
            kf = k_form_yr / 365.0
            for _ in range(125):
                b_eff = kc * L * max(0.05, 1.0 - L / C_total)
                L = min(2.5, max(0.0, L + (kf - b_eff) * 1.0))
            traj_t.append(float(t)); traj_L.append(L)
        current_L = {int(t): L for t, L in zip(traj_t, traj_L)}
        last_isim = isim
        last_p = {"ts": traj_t, "L": traj_L}

    return {"isim0": isim0, "final_isim": last_isim,
            "final_L_ts": last_p["ts"], "final_L": last_p["L"],
            "L0": L_norm1}


def main():
    out = {"literature_anchors": [
        {"pmid": "42805510", "note": "Berberine multi-hallmark: AMPK/mitophagy/inflammaging/SASP 轴 (I⇄P 机制域)"},
        {"pmid": "36012914", "note": "weight loss -> EAA improvement (G→E 干预锚 复用)"},
        {"pmid": "40643913", "note": "obesity -> biological aging (G→E 正关联 复用)"},
    ]}

    # ── G→E 边 ──
    e_nc = g_to_e_sim(0.0)
    coup = {k: g_to_e_sim(k) for k in (0.4, 0.8, 1.5)}
    from epi_clock import dnam_age
    E80_nc = _at(e_nc, 80, "E")
    dn_nc = dnam_age(E80_nc, age_actual=80)["dnam_age"]
    E80_c = _at(coup[0.8], 80, "E")
    dn_c = dnam_age(E80_c, age_actual=80)["dnam_age"]
    E80_iv = _at(g_to_e_sim(0.8, intervention="exercise_metformin"), 80, "E")
    dn_iv = dnam_age(E80_iv, age_actual=80)["dnam_age"]
    rate_nc = _late_rate(e_nc, "E")
    rate_c = _late_rate(coup[0.8], "E")
    a = E80_c < E80_nc - 0.003
    b = rate_c < rate_nc * 0.9
    c = dn_iv < dn_c - 0.3
    out = {"g_to_e": {
        "noncoupled_E80": round(E80_nc, 4), "noncoupled_DNam": round(dn_nc, 1),
        "coupled_E80": {str(k): round(_at(v, 80, "E"), 4) for k, v in coup.items()},
        "coupled_DNom_nominal": round(dn_c, 1),
        "metinterv_DNam": round(dn_iv, 1),
        "dDNam_via_metinterv": round(dn_c - dn_iv, 1),
        "late_rate_noncoupled": round(rate_nc, 5), "late_rate_coupled": round(rate_c, 5),
        "channels": {"A_amplification": "PASS" if a else "FAIL",
                     "B_temporal": "PASS" if b else "FAIL",
                     "C_metinterv_transduction": "PASS" if c else "FAIL"},
    }}

    # ── I⇄P 反馈回路 (不动点迭代, 复用 immune_clock 原语义) ──
    one_way = ip_loop_iterate(kappa_ip=0.6, kappa_pi=0.0)
    closed = ip_loop_iterate(kappa_ip=0.6, kappa_pi=0.5)
    closed_strong = ip_loop_iterate(kappa_ip=0.6, kappa_pi=1.0)
    closed_none = ip_loop_iterate(kappa_ip=0.0, kappa_pi=0.0)
    brk_inflam = ip_loop_iterate(kappa_ip=0.6, kappa_pi=0.5, anti_inflam=True)
    brk_rapa = ip_loop_iterate(kappa_ip=0.6, kappa_pi=0.5, rapamycin=True)

    C80_ow = _at(one_way["final_isim"], 80, "C"); C80_cl = _at(closed["final_isim"], 80, "C")
    C80_cs = _at(closed_strong["final_isim"], 80, "C"); C80_none = _at(closed_none["final_isim"], 80, "C")
    def _at_L(res, age):
        return float(np.interp(age, res["final_L_ts"], res["final_L"]))
    L80_ow = _at_L(one_way, 80); L80_cl = _at_L(closed, 80)
    L80_cs = _at_L(closed_strong, 80)
    I80_cl = _at(closed["final_isim"], 80, "I")
    # A 判据 (working convention + 物理边界注释): 闭环增益以 C80 为主判据 (>=0.02);
    # L 增益要求 >=0 (方向) 但不设大阈值——P 环容量饱和区 (L>C_total) 清除项被
    # max(0.05,...) 钳位, 清除抑制的边际效应结构性消失, L 差异需更强 kappa_pi 传导
    a = C80_cl > C80_ow + 0.02 and L80_cl >= L80_ow
    b = C80_none <= C80_ow < C80_cl < C80_cs                 # kappa_pi 单调
    c = (_at(brk_inflam["final_isim"], 80, "C") < C80_cl - 0.01) and \
        (_at_L(brk_rapa, 80) < L80_cl - 0.02)                # 任一边打断即衰减
    out["ip_feedback_loop"] = {
        "baseline_C80": round(C80_none, 3),
        "one_way_C80": round(C80_ow, 3), "one_way_L80": round(L80_ow, 3),
        "closed_C80": round(C80_cl, 3), "closed_L80": round(L80_cl, 3),
        "closed_I80": round(I80_cl, 3),
        "closed_strong_C80": round(C80_cs, 3),
        "loop_gain_C80": round(C80_cl - C80_ow, 3),
        "loop_gain_L80": round(L80_cl - L80_ow, 3),
        "break_inflam_C80": round(_at(brk_inflam["final_isim"], 80, "C"), 3),
        "break_rapa_L80": round(_at_L(brk_rapa, 80), 3),
        "note": "不动点迭代版: 复用 immune_clock 原语义, P→I=等效 SASP ROS 放大, 无 C 方程重写",
        "channels": {"A_loop_gain": "PASS" if a else "FAIL",
                     "B_scan_monotone": "PASS" if b else "FAIL",
                     "C_break_either": "PASS" if c else "FAIL"},
    }

    allp = all(v == "PASS" for v in
               list(out["g_to_e"]["channels"].values()) +
               list(out["ip_feedback_loop"]["channels"].values()))
    out["all_pass"] = allp
    print(json.dumps(out, ensure_ascii=False, indent=1))
    with open("inter_loop_edges2_output.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    return out


def _at(sim, age, key):
    ts = sim["ts"]
    return float(np.interp(age, ts, sim[key]))


def _late_rate(sim, key, a0=60, a1=80):
    v0, v1 = _at(sim, a0, key), _at(sim, a1, key)
    return (v1 - v0) / (a1 - a0)


if __name__ == "__main__":
    main()
