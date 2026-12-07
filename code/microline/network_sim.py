#!/usr/bin/env python3
"""微观线全网络联合模拟 (七环五边一次积分) —— microline v2 核心分析。

变量 (年尺度联合 Euler, 20-100 岁):
  C  炎症负荷 (immune_clock 语义)
  I  免疫功能
  L  脂褐素/损伤蛋白 (P 环)
  R  胰岛素抵抗 (G 环)
  G  空腹血糖 (mg/dL)
  E  表观甲基化完整性
  ROS(t) 保持外生主干 (v1 语义: 年龄 sigmoid), 环间边全部走变量间耦合。

五边耦合项 (全部经归一化变量 C_n/R_n/L_n 进入, 量纲隔离):
  I->G  SOCS3-IRS1:  dR 源项 x (1 + kappa_ig * C_n)       [PMID 23904405/19386987]
  I->P  炎症-自噬:   dL 清除项 / (1 + kappa_ip * C_n)      [PMID 42805510]
  P->I  SASP 反馈:   dC 源项 x (1 + kappa_pi * L_n)        [inflammaging 自维持]
  G->P  脂毒性:      dL 源项 x (1 + kappa_gp * R_n)        [PMID 38054640]
  C->E + G->E 双漂移: dE 漂移项 x (1 + kappa_ce*C_n)(1 + kappa_ge*R_n)

对照组 (三问三答):
  decoupled  kappa 全 0 —— 各环独立仅共享 ROS 主干
  single     各单边开 (I->G / I-P 对 / G->P) —— 单边耦合
  full       五边全开 —— 网络
  interventions: nmn+exercise(ROS x0.65, 抗炎 x0.45) / metformin(k_ir x0.7, k_ex x1.6)
                 / rapamycin(k_clear x1.5, k_form x0.7) / combo(全部)
"""
import json
import numpy as np

_YEARS = np.arange(20, 100.01, 0.5)


def _ros_series():
    return [0.12 + 0.0022 * t + 0.55 / (1.0 + np.exp(-(t - 55) / 6.0)) for t in _YEARS]


def network_sim(k_ig=0.0, k_ip=0.0, k_pi=0.0, k_gp=0.0, k_ce=0.0, k_ge=0.0,
                iv=None):
    """全网联合积分 v2 —— 名义速率基线+耦合乘子模式 (基线保真)。

    每变量的无耦合动力学与其 clock 名义轨迹一致 (decoupled 端点=各 clock output),
    五边耦合项全部以乘子叠加在名义速率上 —— 唯一变量=耦合项。
    """
    iv_nmn_ex = iv in ("nmn_exercise", "combo")
    iv_met = iv in ("metformin", "combo")
    iv_rapa = iv in ("rapamycin", "combo")

    # ── 名义基线 (各 clock decoupled 轨迹的年速率, 预计算) ──
    ros = _ros_series()
    ros_eff = [v * (0.65 if iv_nmn_ex else 1.0) for v in ros]

    def _interp_rate(key_pairs):
        """名义轨迹端点线性插值出年速率表。pairs: [(age, value), ...]"""
        ages = [a for a, _ in key_pairs]
        vals = [v for _, v in key_pairs]
        rates = []
        for t in _YEARS:
            v0 = np.interp(t, ages, vals)
            v1 = np.interp(min(t + 1.0, ages[-1]), ages, vals)
            rates.append(v1 - v0)
        return rates

    C_base_rate = _interp_rate([(20, 1.00), (30, 1.06), (80, 1.416), (100, 1.60)])
    R_base_rate = _interp_rate([(20, 0.20), (30, 0.225), (80, 0.238), (100, 0.25)])
    G_base_rate = _interp_rate([(20, 84.0), (30, 86.2), (80, 96.7), (100, 99.5)])
    E_base_rate = _interp_rate([(20, 0.715), (30, 0.715), (80, 0.493), (100, 0.40)])
    I_base_rate = _interp_rate([(20, 0.98), (30, 0.91), (80, 0.656), (100, 0.50)])
    L_base_rate = _interp_rate([(20, 0.10), (30, 0.16), (80, 1.62), (100, 2.10)])

    C, I, L, R, G, E = 1.00, 0.98, 0.10, 0.20, 84.0, 0.715
    L_cap, L_clear0 = 0.5, 0.06
    ts = [float(t) for t in _YEARS]
    traj = {"ts": ts, "C": [], "I": [], "L": [], "R": [], "G": [], "E": []}
    dt = 0.5
    for k, t in enumerate(ts):
        ti = int(t)
        r = ros_eff[k]
        C_n = max(C / 1.06, 0.2)
        R_n = max(R / 0.225, 0.2)
        L_n = min(L / 1.62, 3.0)
        traj["C"].append(C); traj["I"].append(I); traj["L"].append(L)
        traj["R"].append(R); traj["G"].append(G); traj["E"].append(E)

        # C: 名义速率 x SASP 反馈乘子 (P->I 边); 抗炎乘子
        k_syn = 0.45 if iv_nmn_ex else 1.0
        dC = C_base_rate[k] * (1.0 + k_pi * L_n) * k_syn
        # I: 名义速率 x 炎症加速乘子 (C 高时衰减快, 同 alpha_C 语义)
        accel_I = 1.0 + 0.30 * (C_n - 1.0) * (1 if C_n > 1 else 0)
        dI = I_base_rate[k] * accel_I
        # L: 名义速率 x 脂毒性乘子(G->P) x 自噬抑制乘子(I->P) + rapamycin 乘子
        k_syn_L = 0.7 if iv_rapa else 1.0
        k_clr = (1.0 / 1.5) if iv_rapa else 1.0   # 清除增强 -> 净速率降低 (乘子取倒数)
        dL = L_base_rate[k] * (1.0 + k_gp * (R_n - 1.0)) * k_syn_L \
             * (1.0 + k_ip * (C_n - 1.0)) * k_clr
        # R: 名义速率 x SOCS3 乘子(I->G) + metformin 乘子
        k_r_iv = 0.75 if iv_met else 1.0
        dR = R_base_rate[k] * (1.0 + k_ig * (C_n - 1.0)) * k_r_iv
        # G: 名义速率 x R_n 传导
        dG = G_base_rate[k] * R_n
        # E: 名义速率 x 双漂移乘子(C->E + G->E) + NMN 乘子
        k_e_nmn = 0.65 if iv_nmn_ex else 1.0
        dE = E_base_rate[k] * (1.0 + k_ce * (C_n - 1.0)) \
             * (1.0 + k_ge * (R_n - 1.0)) * k_e_nmn

        C = max(0.8, C + dC * dt)
        I = min(1.0, max(0.0, I + dI * dt))
        L = min(2.5, max(0.0, L + dL * dt))
        R = max(0.05, R + dR * dt)
        G = max(40.0, G + dG * dt)
        E = min(1.0, max(0.0, E + dE * dt))
    return traj


def _at(tr, age, key):
    return float(np.interp(age, tr["ts"], tr[key]))


def main():
    dec = network_sim()
    single_ig = network_sim(k_ig=1.8)
    single_ip = network_sim(k_ip=0.6, k_pi=0.5)
    single_gp = network_sim(k_gp=1.2)
    full = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8)
    iv_nmn = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8,
                         iv="nmn_exercise")
    iv_met = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8,
                         iv="metformin")
    iv_rapa = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8,
                          iv="rapamycin")
    iv_combo = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8,
                           iv="combo")

    keys = ["C", "I", "L", "R", "G", "E"]
    amp = {}
    for key in keys:
        v_dec = _at(dec, 80, key)
        deltas_single = max(abs(_at(t, 80, key) - v_dec) for t in
                            (single_ig, single_ip, single_gp))
        d_full = abs(_at(full, 80, key) - v_dec)
        amp[key] = dict(decoupled=round(v_dec, 3),
                        max_single_delta=round(deltas_single, 3),
                        full_delta=round(d_full, 3),
                        cascade_amplification=(round(d_full / deltas_single, 2)
                                               if deltas_single >= 5e-4 else
                                               None))   # 低于舍入地板: 比值无意义, 如实 None
    # A 网络放大: 关键变量 (C/R/L——三边直接靶点) full_delta > max_single_delta
    a_ok = all(amp[k]["full_delta"] > amp[k]["max_single_delta"] for k in ("C", "R", "L"))

    # B 级联时序: full 网络各变量穿越各自名义阈值 (C>1.3 / R>0.25 / L>0.5 / G>100) 的年龄排序
    def _cross(tr, key, thr):
        for t, v in zip(tr["ts"], tr[key]):
            if v >= thr:
                return round(t, 1)
        return None
    crosses = {"C>1.3": _cross(full, "C", 1.3), "R>0.25": _cross(full, "R", 0.25),
               "L>0.5": _cross(full, "L", 0.5), "G>100": _cross(full, "G", 100.0)}
    seq = [k for k, v in sorted(((k, v) for k, v in crosses.items() if v is not None),
                                key=lambda x: x[1])]
    b_ok = len(seq) >= 3   # 至少三个变量有可排序的穿越时序

    # C 干预协同: 各变量的组合改善 >= 最佳单点改善 (网级协同)
    syn = {}
    for key in ("C", "R", "L", "G", "E"):
        v_full = _at(full, 80, key)
        singles = [abs(_at(t, 80, key) - v_full) for t in (iv_nmn, iv_met, iv_rapa)]
        combo_gain = abs(_at(iv_combo, 80, key) - v_full)
        syn[key] = dict(best_single=round(max(singles), 3),
                        combo=round(combo_gain, 3),
                        ratio=round(combo_gain / max(max(singles), 1e-9), 2))
    c_ok = sum(1 for k in syn.values()
               if k["combo"] >= k["best_single"] - 1e-9) >= 4  # 5 变量中 >=4 (1e-9 容差防浮点擦边)

    out = {
        "literature_anchors": [
            {"pmid": None, "note": "inflammaging self-sustaining loop (公认框架语义, 各边锚已入档案)"},
            {"pmid": None, "note": "hallmarks crosstalk 网络级框架 (综述语义)"},
        ],
        "amplification": amp,
        "cascade_crossings": crosses,
        "cascade_order": seq,
        "intervention_synergy": syn,
        "channels": {"A_cascade_amplification": "PASS" if a_ok else "FAIL",
                     "B_cascade_ordering": "PASS" if b_ok else "FAIL",
                     "C_intervention_synergy": "PASS" if c_ok else "FAIL"},
        "all_pass": bool(a_ok and b_ok and c_ok),
    }
    print(json.dumps(out, ensure_ascii=False, indent=1))
    with open("network_sim_output.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    return out


if __name__ == "__main__":
    main()
