#!/usr/bin/env python3
"""微观线全网络联合模拟 —— L1 分段协同仿真 (路线 B Phase 2 重写)。

设计 (取代旧 L3 线性化积分器):
  六环全部直接调用各原版 clock 的 simulate —— 无局部线性化方程, 数值与
  L1/L2 同层可互证 (r5 混层批判的结构性消除):
    M 环  mtqc_clock.simulate            -> ROS(t) 外生主干 (自然/干预臂)
    I 环  immune_clock.immune_sim        -> C 炎症 / I 免疫
    P 环  proteostasis_mtqc_coupled.lipofuscin_sim -> L 脂褐素 (ROS 驱动 k_dmg)
    G 环  metabolic_clock.metabolic_sim  -> B 容量 / R 抵抗 / G 血糖
    E 环  epi_clock.simulate             -> E 甲基化完整性
    T 环  telomere_clock.simulate        -> T 端粒 (无网络边, 下游读出)

分段协同仿真 (算子分裂, Δ=0.25y, t∈[20,100]):
  每段开始冻结归一化耦合子 (偏离调制, 单一形式——r2 教训): 归一化器 =
  同臂解耦参照轨迹的 30 岁值 (C30/R30/L30), X_n = 当前值/参照30;
  边乘子 = 1 + kappa * max(0, X_n - 1) —— 基线老化本身激活边 (30 岁以上
  源变量超出年轻基线的部分), 低于基线时乘子=1 (边只定义损伤语义, 无负源项)。
    P->I  dC SASP 源项 x (1 + k_pi*max(0,L_n-1))   [immune_clock mod.dC_source_mult]
    I->G  dR 源项 x (1 + k_ig*max(0,C_n-1))        [metabolic_clock mod.dR_source_mult]
    G->P  dL 沉积通道 x (1 + k_gp*max(0,R_n-1))    [lipofuscin_sim mod.dL_source_mult]
    I->P  dL 清除项 / (1 + k_ip*max(0,C_n-1))      [lipofuscin_sim mod.clear_div]
    C->E + G->E  dE 漂移项 x (1+k_ce*max(0,C_n-1))(1+k_ge*max(0,R_n-1))  [epi_clock mod.drift_mult]
  解耦参照 = 同 ROS 主干下各 clock 全程独立跑 (mod=None) —— kappa=0 端点
  即各原版 clock 轨迹 (分段链式与全程跑在回归中逐位对照)。

干预映射 (L1 原生化, 取代 Phase 1 的净速率乘子):
  nmn_exercise: ROS <- mtqc(nmn=True, exercise=True); immune k_sasp x0.45
  metformin:    metabolic dR 源项 x0.75 (经 mod 钩子组合)
  rapamycin:    lipofuscin rapa=True (L1 原生: k_form0x0.7 + L_cap x1.5)
  combo:        三者同施

臂结构 (与 Phase 1 schema 兼容):
  decoupled (kappa 全 0) / single_ig / single_ip(I->P+P->I 对) / single_gp
  / full (五边) / 干预四臂 (full kappa + iv) / 等预算六臂 (单边 kappa=5.4)
"""
import json
import numpy as np

from mtqc_clock import simulate as mtqc_sim, YEARS as MTQC_YEARS
from immune_clock import immune_sim
from metabolic_clock import metabolic_sim, glucose_from
from proteostasis_mtqc_coupled import lipofuscin_sim
from epi_clock import simulate as epi_sim
from telomere_clock import simulate as telo_sim

_DELTA = 0.25
_T0, _T1 = 20.0, 100.0
_KAPPA_SUM = 1.8 + 0.6 + 0.5 + 1.2 + 0.5 + 0.8   # = 5.4 (等预算对照)


def _ros_backbone(iv_nmn_ex):
    """M 环 ROS 主干: 自然 / NMN+运动 (mtqc 原生干预)。返回 (grid 数组, int 年 dict)。"""
    m = mtqc_sim(nmn=iv_nmn_ex, exercise=iv_nmn_ex)
    ros_arr = m["ROS"]
    ros_dict = {int(t): float(v) for t, v in zip(MTQC_YEARS, ros_arr) if t == int(t)}
    return ros_arr, ros_dict


def _decoupled_refs(ros_arr, ros_dict):
    """解耦参照: 同 ROS 主干下各 clock 全程独立跑 (mod=None)。全部插值到 0.25 网格。"""
    grid = np.arange(_T0, _T1 + 1e-9, _DELTA)
    yrs_i = MTQC_YEARS[MTQC_YEARS >= _T0]                      # 20..99.75 (immune/metabolic 原生约定)
    ros_i = np.interp(yrs_i, MTQC_YEARS, ros_arr)
    im = immune_sim(yrs_i, ros_i)
    me = metabolic_sim(yrs_i, ros_i)
    L_full = lipofuscin_sim(ros_dict)
    ep = epi_sim(ros_dict)
    ref = {
        "grid": grid,
        "C": np.interp(grid, im["ts"], im["C"]),
        "I": np.interp(grid, im["ts"], im["I"]),
        "B": np.interp(grid, me["ts"], me["B"]),
        "R": np.interp(grid, me["ts"], me["R"]),
        "G": np.interp(grid, me["ts"], me["G"]),
        "L": np.interp(grid, sorted(L_full), [L_full[k] for k in sorted(L_full)]),
        "E": np.interp(grid, ep["ts"], ep["E"]),
    }
    return ref


def _at_ref(ref, key, t):
    return float(np.interp(t, ref["grid"], ref[key]))


def network_sim(k_ig=0.0, k_ip=0.0, k_pi=0.0, k_gp=0.0, k_ce=0.0, k_ge=0.0,
                iv=None):
    """L1 分段协同仿真 (算子分裂, Δ=0.25y)。返回 dict(ts, C, I, L, R, G, B, E, T)。"""
    iv_nmn_ex = iv in ("nmn_exercise", "combo")
    iv_met = iv in ("metformin", "combo")
    iv_rapa = iv in ("rapamycin", "combo")

    ros_arr, ros_dict = _ros_backbone(iv_nmn_ex)
    ref = _decoupled_refs(ros_arr, ros_dict)
    # 30 岁参照 (偏离调制的归一化器): 基线老化本身激活边
    C30 = max(_at_ref(ref, "C", 30.0), 1e-6)
    R30 = max(_at_ref(ref, "R", 30.0), 1e-6)
    L30 = max(_at_ref(ref, "L", 30.0), 1e-6)

    def ros_at(t):
        return float(np.interp(t, MTQC_YEARS, ros_arr))

    # ── 初始状态 (t=20): immune/metabolic 原生初值即 20 岁态;
    #    lipofuscin/epi 用短程跑 (0->20, 显式 steps=400=20y/0.05dt) 取 20 岁末态。
    #    漂移对齐: 原生全程跑的 t 是顺序累加 (向上漂移), int(t) 查表在整数年边界的
    #    取值依赖该漂移路径 —— network_sim 维护同款顺序累加器, 传给 clock 的 t0 用
    #    漂移值, 使链条的 int(t) 序列与原生全程逐步一致 (浮点加法确定性)。──
    t_run = 0.0
    for _ in range(400):
        t_run += 0.05
    c, i = 0.85, 0.98
    b, r = 0.97, 0.22
    _, D, l = lipofuscin_sim(ros_dict, years=_T0, return_state=True, steps=400)
    _, mi29, e = epi_sim(ros_dict, years=_T0, return_state=True, steps=400)

    ts = [float(t) for t in np.arange(_T0, _T1 + 1e-9, _DELTA)]
    traj = {k: [] for k in ("C", "I", "L", "R", "G", "B", "E")}
    for t in ts:
        C_n = max(c / C30, 0.2)
        R_n = max(r / R30, 0.2)
        L_n = min(l / L30, 3.0)
        traj["C"].append(c); traj["I"].append(i); traj["L"].append(l)
        traj["R"].append(r); traj["G"].append(float(glucose_from(b, r)))
        traj["B"].append(b); traj["E"].append(e)

        if t >= _T1 - 1e-9:
            break
        # I 环段: 2 点段 = 原生约定 (记录 pre-step, 走一个 dt); P->I 边 (偏离调制) 乘 SASP 源项
        m_pi = 1.0 + k_pi * max(0.0, L_n - 1.0)
        im = immune_sim(np.array([t, t + _DELTA]), np.array([ros_at(t), ros_at(t + _DELTA)]),
                        C0=c, I0=i, k_sasp=0.9 * (0.45 if iv_nmn_ex else 1.0),
                        mod={"dC_source_mult": lambda tt, cc: m_pi})
        c, i = float(im["C"][-1]), float(im["I"][-1])
        # G 环段: 2 点段 x sub=5 子步 = 0.25y; I->G 边 + metformin 组合乘 R 源项
        s_ir_mult = (0.75 if iv_met else 1.0) * (1.0 + k_ig * max(0.0, C_n - 1.0))
        me = metabolic_sim(np.array([t, t + _DELTA]), np.array([ros_at(t), ros_at(t + _DELTA)]),
                           B0=b, R0=r, mod={"dR_source_mult": lambda tt, cc: s_ir_mult})
        b, r = float(me["B"][-1]), float(me["R"][-1])
        # P 环段: G->P 乘沉积通道, I->P 除清除项 (偏离调制); rapamycin 走 L1 原生 rapa;
        # t0 用漂移累加器 (int(t) 查表路径与原生全程一致)
        lp, D, l = lipofuscin_sim(ros_dict, years=_DELTA, t0=t_run, D0=D, L0=l,
                                  rapa=iv_rapa, return_state=True, steps=5,
                                  mod={"dL_source_mult": lambda tt, ll: 1.0 + k_gp * max(0.0, R_n - 1.0),
                                       "clear_div": lambda tt, ll: 1.0 + k_ip * max(0.0, C_n - 1.0)})
        # E 环段: C->E + G->E 双漂移乘子 (偏离调制)
        m_drift = (1.0 + k_ce * max(0.0, C_n - 1.0)) * (1.0 + k_ge * max(0.0, R_n - 1.0))
        ep, mi29, e = epi_sim(ros_dict, years=_DELTA, t0=t_run, mi0=mi29, E0=e,
                              return_state=True, steps=5,
                              mod={"drift_mult": lambda tt, ee: m_drift})
        for _ in range(5):
            t_run += 0.05   # 与原生全程同款顺序累加, 保持 int(t) 采样路径逐步一致

    # T 环 (无网络边, 下游读出): 同 ROS 主干全程跑
    telo = telo_sim(ros_dict)
    traj_out = dict(ts=ts)
    traj_out.update({k: np.asarray(v, dtype=float) for k, v in traj.items()})
    traj_out["T"] = np.interp(np.asarray(ts), MTQC_YEARS, telo["T"])
    return traj_out


def _at(tr, age, key):
    return float(np.interp(age, tr["ts"], tr[key]))


def main():
    # ── kappa=0 保真回归 (r5 #5: 全部变量端点对照, 非选择性引用)。
    #    L/E 参照用积分末态口径 (steps 显式: 30y=600 步 / 80y=1600 步),
    #    绕开原生整数年记录的 round(4) 舍入 —— 全部变量统一 1e-6 容差。──
    dec = network_sim()
    ros_nat, ros_dict_nat = _ros_backbone(False)
    ref = _decoupled_refs(ros_nat, ros_dict_nat)
    _, _, L_ref80 = lipofuscin_sim(ros_dict_nat, years=80.0, return_state=True, steps=1600)
    _, _, L_ref30 = lipofuscin_sim(ros_dict_nat, years=30.0, return_state=True, steps=600)
    _, _, E_ref80 = epi_sim(ros_dict_nat, years=80.0, return_state=True, steps=1600)
    _, _, E_ref30 = epi_sim(ros_dict_nat, years=30.0, return_state=True, steps=600)
    fid = {}
    for key in ("C", "I", "L", "R", "G", "B", "E"):
        d30, d80 = _at(dec, 30, key), _at(dec, 80, key)
        if key == "L":
            r30, r80 = L_ref30, L_ref80
        elif key == "E":
            r30, r80 = E_ref30, E_ref80
        else:
            r30, r80 = _at_ref(ref, key, 30), _at_ref(ref, key, 80)
        fid[key] = dict(net_30=round(d30, 6), ref_30=round(r30, 6),
                        net_80=round(d80, 6), ref_80=round(r80, 6),
                        max_abs_diff=round(max(abs(d30 - r30), abs(d80 - r80)), 9))
    fid_ok = all(v["max_abs_diff"] < 1e-6 for v in fid.values())

    # ── 单边臂 (六臂覆盖全部五边 + I-P 反馈对) / 满耦合臂 ──
    single_ig = network_sim(k_ig=1.8)
    single_pi = network_sim(k_pi=0.5)
    single_ip = network_sim(k_ip=0.6, k_pi=0.5)   # I-P 反馈对 (两臂同开)
    single_gp = network_sim(k_gp=1.2)
    single_ce = network_sim(k_ce=0.5)
    single_ge = network_sim(k_ge=0.8)
    full = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8)

    # A 网络放大 (一致性检查: 同号单调系统 full >= best single 为加性必然, 非涌现主张)
    amp = {}
    for key in ("C", "I", "L", "R", "G", "E"):
        v_dec = _at(dec, 80, key)
        deltas_single = max(abs(_at(t, 80, key) - v_dec) for t in
                            (single_ig, single_pi, single_ip, single_gp,
                             single_ce, single_ge))
        d_full = abs(_at(full, 80, key) - v_dec)
        amp[key] = dict(decoupled=round(v_dec, 3),
                        max_single_delta=round(deltas_single, 3),
                        full_delta=round(d_full, 3),
                        full_over_best_single=(round(d_full / deltas_single, 2)
                                               if deltas_single >= 5e-4 else None))
    a_ok = all(amp[k]["full_delta"] > amp[k]["max_single_delta"] for k in ("C", "R", "L"))

    # B 级联时序 (阈值沿用 Phase 1 口径: C>1.3 / R>0.25 / L>0.5 / G>100 绝对值)
    def _cross(tr, key, thr):
        for t, v in zip(tr["ts"], tr[key]):
            if v >= thr:
                return round(t, 1)
        return None
    crosses = {}
    for arm_name, tr in (("decoupled", dec), ("full", full)):
        crosses[arm_name] = {"C>1.3": _cross(tr, "C", 1.3), "R>0.25": _cross(tr, "R", 0.25),
                             "L>0.5": _cross(tr, "L", 0.5), "G>100": _cross(tr, "G", 100.0)}
    seq = [k for k, v in sorted(((k, v) for k, v in crosses["full"].items() if v is not None),
                                key=lambda x: x[1])]
    b_ok = len(seq) >= 3

    # C 干预对照 (L1 原生映射; combo vs 最佳单臂)
    iv_nmn = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8,
                         iv="nmn_exercise")
    iv_met = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8,
                         iv="metformin")
    iv_rapa = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8,
                          iv="rapamycin")
    iv_combo = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.5, k_gp=1.2, k_ce=0.5, k_ge=0.8,
                           iv="combo")
    syn = {}
    for key in ("C", "R", "L", "G", "E"):
        v_full = _at(full, 80, key)
        singles = [abs(_at(t, 80, key) - v_full) for t in (iv_nmn, iv_met, iv_rapa)]
        combo_gain = abs(_at(iv_combo, 80, key) - v_full)
        syn[key] = dict(best_single=round(max(singles), 3),
                        combo=round(combo_gain, 3),
                        ratio=round(combo_gain / max(max(singles), 1e-9), 2))
    c_ok = sum(1 for k in syn.values()
               if k["combo"] >= k["best_single"] - 1e-9) >= 4

    # D 等扰动预算对照 (路线 B Phase 1 口径, L1 重跑): combo 臂 Sigma kappa=5.4
    # vs 六臂各 kappa=5.4 投入单边。
    # E 零反馈对照 (r6 C4): 关 P->I 打破反馈环 (其余四边构成 DAG) ——
    # 检验放大归因于反馈结构而非"边数更多"。
    nofb = network_sim(k_ig=1.8, k_ip=0.6, k_pi=0.0, k_gp=1.2, k_ce=0.5, k_ge=0.8)
    fb = {}
    for key in ("C", "I", "L", "R", "G", "E"):
        v_dec = _at(dec, 80, key)
        df = abs(_at(full, 80, key) - v_dec)
        dn = abs(_at(nofb, 80, key) - v_dec)
        fb[key] = dict(full_delta=round(df, 3), no_feedback_delta=round(dn, 3),
                       feedback_ratio=(round(df / dn, 2) if dn >= 5e-4 else None))
    fb_cross = {"G>100": {"full": _cross(full, "G", 100.0), "no_feedback": _cross(nofb, "G", 100.0),
                          "decoupled": _cross(dec, "G", 100.0)},
                "R>0.25": {"full": _cross(full, "R", 0.25), "no_feedback": _cross(nofb, "R", 0.25),
                           "decoupled": _cross(dec, "R", 0.25)}}

    eb_arms = {
        "all_in_ig": network_sim(k_ig=_KAPPA_SUM),
        "all_in_ip": network_sim(k_ip=_KAPPA_SUM),
        "all_in_pi": network_sim(k_pi=_KAPPA_SUM),
        "all_in_gp": network_sim(k_gp=_KAPPA_SUM),
        "all_in_ce": network_sim(k_ce=_KAPPA_SUM),
        "all_in_ge": network_sim(k_ge=_KAPPA_SUM),
    }
    eb = {}
    for key in ("C", "R", "L", "G", "E"):
        v_dec = _at(dec, 80, key)
        combo_eff = abs(_at(full, 80, key) - v_dec)
        eb_effs = {name: abs(_at(tr, 80, key) - v_dec) for name, tr in eb_arms.items()}
        best_eb_name = max(eb_effs, key=eb_effs.get)
        best_eb = eb_effs[best_eb_name]
        eb[key] = dict(combo_effect=round(combo_eff, 3),
                       best_equal_budget_name=best_eb_name,
                       best_equal_budget_effect=round(best_eb, 3),
                       combo_over_equal_budget=round(combo_eff / max(best_eb, 1e-9), 2))

    out = {
        "layer": "L1_segmented_cosim",
        "rewrite_note": "六环直接调用原版 clock simulate (Δ=0.25y 算子分裂), "
                        "旧 L3 线性化积分器退役; 数值与 L1/L2 同层可互证",
        "coupling_semantics": "偏离调制单一形式 (r2 教训): 归一化器=同臂解耦参照 30 岁值, "
                              "边乘子=1+kappa*max(0,X_n-1) —— 基线老化激活边, 低于年轻基线时乘子=1 "
                              "(边只定义损伤语义, 无负源项; 旧 L3 的 P->I 水平形式与混合归一化锚一并退役)",
        "ros_backbone": "mtqc_clock 自然轨迹 (干预臂 mtqc nmn+exercise 原生)",
        "intervention_mapping": {
            "nmn_exercise": "ROS<-mtqc(nmn,exercise); immune k_sasp x0.45 "
                            "(Phase 1 的净速率乘子 k_e_nmn=0.65 弃用: L1 中 NMN 仅经 ROS 传导)",
            "metformin": "metabolic dR 源项 x0.75 (mod 钩子组合)",
            "rapamycin": "lipofuscin rapa=True (L1 原生: k_form0 x0.7 + L_cap x1.5)",
            "combo": "三者同施",
        },
        "threshold_note": "级联阈值沿用 Phase 1 绝对口径 (C>1.3/R>0.25/L>0.5/G>100); "
                          "解耦臂穿越一并列出供对照",
        "kappa0_fidelity": fid,
        "kappa0_fidelity_ok": bool(fid_ok),
        "amplification": amp,
        "cascade_crossings": crosses,
        "cascade_order": seq,
        "intervention_synergy": syn,
        "equal_budget": eb,
        "feedback_control": {"endpoints": fb, "crossings": fb_cross,
                             "note": "no-feedback arm = full minus P->I (remaining four edges form a DAG); "
                                     "delta collapse to direct-effect level attributes amplification to the feedback structure"},
        "channels": {"A_cascade_amplification": "PASS" if a_ok else "FAIL",
                     "B_cascade_ordering": "PASS" if b_ok else "FAIL",
                     "C_intervention_synergy": "PASS" if c_ok else "FAIL",
                     "F_kappa0_fidelity": "PASS" if fid_ok else "FAIL"},
        "all_pass": bool(a_ok and b_ok and c_ok and fid_ok),
    }
    print(json.dumps(out, ensure_ascii=False, indent=1))
    with open("network_sim_output.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    # 轨迹落盘 (fig3 用): dec / full / 等预算臂
    np.savez("network_sim_traj_l1.npz",
             ts=np.asarray(dec["ts"]),
             dec_C=dec["C"], dec_R=dec["R"], dec_L=dec["L"], dec_G=dec["G"], dec_E=dec["E"],
             full_C=full["C"], full_R=full["R"], full_L=full["L"], full_G=full["G"], full_E=full["E"],
             **{f"eb_{n}_{k}": tr[k] for n, tr in eb_arms.items() for k in ("C", "R", "L", "G", "E")})
    return out


if __name__ == "__main__":
    main()