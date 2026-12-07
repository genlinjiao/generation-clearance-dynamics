#!/usr/bin/env python3
"""metabolic_clock.py — 代谢环 (G loop): beta-cell capacity vs insulin resistance -> fasting glucose.

机制链: 年龄 -> 胰岛素抵抗 R(t) 升 (肌/肝) -> beta 细胞代偿损耗加速 (葡萄糖毒性)
        -> 血糖调节能力下降 -> 空腹血糖 G(t) 缓慢上升

变量 (年尺度 ODE):
    dB/dt = -k_b * (1 + rho * R) * B          beta 容量损耗 (高抵抗加速 = 葡萄糖毒性)
    dR/dt = k_ir * (1 + g_ros * ROS(t)) - k_ex * (R - R_base)   抵抗随年龄升 (ROS 放大), 运动压
    G(t)  = G0 * (1 + w_r * R) / (w_b + (1 - w_b) * B)          稳态血糖映射

文献锚点 (nominal 定标, 待队列精化):
- PMID 11103847 Ryan 2000 (Sports Med): 胰岛素抵抗随年龄/体重升; 运动与减重改善
- PMID 37306399 Malin 2023: 老年 beta 细胞在高脂餐下代偿差异; 运动角色
- ADA 临床阈值 (常识锚): 空腹血糖 100 mg/dL 前糖尿病 / 126 糖尿病
- 空腹血糖随年龄 +1-2 mg/dL/decade 健康人群 (nominal, 精确 PMID 待补)
"""
import json
import numpy as np


def ros_year():
    """ROS(t) 解析近似 (与 immune_clock 同款形状; mtqc_clock 轨迹可替换接入)."""
    yrs = np.arange(20, 101, 0.25)
    base = 0.12 + 0.0022 * (yrs - 20)
    accel = 0.55 / (1.0 + np.exp(-(yrs - 70.0) / 6.0))
    return yrs, np.clip(base + accel, 0, 1)


def metabolic_sim(years, ros_by_year, k_b=0.0022, rho=1.6, k_regen=0.0,
                  k_ir=0.0045, g_ros=0.55, k_ex=0.10, R_base=0.18,
                  B0=0.97, R0=0.22, dt=0.05, mod=None, sub=5):
    """B beta 容量 (0-1), R 抵抗 (0-1), G 空腹血糖 (mg/dL).

    外源调制钩子 (network_sim 跨环耦合注入, mod=None 时逐位向后兼容):
      mod["dR_source_mult"] = callable(t, r) -> float   # 乘在 R 源项 k_ir*(1+g_ros*ros) 上 (I->G 边)
    """
    yrs = np.asarray(years, dtype=float)
    n = len(yrs)
    B = np.zeros(n); R = np.zeros(n); G = np.zeros(n)
    m_rsrc = (mod or {}).get("dR_source_mult")
    b, r = B0, R0
    # 内部子步: 缺省 5 对应外层格点 0.25 年 (5 x dt=0.05); network_sim
    # 变外层分裂段长时显式传 sub=int(delta/0.05) 保持时间语义不变
    for k, t in enumerate(yrs):
        B[k] = b; R[k] = r
        G[k] = glucose_from(b, r)
        for _ in range(sub):
            ros = float(np.interp(t, years, ros_by_year))
            dB = -k_b * (1.0 + rho * r) * b + k_regen * b * (1.0 - b)
            s_ir = k_ir * (1.0 + g_ros * ros)
            if m_rsrc is not None:
                s_ir = s_ir * m_rsrc(float(t), r)
            dR = s_ir - k_ex * (r - R_base)
            b = min(1.0, max(0.01, b + dB * dt))
            r = min(1.0, max(0.0, r + dR * dt))
    return {"ts": yrs, "B": B, "R": R, "G": G}


def glucose_from(B, R, G0=74.0, w_r=0.50, w_b=0.45, gamma=1.4):
    return G0 * (1.0 + w_r * R) / (w_b + (1.0 - w_b) * B) ** gamma


def crossing_year(ts, G, threshold):
    idx = np.where(G >= threshold)[0]
    return float(ts[idx[0]]) if len(idx) else None


def main():
    out = {}
    yrs, ros = ros_year()
    nat = metabolic_sim(yrs, ros)
    # 干预臂: 运动+二甲双胍 (k_ir 降 30%, k_ex 升 60%) + NMN (ROS x0.65)
    ros_iv = ros * 0.65
    iv = metabolic_sim(yrs, ros_iv, k_ir=0.0055 * 0.70, k_ex=0.10 * 1.6)

    def at(sim, t, key):
        return float(np.interp(t, sim["ts"], sim[key]))

    out["natural"] = {
        "G_30": round(at(nat, 30, "G"), 1), "G_80": round(at(nat, 80, "G"), 1),
        "B_30": round(at(nat, 30, "B"), 3), "B_80": round(at(nat, 80, "B"), 3),
        "R_30": round(at(nat, 30, "R"), 3), "R_80": round(at(nat, 80, "R"), 3),
        "cross_preDiabetic_100": crossing_year(nat["ts"], nat["G"], 100.0),
        "G_slope_40_70_mgdL_yr": round((at(nat, 70, "G") - at(nat, 40, "G")) / 30.0, 3),
    }
    out["intervened"] = {
        "G_80": round(at(iv, 80, "G"), 1),
        "cross_preDiabetic_100": crossing_year(iv["ts"], iv["G"], 100.0),
    }
    # 三通道
    dG = out["natural"]["G_80"] - out["natural"]["G_30"]
    slope = out["natural"]["G_slope_40_70_mgdL_yr"]
    a_ok = dG >= 10.0
    b_ok = 0.05 <= slope <= 0.25   # +0.5-2.5 mg/dL/decade
    # C 判据 (working convention): 绝对降幅 >=1.5 mg/dL (二甲双胍典型空腹降幅量级)
    # 且干预臂百年不穿越前糖尿病线 —— 临床语义为"延缓/避免"而非"大幅下降"
    c_ok = (out["natural"]["G_80"] - out["intervened"]["G_80"] >= 1.5
            and out["intervened"]["cross_preDiabetic_100"] is None)
    out["channels"] = {"A_discrimination": "PASS" if a_ok else "FAIL",
                       "B_rate_spectrum": "PASS" if b_ok else "FAIL",
                       "C_intervention": "PASS" if c_ok else "FAIL"}
    out["readings"] = {"dG_30_80": round(dG, 1), "slope_mgdL_yr": slope,
                       "delay_preDiabetic_yr": (None if
                           (out["intervened"]["cross_preDiabetic_100"] is None or
                            out["natural"]["cross_preDiabetic_100"] is None)
                           else round(out["intervened"]["cross_preDiabetic_100"] -
                                      out["natural"]["cross_preDiabetic_100"], 1))}
    out["literature_anchors"] = [
        {"pmid": "11103847", "note": "Ryan 2000 Sports Med: insulin resistance rises with aging; diet/exercise improve"},
        {"pmid": "37306399", "note": "Malin 2023: beta-cell function young vs old; role of exercise"},
        {"pmid": None, "note": "ADA thresholds 100/126 mg/dL (clinical convention)"},
        {"pmid": None, "note": "fasting glucose +1-2 mg/dL/decade healthy aging (nominal, PMID to refine)"},
    ]
    print(json.dumps(out, indent=1))
    json.dump(out, open("metabolic_clock_output.json", "w"), indent=1)
    np.savez("metabolic_clock_traj.npz",
             ts=nat["ts"], B=nat["B"], R=nat["R"], G=nat["G"],
             ts_iv=iv["ts"], B_iv=iv["B"], R_iv=iv["R"], G_iv=iv["G"])


if __name__ == "__main__":
    main()
