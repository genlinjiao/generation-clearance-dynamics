#!/usr/bin/env python3
"""immune_clock.py — 免疫环 (I loop): inflammaging + thymic involution.

机制链: ROS/损伤 -> 衰老细胞 SASP -> 慢性低度炎症 C(t) (CRP 代理)
        -> 胸腺退化加速 + 免疫功能 I(t) 下降 (naive T 输出/免疫监视代理)

双变量 ODE (年尺度):
    dC/dt = k_sasp * S(t) - k_clear * (C - C_base)      C 收敛到稳态 C* = C_base + k_sasp*S/k_clear
    dI/dt = -(k_thymic * (1 + alpha_C * C)) * I + k_educ * I * (1 - I) * edu_decay(t)

接口: ROS(t) 来自 mtqc_clock (M 环); S(t) = s0 + s_ros * ROS(t) (SASP 信号)

文献锚点 (nominal 定标, 待队列精化):
- PMID 22367431 CHS All Stars: 1051 名 ~85 岁 9 年纵向, 21% CRP 至少翻倍
  -> 老年 CRP 中位年增名义 ~1-3%
- PMID 17116321 Franceschi 2007: inflammaging = IL-6/CRP 随年龄升的慢性低度炎症
- PMID 42000176 Anaya 2026: 免疫衰老 = inflammaging + T 耗竭 + 胸腺退化 (多维重塑)
- 胸腺退化 ~1-3%/年 (nominal, 无精确 PMID 锚)
"""
import json
import numpy as np


def ros_year(mtqc_years=None, mtqc_ros=None):
    """ROS(t) 年序列: 复用 mtqc_clock 自然轨迹 (0-1 归一); 缺省用解析近似."""
    if mtqc_years is not None and mtqc_ros is not None:
        return mtqc_years, np.asarray(mtqc_ros, dtype=float)
    # 解析近似: ROS 随年龄升, M 环崩塌 ~79 岁附近加速 (mtqc_clock main() 名义轨迹的形状代理)
    yrs = np.arange(20, 101, 0.25)
    base = 0.12 + 0.0022 * (yrs - 20)
    accel = 0.55 / (1.0 + np.exp(-(yrs - 70.0) / 6.0))  # sigmoid 70 岁附近加速
    return yrs, np.clip(base + accel, 0, 1)


def immune_sim(years, ros_by_year, k_sasp=0.9, k_clear=1.2, C_base=0.8,
               k_thymic=0.028, alpha_C=0.85, k_educ0=0.30, edu_half=25.0,
               I0=0.98, C0=0.85, dt=0.05, mod=None):
    """双变量模拟: C 炎症负荷 (CRP 归一代理), I 免疫功能.

    返回 dict(ts, C, I, CRP_mgL)
    CRP_mgL = 0.6 + 5.5 * C  (名义映射: C=0 -> 0.6 mg/L 年轻基线; C=1 -> 6.1 mg/L 高炎症)

    外源调制钩子 (network_sim 跨环耦合注入, mod=None 时逐位向后兼容):
      mod["dC_source_mult"] = callable(t, c) -> float   # 乘在 SASP 源项 k_sasp*S 上 (P->I 边)
    """
    yrs = np.asarray(years, dtype=float)
    n = len(yrs)
    C = np.zeros(n); I = np.zeros(n)
    m_src = (mod or {}).get("dC_source_mult")
    c, i = C0, I0
    for k, t in enumerate(yrs):
        C[k] = c; I[k] = i
        ros = float(np.interp(t, years, ros_by_year))
        S = 0.25 + 0.9 * ros                                  # SASP 信号 (ROS 驱动)
        if m_src is not None:
            S = S * m_src(float(t), c)
        edu = k_educ0 * 0.5 ** (max(0.0, t - 20.0) / edu_half)  # 胸腺教育能力随发育后指数衰减
        dC = k_sasp * S - k_clear * (c - C_base)
        dI = -(k_thymic * (1.0 + alpha_C * c)) * i + edu * i * (1.0 - i)
        c = max(0.0, c + dC * dt)
        i = min(1.0, max(0.0, i + dI * dt))
    return {"ts": yrs, "C": C, "I": I,
            "CRP_mgL": 0.6 + 5.5 * C}


def collapse_year(ts, I, threshold=0.30):
    """I 首次穿越 threshold 的年龄 (免疫监视显著下降带)."""
    idx = np.where(I < threshold)[0]
    return float(ts[idx[0]]) if len(idx) else None


def main():
    out = {}
    # 自然臂
    yrs, ros = ros_year()
    nat = immune_sim(yrs, ros)
    # 干预臂: 运动+抗炎 (k_sasp x0.6) + NMN (ROS 低 -> k_thymic 有效 x0.85)
    yrs_iv, ros_iv = ros_year()
    ros_iv = ros_iv * 0.65                                # NMN+运动经 M 环压 ROS
    # 干预组合: 运动+NMN(抗炎) + 胸腺再生 (TRIIM 试验语义: GH+DHEA 使胸腺脂肪逆转, PMID 31150341)
    iv = immune_sim(yrs_iv, ros_iv, k_sasp=0.9 * 0.45, k_thymic=0.028 * 0.72)

    out["natural"] = {
        "C_30": round(float(np.interp(30, nat["ts"], nat["C"])), 3),
        "C_80": round(float(np.interp(80, nat["ts"], nat["C"])), 3),
        "I_30": round(float(np.interp(30, nat["ts"], nat["I"])), 3),
        "I_80": round(float(np.interp(80, nat["ts"], nat["I"])), 3),
        "CRP_30": round(float(np.interp(30, nat["ts"], nat["CRP_mgL"])), 2),
        "CRP_80": round(float(np.interp(80, nat["ts"], nat["CRP_mgL"])), 2),
        "collapse_I030": collapse_year(nat["ts"], nat["I"], 0.30),
        "CRP_growth_pct_yr_60_85": round(100 * (np.interp(85, nat["ts"], nat["C"]) /
                                                np.interp(60, nat["ts"], nat["C"]) - 1) / 25, 2),
    }
    out["intervened"] = {
        "C_80": round(float(np.interp(80, iv["ts"], iv["C"])), 3),
        "I_80": round(float(np.interp(80, iv["ts"], iv["I"])), 3),
        "CRP_80": round(float(np.interp(80, iv["ts"], iv["CRP_mgL"])), 2),
        "collapse_I030": collapse_year(iv["ts"], iv["I"], 0.30),
    }
    # 三通道判定
    dI = out["natural"]["I_30"] - out["natural"]["I_80"]
    dC = out["natural"]["C_80"] - out["natural"]["C_30"]
    growth = out["natural"]["CRP_growth_pct_yr_60_85"]
    a_ok = dI >= 0.20 and dC >= 0.25
    # B: CRP 年增率落 CHS 带 (名义 0.5%-3.5%/年, 21%/9yr 翻倍子群隐含)
    b_ok = 0.5 <= growth <= 3.5   # CHS 带: 名义年增 0.5%-3.5% (百分数口径)
    # C: 干预臂 80 岁免疫显著高于自然臂 + 百年不崩
    c_ok = (out["intervened"]["I_80"] - out["natural"]["I_80"] >= 0.10
            and out["intervened"]["collapse_I030"] is None)
    out["channels"] = {"A_discrimination": "PASS" if a_ok else "FAIL",
                       "B_rate_spectrum": "PASS" if b_ok else "FAIL",
                       "C_intervention": "PASS" if c_ok else "FAIL"}
    out["readings"] = {"dI_30_80": round(dI, 3), "dC_30_80": round(dC, 3),
                       "CRP_growth": growth}
    out["literature_anchors"] = [
        {"pmid": "22367431", "note": "CHS All Stars: 9y, 21% CRP doubling; OR 1.29 per CRP doubling"},
        {"pmid": "17116321", "note": "Franceschi 2007 inflammaging review"},
        {"pmid": "42000176", "note": "Anaya 2026 immunosenescence multidimensional remodeling"},
        {"pmid": None, "note": "thymic involution ~1-3%/yr (nominal, no precise PMID yet)"},
    ]
    print(json.dumps(out, indent=1))
    json.dump(out, open("immune_clock_output.json", "w"), indent=1)
    # 保存轨迹供耦合/绘图
    np.savez("immune_clock_traj.npz",
             ts=nat["ts"], C=nat["C"], I=nat["I"], CRP=nat["CRP_mgL"],
             ts_iv=iv["ts"], C_iv=iv["C"], I_iv=iv["I"], CRP_iv=iv["CRP_mgL"])


if __name__ == "__main__":
    main()
