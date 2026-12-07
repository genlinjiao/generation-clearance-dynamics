#!/usr/bin/env python3
"""immune_ig_coupled.py — I→G 环间耦合: 慢性炎症驱动胰岛素抵抗 (微观线第一个非 ROS 环间边).

机制链 (文献锚):
    免疫环 C(t) 慢性炎症 (CRP 代理, IL-6/TNF-α)
      -> SOCS3 上调 -> IRS-1 丝氨酸磷酸化 -> 胰岛素信号受损 (PMID 19386987, 32786125)
      -> 胰岛素抵抗 R(t) 加速 (PMID 23904405: TNF-α 输注在健康志愿者直接产生 IR)
      -> 血糖 G(t) 升高加速
    综述: PMID 30317615 (IR 分子机制, 炎症通路在列)

实现: G 环 R 方程炎症偏离调制 (1 + kappa * (C_norm(t)-1)), 2026-12-07 统一形式,
      C(t) 来自免疫环 immune_sim 自然臂轨迹 (C_norm = C/C_30 归一).
对照设计: 非耦合臂 (= metabolic_clock 原版, 仅 ROS 驱动) vs 耦合臂.
"""
import json
import numpy as np

from immune_clock import ros_year as _iros, immune_sim as _isim
from metabolic_clock import ros_year as _gros


def coupled_sim(years, ros_by_year, C_traj_ts, C_traj, kappa=1.8,
                k_b=0.0022, rho=1.6, k_ir=0.0045, g_ros=0.55,
                k_ex=0.10, R_base=0.18, B0=0.97, R0=0.22, dt=0.05, anti_inflam=False):
    """G 环耦合版: R 方程加炎症放大项 (1 + kappa * C_norm(t)).

    C_norm = C(t)/C(30) (免疫环自然臂轨迹归一); anti_inflam=True 时 C 轨迹
    换用免疫环干预臂 (k_sasp x0.45) — 抗炎经耦合传导改善 IR.
    """
    # 炎症轨迹 (自然或干预)
    iy, iros = _iros()
    if anti_inflam:
        iros = iros * 0.65
    isim = _isim(iy, iros, k_sasp=0.9 * (0.45 if anti_inflam else 1.0))
    C30 = float(np.interp(30, isim["ts"], isim["C"]))
    C_norm_at = lambda t: max(0.5, float(np.interp(t, isim["ts"], isim["C"])) / C30)

    yrs = np.asarray(years, dtype=float)
    n = len(yrs)
    B = np.zeros(n); R = np.zeros(n); G = np.zeros(n)
    b, r = B0, R0
    sub = 5
    for k, t in enumerate(yrs):
        B[k] = b; R[k] = r
        from metabolic_clock import glucose_from
        G[k] = glucose_from(b, r)
        cn = C_norm_at(t)
        for _ in range(sub):
            ros = float(np.interp(t, years, ros_by_year))
            dB = -k_b * (1.0 + rho * r) * b
            # 偏离调制形式 (2026-12-07 统一): 基线水平的 SOCS3 抑制已吸收在名义速率
            # k_ir 中, 耦合项只调制炎症相对基线的偏离——与 network_sim 五边形式一致
            dR = k_ir * (1.0 + g_ros * ros) * (1.0 + kappa * (cn - 1.0)) - k_ex * (r - R_base)
            b = min(1.0, max(0.01, b + dB * dt))
            r = min(1.0, max(0.0, r + dR * dt))
    return {"ts": yrs, "B": B, "R": R, "G": G}


def main():
    out = {}
    yrs, ros = _gros()
    # 非耦合臂 = metabolic_clock 原版
    from metabolic_clock import metabolic_sim
    nc = metabolic_sim(yrs, ros)
    # 耦合臂 (kappa 扫描)
    KAPPAS = (0.9, 1.8, 2.7)
    coupled = {k: coupled_sim(yrs, ros, None, None, kappa=k) for k in KAPPAS}

    def at(sim, t, key):
        return float(np.interp(t, sim["ts"], sim[key]))

    out["noncoupled"] = {"R_80": round(at(nc, 80, "R"), 3),
                         "G_80": round(at(nc, 80, "G"), 1)}
    def _cross(sim):
        idx = [i for i, g in enumerate(sim["G"]) if g >= 100.0]
        return round(float(sim["ts"][idx[0]]), 1) if idx else None

    out["coupled"] = {str(k): {"R_80": round(at(c, 80, "R"), 3),
                               "G_80": round(at(c, 80, "G"), 1),
                               "cross_100": _cross(c)}
                      for k, c in coupled.items()}

    # 三通道
    dR = {k: round(coupled[k] and at(coupled[k], 80, "R") - at(nc, 80, "R"), 3)
          for k in KAPPAS}
    dG = {k: round(at(coupled[k], 80, "G") - at(nc, 80, "G"), 1) for k in KAPPAS}
    # A: 耦合放大 (名义 kappa=1.8 时 delta_R >= 0.02 且 delta_G >= 1.0)
    a_ok = dR[1.8] >= 0.02 and dG[1.8] >= 1.0
    # B: 耦合臂 IR 加速段与炎症上升段时序对应 — R 耦合臂 60->80 增速 > 非耦合臂同段
    rate_nc = at(nc, 80, "R") - at(nc, 60, "R")
    rate_cp = at(coupled[1.8], 80, "R") - at(coupled[1.8], 60, "R")
    b_ok = rate_cp > rate_nc * 1.3
    # C: 抗炎经耦合传导改善 IR/血糖 (anti_inflam vs 自然耦合)
    ai = coupled_sim(yrs, ros, None, None, kappa=1.8, anti_inflam=True)
    c_dR = at(ai, 80, "R") - at(coupled[1.8], 80, "R")
    c_dG = at(ai, 80, "G") - at(coupled[1.8], 80, "G")
    # C 判据 (working convention): 单通道抗炎传导产生有意义改善
    #     IR >=0.01 / 血糖 >=0.5 mg/dL (分层语义: 单抗炎弱于双干预 1.5)
    c_ok = c_dR <= -0.01 and c_dG <= -0.5
    out["channels"] = {"A_coupling_amplification": "PASS" if a_ok else "FAIL",
                       "B_temporal_alignment": "PASS" if b_ok else "FAIL",
                       "C_antiinflam_transduction": "PASS" if c_ok else "FAIL"}
    out["readings"] = {"dR_80": dR, "dG_80": dG,
                       "late_rate_nc": round(rate_nc, 4), "late_rate_cp": round(rate_cp, 4),
                       "antiinflam_dR80": round(c_dR, 3), "antiinflam_dG80": round(c_dG, 1)}
    out["literature_anchors"] = [
        {"pmid": "23904405", "note": "Nielsen 2013: TNF-alpha infusion -> IR in healthy volunteers (因果锚)"},
        {"pmid": "19386987", "note": "HFD -> IRS-1/SOCS-3 co-IP increase (SOCS3-IRS1 机制锚)"},
        {"pmid": "32786125", "note": "Angptl7 -> IR via SOCS3 pathway"},
        {"pmid": "30317615", "note": "Yaribeygi 2019 IR molecular mechanisms review"},
    ]
    print(json.dumps(out, indent=1))
    json.dump(out, open("immune_ig_coupled_output.json", "w"), indent=1)


if __name__ == "__main__":
    main()
