#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""慢性失眠机制层 — 睡眠驱动力 + 药物依赖相变(第二十三条件泛化)。

  A: 睡眠驱动力(稳态+昼夜节律, **可恢复**——CBT-I) /
  B: 失眠症状负荷(入睡困难+维持+早醒) / R: 药物耐受依赖(Z 药/苯二氮卓)
  ISI 代数: isi = clamp(B*10 - A*4 + R*2, 0, 28)
  **药物依赖相变**(第 12 变体, 治疗诱发/时间累积——同帕金森并发症家族):
  安眠药压 B(R↑)→耐受后停药反跳(B 暴涨)——"越吃越依赖"。
  CBT-I=根治路径(恢复 A+压 B, 无依赖)——一线(美国内科医师学院)。
  干预: CBT-I(A regen x1.6 + B x0.7) / 安眠药(B x0.6, R↑) [处方] /
  睡眠卫生(A regen x1.2) / 渐减停药(R 消退 x2, 需配合 CBT-I)。

锚点: ACP 指南 CBT-I 一线 / ISI 0-28(8-14 轻/15-21 中/22-28 重) /
安眠药长期使用依赖反跳。
"""
from bone_mechanistic import ag_from_age


class InsomniaMechanistic:
    def __init__(self, params=None, A0=0.90, B0=0.30, R0=0.0,
                 intervention=None):
        p = {"regen": 0.40, "k_B0": 0.70, "d_B": 0.55, "B_max": 1.20,
             "k_ldopa": 0.14, "d_R": 0.05,
             "isi_b": 10.0, "isi_a": 4.0, "isi_r": 2.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})

    def _isi_of(self, A, B, R):
        p = self.p
        return max(0.0, min(28.0, B * p["isi_b"] - A * p["isi_a"]
                            + R * p["isi_r"]))

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) - 0.006 * ag * A)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        drug = self.intervention.get("drug", 0.0)
        dR = p["k_ldopa"] * drug * (1.0 + drug) \
             - p["d_R"] * self.intervention.get("d_R_mult", 1.0) * R
        return dA, dB, dR

    def simulate(self, t_end=12.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._isi_of(A, B, R), 1), R)]
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._isi_of(A, B, R), 1), R))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def rebound_demo(ag=1.5):
    """依赖反跳演示: 安眠药 6 月 → 停药(耐受反跳) vs CBT-I(无依赖)。"""
    out = {}
    for name, iv, after in (("安眠药6月", {"drug": 1.0}, {}),
                            ("CBT-I", {"regen_mult": 1.6, "k_B0_mult": 0.7},
                             {"regen_mult": 1.2})):
        m1 = InsomniaMechanistic(A0=0.55, B0=0.85, intervention=dict(iv))
        m1.intervention["ag_mult"] = ag
        tr1 = m1.simulate(t_end=6.0, dt=0.02)
        m2 = InsomniaMechanistic(A0=tr1[-1][1], B0=tr1[-1][2], R0=tr1[-1][4],
                                 intervention=dict(after))
        m2.intervention["ag_mult"] = ag
        tr2 = m2.simulate(t_end=3.0, dt=0.02)
        out[name] = {"isi_6mo": round(tr1[-1][3], 1),
                     "isi_after": round(tr2[-1][3], 1),
                     "R_at_stop": round(tr1[-1][4], 2),
                     "rebound": bool(tr2[6][3] > tr1[-1][3] + 2)}
    return out


def intervention_matrix(A0=0.55, B0=0.85, ag=1.5):
    IVS = {"none": {}, "CBT-I": {"regen_mult": 1.6, "k_B0_mult": 0.7},
           "睡眠卫生": {"regen_mult": 1.2},
           "安眠药": {"drug": 1.0},
           "安眠药渐减+CBT": {"drug": 0.4, "d_R_mult": 2.0,
                              "regen_mult": 1.4}}
    rows = []
    for phase, B0_, R0_ in (("急性(B 低)", 0.50, 0.05),
                            ("慢性+依赖(R 高)", 0.90, 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = InsomniaMechanistic(A0=A0, B0=B0_, R0=R0_, intervention=iv)
            isi, _, _, _ = m.attractor()
            row["effects"][name] = {
                "ISI_inf": round(isi, 1),
                "remission": bool(isi < 8),
                "needs_rx": "安眠药" in name,
            }
        rows.append(row)
    return rows


def phase_advice(isi, drug_years=None, age=None):
    """isi: 失眠严重指数 (0-28)。drug_years 可选(安眠药使用年数)。"""
    ag = ag_from_age(age) if age else 1.0
    isi = float(isi)
    B0 = max(0.05, min(1.15, (isi + 3.6) / 10.0))
    IVS = {"CBT-I": {"regen_mult": 1.6, "k_B0_mult": 0.7},
           "睡眠卫生": {"regen_mult": 1.2},
           "安眠药": {"drug": 1.0},
           "渐减+CBT-I": {"drug": 0.4, "d_R_mult": 2.0, "regen_mult": 1.4}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = InsomniaMechanistic(A0=0.50, B0=B0,
                                R0=(0.85 if (drug_years or 0) >= 1 else 0.10),
                                intervention=iv)
        isi_inf, _, _, _ = m.attractor()
        verdict = {"CBT-I": "一线根治路径(无依赖)",
                   "睡眠卫生": "基础(辅助)",
                   "安眠药": "短期症状控制; 长期耐受依赖(反例)",
                   "渐减+CBT-I": "依赖者出路(渐减防反跳)"}.get(name, "")
        measures.append({"name": name, "ISI_inf": round(isi_inf, 1),
                         "needs_rx": "安眠药" in name, "verdict": verdict})
    stage = ("重度" if isi >= 22 else "中度" if isi >= 15 else
             "轻度" if isi >= 8 else "无")
    if (drug_years or 0) >= 1:
        headline = (f"失眠{stage} + 安眠药 {drug_years} 年: 耐受依赖已积累——"
                    "渐减停药+CBT-I 是出路(反跳风险需医生指导下)")
    else:
        headline = (f"失眠{stage}: CBT-I 是一线根治路径——安眠药仅短期用"
                    "(依赖相变风险; 需医生处方)")
    phase = (f"依赖相({drug_years}yr)" if (drug_years or 0) >= 1
             else f"{stage}失眠")
    return {"phase": phase, "isi_stage": stage, "ag": round(ag, 3),
            "measures": measures, "headline": headline,
            "note": "机制层模型推断(依赖相变), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=45, end_age=85, frailty=1.0, intervention=None):
    A, B, R = 0.90, 0.30, 0.0
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = InsomniaMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        isi, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if chronic_age is None and isi >= 15:
            chronic_age = age
        out.append((age, round(isi, 1)))
        age += 1
    return out, chronic_age


def _demo():
    print("== 依赖反跳演示 ==")
    for n, r in rebound_demo().items():
        print(f"  [{n}] ISI 6月={r['isi_6mo']} → 停后={r['isi_after']}"
              f" (R={r['R_at_stop']} 反跳={r['rebound']})")
    print("== 衰老链(自然) ==")
    traj, ch = aging_trajectory(45, 85)
    print(f"  慢性化年龄: {ch}")


if __name__ == "__main__":
    _demo()
