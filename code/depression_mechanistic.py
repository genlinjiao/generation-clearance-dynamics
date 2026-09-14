#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""抑郁机制层 — 单胺-神经发生 + SSRI 起效延迟 + 停药复发(第二十八条件)。

  A: 神经可塑性(BDNF/海马神经发生, 慢恢复) / B: 应激负荷(HPA/炎症) /
  R: 单胺即刻态(5-HT/NE, 药物直接提升)
  PHQ-9 代数: phq9 = clamp(4 + 20*B*(1.10-A) - 9*R, 0, 27)
  起效延迟: SSRI 即刻升 R 但 PHQ-9 改善依赖 A 恢复(2-6 周)——
  模型内生复现"抗抑郁药起效延迟"临床现象;
  停药复发: A 未达修复阈时撤药 → R 骤降 PHQ-9 反跳(复发相变)。
  干预: SSRI(R+x, A 慢修复) / SSRI+心理治疗(A 加速) / 运动(A) /
  rTMS(A)。

锚点: SSRI 有效率 ~60% vs 安慰剂 ~40% / 起效延迟 2-6 周 /
未治疗发作持续 6-13 月 / 停药 1 年复发率 ~50% / 运动 效量与 SSRI 相当(轻中度)。
"""
from bone_mechanistic import ag_from_age


class DepressionMechanistic:
    def __init__(self, params=None, A0=0.55, B0=0.70, R0=0.30,
                 intervention=None, rx_on=False):
        p = {"regen": 0.08, "k_B0": 0.75, "d_B": 0.30, "B_max": 1.40,
             "B50": 0.55, "k_dmg": 0.10, "alpha_R": 0.90, "d_R": 0.50,
             "r_boost": 0.50}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.rx_on = bool(rx_on)

    def _phq9_of(self, A, B, R):
        p = self.p
        return max(0.0, min(27.0,
                            3.0 + 22.0 * B * max(0.05, 1.10 - A) - 4.0 * R))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 可塑性修复: 药物/运动经 A 加速; 应激经 hill 压制
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / (max(ag, 0.5) * (1.0 + self._hill(B)))
              - p["k_dmg"] * self._hill(B) * A)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        # 单胺即刻态: 药物提升(rx_on) + 应激消耗, 周尺度快变量
        rx = (p["r_boost"] * self.intervention.get("rx_mult", 0.0)
              if self.rx_on else 0.0)
        dR = (p["alpha_R"] * (0.4 - R) + rx * (1.0 - R)
              - p["d_R"] * self._hill(B) * R)
        return dA, dB, dR

    def simulate(self, t_end=52.0, dt=0.02, weeks_to_rx=None):
        """t 单位=周。weeks_to_rx: 第 N 周开药(复发演示用撤药=再传 None)。"""
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._phq9_of(A, B, R), 1), R)]
        rx_on0 = self.rx_on
        for i in range(int(t_end / dt)):
            t = i * dt
            if weeks_to_rx is not None:
                self.rx_on = t >= weeks_to_rx
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 1.0)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._phq9_of(A, B, R), 1), R))
        self.rx_on = rx_on0
        return traj

    def attractor(self, t_end=104.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.45, B0=0.80, ag=1.5):
    """PHQ-9@16 周: SSRI 起效延迟(早期 R 升 A 未复) vs 联合加速。"""
    IVS = {"none": {}, "SSRI": {"rx_mult": 1.0, "regen_mult": 2.0},
           "SSRI+心理治疗": {"rx_mult": 1.0, "regen_mult": 3.2},
           "运动": {"rx_mult": 0.0, "regen_mult": 2.2},
           "rTMS": {"rx_mult": 0.0, "regen_mult": 2.6}}
    rows = []
    for phase, A0_ in (("中度发作", 0.45), ("重度发作", 0.30)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = DepressionMechanistic(A0=A0_, B0=0.90, R0=0.25,
                                      intervention=iv, rx_on=True)
            p16 = m.simulate(t_end=16.0)[-1][3]
            row["effects"][name] = {"phq9_wk16": round(p16, 1),
                                    "needs_rx": name in ("SSRI", "SSRI+心理治疗",
                                                         "rTMS")}
        rows.append(row)
    return rows


def phase_advice(phq9, age=None):
    """phq9: PHQ-9 评分 (0-27)。"""
    ag = ag_from_age(age) if age else 1.0
    q = float(phq9)
    A0 = max(0.15, min(1.0, 1.10 - (q - 4.0) / 20.0 / 1.0))
    IVS = {"SSRI": {"rx_mult": 1.0, "regen_mult": 2.0},
           "SSRI+心理治疗": {"rx_mult": 1.0, "regen_mult": 3.2},
           "运动": {"rx_mult": 0.0, "regen_mult": 2.2},
           "rTMS": {"rx_mult": 0.0, "regen_mult": 2.6}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = DepressionMechanistic(A0=A0, B0=0.80, R0=0.30,
                                  intervention=iv, rx_on=True)
        q16 = m.simulate(t_end=16.0)[-1][3]
        measures.append({"name": name, "phq9_wk16": round(q16, 1),
                         "needs_rx": name in ("SSRI", "SSRI+心理治疗", "rTMS"),
                         "verdict": ("缓解(<5)" if q16 < 5
                                     else "改善" if q16 < 10 else "有限")})
    stage = ("重度" if q >= 20 else "中重度" if q >= 15 else
             "中度" if q >= 10 else "轻度" if q >= 5 else "最小")
    if q >= 15:
        headline = (f"抑郁{stage}: 药物+心理联合一线——注意抗抑郁药起效延迟 "
                    "2-6 周(勿自行停药), 停药须医生指导渐撤(复发风险)")
    elif q >= 10:
        headline = (f"抑郁{stage}: SSRI 或心理治疗均可——运动为基线处方, "
                    "2 周复评 PHQ-9(用药需医生处方)")
    else:
        headline = (f"抑郁{stage}: 生活方式与心理支持, 规律运动+睡眠卫生, "
                    "持续监测")
    phase = f"抑郁{stage}"
    return {"phase": phase, "phq9_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(起效延迟/复发相变语义), 仅供参考, 请遵医嘱"}


def relapse_demo(phq9_0=12.0):
    """停药复发演示: SSRI 24 周缓解后撤药——A 未充分修复则反跳。"""
    A0 = max(0.15, min(1.0, 1.10 - (phq9_0 - 4.0) / 20.0 / 1.0))
    m = DepressionMechanistic(A0=A0, B0=0.80, R0=0.30,
                              intervention={"rx_mult": 1.0,
                                            "regen_mult": 2.0}, rx_on=True)
    tr = m.simulate(t_end=48.0, weeks_to_rx=0)
    wk24 = next(r for r in tr if r[0] >= 24.0)
    # 撤药: rx_mult→0 续跑 24 周
    m2 = DepressionMechanistic(A0=wk24[1], B0=wk24[2], R0=wk24[4],
                               intervention={"regen_mult": 1.3}, rx_on=False)
    tr2 = m2.simulate(t_end=24.0)
    return {"wk24_phq9": wk24[3], "A_at_stop": round(wk24[1], 2),
            "wk48_phq9_off": tr2[-1][3],
            "relapsed": tr2[-1][3] >= 10.0}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B, R = 0.70, 0.45, 0.30
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = DepressionMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        q, R2, A2, B2 = m.attractor(t_end=52.0)
        A, B, R = A2, B2, R2
        if chronic_age is None and q >= 10.0:
            chronic_age = age
        out.append((age, round(q, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["phq9_wk16"] for n, e in row["effects"].items()})
    print("复发演示:", relapse_demo(12.0))
    traj, ch = aging_trajectory(40, 85)
    print(f"发作化年龄: {ch}")


if __name__ == "__main__":
    _demo()
