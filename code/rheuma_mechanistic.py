#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""类风湿关节炎机制层 — 滑膜炎-骨侵蚀 + 缓解-复发双稳(第二十七条件)。

  A: 关节保护力(滑膜修复/DMARD 血药) / B: 滑膜炎负荷(自身免疫) /
  R: 骨侵蚀累积(放射学损伤, 不可逆)
  DAS28 代数: das28 = clamp(1.2 + 3.5*B*(1.08-A) + 0.8*R, 0.6, 9.4)
  缓解-复发双稳: DAS28<2.6 缓解带滑膜炎低载荷自维持——停药复发
  (慢性疼痛双稳同构); 骨侵蚀不可逆(青光眼 RNFL 同族)。
  干预: MTX(炎症 x0.40) / MTX+生物制剂(x0.22) / 糖皮质激素桥(x0.55, 短期) /
  康复锻炼(x0.75)。

锚点: MTX 单药 DAS28 缓解率 ~30% / MTX+生物制剂 ~50% /
达标治疗(treat-to-target) EULAR 推荐 / 侵蚀 1-2 年内出现(未治疗)。
"""
from bone_mechanistic import ag_from_age


class RheumaMechanistic:
    def __init__(self, params=None, A0=0.80, B0=0.65, R0=0.15,
                 intervention=None, erosion=False):
        p = {"regen": 0.40, "k_B0": 0.90, "d_B": 0.50, "B_max": 1.30,
             "B50": 0.65, "k_dmg": 0.09, "alpha_R": 0.18, "d_R": 0.06}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.erosion = bool(erosion)

    def _das28_of(self, A, B, R):
        p = self.p
        return max(0.6, min(9.4,
                            1.2 + 3.5 * B * max(0.05, 1.08 - A) + 0.8 * R))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / (max(ag, 0.5) * (1.0 + self._hill(B)))
              - p["k_dmg"] * self._hill(B) * A)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        dR = (p["alpha_R"] * self._hill(B) * B * A
              * self.intervention.get("dR_mult", 1.0) - p["d_R"] * R)
        return dA, dB, dR

    def simulate(self, t_end=24.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._das28_of(A, B, R), 1), R)]
        expo = 0.0
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            expo += self._hill(B) * B * A * dt / 52.0
            if expo > 1.2:
                self.erosion = True   # 骨侵蚀事件(放射学, 不可逆)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._das28_of(A, B, R), 1), R))
        return traj

    def attractor(self, t_end=24.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.60, B0=0.85, ag=1.5):
    IVS = {"none": {}, "MTX": {"k_B0_mult": 0.40},
           "MTX+生物制剂": {"k_B0_mult": 0.22},
           "糖皮质激素桥": {"k_B0_mult": 0.55},
           "康复锻炼": {"k_B0_mult": 0.75}}
    rows = []
    for phase, B0_ in (("活动期(高滑膜炎)", 0.95), ("低疾病活动", 0.40)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = RheumaMechanistic(A0=A0, B0=B0_, intervention=iv)
            d28, _, _, _ = m.attractor()
            row["effects"][name] = {"das28_inf": round(d28, 1),
                                    "needs_rx": name in ("MTX", "MTX+生物制剂",
                                                         "糖皮质激素桥")}
        rows.append(row)
    return rows


def phase_advice(das28, crp=None, age=None):
    """das28: DAS28 评分 (0.6-9.4)。crp 可选(mg/L)。"""
    ag = ag_from_age(age) if age else 1.0
    d = float(das28)
    A0 = max(0.15, min(1.0, 1.08 - (d - 1.2) / 3.5 / 1.0))
    IVS = {"MTX": {"k_B0_mult": 0.40}, "MTX+生物制剂": {"k_B0_mult": 0.22},
           "糖皮质激素桥": {"k_B0_mult": 0.55}, "康复锻炼": {"k_B0_mult": 0.75}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = RheumaMechanistic(A0=A0, B0=0.85, intervention=iv)
        d_inf, _, _, _ = m.attractor()
        measures.append({"name": name, "das28_inf": round(d_inf, 1),
                         "needs_rx": name in ("MTX", "MTX+生物制剂",
                                              "糖皮质激素桥"),
                         "verdict": ("缓解(<2.6)" if d_inf < 2.6
                                     else "低活动(<3.2)" if d_inf < 3.2
                                     else "仍活动")})
    stage = ("高疾病活动" if d > 5.1 else "中疾病活动" if d > 3.2
             else "低疾病活动" if d >= 2.6 else "缓解")
    if d > 5.1:
        headline = (f"RA{stage}: 达标治疗窗口——MTX+生物制剂联合力争缓解, "
                    "防骨侵蚀进展(需风湿科处方)")
    elif d >= 3.2:
        headline = (f"RA{stage}: 强化 DMARD 达 <2.6 缓解, 每次随访调方案"
                    "(treat-to-target, 需处方)")
    else:
        headline = (f"RA{stage}: 维持缓解——DMARD 减量需谨慎(停药复发双稳), "
                    "康复锻炼保持关节功能")
    phase = f"RA{stage}"
    return {"phase": phase, "das28_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(缓解-复发双稳语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B, R = 0.85, 0.45, 0.10
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = RheumaMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        d28, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if chronic_age is None and d28 >= 3.2:
            chronic_age = age   # 活动化年龄(老年免疫调节失衡)
        out.append((age, round(d28, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["das28_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"活动化年龄: {ch}")


if __name__ == "__main__":
    _demo()
