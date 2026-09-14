#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""压疮(压力性损伤)机制层 — 组织耐受-受压缺血 + 分期不可逆(第三十三条件)。

  A: 组织耐受(营养/灌注/微环境, 减压+营养可恢复) /
  B: 受压缺血+感染负荷(持续压力剪切) /
  R: 压疮面积 mm²
  NPUAP 分期代数(面积+深度代理): 1 期红斑 → 2 期部分皮层 →
  3 期全层 → 4 期全层+组织暴露。3 期以上=深部损伤, 愈合后
  瘢痕组织耐受低——**分期不可逆语义**(同 DR 分期族)。
  干预: q2h 翻身减压(B↓核心) / 减压垫(B↓) / 蛋白营养(A↑) /
  清创+敷料(B↓, 愈合促进)。

锚点: 卧床未预防 压疮年发生率 10-25% / q2h 翻身 显著降低 /
蛋白补充(1.2-1.5g/kg/d) 愈合率提升 / 3 期+ 愈合周期 月-年。
"""
from bone_mechanistic import ag_from_age


class PressureUlcerMechanistic:
    def __init__(self, params=None, A0=0.60, B0=0.60, R0=150.0,
                 intervention=None, deep=False):
        p = {"k_heal": 0.15, "k_wor": 8.0, "B50": 0.60, "deep_b": 0.70,
             "a_floor": 0.45}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.deep = bool(deep)

    def _stage_of(self, R, B):
        if B > 0.80 and R > 300:
            return 4
        if R > 200:
            return 3
        if R > 40:
            return 2
        if R > 3:
            return 1
        return 0

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        dA = (0.11 * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - 0.09 * self._hill(B) * A)
        dB = (0.09 * (1.0 + 0.4 * (1.0 - A))
              * self.intervention.get("k_B0_mult", 1.0)
              - 0.06 * B)
        dR = -p["k_heal"] * A * (R + 30.0) + p["k_wor"] * self._hill(B)
        return dA, dB, dR

    def simulate(self, t_end=16.0, dt=0.02):
        """t 单位=周。"""
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(R, 0), self._stage_of(R, B))]
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            if not self.deep and self._stage_of(R, B) >= 3:
                self.deep = True   # 深部损伤事件(3 期+, 愈合后瘢痕耐受低)
            traj.append((round((len(traj)) * dt, 1), A, B, round(R, 0),
                         self._stage_of(R, B)))
        return traj

    def attractor(self, t_end=16.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.50, B0=0.70, ag=1.5):
    IVS = {"none": {}, "q2h翻身": {"k_B0_mult": 0.45},
           "减压垫": {"k_B0_mult": 0.60},
           "蛋白营养": {"regen_mult": 1.5},
           "翻身+垫+营养": {"k_B0_mult": 0.30, "regen_mult": 1.5}}
    rows = []
    for phase, B0_ in (("1-2 期(浅)", 0.50), ("3-4 期(深)", 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = PressureUlcerMechanistic(A0=A0, B0=B0_, R0=150.0,
                                         intervention=iv)
            R16, _, _, _ = m.attractor(t_end=16.0)
            row["effects"][name] = {"area_wk16": round(R16, 0),
                                    "healed": R16 <= 3.0}
        rows.append(row)
    return rows


def phase_advice(area_mm2, age=None):
    """area_mm2: 压疮面积。"""
    ag = ag_from_age(age) if age else 1.0
    R = float(area_mm2)
    A0 = max(0.15, min(1.0, 1.05 - R / 300.0))
    IVS = {"q2h翻身": {"k_B0_mult": 0.45},
           "减压垫": {"k_B0_mult": 0.60},
           "蛋白营养": {"regen_mult": 1.5},
           "翻身+垫+营养": {"k_B0_mult": 0.30, "regen_mult": 1.5}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = PressureUlcerMechanistic(A0=A0, B0=0.70, R0=R, intervention=iv)
        R16, _, _, _ = m.attractor(t_end=16.0)
        measures.append({"name": name, "area_wk16": round(R16, 0),
                         "healed": R16 <= 3.0,
                         "verdict": ("愈合" if R16 <= 3 else
                                     "缩小>50%" if R16 < R * 0.5 else
                                     "缩小" if R16 < R else "难愈")})
    stage = ("4期" if R > 300 else "3期" if R > 200 else
             "2期" if R > 40 else "1期" if R > 3 else "已愈")
    if R > 200:
        headline = (f"压疮{stage}(深部): 减压是根本——q2h 翻身+减压垫+蛋白"
                    "营养+清创敷料综合; 深部损伤愈合后瘢痕耐受低, 防复发"
                    "(需专科护理)")
    elif R > 3:
        headline = (f"压疮{stage}: 立即减压(q2h 翻身/减压垫)+蛋白营养, "
                    "浅溃疡及时处理可完全愈合")
    else:
        headline = "压疮已愈: 持续减压+营养+每日皮肤检查防复发"
    phase = f"压疮{stage}"
    return {"phase": phase, "stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(减压核心语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B, R = 0.80, 0.30, 2.0
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = PressureUlcerMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        R2, s2, A2, B2 = m.attractor(t_end=4.0)
        A, B, R = A2, B2, max(R2, 2.0)
        if chronic_age is None and R > 40.0:
            chronic_age = age
        out.append((age, round(R, 0), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: (e["area_wk16"], e["healed"]) for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"2期+年龄: {ch}")


if __name__ == "__main__":
    _demo()
