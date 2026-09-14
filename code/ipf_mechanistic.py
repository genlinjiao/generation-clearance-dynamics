#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""特发性肺纤维化机制层 — 纤维化不可逆 + 抗纤维化延缓(第四十一条件)。

  A: 肺实质储备(气体交换单位, 不可再生) /
  B: 纤维化负荷(成纤维细胞灶, 自驱沉积)
  FVC 读出代数: fvc = clamp(95 - 30*B*(1.1-A), 30, 120) %预测
  不可逆分水岭: B>0.7(蜂窝肺)→end_stage=True——预后阶跃
  (中位生存 3-5 年, 移植是唯一根治)。同肝硬化族但更致死。
  干预: 抗纤维化(尼达尼布/吡非尼酮, 沉积 x0.5, FVC 下降减缓 ~50%) /
  氧疗(症状) / 肺移植评估(终末)。
  诚实语义: 抗纤维化只减缓不逆转——"IPF 无治愈, 只有延缓"。

锚点: IPF 未治 FVC 年降 0.15-0.2L(5-8%) / 尼达尼布减缓 ~50% /
中位生存 诊断后 3-5 年 / 肺移植 5 年生存 ~50%。
"""
from bone_mechanistic import ag_from_age


class IPFMechanistic:
    def __init__(self, params=None, A0=0.72, B0=0.35, intervention=None,
                 end_stage=False):
        p = {"k_B0": 0.055, "b_base": 0.008, "B50": 0.55, "k_dmg": 0.10,
             "fvc_b": 30.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.end_stage = bool(end_stage)

    def _fvc_of(self, A, B):
        p = self.p
        return max(30.0, min(120.0, 95.0 - p["fvc_b"] * B * max(0.05, 1.10 - A)))

    def _hill(self, B):
        b4 = B ** 4
        return b4 / (self.p["B50"] ** 4 + b4)

    def dynamics(self, t, A, B):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 纤维化: 基础+自驱(晚期加速), 抗纤维化药 x0.5
        dB = ((p["b_base"] + p["k_B0"] * self._hill(B))
              * self.intervention.get("k_B0_mult", 1.0)
              * (1.0 - B))
        dA = (0.05 * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A)
        return dA, dB

    def simulate(self, t_end=60.0, dt=0.05):
        """t 单位=月。"""
        A, B = self.A0, self.B0
        traj = [(0.0, A, B, round(self._fvc_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            if not self.end_stage and B > 0.70:
                self.end_stage = True   # 蜂窝肺(终末前分水岭)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._fvc_of(A, B), 1)))
        return traj

    def attractor(self, t_end=60.0, dt=0.05):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.68, B0=0.45, ag=1.5):
    IVS = {"none": {}, "尼达尼布": {"k_B0_mult": 0.50},
           "吡非尼酮": {"k_B0_mult": 0.55},
           "氧疗": {"regen_mult": 1.1},
           "肺移植评估": {"regen_mult": 1.2}}
    rows = []
    for phase, B0_ in (("早期(轻纤维化)", 0.35), ("进展期", 0.60)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = IPFMechanistic(A0=A0, B0=B0_, intervention=iv)
            fvc, _, _ = m.attractor(t_end=36.0)
            row["effects"][name] = {"fvc_3yr": round(fvc, 1)}
        rows.append(row)
    return rows


def phase_advice(fvc_pct, age=None):
    """fvc_pct: FVC %预测值。"""
    ag = ag_from_age(age) if age else 1.0
    f = float(fvc_pct)
    A0 = max(0.15, min(1.0, 1.10 - (95.0 - f) / 30.0 / 1.0))
    IVS = {"尼达尼布": {"k_B0_mult": 0.50},
           "吡非尼酮": {"k_B0_mult": 0.55},
           "氧疗": {"regen_mult": 1.1},
           "肺移植评估": {}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = IPFMechanistic(A0=A0, B0=0.45, intervention=iv)
        f3, _, _ = m.attractor(t_end=36.0)
        measures.append({"name": name, "fvc_3yr": round(f3, 1),
                         "needs_rx": name in ("尼达尼布", "吡非尼酮"),
                         "verdict": ("减缓下降" if f3 > f - 5 else "有限")})
    stage = ("重度受限" if f < 50 else "中度受限" if f < 65 else
             "轻度受限" if f < 80 else "代偿")
    if f < 65:
        headline = (f"IPF{stage}: 纤维化不可逆——抗纤维化药减缓下降(~50%)+"
                    "移植评估+氧疗对症; 3-6 月随访 FVC(需间质性肺病专科)")
    else:
        headline = (f"IPF{stage}: 尽早启动抗纤维化治疗(尼达尼布/吡非尼酮, "
                    "减缓 FVC 下降 ~50%, 需专科处方)+康复运动")
    phase = f"IPF{stage}"
    return {"phase": phase, "fvc_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(不可逆/延缓语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.85, 0.20
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = IPFMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        fvc, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and fvc < 65.0:
            chronic_age = age
        out.append((age, round(fvc, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["fvc_3yr"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"重度化年龄: {ch}")


if __name__ == "__main__":
    _demo()
