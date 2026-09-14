#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""尿失禁机制层 — 盆底支撑-膀胱压力 + 分型双轨(第三十七条件)。

  A: 盆底肌支撑力(训练可恢复, 一线) /
  B: 膀胱压力负荷(逼尿肌过度活动/急迫)
  ICIQ 读出代数: iciq = clamp(2 + 14*B*(1.15-A), 0, 21)
  (国际尿失禁咨询问卷 0-21, 越高越差)
  分型双轨: 压力性(A 型——咳嗽/负重漏, 盆底训练+手术路径) vs
  急迫性(B 型——尿意急不可耐, 膀胱训练+抗胆碱药路径)——
  两型干预矩阵不同(混合型常见)。
  干预: 盆底训练(A↑ 一线, 50-70% 有效) / 膀胱训练(B↓) /
  抗胆碱药(B↓ 需处方) / 手术评估(压力性重度)。

锚点: 老年女性 UI 30-50% / 盆底训练 3 月有效率 50-70% /
常被隐瞒不就医(主动询问是关键)。
"""
from bone_mechanistic import ag_from_age


class IncontinenceMechanistic:
    def __init__(self, params=None, A0=0.55, B0=0.60, intervention=None):
        p = {"regen": 0.34, "k_B0": 0.50, "d_B": 0.32, "B_max": 1.25,
             "B50": 0.55, "k_dmg": 0.07, "iciq_b": 14.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})

    def _iciq_of(self, A, B):
        p = self.p
        return max(0.0, min(21.0, 2.0 + p["iciq_b"] * B * max(0.05, 1.15 - A)))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A)
        dB = (p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
              * (1.0 - B / p["B_max"]) - p["d_B"] * B)
        return dA, dB

    def simulate(self, t_end=12.0, dt=0.02):
        """t 单位=月。"""
        A, B = self.A0, self.B0
        traj = [(0.0, A, B, round(self._iciq_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._iciq_of(A, B), 1)))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.50, B0=0.70, ag=1.5):
    IVS = {"none": {}, "盆底训练": {"regen_mult": 1.9},
           "膀胱训练": {"k_B0_mult": 0.60},
           "抗胆碱药": {"k_B0_mult": 0.50},
           "手术评估": {"k_B0_mult": 0.35, "regen_mult": 1.2}}
    rows = []
    for phase, B0_ in (("轻度(偶漏)", 0.50), ("中重度(影响生活)", 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = IncontinenceMechanistic(A0=A0, B0=B0_, intervention=iv)
            ic, _, _ = m.attractor()
            row["effects"][name] = {"iciq_inf": round(ic, 1),
                                    "needs_rx": name in ("抗胆碱药", "手术评估")}
        rows.append(row)
    return rows


def phase_advice(iciq, ui_type=None, age=None):
    """iciq: ICIQ 评分 (0-21)。ui_type 可选('压力性'/'急迫性'/'混合')。"""
    ag = ag_from_age(age) if age else 1.0
    q = float(iciq)
    A0 = max(0.15, min(1.0, 1.15 - (q - 2.0) / 14.0 / 1.0))
    IVS = {"盆底训练": {"regen_mult": 1.9},
           "膀胱训练": {"k_B0_mult": 0.60},
           "抗胆碱药": {"k_B0_mult": 0.50},
           "手术评估": {"k_B0_mult": 0.35, "regen_mult": 1.2}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = IncontinenceMechanistic(A0=A0, B0=0.70, intervention=iv)
        ic, _, _ = m.attractor()
        measures.append({"name": name, "iciq_inf": round(ic, 1),
                         "needs_rx": name in ("抗胆碱药", "手术评估"),
                         "verdict": ("轻微(≤3)" if ic <= 3 else
                                     "改善" if ic < q else "有限")})
    stage = ("重度" if q >= 14 else "中度" if q >= 7 else
             "轻度" if q > 2 else "无")
    utype = ui_type or "混合"
    if q >= 7:
        headline = (f"尿失禁{stage}({utype}): 盆底训练是一线(3 月有效率 50-70%), "
                    "急迫性为主考虑抗胆碱药, 压力性重度手术评估——"
                    "主动告知勿隐瞒(需医生评估)")
    elif q > 2:
        headline = (f"尿失禁{stage}: 盆底训练(凯格尔)坚持 3 月+膀胱训练"
                    "(定时排尿), 减重+限咖啡因")
    else:
        headline = "尿失禁无/轻微: 保持盆底训练习惯, 年度复评"
    phase = f"尿失禁{stage}" if q > 2 else "尿失禁轻微"
    return {"phase": phase, "iciq_stage": stage, "ui_type": utype,
            "A0": round(A0, 3), "ag": round(ag, 3), "measures": measures,
            "headline": headline,
            "note": "机制层模型推断(分型双轨语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.80, 0.35
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = IncontinenceMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        ic, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and ic >= 7.0:
            chronic_age = age
        out.append((age, round(ic, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["iciq_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"中度化年龄: {ch}")


if __name__ == "__main__":
    _demo()
