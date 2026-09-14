#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""吞咽困难机制层 — 咽喉肌-误吸风险 + 代偿依赖稳定(第三十四条件)。

  A: 咽喉肌功能(吞咽康复训练可恢复) /
  B: 误吸风险负荷(咽延迟+咳嗽反射弱+分泌物)
  洼田饮水试验代数: watian = clamp(1 + 3.5*B*(1.20-A), 1, 5)
  (1 正常 / 2 轻度 / 3 中度 / 4 重度 / 5 严重, 越高越差)
  代偿依赖稳定: 增稠剂/体位代偿掩蔽误吸风险(可安全进食)但不改
  咽喉功能——撤代偿回落(治疗依赖语义, 安眠药依赖同族);
  康复训练是唯一改 A 的路径(根治路径)。
  误吸肺炎事件: B 高且未代偿 → aspiration_risk(肺炎级联入口,
  接 COPD/老年肺炎)。
  干预: 吞咽康复训练(A↑, 根治) / 增稠剂+体位代偿(B 掩蔽) /
  营养管理(A 辅助) / 鼻饲评估(重度)。

锚点: 卒中后吞咽困难 50%+ / 2 周内恢复过半(自然史) /
吞咽训练 有效 / 误吸性肺炎是老年主要肺炎类型。
"""
from bone_mechanistic import ag_from_age


class DysphagiaMechanistic:
    def __init__(self, params=None, A0=0.55, B0=0.60, intervention=None,
                 aspiration_risk=False, compensating=False):
        p = {"regen": 0.32, "k_B0": 0.50, "d_B": 0.35, "B_max": 1.20,
             "B50": 0.55, "k_dmg": 0.07, "w50": 0.50}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.aspiration_risk = bool(aspiration_risk)
        self.compensating = bool(compensating)

    def _watian_of(self, A, B):
        p = self.p
        return max(1.0, min(5.0, 1.0 + 3.5 * B * max(0.05, 1.20 - A)))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 康复是主恢复路径(regen_mult); 代偿只掩蔽读出不改 A/B
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A)
        dB = (p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
              * (1.0 - B / p["B_max"]) - p["d_B"] * B)
        return dA, dB

    def simulate(self, t_end=12.0, dt=0.02):
        """t 单位=周。"""
        A, B = self.A0, self.B0
        traj = [(0.0, A, B, round(self._watian_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            w = self._watian_of(A, B)
            if not self.aspiration_risk and B > self.p["w50"] and w >= 3.5:
                self.aspiration_risk = True   # 误吸肺炎事件(级联入口)
            traj.append((round((len(traj)) * dt, 1), A, B, round(w, 1)))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.45, B0=0.70, ag=1.5):
    IVS = {"none": {}, "吞咽康复训练": {"regen_mult": 2.0},
           "增稠剂+体位": {"k_B0_mult": 0.50},
           "营养管理": {"regen_mult": 1.3},
           "训练+代偿": {"regen_mult": 2.0, "k_B0_mult": 0.50}}
    rows = []
    for phase, B0_ in (("轻度(饮水呛)", 0.50), ("中重度(进食困难)", 0.85)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = DysphagiaMechanistic(A0=A0, B0=B0_, intervention=iv)
            w, _, _ = m.attractor()
            row["effects"][name] = {"watian_inf": round(w, 1)}
        rows.append(row)
    return rows


def phase_advice(watian_grade, age=None):
    """watian_grade: 洼田饮水试验分级 (1-5)。"""
    ag = ag_from_age(age) if age else 1.0
    q = float(watian_grade)
    A0 = max(0.15, min(1.0, 1.20 - (q - 1.0) / 3.5 / 1.0))
    IVS = {"吞咽康复训练": {"regen_mult": 2.0},
           "增稠剂+体位": {"k_B0_mult": 0.50},
           "营养管理": {"regen_mult": 1.3},
           "训练+代偿": {"regen_mult": 2.0, "k_B0_mult": 0.50}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = DysphagiaMechanistic(A0=A0, B0=0.70, intervention=iv)
        w, _, _ = m.attractor()
        measures.append({"name": name, "watian_inf": round(w, 1),
                         "verdict": ("正常(1 级)" if w < 1.5 else
                                     "改善(≤2 级)" if w <= 2.0 else
                                     "仍需代偿")})
    stage = ("严重" if q >= 4.5 else "重度" if q >= 3.5 else
             "中度" if q >= 2.5 else "轻度" if q > 1 else "正常")
    if q >= 3.5:
        headline = (f"吞咽困难{stage}: 误吸肺炎风险高——康复训练+增稠剂/体位"
                    "代偿双轨, 重度需鼻饲评估(需医生/言语治疗师)")
    elif q > 1:
        headline = (f"吞咽困难{stage}: 吞咽康复训练是根治路径——增稠剂/体位"
                    "代偿可安全进食但撤代偿回落, 训练改功能")
    else:
        headline = "吞咽正常: 保持口腔卫生+进食专注, 卒中后定期复评"
    phase = f"吞咽困难{stage}" if q > 1 else "吞咽正常"
    return {"phase": phase, "watian_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(代偿依赖语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.85, 0.30
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = DysphagiaMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        w, A2, B2 = m.attractor(t_end=4.0)
        A, B = A2, B2
        if chronic_age is None and w >= 2.5:
            chronic_age = age
        out.append((age, round(w, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["watian_inf"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"中度化年龄: {ch}")


if __name__ == "__main__":
    _demo()
