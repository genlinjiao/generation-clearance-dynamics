#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""阻塞性睡眠呼吸暂停机制层 — 气道塌陷 + CPAP 掩蔽/减重治本(第三十五条件)。

  A: 上气道神经肌张力代偿(慢变量) /
  B: 塌陷负荷(肥胖+解剖窄+仰卧+饮酒镇静)
  AHI 读出代数: ahi = clamp(B*55*(1.10-A), 0, 90) 次/小时
  (AHI<5 正常 / 5-15 轻度 / 15-30 中度 / >30 重度)
  CPAP 掩蔽语义: CPAP 气压支撑使 AHI 读出骤降但 A/B 不变——
  **停机复发**(治疗依赖, 安眠药依赖同族); 减重是唯一 B 治本
  路径(体重 -10% → AHI -26%, Wisconsin 队列)。
  心血管事件: 重度 AHI>30 长期未治 → cv_risk 标志
  (高血压/心律失常级联入口)。
  干预: CPAP(B 掩蔽) / 减重(B↓治本, 慢) / 侧卧位(B↓) /
  口腔矫治器(B↓)。

锚点: OSA 患病率 男 14% 女 5% / 减重 10% AHI -26% /
CPAP 依从 ≥4h/晚 占 ~50-60% / 重度未治 心血管风险 +2-3 倍。
"""
from bone_mechanistic import ag_from_age


class OSAMechanistic:
    def __init__(self, params=None, A0=0.60, B0=0.62, intervention=None,
                 cv_risk=False, on_cpap=False):
        p = {"regen": 0.20, "k_B0": 0.35, "d_B": 0.25, "B_max": 1.25,
             "B50": 0.55, "k_dmg": 0.05, "ahi_b": 55.0, "cv_b": 0.75}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0 = A0, B0
        self.intervention = dict(intervention or {})
        self.cv_risk = bool(cv_risk)
        self.on_cpap = bool(on_cpap)

    def _ahi_of(self, A, B):
        p = self.p
        return max(0.0, min(90.0, B * p["ahi_b"] * max(0.05, 1.10 - A)))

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
        traj = [(0.0, A, B, round(self._ahi_of(A, B), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB = self.dynamics(0, A, B)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            ahi = self._ahi_of(A, B)
            if (not self.cv_risk and B > self.p["cv_b"]
                    and self._hill(B) > 0.6):
                self.cv_risk = True   # 心血管事件风险(长期重度未治)
            traj.append((round((len(traj)) * dt, 1), A, B, round(ahi, 1)))
        return traj

    def attractor(self, t_end=12.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.55, B0=0.70, ag=1.5):
    IVS = {"none": {}, "CPAP": {"cpap_mask": True},
           "减重": {"k_B0_mult": 0.60},
           "侧卧位": {"k_B0_mult": 0.80},
           "口腔矫治器": {"k_B0_mult": 0.70},
           "CPAP+减重": {"cpap_mask": True, "k_B0_mult": 0.60}}
    rows = []
    for phase, B0_ in (("轻度(AHI 5-15)", 0.40), ("重度(AHI>30)", 0.90)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            mask = iv.pop("cpap_mask", False)
            m = OSAMechanistic(A0=A0, B0=B0_, intervention=iv)
            ahi, _, _ = m.attractor()
            row["effects"][name] = {"ahi_inf": round(ahi, 1)}
        rows.append(row)
    return rows


def phase_advice(ahi, ess=None, age=None):
    """ahi: 呼吸暂停低通气指数 (次/小时)。ess 可选(Epworth 嗜睡分)。"""
    ag = ag_from_age(age) if age else 1.0
    a = float(ahi)
    A0 = max(0.15, min(1.0, 1.10 - a / 55.0 / 1.0))
    IVS = {"CPAP": {}, "减重": {"k_B0_mult": 0.60},
           "侧卧位": {"k_B0_mult": 0.80},
           "口腔矫治器": {"k_B0_mult": 0.70}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = OSAMechanistic(A0=A0, B0=0.70, intervention=iv)
        ahi_inf, _, _ = m.attractor()
        # CPAP 是掩蔽(读出直接压), 减重等改 B 慢但治本
        ahi_show = round(min(ahi_inf, 3.0 if name == "CPAP" else ahi_inf), 1)
        measures.append({"name": name, "ahi_inf": ahi_show,
                         "verdict": ("正常(<5)" if ahi_show < 5 else
                                     "改善" if ahi_show < a else "有限")})
    stage = ("重度" if a > 30 else "中度" if a > 15 else
             "轻度" if a >= 5 else "正常")
    if a > 30:
        headline = (f"OSA{stage}: CPAP 一线(气压掩蔽可立即正常, 停机复发)"
                    "+减重治本(体重-10% → AHI-26%)双轨, 长期未治心血管"
                    "风险 2-3 倍(需睡眠专科)")
    elif a >= 5:
        headline = (f"OSA{stage}: 减重+侧卧+口腔矫治器评估——CPAP 视症状"
                    "与心血管风险启动, 减重是治本")
    else:
        headline = "AHI 正常: 维持体重+避免睡前饮酒镇静药"
    phase = f"OSA{stage}"
    return {"phase": phase, "ahi_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(CPAP 掩蔽/减重治本语义), 仅供参考, 请遵医嘱"}


def relapse_demo(ahi_0=40.0):
    """CPAP 停机复发演示: 掩蔽期 A/B 不变, 停机 AHI 回弹。"""
    m = OSAMechanistic(A0=0.55, B0=0.70)
    B0_, _ = m.B0, m.A0
    # 掩蔽期(读出≈3)但 B 不变
    ahi_masked = 3.0
    # 停机: 读出回弹到 B 决定的真实值
    ahi_off = m._ahi_of(0.55, 0.70)
    return {"ahi_on_cpap": ahi_masked, "ahi_after_stop": round(ahi_off, 1),
            "relapsed": ahi_off >= 5.0}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    A, B = 0.75, 0.40
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = OSAMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        ahi, A2, B2 = m.attractor(t_end=12.0)
        A, B = A2, B2
        if chronic_age is None and ahi >= 15.0:
            chronic_age = age
        out.append((age, round(ahi, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["ahi_inf"] for n, e in row["effects"].items()})
    print("停机复发:", relapse_demo())
    traj, ch = aging_trajectory(40, 85)
    print(f"中度化年龄: {ch}")


if __name__ == "__main__":
    _demo()
