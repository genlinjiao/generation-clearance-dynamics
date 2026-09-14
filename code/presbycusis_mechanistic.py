#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""老年性耳聋机制层 — 毛细胞不可逆丢失 + 助听器止损(第二十二条件)。

  A: 耳蜗毛细胞功能(不可再生, 高频先丢简化为整体) / B: 噪声/耳毒性负荷
  听力阈值代数: ht = 15 + (1-A)*65 dB (A=0.95 -> 18 正常 / 0.55 -> 37 轻
  中 / 0.35 -> 51 中度 / 0.15 -> 69 重度)
  沉默进展+助听器止损语义(青光眼同构): 助听器(ht-20)不恢复毛细胞,
  是"听得到"的代偿——验配越早社交隔离越少。
  干预: 避噪(k_B0 x0.6) / 避耳毒性药 / 助听器验配 [处方]。

锚点: WHO 听力损失分级(正常<25/轻 26-40/中 41-60/重 61-80 dB) /
65+ 人群 1/3 有听力下降 / 助听器延迟验配→认知衰退风险↑。
"""
from bone_mechanistic import ag_from_age


class PresbycusisMechanistic:
    def __init__(self, params=None, A0=0.95, B0=0.25, R0=0.0,
                 intervention=None):
        p = {"k_B0": 0.42, "d_B": 0.50, "B_max": 1.25, "B50": 0.70,
             "k_dmg": 0.035, "ht0": 15.0, "ht_a": 65.0}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})

    def _ht_of(self, A):
        p = self.p
        ht = p["ht0"] + (1.0 - A) * p["ht_a"]
        return ht - 20.0 * self.intervention.get("aid", 0.0)   # 助听代偿

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        dA = -p["k_dmg"] * self._hill(B) * A
        return dA, dB, 0.0

    def _hill(self, B):
        p = self.p
        b2 = B * B
        return b2 / (p["B50"] ** 2 + b2)

    def simulate(self, t_end=15.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._ht_of(A), 1))]
        for _ in range(int(t_end / dt)):
            dA, dB, _ = self.dynamics(0, A, B, R)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._ht_of(A), 1)))
        return traj

    def attractor(self, t_end=10.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], 0.0, tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.75, B0=0.60, ag=2.2, years=10.0):
    IVS = {"none": {}, "避噪": {"k_B0_mult": 0.60},
           "避耳毒性药": {"k_B0_mult": 0.85}, "助听器": {"aid": 1.0}}
    rows = []
    for phase, A0_, B0_ in (("早期(高频)", 0.85, 0.40), ("中期(言语受累)", 0.60, 0.65)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = PresbycusisMechanistic(A0=A0_, B0=B0_, intervention=iv)
            tr = m.simulate(t_end=years, dt=0.05)
            row["effects"][name] = {"HT_inf": round(tr[-1][3], 1),
                                    "needs_rx": name == "助听器"}
        rows.append(row)
    return rows


def phase_advice(ht_db, age=None):
    """ht_db: 纯音听阈 (dB, 好耳 0.5-4kHz 平均)。"""
    ag = ag_from_age(age) if age else 1.0
    ht = float(ht_db)
    A0 = max(0.05, min(1.0, 1.0 - (ht - 15.0) / 65.0))
    IVS = {"避噪": {"k_B0_mult": 0.60}, "避耳毒性药": {"k_B0_mult": 0.85},
           "助听器": {"aid": 1.0}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = PresbycusisMechanistic(A0=A0, B0=0.55, intervention=iv)
        tr = m.simulate(t_end=10.0, dt=0.05)
        measures.append({"name": name, "HT_inf": round(tr[-1][3], 1),
                         "needs_rx": name == "助听器",
                         "verdict": ("代偿(听得到, 不恢复毛细胞)" if name == "助听器"
                                     else "危险因素管理")})
    stage = ("重度" if ht > 60 else "中度" if ht > 40 else
             "轻度" if ht > 25 else "正常")
    headline = (f"听力{stage}: 毛细胞不可再生——助听器早期验配止损"
                "(延迟验配→社交隔离→认知衰退风险↑; 需验配师)")
    return {"phase": stage, "A0": round(A0, 3), "ag": round(ag, 3),
            "measures": measures, "headline": headline,
            "note": "机制层模型推断(止损语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=50, end_age=90, frailty=1.0, intervention=None):
    A, B = 0.97, 0.25
    hl_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = PresbycusisMechanistic(A0=A, B0=B, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        ht, _, _, _ = m.attractor(t_end=1.0)
        A = 1.0 - (ht - 15.0) / 65.0
        if hl_age is None and ht > 40.0:
            hl_age = age
        out.append((age, round(ht, 1)))
        age += 1
    return out, hl_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]", {n: e["HT_inf"] for n, e in row["effects"].items()})
    traj, hl = aging_trajectory(50, 90)
    print(f"中度以上年龄: {hl}")


if __name__ == "__main__":
    _demo()
