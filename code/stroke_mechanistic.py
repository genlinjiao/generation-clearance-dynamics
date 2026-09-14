#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""卒中康复机制层 — 可塑性-康复窗口 + 黄金期相变(第三十条件)。

  A: 神经功能恢复力(可塑性/突触重塑, 时间依赖) /
  B: 残损负荷(梗死体积, 相对固定) /
  R: 功能独立度(mRS 反向,BI 指数)
  康复窗口(黄金期): 可塑性增益塑性窗因子 W(t) = 1/(1+months/3) ——
  发病 3 月内增益最强, 6 月后平台——"时间就是功能"(黄金期相变,
  时间依赖型变体)。康复强度经 W(t) 调制 A 恢复。
  mRS 代数: mrs = clamp(B*4.2*(1.15-A) + 0.6, 0, 6)
  干预: 强化康复(强度 x1.6) / 常规康复(x1.0) / 家庭自行(x0.5) /
  强化+辅助器(x1.8)。

锚点: 上肢功能 3 月内恢复 70% 发生于首 8-10 周 /
强化康复 mRS 改善 ~0.5 vs 常规 / AVERT 试验 超早期高剂量有害(适度)。
"""
from bone_mechanistic import ag_from_age


class StrokeMechanistic:
    def __init__(self, params=None, A0=0.30, B0=0.65, R0=0.20,
                 intervention=None, months=0.0):
        p = {"plastic": 0.16, "B50": 0.50, "k_dmg": 0.015, "w_tau": 3.0,
             "alpha_R": 0.35, "d_R": 0.30}
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.months = float(months)

    def _w_of(self, months):
        """塑性窗因子: 1/(1+months/w_tau), 黄金期衰减。"""
        return 1.0 / (1.0 + months / self.p["w_tau"])

    def _mrs_of(self, A, B):
        p = self.p
        return max(0.0, min(6.0, B * 4.2 * max(0.05, 1.15 - A) + 0.6))

    def _hill(self, B):
        b2 = B * B
        return b2 / (self.p["B50"] ** 2 + b2)

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        w = self._w_of(self.months + t)
        intensity = self.intervention.get("rx_mult", 1.0)
        # 可塑性恢复: 强度 x 塑性窗 调制(黄金期语义)
        dA = (p["plastic"] * intensity * w * self.intervention.get(
                  "regen_mult", 1.0)
              * (1.0 - A) / max(ag, 0.5)
              - p["k_dmg"] * self._hill(B) * A)
        # 残损: 相对固定(缓慢吸收)
        dB = -0.004 * (1.0 - B)
        dR = p["alpha_R"] * ((1.0 - self._mrs_of(A, B) / 6.0) - R)
        return dA, dB, dR

    def simulate(self, t_end=12.0, dt=0.05):
        """t 单位=月(自发病起)。"""
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._mrs_of(A, B), 1), R)]
        for _ in range(int(t_end / dt)):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((len(traj)) * dt, 1), A, B,
                         round(self._mrs_of(A, B), 1), R))
        return traj

    def attractor(self, t_end=12.0, dt=0.05):
        tr = self.simulate(t_end, dt)
        return tr[-1][3], tr[-1][4], tr[-1][1], tr[-1][2]


def intervention_matrix(A0=0.30, B0=0.65, months=0.0, ag=1.5):
    IVS = {"家庭自行": {"rx_mult": 0.5}, "常规康复": {"rx_mult": 1.0},
           "强化康复": {"rx_mult": 1.6}, "强化+辅助器": {"rx_mult": 1.8}}
    rows = []
    for phase, m0 in (("黄金期(0-3 月)", 0.0), ("亚急性(3-6 月)", 3.0),
                      ("慢性期(>6 月)", 6.0)):
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = StrokeMechanistic(A0=A0, B0=B0, R0=0.20, intervention=iv,
                                  months=m0)
            mrs, _, _, _ = m.attractor(t_end=6.0)
            row["effects"][name] = {"mrs_6mo": round(mrs, 1)}
        rows.append(row)
    return rows


def phase_advice(mrs_now, months, age=None):
    """mrs_now: mRS 评分 (0-6)。months: 发病至今月数(康复窗口核心)。"""
    ag = ag_from_age(age) if age else 1.0
    q = float(mrs_now)
    A0 = max(0.15, min(1.0, 1.15 - (q - 0.6) / 4.2 / 1.0))
    IVS = {"家庭自行": {"rx_mult": 0.5}, "常规康复": {"rx_mult": 1.0},
           "强化康复": {"rx_mult": 1.6}, "强化+辅助器": {"rx_mult": 1.8}}
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = StrokeMechanistic(A0=A0, B0=0.65, R0=0.20, intervention=iv,
                              months=float(months))
        mrs6, _, _, _ = m.attractor(t_end=6.0)
        measures.append({"name": name, "mrs_6mo": round(mrs6, 1),
                         "verdict": ("良好恢复(≤2)" if mrs6 <= 2
                                     else "改善" if mrs6 < q else "有限")})
    m0 = float(months)
    window = ("黄金期(0-3 月)" if m0 <= 3 else
              "亚急性(3-6 月)" if m0 <= 6 else "慢性期(>6 月)")
    if m0 <= 3:
        headline = (f"卒中康复{window}: 可塑性增益最大——强化康复窗口"
                    "(时间就是功能, 错过黄金期增益衰减)")
    elif m0 <= 6:
        headline = (f"卒中康复{window}: 增益仍可观——维持强度训练, "
                    "防并发症(肩痛/痉挛/跌倒)")
    else:
        headline = (f"卒中康复{window}: 恢复平台——转向代偿策略+辅助器"
                    "+二级预防(防复发是头等大事)")
    phase = f"卒中康复{window}"
    return {"phase": phase, "window": window, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(康复窗口语义), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    """卒中事件本身年龄依赖——以"虚拟 65 岁事件"探针每岁评估恢复终值。"""
    chronic_age = None
    out = []
    for age in range(int(start_age), int(end_age) + 1):
        ag = ag_from_age(float(age), frailty)
        m = StrokeMechanistic(A0=0.30, B0=0.65, R0=0.20,
                              intervention=dict(intervention or {}),
                              months=0.0)
        m.intervention["ag_mult"] = ag
        mrs, _, _, _ = m.attractor(t_end=6.0)
        if chronic_age is None and mrs > 3.0:
            chronic_age = age   # 恢复不良年龄(老年可塑性下降)
        out.append((age, round(mrs, 1), round(0.30 / ag, 2)))
    return out, chronic_age


def _demo():
    for row in intervention_matrix():
        print(f"[{row['phase']}]",
              {n: e["mrs_6mo"] for n, e in row["effects"].items()})
    traj, ch = aging_trajectory(40, 85)
    print(f"恢复不良年龄: {ch}")


if __name__ == "__main__":
    _demo()
