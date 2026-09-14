#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""慢性疼痛机制层 — 中枢敏化 + 急性→慢性化相变(第十九条件泛化)。

生物学骨架(疼痛双元: 外周驱动 + 中枢放大):
  状态: A 痛觉调控能力(下行抑制系统 5-HT/NE, **可恢复**, 运动/CBT
        训练可增强) / B 伤害驱动(原发病灶: 关节炎/神经损伤/肌筋膜) /
        R 中枢敏化信号(wind-up, NMDA/胶质细胞, **自维持记忆**)
  - VAS 代数快变量: VAS = clamp(B*7 - A*3.5 + R*2.5, 0, 10)
      (健康 A=0.9/B=0.1 -> 0 / 慢性敏化 A=0.3/B=0.5/R=0.8 -> 5.3)
  - **慢性化相变(核心)**: 急性痛(B 高)持续 → 中枢敏化 R 建立 →
    R 自维持后即使原发病灶好转(B↓)疼痛仍持续——"疼痛记忆"。
    临床: 急性腰痛 ~10% 慢性化; 敏化一旦建立, 镇痛药疗效骤降。
  - 双出口语义: ①治原发病(B↓, 敏化建立前最有效) ②敏化已建立后
    出口改为"调 A+压 R"(运动/CBT/加巴喷丁类)——**同一干预不同相
    有效性相反**(相位依赖的极端案例)。
  - 衰老连接: ag → 下行抑制减退 + 慢性化风险升高。

干预机制映射(多学科镇痛):
  治疗原发病        伤害源 x0.50(敏化建立前首选)
  运动康复          调控再生 x1.4(敏化期首选; 急性期可用)
  认知行为(CBT)      敏化消退 x2.0(慢性化后关键)
  加巴喷丁类         敏化清除 x1.8                        [处方]
  NSAID 短期        伤害源 x0.70(症状性, 不触敏化; 长期胃肠风险)
  阿片类            如实标注: 不推荐(敏化加重+依赖, 机制层反例)

临床锚点: 急性腰痛慢性化 ~10% / 中枢敏化(fibromyalgia/CRPS) /
VAS 分期(0-3 轻/4-6 中/7-10 重) / 多学科镇痛阶梯。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class ChronicPainMechanistic:
    """中枢敏化模型。时间单位: 月(疼痛快-中速变量)。"""

    def __init__(self, params=None, A0=0.90, B0=0.30, R0=0.10,
                 intervention=None, sensitized=None):
        p = {
            # 痛觉调控(可恢复): 运动康复再生 - 自然减退(随龄)
            "regen": 0.30, "k_age": 0.004,
            # 伤害驱动: 原发病灶输入 - 自愈清除
            "k_B0": 0.75, "d_B": 0.55, "B_max": 1.30,
            # 中枢敏化: 强驱动持续(wind-up) + 自维持(慢性化门控) - 消退
            "alpha_R": 1.05, "d_R": 0.30, "B50": 0.70,
            "vas_b": 7.0, "vas_a": 3.5, "vas_r": 2.5,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 慢性化滞回: R>0.50 敏化建立; R<0.20 消退(需长期干预)
        self.R_ON, self.R_OFF = 0.50, 0.20
        if sensitized is None:
            sensitized = bool(R0 >= self.R_ON)
        self.sensitized = bool(sensitized)

    def _vas_of(self, A, B, R):
        p = self.p
        return max(0.0, min(10.0, B * p["vas_b"] - A * p["vas_a"]
                            + R * p["vas_r"]))

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 调控能力(可再生): 康复再生 - 自然减退
        dA = (p["regen"] * self.intervention.get("regen_mult", 1.0)
              * (1.0 - A) - p["k_age"] * ag * A)
        # 伤害驱动: 原发病灶(治原发病 -> k_B0_mult↓; NSAID x0.70)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        # 中枢敏化: 强驱动 wind-up + 自维持(慢性化门控; CBT/加巴喷丁
        #   -> d_R_mult↑ 加速消退) - 基础消退
        sensitization = (p["alpha_R"] * self._wakeup(B)
                         + 0.85 * (R * R / (1.0 + R * R))
                         * self.sensitized) \
            - p["d_R"] * self.intervention.get("d_R_mult", 1.0) * R
        dR = sensitization
        return dA, dB, dR

    def _wakeup(self, B):
        """wind-up: 强伤害持续驱动敏化(阈值 B>0.55 起效)。"""
        return max(0.0, B - 0.55) / 0.75

    def simulate(self, t_end=24.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        vas = self._vas_of(A, B, R)
        traj = [(0.0, A, B, round(vas, 1), R)]
        steps = int(t_end / dt)
        for _ in range(steps):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(min(R + dR * dt, 1.5), 0.0)
            if R >= self.R_ON:
                self.sensitized = True     # 慢性化(敏化记忆建立)
            elif R <= self.R_OFF:
                self.sensitized = False    # 敏化消退(长期干预)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._vas_of(A, B, R), 1), R))
        return traj

    def attractor(self, t_end=24.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        _, A, B, vas, R = tr[-1]
        return vas, R, A, B


def find_separatrix(kB_lo=0.20, kB_hi=1.30, n=13, ag=1.5, **kw):
    """伤害源强度扫描: 源越强 → 敏化越深 → VAS 越高(慢性化边界)。"""
    out = []
    for i in range(n):
        km = kB_lo + (kB_hi - kB_lo) * i / (n - 1)
        m = ChronicPainMechanistic(A0=0.90, B0=0.30, **kw)
        m.intervention["ag_mult"] = ag
        m.intervention["k_B0_mult"] = km
        vas, R, _, _ = m.attractor()
        out.append((round(km, 2), round(R, 2), round(vas, 1),
                    "敏化" if R >= 0.5 else ""))
    return out


def phase_dependence_demo(B0=0.90, ag=1.5):
    """相位依赖极端演示: '治原发病'在敏化前后疗效反转。"""
    out = {}
    for phase, R0, sens in (("敏化前(急性)", 0.10, False),
                            ("敏化后(慢性)", 0.85, True)):
        m = ChronicPainMechanistic(A0=0.45, B0=B0, R0=R0,
                                   sensitized=sens,
                                   intervention={"k_B0_mult": 0.50})
        m.intervention["ag_mult"] = ag
        vas, _, _, _ = m.attractor()
        m_none = ChronicPainMechanistic(A0=0.45, B0=B0, R0=R0,
                                        sensitized=sens)
        m_none.intervention["ag_mult"] = ag
        vas_none, _, _, _ = m_none.attractor()
        out[phase] = {"vas": round(vas, 1),
                      "delta_vs_none": round(vas - vas_none, 1),
                      "still_sensitized": bool(m.sensitized)}
    return out


def intervention_matrix(A0=0.45, B0=0.80, ag=1.5):
    """相位×干预矩阵(12 月 VAS 终态)。"""
    IVS = {
        "none":     {},
        "治疗原发病":  {"k_B0_mult": 0.50},
        "运动康复":    {"regen_mult": 1.4},
        "认知行为CBT": {"d_R_mult": 2.0},
        "加巴喷丁类":   {"d_R_mult": 1.8},
        "NSAID短期":  {"k_B0_mult": 0.70},
    }
    rows = []
    for phase, R0_, sens in (("急性(敏化前)", 0.10, False),
                             ("慢性(敏化后)", 0.85, True)):
        base_m = ChronicPainMechanistic(A0=A0, B0=B0, R0=R0_,
                                        sensitized=sens)
        base_m.intervention["ag_mult"] = ag
        row = {"phase": phase, "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = ChronicPainMechanistic(A0=A0, B0=B0, R0=R0_,
                                       sensitized=sens, intervention=iv)
            vas, _, _, _ = m.attractor()
            row["effects"][name] = {
                "VAS_inf": round(vas, 1),
                "still_sensitized": bool(m.sensitized),
                "opioid_noted": False,
            }
        rows.append(row)
    return rows


def phase_advice(vas, months=None, age=None):
    """疼痛相期判定 + 干预排序(机制层; 相位依赖警告)。

    vas: VAS 疼痛评分 (0-10)。months 可选(疼痛持续月数): **单次评分
    不含时间维度**——慢性化判定需要持续时间(>3 月=慢性疼痛定义)。
    无时长时相位如实"未定"并问诊疼痛持续多久。
    """
    ag = ag_from_age(age) if age else 1.0
    vas = float(vas)
    chronic_by_time = bool(months is not None and months >= 3)
    B0 = max(0.10, min(1.25, vas / 9.0))
    R0 = 0.85 if chronic_by_time else 0.15
    A0 = max(0.15, min(0.95, (B0 * 7.0 - vas) / 3.5 if B0 else 0.9))
    IVS = {
        "治疗原发病":  {"k_B0_mult": 0.50},
        "运动康复":    {"regen_mult": 1.4},
        "认知行为CBT": {"d_R_mult": 2.0},
        "加巴喷丁类":   {"d_R_mult": 1.8},
        "NSAID短期":  {"k_B0_mult": 0.70},
    }
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = ChronicPainMechanistic(A0=A0, B0=B0, R0=R0,
                                   sensitized=chronic_by_time,
                                   intervention=iv)
        vas_inf, _, _, _ = m.attractor()
        if name == "治疗原发病":
            verdict = ("敏化前首选(除源)" if not chronic_by_time
                       else "仍需但单独不足(敏化记忆在)")
        elif name in ("认知行为CBT", "加巴喷丁类"):
            verdict = ("敏化期关键(压敏化)" if chronic_by_time
                       else "急性期非首选")
        elif name == "运动康复":
            verdict = "两相皆宜(调控再生)"
        else:
            verdict = "症状性短期用"
        measures.append({"name": name, "VAS_inf": round(vas_inf, 1),
                         "still_sensitized": bool(m.sensitized),
                         "needs_rx": name == "加巴喷丁类",
                         "verdict": verdict})
    stage = ("重度" if vas >= 7 else "中度" if vas >= 4 else
             "轻度" if vas > 0 else "无痛")
    if months is None and vas >= 4:
        headline = ("单次评分不含时间维度: 疼痛持续超过 3 个月了吗？"
                    "(慢性化判定改变治疗策略——敏化建立后出口不同)")
    elif chronic_by_time:
        headline = (f"慢性疼痛({stage}, {months}月): 中枢敏化已建立——"
                    "治原发病+压敏化+调调控三线并行(加巴喷丁类需处方)")
    else:
        headline = (f"急性疼痛({stage}): 敏化建立前治原发病最有效——"
                    "防止慢性化的窗口期")
    phase = ("慢性化(中枢敏化)" if chronic_by_time else
             "急性(敏化前)" if vas >= 4 else "未定(缺持续时间)")
    return {"phase": phase, "vas_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures,
            "headline": headline,
            "note": "机制层模型推断(敏化记忆), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=85, frailty=1.0, intervention=None):
    """衰老驱动慢性疼痛定量链: ag ← ASR。"""
    A, B, R = 0.90, 0.30, 0.10
    chronic_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = ChronicPainMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        vas, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if chronic_age is None and R >= 0.5:
            chronic_age = age
        out.append((age, round(vas, 1), round(A, 2)))
        age += 1
    return out, chronic_age


def _demo():
    print("== 1) 伤害源强度扫描(敏化边界) ==")
    for k, R, vas, s in find_separatrix():
        print(f"  暴露={k:.2f} -> 敏化R={R} VAS={vas} {s}")

    print("\n== 2) 相位依赖极端演示(治原发病 疗效反转) ==")
    for phase, r in phase_dependence_demo().items():
        print(f"  [{phase}] 治原发病 VAS={r['vas']}"
              f" (Δ{r['delta_vs_none']:+}) 仍敏化={r['still_sensitized']}")

    print("\n== 3) 相位×干预矩阵(12 月 VAS) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}]")
        for name, e in row["effects"].items():
            print(f"    {name:<10} VAS终={e['VAS_inf']} "
                  f"仍敏化={e['still_sensitized']}")

    print("\n== 4) 衰老驱动定量链 (ag ← ASR, 40→85 岁) ==")
    traj, ch = aging_trajectory(40, 85)
    print(f"  慢性化年龄: {ch}")
    for age, vas, a in traj:
        if age % 10 == 0 or (ch and age == ch):
            print(f"    {age}岁: VAS={vas} 调控={a}")

    print("\n== 5) phase_advice 读出 ==")
    r1 = phase_advice(5.5, months=8, age=60)
    print("  VAS5.5/8月:", r1["phase"], "|", r1["headline"][:55])
    r2 = phase_advice(5.5, age=60)
    print("  VAS5.5 无时长:", r2["phase"])


if __name__ == "__main__":
    _demo()
