"""parkinson_unified.py — 帕金森统一模型: 机制轨道×症状轨道合并(2026-09-18)

合并两个既有模型(本日跨层桥 + 既有 3-ODE):
  机制轨道(asyn_surface_bridge): f(α-syn 错误折叠)×c1(复合体 I) 正反馈
    —— 决定**疾病修饰**(基础退化速度)
  症状轨道(parkinson_mechanistic 3-ODE): A(黑质)/B(病理)/R(并发症)
    —— 决定**症状表现与治疗**(L-dopa 蜜月期/运动并发症)

焊接点(合并的核心新增):
  dA = -k_neuro·Hill(B)·A / c1    —— 能量缺陷加速神经元死亡
                                       (帕金森桥的 1/c1 映射进 3-ODE)
  dc1 损伤 += dopa_tox·ldopa      —— L-dopa 毒性争论参数化(0=无毒)

临床现象复现目标: 蜜月期/运动并发症/进行性/L-dopa 毒性量化争论。
运行: python3 parkinson_unified.py
"""
import os
import sys


class ParkinsonUnified:
    """f/c1(机制) × A/B/R(症状) 五变量统一模型。时间单位: 年。"""

    def __init__(self, params=None, intervention=None):
        p = {
            # 表面闭环(机制轨道)
            "f0": 0.05, "c1_0": 1.0,
            "base_misfold": 0.02, "olig_tox": 0.30,
            "c1_repair": 0.05, "mech_repair": 0.0,     # 运动/CoQ10 机制修复
            # 症状轨道(3-ODE)
            "A0": 0.40, "B0": 0.20, "R0": 0.05,   # 已诊断早期起步(≈UPDRS 4.5)
            "k_B0": 0.42, "d_B": 0.55, "B_max": 1.30, "B50": 0.70,
            "k_neuro": 0.12, "A_onset": 0.35,
            "k_ldopa": 0.07, "d_R": 0.05,
            "updrs_scale": 90.0,
            # L-dopa 毒性争论参数(0=无毒 / 0.08=毒性假设)
            "dopa_tox": 0.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.intervention = dict(intervention or {})
        self.iv = {
            "ldopa": self.intervention.get("ldopa", 0.0),
            "ldopa_on": self.intervention.get("ldopa", 0.0) > 0,
        }
        self.f, self.c1 = p["f0"], p["c1_0"]
        self.A, self.B, self.R = p["A0"], p["B0"], p["R0"]
        self.complications = self.R > 0.5

    def _hill(self, B):
        return B * B / (self.p["B50"] ** 2 + B * B)

    def _updrs_shown(self, A):
        """表现 UPDRS(含 L-dopa 症状替代)。"""
        a_eff = A + 0.18 * self.iv["ldopa"]
        return max(0.0, (self.p["A_onset"] - a_eff)) * self.p["updrs_scale"]

    def _updrs_true(self, A):
        """真值 UPDRS(无替代——基础退化的实际严重度)。"""
        return max(0.0, (self.p["A_onset"] - A)) * self.p["updrs_scale"]

    def simulate(self, t_end=20.0, dt=0.02):
        p, iv = self.p, self.iv
        f, c1, A, B, R = self.f, self.c1, self.A, self.B, self.R
        traj = [{"yr": 0.0, "f": f, "c1": round(c1, 3), "A": round(A, 3),
                 "B": round(B, 3), "R": round(R, 3),
                 "updrs_shown": round(self._updrs_shown(A), 1),
                 "updrs_true": round(self._updrs_true(A), 1),
                 "complications": self.complications,
                 "honeymoon_over": False}]
        steps = int(t_end / dt)
        for i in range(steps):
            t = (i + 1) * dt
            # ── 机制轨道: f/c1 正反馈(含 L-dopa 毒性争论参数)——速率×dt ──
            f = min(f + p["base_misfold"] * (1 + 2.0 * (1 - c1)) * f * 0.6 * dt
                    + 0.005 * dt, 1.0)
            f = max(f * (0.98 ** dt), 0.0)   # 自噬/蛋白酶体清除(年 2%)
            c1 = min(max(c1 - (p["olig_tox"] * f + p["dopa_tox"] * iv["ldopa"]) * dt
                     + (p["c1_repair"] * (1 - c1) + p["mech_repair"]) * dt, 0.05), 1.0)
            # ── 症状轨道: B/A/R 3-ODE(c1 焊接: 能量缺陷加速神经元死亡) ──
            dB = p["k_B0"] * (1.0 - B / p["B_max"]) - p["d_B"] * B
            B = max(B + dB * dt, 0.0)
            dA = -p["k_neuro"] * self._hill(B) * A / c1
            A = max(A + dA * dt, 0.0)
            dR = p["k_ldopa"] * iv["ldopa"] * (1 + 0.6 * iv["ldopa"]) - p["d_R"] * R
            R = max(R + dR * dt, 0.0)
            if R > 0.5 and not self.complications:
                self.complications = True
            if (i + 1) % int(1.0 / dt) == 0:
                traj.append({"yr": round(t, 1), "f": round(f, 3),
                             "c1": round(c1, 3), "A": round(A, 3), "B": round(B, 3),
                             "R": round(R, 3),
                             "updrs_shown": round(self._updrs_shown(A), 1),
                             "updrs_true": round(self._updrs_true(A), 1),
                             "complications": self.complications,
                             "honeymoon_over": R > 0.5})
        return traj


def _events(traj):
    """事件时刻提取。"""
    comp_yr = next((r["yr"] for r in traj if r["complications"]), None)
    hone = next((r["yr"] for r in traj if r["honeymoon_over"]), None)
    return comp_yr, hone


def main():
    print("=" * 72)
    print("帕金森统一模型 — 机制轨道(f/c1) × 症状轨道(A/B/R) 合并 20 年")
    print("=" * 72)

    scenes = [
        ("① 无治疗(自然进展)", dict()),
        ("② L-dopa 标准(1.0, 无毒假设)", dict(params={"dopa_tox": 0.0},
                                             intervention={"ldopa": 1.0})),
        ("③ L-dopa 大剂量(1.5, 无毒)", dict(params={"dopa_tox": 0.0},
                                            intervention={"ldopa": 1.5})),
        ("④ L-dopa 标准+毒性假设(0.08)", dict(params={"dopa_tox": 0.08},
                                              intervention={"ldopa": 1.0})),
        ("⑤ L-dopa+机制干预(运动/CoQ10, 无毒)", dict(params={"dopa_tox": 0.0,
                                                             "mech_repair": 0.06},
                                                    intervention={"ldopa": 1.0})),
    ]
    print("\n场景      | 20年终点                     | 事件(并发症/蜜月结束)")
    for label, kw in scenes:
        m = ParkinsonUnified(**kw)
        traj = m.simulate(20.0)
        comp_yr, hone_yr = _events(traj)
        last = traj[-1]
        comp_s = f"{comp_yr:.1f}yr" if comp_yr else "未发生"
        hone_s = f"{hone_yr:.1f}yr" if hone_yr else "未"
        print(f"  {label:<28} 表现UPDRS {last['updrs_shown']:>5.1f} "
              f"(真值 {last['updrs_true']:>5.1f}) c1={last['c1']:.2f} "
              f"| 并发症 {comp_s} / 蜜月结束 {hone_s}")

    print("\n── 轨迹细节(场景② L-dopa 标准, 5 年步长) ──")
    m = ParkinsonUnified(params={"dopa_tox": 0.0},
                         intervention={"ldopa": 1.0})
    traj = m.simulate(20.0)
    for r in traj[::5]:
        print(f"    yr{r['yr']:>5.1f} 表现UPDRS {r['updrs_shown']:>6.1f}  "
              f"真值UPDRS {r['updrs_true']:>6.1f}  R(并发症) {r['R']:.2f}  c1 {r['c1']:.2f}")

    print("\n── 统一模型的三重临床复现 ──")
    print("  ① 蜜月期: L-dopa 起效→表现 UPDRS 骤降(症状替代)")
    print("  ② 运动并发症: R 破 0.5(暴露累积)→疗效减退/异动——剂量×病程")
    print("  ③ 进行性: 表现 UPDRS 随 c1 机制轨道继续上升——症状替代不改退化")
    print("  ④ 毒性量化: 场景②③④对比给出'L-dopa 是否加速退化'的参数化答案")
    print("     (tox=0.08 假设下 c1 额外损伤可测——争论变为可计算命题)")


if __name__ == "__main__":
    main()
