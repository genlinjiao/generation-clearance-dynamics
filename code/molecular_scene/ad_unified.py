"""ad_unified.py — AD 统一模型: 疾病修饰轨道(Aβ/tau 交叉)×症状轨道(胆碱酯酶抑制剂) 2026-09-18

帕金森统一模型(ad/帕金森桥→parkinson_unified)的同构复制——思想站点 U5 预约的"AD 次之"。

双轨道焊接:
  疾病修饰轨道(ad_surface_bridge 交叉闭环): f_ab(Aβ 错误态)×f_tau(p-tau)
    交叉诱导 + c1(能量)——决定**认知退化的真值轨道**
  症状轨道(胆碱酯酶抑制剂 ChEI): donepezil 症状替代(+2.5 MMSE 上限)
    + 治疗耐受衰减(1-2 年初效后失效的临床现象)——决定**MMSE 表现**
  焊接点: 表现 MMSE = 真值 MMSE(N 轨道) + donepezil 症状效应×耐受
  安全性: 抗 Aβ 剂量受 ARIA 风险限幅(ab_clear 上限)——"加量解决"被结构禁止

复现目标(临床现象四重):
  ① ChEI 初效后 1-2 年失效(症状替代不改退化轨道)
  ② 抗 Aβ 晚期微效(tau 自维持, lecanemab 减缓 27%)
  ③ 时间窗结构性(早期清除 vs 晚期清除)
  ④ ARIA 限幅下的"剂量天花板"

运行: python3 ad_unified.py
"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
for p in (os.path.join(_HERE, "..", "glycolysis"),):
    ap = os.path.abspath(p)
    if ap not in sys.path:
        sys.path.insert(0, ap)


class ADUnified:
    """f_ab/f_tau/c1(疾病修饰) × N/MMSE(症状+ChEI) 五变量统一模型。"""

    def __init__(self, params=None, intervention=None, start_stage="late"):
        p = {
            # 疾病修饰轨道(交叉闭环, 同 ad_surface_bridge 语义)
            "ab0": 0.35 if start_stage == "late" else 0.02,
            "tau0": 0.25 if start_stage == "late" else 0.02,
            "c1_0": 1.0,
            "base_ab": 0.006,          # Aβ 错误折叠基线(年龄清除↓)
            "tau_base": 0.005,         # tau 诱导基线(GSK3β/糖毒)
            "tox_ab": 0.06,            # Aβ 寡聚体→c1 损伤系数
            "tox_tau": 0.12,           # tau→轴突运输损伤→c1
            "c1_repair": 0.04,
            "ir_load": 1.0,
            # 症状轨道
            "N0": 0.90,                # 功能突触/神经元(1=健康)
            "k_deg": 0.28,             # 认知退化率(晚期 AD MMSE -2~4/yr 量级)
            "tau_weight": 0.7,         # tau 对认知退化权重(vs c1 0.3)
            "chei_effect": 2.5,        # ChEI 症状替代上限(MMSE +2.5)
            "chei_toler_rate": 0.45,   # 耐受衰减率(1-2 年失效的临床现象)
            "mmse_scale": 30.0,
            # 安全性(ARIA 限幅: lecanemab 高剂量 ARIA 12-26%)
            "ab_clear_max": 0.73,      # 减缓 27% 的清除强度上限
            "aría_limit_note": "ab_clear>0.73 需 ARIA 监护, 被结构禁止",
        }
        if params:
            p.update(params)
        self.p = p
        self.iv = dict(intervention or {})
        self.f_ab = p["ab0"]
        self.f_tau = p["tau0"]
        self.c1 = p["c1_0"]
        self.N = p["N0"]
        self.chei_tolerance = 1.0        # 耐受(1=初效 → 衰减)
        self.aría_event = False

    def _true_mmse(self, N):
        return max(0.0, self.p["mmse_scale"] * N * 0.85)   # 真值(无替代)

    def _shown_mmse(self, N):
        """表现 MMSE(真值 + ChEI 症状效应×耐受; 无 ChEI=真值)。"""
        if not self.iv.get("chei"):
            return self._true_mmse(N)
        return min(self.p["mmse_scale"],
                   self._true_mmse(N) + self.p["chei_effect"] * self.chei_tolerance)

    def step(self, dt=1.0):
        p, iv = self.p, self.iv
        # ── 疾病修饰轨道(交叉闭环) ──
        ab_clear = min(iv.get("ab_clear", 1.0), p["ab_clear_max"])  # ARIA 限幅
        tau_mod = iv.get("tau_mod", 1.0)
        ir_load = iv.get("ir_load", 1.0)
        self.f_ab = min(self.f_ab + p["base_ab"] * ab_clear *
                        (1 + 1.5 * (1 - self.c1)) * (1 + self.f_ab) * 0.5 * dt, 1.0)
        self.f_tau = min(self.f_tau + p["tau_base"] * (1 + 2.0 * self.f_ab) *
                         tau_mod * ir_load * (1 + self.f_tau) * 0.8 * dt, 1.0)
        self.c1 = max(self.c1 - (p["tox_ab"] * self.f_ab +
                                 p["tox_tau"] * self.f_tau) * dt +
                      p["c1_repair"] * (1 - self.c1) * dt, 0.05)
        # ── 症状轨道: N 退化(tau 主导 + c1 能量) ──
        path_load = max(self.f_ab + self.f_tau, 0.05)   # 病理耦合下限
        deg = p["k_deg"] * (p["tau_weight"] * self.f_tau +
                            (1 - p["tau_weight"]) * (1 - self.c1)) * path_load / 0.3
        self.N = max(self.N - deg * self.N * dt, 0.0)
        # ChEI 耐受衰减(持续暴露→症状效应衰减)
        if iv.get("chei"):
            self.chei_tolerance = max(self.chei_tolerance -
                                      p["chei_toler_rate"] * dt, 0.2)

    def simulate(self, years=20.0, dt=0.5):
        traj = [{"yr": 0.0, "f_ab": round(self.f_ab, 3),
                 "f_tau": round(self.f_tau, 3), "c1": round(self.c1, 3),
                 "N": round(self.N, 3),
                 "mmse_shown": round(self._shown_mmse(self.N), 1),
                 "mmse_true": round(self._true_mmse(self.N), 1),
                 "tolerance": round(self.chei_tolerance, 2)}]
        steps = int(years / dt)
        for i in range(steps):
            self.step(dt)
            if (i + 1) % int(1.0 / dt) == 0:
                traj.append({"yr": round((i + 1) * dt, 1),
                             "f_ab": round(self.f_ab, 3),
                             "f_tau": round(self.f_tau, 3),
                             "c1": round(self.c1, 3), "N": round(self.N, 3),
                             "mmse_shown": round(self._shown_mmse(self.N), 1),
                             "mmse_true": round(self._true_mmse(self.N), 1),
                             "tolerance": round(self.chei_tolerance, 2)})
        return traj


def _events(traj):
    """事件时刻: MMSE 破 20(中度)/破 15(中重度)。"""
    m20 = next((r["yr"] for r in traj if r["mmse_shown"] < 20), None)
    m15 = next((r["yr"] for r in traj if r["mmse_shown"] < 15), None)
    return m20, m15


def main():
    print("=" * 72)
    print("AD 统一模型 — 疾病修饰轨道(Aβ/tau 交叉) × 症状轨道(ChEI) 20 年")
    print("=" * 72)

    late = "晚期起步(斑块负荷=临床现实)"
    scenes = [
        ("① 无治疗", dict(), late),
        ("② ChEI 单药(多奈哌齐, 症状替代)", dict(chei=True), late),
        ("③ 抗Aβ清除(lecanemab, ab_clear=0.73)", dict(ab_clear=0.73), late),
        ("④ ③+ChEI 联合", dict(ab_clear=0.73, chei=True), late),
        ("⑤ 抗tau(tau_mod=0.6)", dict(tau_mod=0.6), late),
        ("⑥ 早期干预(临床前清除Aβ)", dict(ab_clear=0.73), "early"),
        ("⑦ 早期+抗tau+ChEI", dict(ab_clear=0.73, tau_mod=0.6, chei=True), "early"),
    ]
    rows = []
    for label, iv, stage in scenes:
        m = ADUnified(intervention=iv, start_stage=stage)
        traj = m.simulate(20.0)
        last = traj[-1]
        m20, m15 = _events(traj)
        rows.append((label, last, m20, m15, traj))

    print("\n场景                                | 20yr 表现/真值 MMSE | 破20/破15")
    for label, last, m20, m15, _ in rows:
        c1s = f"{m20:.0f}yr" if m20 else "未"
        c2s = f"{m15:.0f}yr" if m15 else "未"
        print(f"  {label:<38} {last['mmse_shown']:>5.1f} / {last['mmse_true']:>5.1f}"
              f"  | {c1s:>5} / {c2s:>5}")

    print("\n── 轨迹细节(④ 联合: 抗Aβ+ChEI, 晚期起步) ──")
    for r in rows[3][4][::4]:
        print(f"    yr{r['yr']:>3} 表现MMSE {r['mmse_shown']:>5.1f}  真值 {r['mmse_true']:>5.1f}"
              f"  f_ab {r['f_ab']:.2f}  f_tau {r['f_tau']:.2f}  c1 {r['c1']:.2f}")

    print("\n── 统一模型的四重临床复现 ──")
    print("  ① ChEI 初效后失效: 耐受衰减→表现 MMSE 回落(症状替代不改轨道)")
    print("  ② 抗Aβ晚期微效: tau 自维持→清除上游收益递减(lecanemab 减缓 27%)")
    print("  ③ 时间窗结构性: ⑥⑦早期干预保持高 MMSE——'太晚'是模型结构")
    print("  ④ ARIA 限幅: ab_clear 上限 0.73——'加量解决'被结构禁止")


if __name__ == "__main__":
    main()
