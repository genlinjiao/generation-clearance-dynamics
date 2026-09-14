#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""骨关节炎(OA)软骨机制层 —— 统一机制层骨架第七条件。

生物学骨架(与 bone/nash 同构四要素):
  A 软骨基质合成能力(SOX9/蛋白聚糖, 软骨细胞有限再生)
  B 降解负荷(MMP/ADAMTS 酶活性池, 体重/使用驱动)
  R 滑膜炎信号(滑膜炎→酶↑→软骨崩塌→碎片→滑膜炎: 正环)
  S 关节间隙宽度 JSW (mm, X 线可测, 代数快变量)

相变语义(第六种变体): **结构崩塌**——早期软骨改变(水分/胶原网松动)
可部分恢复; 跨过崩塌阈后降解酶正环主导, 结构进行性丢失(不可逆)。
滞回开关: JSW<2.8(中度狭窄)开启崩塌相 / JSW>3.6 关断。

干预(通路作用点):
  减重10%        → 负荷↓(B 输入↓, OAI 队列)
  股四头肌训练   → A↑ 适度 + R↓
  NSAID          → 对症镇痛: **不改变结构进展**(显式标注)
  GLPG1972       → ADAMTS-5 抑制剂(阴性试验——诚实校准: 结构效应未达)
  玻璃酸钠注射   → 对症

ASR 连接: ag → 滑膜衰老 SASP + 软骨细胞老化 → R↑/A↓。

锚点: OAI 队列(JSW 自然进展 −0.1~−0.3mm/yr)、GLPG1972 Phase II 阴性、
KL 分期(X 线: JSW<3.0 轻/2-3 中/<1.5 重近似)。

CLI: python3 oa_mechanistic.py  (跑四节 demo)
"""
import io as _io  # noqa: F401 (保持与骨架一致的最小依赖)


class OAMechanistic:
    """OA 软骨结构崩塌相变模型。"""

    def __init__(self, params=None, A0=1.0, B0=0.55, R0=0.30,
                 intervention=None, bd_active=None):
        p = {
            # 软骨细胞: 有限再生(comp 弱) + 老化衰退(ag×) + 炎症损伤
            "k_A0": 0.30, "d_A": 0.40, "k_comp": 0.35,
            # 降解酶池: 体重/使用负荷输入(ag 放大) + 清除
            "k_B0": 0.85, "d_B": 0.70, "B_max": 1.30,
            # 滑膜炎信号: 负荷饱和输入(×衰老) + 崩塌相自维持源 + 清除
            "alpha_R": 3.00, "B50": 0.60, "d_R": 2.20, "R50": 1.20,
            "vuln_src": 1.30,
            # 崩塌相炎症对 A 的额外损伤
            "k_inj": 0.45,
            # JSW 代数映射(mm; 两点定标: 健康 B=.35,A=1→4.2;
            #  重度 B=1.15,A=.4→1.2)
            "s_base": 3.24, "s_kB": 2.40, "s_kA": 1.80,
            "s_lo": 0.5, "s_hi": 5.5,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 崩塌滞回开关: S<2.8(中度狭窄)开启 / S>3.6 关断
        # (带内记忆=结构崩塌不可逆的操作化; 关断后 A 仅部分恢复)
        self.S_ON, self.S_OFF = 2.80, 3.60
        self._s_of_cache = self._s_of(A0, B0)
        if bd_active is None:
            bd_active = bool(self._s_of_cache < self.S_ON)
        self.bd_active = bool(bd_active)

    def _hill(self, R):
        R50, h = self.p["R50"], 2.0
        return R * R / (R50 * R50 + R * R) if R50 else 0.0

    def _s_of(self, A, B):
        """JSW 代数映射(mm, X 线快变量)。"""
        p = self.p
        s = p["s_base"] - p["s_kB"] * B + p["s_kA"] * min(A, 1.1)
        return max(p["s_lo"], min(p["s_hi"], s))

    def dynamics(self, t, A, B, S, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 软骨细胞: 有限再生(高 S 时) − 老化衰退 − 崩塌相炎症损伤
        comp = max(0.0, (S - 3.0) / 2.0) if S > 3.0 else 0.0
        kA0_eff = p["k_A0"] * (1.0 + p["k_comp"] * comp) \
            * self.intervention.get("k_A0_mult", 1.0)
        inj = p["k_inj"] * self._hill(R) * (1.6 if self.bd_active else 0.0)
        dA = kA0_eff - p["d_A"] * (1.0 + 0.30 * (ag - 1.0)) * A - inj * A
        # 降解酶池: 负荷输入(×衰老; 减重→k_B0_mult↓) − 清除
        kB0_eff = p["k_B0"] * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0_eff * ag * (1.0 - B / p["B_max"]) \
            - p["d_B"] * self.intervention.get("d_B_mult", 1.0) * B
        # 滑膜炎: 负荷输入 + 崩塌相自维持源(碎片→滑膜炎正环) − 清除
        clearance = p["d_R"] * self.intervention.get("d_R_mult", 1.0)
        src_v = p["vuln_src"] * (R * R / (1.0 + R * R)) * self.bd_active
        dR = p["alpha_R"] * (B / (B + p["B50"])) * ag + src_v - clearance * R
        return dA, dB, dR

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        S = self._s_of(A, B)
        traj = [(0.0, A, B, S, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            if S < self.S_ON:
                self.bd_active = True     # 跨崩塌阈: 降解正环开启
            elif S > self.S_OFF:
                self.bd_active = False    # 回升关断(早期可部分恢复)
            dA, dB, dR = self.dynamics(0, A, B, S, R)
            A = max(min(A + dA * dt, 1.1), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            S = self._s_of(A, B)
            traj.append((round((i + 1) * dt, 2), A, B, S, R))
        return traj

    def attractor(self, t_end=10.0, dt=0.01):
        t, A, B, S, R = self.simulate(t_end, dt)[-1]
        return S, R, A, B


# ============ 三件套 ============
def find_separatrix(B_lo=0.35, B_hi=1.25, n=19, ag=1.0, **kw):
    """负荷扫描 → 结构崩塌跳变(JSW 吸引子两支)。"""
    out = []
    for i in range(n):
        B0 = B_lo + (B_hi - B_lo) * i / (n - 1)
        m = OAMechanistic(B0=B0, **kw)
        m.intervention["ag_mult"] = ag
        S_inf, _, A_inf, _ = m.attractor(t_end=12.0)
        out.append((round(B0, 4), round(S_inf, 3), round(A_inf, 3)))
    return out


def hysteresis():
    """迟滞: 负荷上行跨崩塌阈 → 减重下行被记忆锁死在崩塌相。"""
    up, down = [], []
    b_grid = [0.40 + 0.1 * k for k in range(9)]
    S, act = 4.2, False
    for b in b_grid:
        m = OAMechanistic(A0=max(S, 1.0) / 3.2, B0=b, bd_active=act)
        m.intervention["ag_mult"] = 2.5      # 老年场景
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0   # 钳制 B 外生场景
        S, _, _, _ = m.attractor(t_end=8.0)
        act = m.bd_active
        up.append((round(b, 2), round(S, 3), bool(act)))
    for b in reversed(b_grid):
        m = OAMechanistic(A0=max(S, 1.0) / 3.2, B0=b, bd_active=True)
        m.intervention["ag_mult"] = 2.5
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        S, _, _, _ = m.attractor(t_end=8.0)
        down.append((round(b, 2), round(S, 3), bool(m.bd_active)))
    return up, list(reversed(down))


IVS = {
    "none":      {},
    "减重10%":    {"k_B0_mult": 0.55},                       # 负荷↓ (OAI)
    "股四头肌训练": {"k_A0_mult": 1.30, "d_R_mult": 1.15},     # A↑+R↓
    "NSAID":     {},                                          # 对症: 无结构效应
    "GLPG1972":  {"k_B0_mult": 0.85},                        # 阴性试验(诚实)
    "综合管理":    {"k_B0_mult": 0.60, "k_A0_mult": 1.25,
                    "d_R_mult": 1.20},
}


def intervention_matrix(B0_healthy=0.45, B0_disease=0.85):
    """相位×干预效应矩阵(10yr JSW)。

    NSAID 显式标注"对症镇痛(不改变结构进展)"——相位依赖干预的
    独特实例: 止痛有效≠病程改变。
    """
    rows = []
    for phase, B0, v0 in (("早期相(软骨可塑)", B0_healthy, False),
                          ("崩塌相(结构丢失)", B0_disease, True)):
        base_m = OAMechanistic(B0=B0, R0=1.30 if v0 else 0.30,
                               bd_active=v0)
        base = base_m.attractor()[0]
        row = {"phase": phase, "B0": B0, "baseline_10yr": round(base, 3),
               "bd": base_m.bd_active, "effects": {}}
        for name, iv in IVS.items():
            m = OAMechanistic(B0=B0, R0=1.30 if v0 else 0.30,
                              bd_active=v0, intervention=iv)
            S_inf, _, A_inf, _ = m.attractor()
            row["effects"][name] = {
                "S_inf": round(S_inf, 3),
                "delta": round(S_inf - base, 3),
                "symptomatic_only": name == "NSAID",
            }
        rows.append(row)
    return rows


# ============ ASR 衰老时钟接通(同骨模式) ============
try:
    from bone_mechanistic import ag_from_age
except ImportError:
    def ag_from_age(age, frailty=1.0):
        from naturals_asr import calc_asr
        return (calc_asr(50.0) / calc_asr(age)) * frailty


def aging_trajectory(start_age=40, end_age=90, frailty=1.0,
                     intervention=None):
    """衰老驱动崩塌定量链: 逐年更新 ag, JSW 状态承接。"""
    A, B = 1.0, 0.45
    m0 = OAMechanistic(A0=A, B0=B)
    S = m0._s_of(A, B)
    act = m0.bd_active
    fall_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = OAMechanistic(A0=A, B0=B, bd_active=act, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        S, _, A, B = m.attractor(t_end=1.0)
        act = m.bd_active
        if fall_age is None and act:
            fall_age = age
        out.append((age, round(S, 3), round(B, 3), act))
        age += 1
    return out, fall_age


# ============ 相位依赖建议(接建议链) ============
def phase_advice(xray_jsw_mm, age=None):
    """相位判定 + 干预排序(通路推导建议, 替代指南查表)。

    xray_jsw_mm: X 线关节间隙宽度(mm)。NSAID 显式"对症镇痛
    (不改变结构进展)"——止痛有效≠病程改变。
    """
    ag = ag_from_age(age) if age else 1.0
    p = OAMechanistic().p
    B0 = max(0.10, min(p["B_max"],
                       (p["s_base"] - xray_jsw_mm + p["s_kA"] * 1.0)
                       / p["s_kB"]))
    base_m = OAMechanistic(B0=B0)
    base = base_m.attractor(t_end=10.0)[0]
    measures = []
    for name, iv in IVS.items():
        if name == "none":
            continue
        m = OAMechanistic(B0=B0, intervention=iv)
        S_inf, _, _, _ = m.attractor(t_end=10.0)
        delta = round(S_inf - base, 3)
        if name == "NSAID":
            verdict = "对症镇痛(不改变结构进展)"
        elif abs(delta) < 0.05:
            verdict = "结构效应有限(诚实校准)"
        else:
            verdict = "结构改善"
        measures.append({"name": name, "delta": delta,
                         "S_inf": round(S_inf, 3), "verdict": verdict})
    phase = ("崩塌相(结构丢失, 降解正环主导)" if base_m.bd_active
             else "早期相(软骨可塑)")
    if base_m.bd_active:
        headline = ("已跨结构崩塌阈: NSAID 只镇痛不改病程, "
                    "减重+肌力训练为核心, 终末期评估关节置换(需医生评估)")
    else:
        headline = "软骨可塑期: 减重与肌力训练可防崩塌, NSAID 仅对症"
    return {"phase": phase, "bd_active": bool(base_m.bd_active),
            "baseline_jsw": round(base, 3), "ag": round(ag, 3),
            "measures": measures, "headline": headline,
            "note": "机制层模型推断(相位依赖), 仅供参考, 请遵医嘱"}


# ============ demo ============
def _demo():
    print("== 1) 结构崩塌跳变(负荷扫描, ag=1) ==")
    prev = None
    for B0, S_inf, A_inf in find_separatrix():
        mark = ""
        if prev is not None and abs(S_inf - prev) > 0.5:
            mark = "   <-- 崩塌跳变"
        print(f"  B0={B0:.3f} -> JSW∞={S_inf:.3f} A∞={A_inf:.3f}{mark}")
        prev = S_inf

    print("\n== 2) 迟滞(负荷上行 vs 减重下行, ag=2.5) ==")
    up, down = hysteresis()
    for (b, s_u, au), (_, s_d, ad) in zip(up, down):
        gap = "  <== 迟滞" if abs(s_u - s_d) > 0.05 else ""
        print(f"  B={b}: 上行 JSW={s_u:.3f}(bd={au}) / "
              f"下行 JSW={s_d:.3f}(bd={ad}){gap}")

    print("\n== 3) 相位×干预效应矩阵 (10yr JSW) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] B0={row['B0']} 基线={row['baseline_10yr']}"
              f" bd={row['bd']}")
        for name, e in row["effects"].items():
            sym = " (对症)" if e["symptomatic_only"] else ""
            print(f"    {name:<8} JSW∞={e['S_inf']:.3f}"
                  f" Δ={e['delta']:+.3f}{sym}")

    print("\n== 4) 衰老驱动崩塌定量链 (ag ← ASR, 40→90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.35, "代谢衰弱×1.35")):
        traj, fall = aging_trajectory(frailty=frailty)
        print(f"  [{label}] 崩塌年龄: {fall}")
        for age, s, b, act in traj:
            if age % 10 == 0 or age == 85 or (fall and age == fall):
                mark = " ◀崩塌" if (fall and age == fall) else ""
                print(f"    {age}岁: JSW={s:.2f}mm"
                      f"{' 崩塌相' if act else ''}{mark}")

    print("\n== 5) 相位依赖建议(DXA→JSW) ==")
    for jsw in (3.6, 2.6, 1.4):
        r = phase_advice(jsw)
        print(f"  JSW={jsw}: {r['phase']}")
        print(f"    {r['headline'][:60]}")


if __name__ == "__main__":
    _demo()
