#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""糖尿病机制层模型 — β 细胞去分化衰竭点 + 衰老时钟接通(模式泛化验证)。

目的: "衰老→相变"模式在第二个慢病条件上的泛化验证(第一个=骨质疏松
bone_mechanistic)。同构四要素: 4 状态 ODE(A/B/S/R) + 滞回相位开关 +
相位×干预矩阵 + ASR 衰老时钟接通。

生物学骨架(简化自 T2D β 细胞去分化认知, Weir/Caccinaro 2012+):
  状态: A β细胞功能(1.0=峰值) / B 代谢负荷(IR×糖脂毒性) / S HbA1c(%) /
        R 糖毒性信号(glucolipotoxicity, 归一)
  - 代偿期: 负荷↑ → β 细胞高分泌+增生(血糖维持) —— A 产出随 S↑ 代偿
  - 衰竭相变: 长期糖毒性 → β 细胞去分化(失去 identity, 功能塌陷)。
    去分化是迟滞的物理载体: 负荷回落时功能不自动恢复(DiRECT: 新诊
    减重 46% 缓解; 病程>6 年缓解率骤降)。
  - 滞回开关 dediff_active: S>7.0(失代偿)开启去分化通道; S<6.0 关断
    (缓解定义 HbA1c<6.5 取严) —— 关断需要 A 尚存(早期)或强干预。
  - 衰老连接: ag(SASP/衰老标度, 共享 bone_mechanistic 的 ASR 时钟)
    驱动 B(脂肪 SASP→IR)与去分化阈(β 细胞自噬↓)。

干预机制映射(从通路作用点推导):
  强化生活方式(减重) 负荷 B↓ (DiRECT 语义: 早期→缓解; 晚期→A 已失, 不缓解)
  二甲双胍   肝糖输出↓ → S 生成×0.87 (UKPDS HbA1c −1.1%)
  GLP-1     负荷↓+S↓ (B×0.8, UKPDS 量级 −1.0~1.5%)
  胰岛素    S 直效×0.80 (外源替代)

临床锚点: DiRECT 2018(46% 缓解, 病程依赖) / UKPDS(二甲双胍−1.1%,
β 功能年衰退 2-4%) / ADA(HbA1c 5.4 正常 / 6.5 诊断 / 8.5 未治典型)。
"""
import bone_mechanistic as _bone            # 共享 ASR 衰老时钟(跨条件同源)
from bone_mechanistic import ag_from_age    # 衰老标度: 同一时钟驱动多器官


class DiabetesMechanistic:
    """β 细胞去分化衰竭模型。时间单位: 年(HbA1c/β 功能慢变量)。"""

    def __init__(self, params=None, A0=1.0, B0=0.4, S0=None, R0=0.3,
                 intervention=None, dediff_active=None, a_cap=1.1):
        p = {
            # β 细胞: 复制维持 + 高血糖代偿; A 钳 [0, 1.1](β 质量上限)
            "k_A0": 0.55, "d_A": 0.55, "k_comp": 0.80, "S_set": 5.4,
            # 代谢负荷: IR 驱动产出(ag 放大) + 清除
            "k_B0": 0.90, "d_B": 0.70, "B_max": 1.30,
            # 糖毒性信号: 负荷饱和输入 + 清除
            "alpha_R": 2.20, "B50": 0.60, "d_R": 6.0,
            # 去分化: 糖毒性 Hill → A 单向失能(相位开关开启时)
            "k_dediff": 1.10, "R_h": 2.0, "R50": 0.60,
            # HbA1c 代数映射(临床 3-6 月达稳态=快变量):
            # S = 7.94 + 3.25·B − 4·min(A,1.1)  [健康 B=.45,A=1→5.40;
            #  未治 T2D B=.85,A=.55→8.50; clamp 4.0..14.0]
            "s_base": 7.94, "s_kB": 3.25, "s_kA": 4.0, "s_lo": 4.0, "s_hi": 14.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        # β 质量上限: 长病程去分化后部分细胞凋亡丢失(不可逆)——
        # a_cap 缩水 = 缓解窗口关闭的物理载体(DiRECT 病程依赖语义)
        self.a_cap = a_cap
        self.intervention = dict(intervention or {})
        self.S0 = S0 if S0 is not None else self._s_of(A0, B0)
        # 去分化滞回开关: S>6.8(失代偿, 诊断线 6.5 上方)开启;
        # S<6.0(缓解定义 6.5 取严)关断——关断需 A 尚存(缓解窗口语义)
        self.S_ON, self.S_OFF = 6.8, 6.0
        if dediff_active is None:
            dediff_active = bool(self.S0 > self.S_ON)
        self.dediff_active = bool(dediff_active)

    def _s_of(self, A, B):
        """HbA1c 代数映射(快变量)。直效药物经 s_offset 进入。"""
        p = self.p
        s = (p["s_base"] + p["s_kB"] * B
             - p["s_kA"] * min(A, self.a_cap)
             + self.intervention.get("s_offset", 0.0))
        return max(p["s_lo"], min(p["s_hi"], s))

    def _hill(self, R):
        p = self.p
        return (R * R) ** (p["R_h"] / 2.0) / (p["R50"] ** p["R_h"] + (R * R) ** (p["R_h"] / 2.0))

    def dynamics(self, t, A, B, S, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # β 细胞: 复制维持 × 高血糖代偿 − 自然衰退 − 糖毒性去分化(相位门控)
        comp = 1.0 + p["k_comp"] * max(0.0, (S - p["S_set"]) / p["S_set"])
        dediff = p["k_dediff"] * self._hill(R) * self.intervention.get("dediff_mult", 1.0)
        dA = p["k_A0"] * comp - p["d_A"] * A - dediff * A * self.dediff_active
        # 代谢负荷: IR 驱动产出(×衰老; 减重/GLP-1 → k_B0_mult 降产出) + 清除
        kB0_eff = p["k_B0"] * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0_eff * ag * (1.0 - B / p["B_max"]) \
             - p["d_B"] * self.intervention.get("d_B_mult", 1.0) * B
        # 糖毒性信号: 负荷饱和输入 ×(高血糖自增强: 失代偿→毒性↑→去分化↑)
        # − 清除。此正环闭合后 A 塌→S 更高→R 更高(衰竭吸引子)
        gluco = 1.0 + 0.8 * max(0.0, S - 6.0) / 0.6
        dR = p["alpha_R"] * (B / (B + p["B50"])) * gluco * ag - p["d_R"] * R
        # HbA1c 为代数快变量(S = _s_of(A,B)), 不进 ODE
        return dA, dB, dR

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        S = self._s_of(A, B)
        traj = [(0.0, A, B, S, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            if S > self.S_ON:
                self.dediff_active = True     # 失代偿: 去分化通道开启
            elif S < self.S_OFF:
                self.dediff_active = False    # 缓解阈: 关断(A 尚存才可能)
            dA, dB, dR = self.dynamics(0, A, B, S, R)
            A = max(min(A + dA * dt, self.a_cap), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            S = self._s_of(A, B)
            traj.append((round((i + 1) * dt, 2), A, B, S, R))
        return traj

    def attractor(self, t_end=20.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, S, R = tr[-1]
        return S, R, A, B


# 负荷水平(B0)扫描 → 衰竭点(β 功能代偿不足处 S 跨 6.8, 同构 bone)
def find_separatrix(B_lo=0.30, B_hi=1.25, n=20, **kw):
    out = []
    for i in range(n):
        B0 = B_lo + (B_hi - B_lo) * i / (n - 1)
        m = DiabetesMechanistic(B0=B0, **kw)
        S_inf, R_inf, A_inf, B_inf = m.attractor()
        out.append((round(B0, 4), round(S_inf, 4), round(A_inf, 4)))
    return out


def hysteresis():
    """迟滞环: 负荷(B)上行失代偿 → 缓解下行被去分化记忆锁死在衰竭支。"""
    path_up, path_down = [], []
    b_grid = [0.35 + 0.1 * k for k in range(9)]
    S, act = 5.6, False
    for b in b_grid:                          # 负荷上行(代偿轨迹)
        m = DiabetesMechanistic(A0=1.0, B0=b, S0=S, dediff_active=act)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0    # 钳制 B: 外生负荷场景
        S, _, _, _ = m.attractor(t_end=15.0)
        path_up.append((round(b, 2), round(S, 3), bool(m.dediff_active)))
    for b in reversed(b_grid):                # 负荷缓解(去分化记忆: 不恢复)
        m = DiabetesMechanistic(A0=0.35, B0=b, S0=max(S, 6.5),
                                dediff_active=True)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        S, _, _, _ = m.attractor(t_end=15.0)
        path_down.append((round(b, 2), round(S, 3), bool(m.dediff_active)))
    return path_up, list(reversed(path_down))


def intervention_matrix(A0_healthy=1.0, A0_exhausted=0.35):
    """相位×干预效应矩阵: 代偿期 vs 衰竭期的 10 年 HbA1c 终态。

    核心验证(DiRECT 语义): 生活方式减重在代偿期→缓解(S<6.5);
    衰竭期(A0=0.35, β 已去分化)→同为减重不缓解(病程不可逆的模型化)。
    """
    IVS = {
        "none":       {},
        "lifestyle":  {"k_B0_mult": 0.45},             # 强化减重(负荷−55%, DiRECT)
        "metformin":  {"s_offset": -1.1},              # 二甲双胍(HbA1c −1.1%, UKPDS)
        "glp1":       {"k_B0_mult": 0.75, "s_offset": -0.9},   # GLP-1
        "insulin":    {"s_offset": -1.8},              # 胰岛素外源替代
    }
    rows = []
    for phase, A0, B0 in (("代偿期(β 功能存)", A0_healthy, 0.75),
                          ("衰竭期(β 去分化)", A0_exhausted, 0.95)):
        base_m = DiabetesMechanistic(A0=A0, B0=B0)
        base = base_m.attractor()[0]
        row = {"phase": phase, "A0": A0, "B0": B0,
               "baseline_10yr": round(base, 3),
               "dediff": base_m.dediff_active, "effects": {}}
        a_cap = 1.1 if A0 == A0_healthy else 0.62   # 长病程 β 质量丢失
        for name, iv in IVS.items():
            m = DiabetesMechanistic(A0=A0, B0=B0, intervention=iv, a_cap=a_cap)
            S_inf, R_inf, A_inf, B_inf = m.attractor()
            row["effects"][name] = {
                "S_inf": round(S_inf, 3),
                "delta_vs_base": round(S_inf - base, 3),
                "remission": bool(S_inf < 6.5),        # 缓解定义(HbA1c<6.5)
                "A_inf": round(A_inf, 3),
            }
        rows.append(row)
    return rows


def phase_advice(hba1c_pct, duration_years=None):
    """相位判定 + 机制层干预排序(DiRECT 病程依赖的通路推导建议)。

    hba1c_pct: HbA1c 测量值(%)。duration_years 病程未知时给双情景
    (β 质量存 a_cap=1.1 / 长病程丢失 a_cap=0.62)——缓解窗口是否关闭
    取决于病程, 模型不虚构单一答案。
    返回 {phase, scenarios: [{scenario, baseline, measures: [...],
    headline}], note}。verdict 分类: 缓解(S<6.5 不用药)/控制(S<7.0)/
    未达标。诚实性: 相位与病程为模型推断情景, 仅供参考请遵医嘱。
    """
    IVS = {
        "强化减重(生活方式)": {"k_B0_mult": 0.45},
        "二甲双胍":           {"s_offset": -1.1},
        "GLP-1":              {"k_B0_mult": 0.75, "s_offset": -0.9},
        "胰岛素":             {"s_offset": -1.8},
    }

    def _run(A0, a_cap, B_from_hba1c):
        # 由 HbA1c 反解负荷初值: B = (S − s_base + s_kA·min(A,cap))/s_kB
        p = DiabetesMechanistic().p
        B0 = max(0.10, min(p["B_max"],
                (hba1c_pct - p["s_base"] + p["s_kA"] * min(A0, a_cap))
                / p["s_kB"]))
        base_m = DiabetesMechanistic(A0=A0, B0=B0, a_cap=a_cap)
        base = base_m.attractor()[0]
        base_dd = base_m.dediff_active
        measures = []
        for name, iv in IVS.items():
            m = DiabetesMechanistic(A0=A0, B0=B0, a_cap=a_cap, intervention=iv)
            S_inf, _, A_inf, _ = m.attractor()
            drug = name != "强化减重(生活方式)"
            if S_inf < 6.5:
                verdict = ("缓解(生活方式, 不用药)" if not drug
                           else "控制达标(用药维持)")
            elif S_inf < 7.0:
                verdict = "控制达标(需持续干预)"
            else:
                verdict = "未达标(该手段不足以控制)"
            measures.append({"name": name, "S_inf": round(S_inf, 3),
                             "delta": round(S_inf - base, 3),
                             "A_inf": round(A_inf, 3), "verdict": verdict})
        return {"A0": A0, "a_cap": a_cap, "B0": round(B0, 3),
                "baseline": round(base, 3), "dediff": bool(base_dd),
                "measures": measures}

    if duration_years is not None:
        a_cap = 1.1 if duration_years < 5 else 0.62
        scen = [_run(1.0 if duration_years < 5 else 0.62, a_cap,
                     duration_years)]
        label = f"病程≈{duration_years:.0f}年"
        return {"phase": f"病程{label}情景", "scenarios": scen,
                "note": "机制层模型推断(病程依赖), 仅供参考, 请遵医嘱"}
    scen = [
        dict(_run(1.0, 1.1, hba1c_pct), scenario="新诊/短病程(β 质量存)"),
        dict(_run(0.62, 0.62, hba1c_pct), scenario="长病程(β 质量丢失)"),
    ]
    return {"phase": "双病程情景", "scenarios": scen,
            "note": ("缓解窗口是否关闭取决于病程(模型双情景), "
                     "仅供参考, 请遵医嘱")}


def aging_trajectory(start_age=40, end_age=90, frailty=1.0, intervention=None):
    """衰老驱动衰竭定量链: ag(SASP→IR↑+β 自噬↓) 逐年更新, 状态承接。

    与 bone_mechanistic.aging_trajectory 同构——同一 ASR 时钟、不同器官。
    返回 [(age, HbA1c, dediff_active), ...] 与衰竭年龄(None=未衰竭)。
    """
    A, B, S, act = 1.0, 0.45, 5.5, False
    fall_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = DiabetesMechanistic(A0=A, B0=B, S0=S, dediff_active=act,
                                intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        S, _, _, _ = m.attractor(t_end=1.0)
        A = m.attractor(t_end=1.0)[2]
        B = m.attractor(t_end=1.0)[3]
        act = m.dediff_active
        if fall_age is None and act:
            fall_age = age
        out.append((age, round(S, 3), act))
        age += 1
    return out, fall_age


def _demo():
    print("== 1) β 细胞衰竭点(代谢负荷扫描) ==")
    prev = None
    for B0, S_inf, A_inf in find_separatrix():
        mark = ""
        if prev is not None and abs(S_inf - prev) > 0.5:
            mark = "   <-- 衰竭点"
        print(f"  B0={B0:.3f} -> S∞={S_inf:.3f} A∞={A_inf:.3f}{mark}")
        prev = S_inf

    print("\n== 2) 迟滞(负荷上行 vs 缓解下行) ==")
    up, down = hysteresis()
    for (b, s_up, au), (_, s_dn, ad) in zip(up, down):
        gap = "  <== 迟滞" if abs(s_up - s_dn) > 0.3 else ""
        print(f"  B={b:.2f}: 上行 S={s_up:.3f}(dd={au}) / 下行 S={s_dn:.3f}(dd={ad}){gap}")

    print("\n== 3) 相位×干预效应矩阵 (10yr HbA1c) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] A0={row['A0']} B0={row['B0']}"
              f" 基线={row['baseline_10yr']} dd={row['dediff']}")
        for name, e in row["effects"].items():
            rem = " ★缓解" if e["remission"] else ""
            print(f"    {name:<10} S∞={e['S_inf']:.3f} Δ={e['delta_vs_base']:+.3f}{rem}"
                  f"  A∞={e['A_inf']:.3f}")

    print("\n== 4) 衰老驱动衰竭定量链 (ag ← ASR 时钟, 40→90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.35, "代谢衰弱×1.35")):
        traj, fall = aging_trajectory(40, 90, frailty=frailty)
        print(f"  [{label}] 衰竭年龄: {fall}")
        for age, s, act in traj:
            if age % 10 == 0 or age == 85 or (fall and age == fall):
                mark = " ◀衰竭" if (fall and age == fall) else ""
                print(f"    {age}岁: HbA1c={s:.2f}{' 去分化' if act else ''}{mark}")
    print("  (同构验证: 同一 ASR 时钟驱动骨骼/β 细胞两器官的相变)")


if __name__ == "__main__":
    _demo()
