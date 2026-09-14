#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""动脉粥样硬化易损斑块机制层 — 稳定/易损相变 + 衰老时钟接通(第三条件泛化)。

模式同构验证的第三个条件(bone→diabetes→plaque), 四要素不变:
4 状态 ODE(A/B/S 代数/R) + 滞回相位开关 + 相位×干预矩阵 + ASR 时钟。

生物学骨架(虚拟活检式极简):
  状态: A 内皮修复/纤维帽维持(VSMC+胶原) / B 斑块负荷(LDL 蓄积+脂核) /
        R 炎症信号(IL-6/MMP 活性, 归一; CRP 外周读出) / S 颈动脉 IMT(mm)
  - 相变(核心临床语义): **稳定斑块相 ↔ 易损斑块相**。MMP/炎症降解纤维帽
    + 巨噬池自维持 → 易损相; IMT 厚度相同而构成不同 —— **影像测不出
    易损性**(临床痛点), 模型从炎症驱动推断相位。
  - 炎症正环: 斑块炎症招募单核细胞 → 更多炎症(自维持=易损相记忆)。
  - 衰老连接: ag(SASP/免疫衰老) → R 输入↑ + 修复 A↓(同骨/β 细胞)。

干预机制映射:
  高强度他汀    LDL↓ → B 产出×0.5 + 部分抗炎(R 清除×1.3)   [ASTEROID 退缩]
  联合降脂      B 产出×0.3 (依折麦布/PCSK9 叠加)
  低剂量抗炎    R 清除×2.2 (秋水仙碱 LoDoCo2 / IL-1β CANTOS——直击炎症轴)
  运动/戒烟     A 产出×1.4 + R 清除×1.3 (内皮功能)

可检验预测(相位依赖): 易损相中单降脂不足以回落炎症相位(炎症池自维持),
需抗炎直击——CANTOS 实证: IL-1β 抗体在 LDL 无变化下事件率降 15%。
临床锚点: RAPID meta(IMT 速率) / ASTEROID / LoDoCo2 / CANTOS。
"""
import bone_mechanistic as _bone
from bone_mechanistic import ag_from_age, calc_asr   # 共享 ASR 衰老时钟


class PlaqueMechanistic:
    """稳定/易损斑块相变模型。时间单位: 年(IMT 慢变量)。"""

    def __init__(self, params=None, A0=1.0, B0=0.35, R0=0.30,
                 intervention=None, vuln_active=None):
        p = {
            # 内皮修复/纤维帽维持: 基线 + 炎症损伤(R 驱动 VSMC 凋亡)
            "k_A0": 0.55, "d_A": 0.55, "k_inj": 0.85,
            # 斑块负荷: LDL 渗透蓄积(ag 放大) + HDL 外流清除
            "k_B0": 0.90, "d_B": 0.70, "B_max": 1.30,
            # 炎症信号: 斑块驻留输入(×衰老) + 清除(抗炎直击加成)
            "alpha_R": 3.50, "B50": 0.60, "d_R": 2.20, "k_anti": 12.0,
            "vuln_src": 1.60,
            # IMT 代数映射(mm; 定标: 健康 B=.35,A=1→0.56; 高危 B=.85,A=.5→1.06)
            "s_base": 0.52, "s_kB": 0.62, "s_kA": 0.06, "s_lo": 0.42, "s_hi": 2.5,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 易损滞回开关: R>1.2(炎症池自维持)开启; R<0.8 关断
        # (带内记忆=易损相不因 LDL 短暂回落而消退)
        self.R_ON, self.R_OFF = 1.20, 0.70
        if vuln_active is None:
            vuln_active = bool(R0 > self.R_ON)
        self.vuln_active = bool(vuln_active)

    def _s_of(self, A, B):
        """IMT 代数映射(mm, 快变量): 负荷增厚 / 修复约束。"""
        p = self.p
        s = (p["s_base"] + p["s_kB"] * B - p["s_kA"] * min(A, 1.1))
        return max(p["s_lo"], min(p["s_hi"], s))

    def dynamics(self, t, A, B, R, S):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 修复: 基线 − 炎症损伤(R 驱动); 运动 → 产出增
        dA = (p["k_A0"] * self.intervention.get("repair_mult", 1.0)
              - p["d_A"] * A - p["k_inj"] * R * 0.10 * A)
        # 斑块负荷: LDL 渗透(×衰老; 他汀/联合 → 产出降) − 外流清除
        kB0 = p["k_B0"] * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * ag * (1.0 - B / p["B_max"]) \
             - p["d_B"] * self.intervention.get("d_B_mult", 1.0) * B
        # 炎症: 斑块驻留输入(×衰老) + 易损相自维持源(巨噬池 S 型自催化,
        # 经典双稳态开关) − 清除(抗炎直击加成)。自维持源=vuln 相记忆。
        src_v = p["vuln_src"] * (R * R / (1.0 + R * R)) * self.vuln_active
        clearance = p["d_R"] + p["k_anti"] * self.intervention.get("anti_mult", 0.0) \
                    + 2.0 * self.intervention.get("life_clear_mult", 0.0)
        dR = p["alpha_R"] * (B / (B + p["B50"])) * ag + src_v - clearance * R
        return dA, dB, dR

    def _s_now(self, A, B):
        return self._s_of(A, B)

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        S = self._s_now(A, B)
        traj = [(0.0, A, B, S, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            if R > self.R_ON:
                self.vuln_active = True     # 炎症跨阈: 易损相开启
            elif R < self.R_OFF:
                self.vuln_active = False    # 抗炎回落: 稳定相恢复
            dA, dB, dR = self.dynamics(0, A, B, R, S)
            A = max(min(A + dA * dt, 1.1), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            S = self._s_now(A, B)
            traj.append((round((i + 1) * dt, 2), A, B, S, R))
        return traj

    def attractor(self, t_end=15.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, S, R = tr[-1]
        return S, R, A, B


def crp_of(R):
    """hsCRP (mg/L) 外周读出: R 0→~0.5, R 1→~2, R 2→~7 (CANTOS 量级)。"""
    return round(0.5 + 3.0 * max(R, 0.0), 2)


# 负荷水平扫描 → 易损跳变(同构 bone/diabetes)
def find_separatrix(B_lo=0.30, B_hi=1.25, n=20, ag=3.72, **kw):
    out = []
    for i in range(n):
        B0 = B_lo + (B_hi - B_lo) * i / (n - 1)
        m = PlaqueMechanistic(B0=B0, R0=0.30, **kw)
        m.intervention["ag_mult"] = ag   # 老年 SASP 场景(跳变在此轴)
        S_inf, R_inf, A_inf, B_inf = m.attractor()
        out.append((round(B0, 4), round(R_inf, 3), round(B_inf, 4)))
    return out


def hysteresis():
    """迟滞环: 负荷上行炎症跨 R_ON → 缓解下行被易损记忆锁死。"""
    up, down = [], []
    b_grid = [0.35 + 0.1 * k for k in range(9)]
    R, act = 0.30, False
    for b in b_grid:                          # 负荷上行
        m = PlaqueMechanistic(B0=b, R0=R, vuln_active=act)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0    # 钳制 B 外生场景
        R, _, _, _ = m.attractor(t_end=8.0)
        act = m.vuln_active
        up.append((round(b, 2), round(R, 3), bool(act)))
    for b in reversed(b_grid):                # 缓解下行(易损记忆)
        m = PlaqueMechanistic(B0=b, R0=R, vuln_active=True)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        R, _, _, _ = m.attractor(t_end=8.0)
        down.append((round(b, 2), round(R, 3), bool(m.vuln_active)))
    return up, list(reversed(down))


def intervention_matrix(B0_stable=0.55, B0_vuln=0.95):
    """相位×干预效应矩阵(15 年 IMT 终态 + 炎症相位)。

    核心验证(相位依赖): 易损相中降脂(B↓)不回落炎症相位——需抗炎直击
    (CANTOS 语义); 稳定相他汀为退缩/预防。
    """
    IVS = {
        "none":       {},
        "他汀":        {"k_B0_mult": 0.50, "anti_mult": 0.04},
        "联合降脂":     {"k_B0_mult": 0.30, "anti_mult": 0.06},
        "抗炎(秋水仙碱)": {"anti_mult": 0.32},
        "运动戒烟":     {"repair_mult": 1.4, "life_clear_mult": 0.65},
    }
    rows = []
    for phase, B0, R0, v0 in (("稳定斑块相", B0_stable, 0.30, False),
                              ("易损斑块相", B0_vuln, 1.50, True)):
        base_m = PlaqueMechanistic(B0=B0, R0=R0, vuln_active=v0)
        base = base_m.attractor()[0]
        row = {"phase": phase, "B0": B0, "baseline": round(base, 4),
               "vuln": base_m.vuln_active, "effects": {}}
        for name, iv in IVS.items():
            m = PlaqueMechanistic(B0=B0, R0=R0, vuln_active=v0,
                                  intervention=iv)
            S_inf, R_inf, A_inf, B_inf = m.attractor()
            row["effects"][name] = {
                "IMT_inf": round(S_inf, 4),
                "delta": round(S_inf - base, 4),
                "still_vuln": bool(m.vuln_active),      # 相位是否仍易损
                "R_inf": round(R_inf, 3),
                "crp": crp_of(R_inf),
            }
        rows.append(row)
    return rows


def phase_advice(imt_mm, age=None, crp=None):
    """相位判定 + 干预排序(机制层建议, 替代 IMT 查表)。

    crp 可选(hsCRP mg/L): **IMT 厚度不含易损性信息**——易损相由炎症
    信号 R 判定, CRP 是其外周读出。无 crp 时相位如实"未定"并建议加测
    (机制层直接产出下一步检查建议)。
    """
    ag = ag_from_age(age) if age else 1.0
    # 由 IMT 反解负荷初值: B = (S − s_base + s_kA·min(A,1.1))/s_kB
    p = PlaqueMechanistic().p
    B0 = max(0.10, min(p["B_max"], (imt_mm - p["s_base"] + p["s_kA"] * 1.0) / p["s_kB"]))
    if crp is not None:
        r0 = 0.30 + max(0.0, float(crp) - 1.0) * 0.9   # CRP→炎症信号读出
        v0 = bool(r0 > 1.20)                            # 超 R_ON 即易损起步
    else:
        r0, v0 = 0.30, False
    base_m = PlaqueMechanistic(B0=B0, R0=r0, vuln_active=v0)
    base_m.intervention["ag_mult"] = ag
    base = base_m.attractor()[0]
    base_dd = base_m.vuln_active
    IVS = {
        "高强度他汀":     {"k_B0_mult": 0.50, "anti_mult": 0.04},
        "联合降脂":       {"k_B0_mult": 0.30, "anti_mult": 0.06},
        "抗炎(秋水仙碱)":  {"anti_mult": 0.32},
        "运动戒烟":       {"repair_mult": 1.4, "life_clear_mult": 0.65},
    }
    measures = []
    for name, iv in IVS.items():
        m = PlaqueMechanistic(B0=B0, intervention=dict(iv, ag_mult=ag))
        S_inf, R_inf, _, _ = m.attractor()
        if base_dd:
            verdict = ("炎症回落+稳定相恢复(直击炎症轴)" if not m.vuln_active
                       else "负荷改善但炎症相位未退(建议联合抗炎)")
        else:
            verdict = "预防性获益(退缩/防易损化)" if S_inf < base else "中性"
        measures.append({"name": name, "IMT_inf": round(S_inf, 4),
                         "delta": round(S_inf - base, 4),
                         "still_vuln": bool(m.vuln_active),
                         "crp": crp_of(R_inf), "verdict": verdict})
    if crp is None:
        headline = ("IMT 厚度不含易损性信息: 建议加测 hsCRP 以判定"
                    "炎症相位(机制层需要炎症读出)")
        phase = "相位未定(缺炎症读出)"
    elif base_dd:
        headline = ("模型推断: 易损炎症相位(IMT 厚度外另有构成风险, 影像不显)——"
                    "单降脂不足以退炎, 建议降脂+抗炎联合(需医生评估)")
        phase = "易损斑块相(炎症主导)"
    else:
        headline = "稳定斑块相位: 降脂退缩与预防为主"
        phase = "稳定斑块相"
    return {"phase": phase,
            "B0": round(B0, 3), "baseline_imt": round(base, 4),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(相位依赖), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=90, frailty=1.0):
    """衰老驱动易损化定量链: ag ← ASR, 逐年承接(同 bone/diabetes)。"""
    A, B, R, act = 1.0, 0.35, 0.30, False
    fall_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = PlaqueMechanistic(A0=A, B0=B, R0=R, vuln_active=act)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        S, R, A, B = m.attractor(t_end=1.0)
        act = m.vuln_active
        if fall_age is None and act:
            fall_age = age
        out.append((age, round(S, 4), round(crp_of(R), 2), act))
        age += 1
    return out, fall_age


def _demo():
    print("== 1) 易损跳变(衰老标度 ag 扫描, B0=0.55) ==")
    for ag in (1.0, 1.5, 2.0, 2.5, 3.0, 3.72):
        m = PlaqueMechanistic(B0=0.55, R0=0.30)
        m.intervention["ag_mult"] = ag
        S, R, A, B = m.attractor()
        print(f"  ag={ag:.2f} -> R∞={R:.3f} IMT∞={S:.3f}"
              f"{'   <-- 跨 R_ON 易损化' if (R > 1.2) != (m.R_ON and ag == 1.0 and False) else ''}"
              f"{'  [易损]' if m.vuln_active else ''}")

    print("\n== 2) 迟滞(负荷上行 vs 缓解下行) ==")
    up, down = hysteresis()
    for (b, r_up, au), (_, r_dn, ad) in zip(up, down):
        gap = "  <== 迟滞" if abs(r_up - r_dn) > 0.3 else ""
        print(f"  B={b:.2f}: 上行 R={r_up:.3f}(v={au}) / 下行 R={r_dn:.3f}(v={ad}){gap}")

    print("\n== 3) 相位×干预效应矩阵 (15yr IMT) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] B0={row['B0']} 基线IMT={row['baseline']} 易损={row['vuln']}")
        for name, e in row["effects"].items():
            vul = " 仍易损" if e["still_vuln"] else " 稳定"
            print(f"    {name:<10} IMT∞={e['IMT_inf']:.4f} Δ={e['delta']:+.4f}{vul}"
                  f"  CRP={e['crp']}")

    print("\n== 4) 衰老驱动易损化定量链 (ag ← ASR, 40→90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.35, "代谢衰弱×1.35")):
        traj, fall = aging_trajectory(40, 90, frailty=frailty)
        print(f"  [{label}] 易损化年龄: {fall}")
        for age, s, crp, act in traj:
            if age % 10 == 0 or (fall and age == fall):
                mark = " ◀易损化" if (fall and age == fall) else ""
                print(f"    {age}岁: IMT={s:.3f} CRP={crp}{' 易损' if act else ''}{mark}")
    print("  (同构验证: 同一 ASR 时钟驱动骨/β 细胞/斑块三器官相变)")


if __name__ == "__main__":
    _demo()
