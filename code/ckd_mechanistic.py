#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CKD 肾单位学说机制层 — 超滤正环加速下滑 + 衰老时钟接通(第四条件泛化)。

模式同构第四条件(bone→diabetes→plaque→ckd), 四要素不变:
3 状态 ODE(A/B/R) + S 代数快变量 + 滞回相位开关 + 相位×干预矩阵 + ASR 时钟。

生物学骨架(Brenner 健存肾单位学说):
  状态: A 健存肾单位功能(归一, ×100=eGFR) / B 硬化驱动负荷(血压/代谢) /
        R 超滤损伤信号(肾小球内压+蛋白尿, 归一; ACR/UACR 外周读出)
  - **稀缺放大损伤正环(CKD 特有)**: 肾单位越少 → 单个肾单位超滤压↑ →
    硬化加速 → 肾单位更少。R 输入含 (1/A) 因子 —— 与 bone(RANKL 池)/
    diabetes(糖毒性)不同, CKD 正环源于"稀缺"本身。
  - 衰竭滞回: eGFR<30(G4) 开启硬化加速通道(fail_active); eGFR>45(G3b 上)
    关断。**CKD 语义=不可逆但可延缓**(无逆转)—— 相变语义第三变体:
    骨=可逆转 / 糖=早期可缓解晚期不可逆 / CKD=不可逆但可延缓。
  - 衰老连接: ag(SASP/血管老化) → 负荷 B↑ + 自然肾单位丢失加速。

干预机制映射(KDIGO/DAPA-CKD):
  SGLT2i(达格列净)  负荷↓×0.6 + 肾小球内压↓(R 清除×1.8)  [DAPA-CKD]
  RAS 阻断(ACEi/ARB) 肾小球内压↓ → R 清除×1.6
  血压血糖管理       负荷产出×0.7
  避免肾毒性(NSAID)  R 清除×1.3 + 负荷×0.9

临床锚点: KDIGO 分期(G1≥90/G2 60-89/G3a 45-59/G3b 30-44/G4 15-29/G5<15) /
糖尿病肾病自然 -3~-5 eGFR/yr / DAPA-CKD(SGLT2i 减缓 50-75%) /
40 岁后 eGFR 每十年约 -10(自然老化)。
"""
import bone_mechanistic as _bone
from bone_mechanistic import ag_from_age, calc_asr   # 共享 ASR 衰老时钟


class CKDMechanistic:
    """健存肾单位/超滤正环模型。时间单位: 年(eGFR 慢变量)。"""

    def __init__(self, params=None, A0=0.92, B0=0.45, R0=0.30,
                 intervention=None, fail_active=None):
        p = {
            # 健存肾单位(不可再生, A 单调下降): 自然老化丢失(×ag) +
            # 超滤硬化丢失(衰竭相位门控)
            "k_age": 0.0055, "k_scler": 0.35, "R_h": 2.0, "R50": 1.20,
            # 硬化驱动负荷: 血压/代谢输入(ag 放大) + 清除
            "k_B0": 0.85, "d_B": 0.70, "B_max": 1.30,
            # 超滤损伤信号: 稀缺放大输入((1/A) 正环核) + 清除(药物加成)
            "alpha_R": 1.90, "d_R": 2.10, "k_anti": 8.0,
            "s_scale": 100.0,   # eGFR = A × 100 (mL/min/1.73m²)
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 衰竭滞回: eGFR<30(G4) 开启硬化加速; eGFR>45(G3b 上)关断
        # (临床"CKD 不缓解只延缓": 回 G3b 以上即视为脱离加速通道)
        self.S_ON, self.S_OFF = 30.0, 45.0
        if fail_active is None:
            fail_active = bool(self._s_of(A0) < self.S_ON)
        self.fail_active = bool(fail_active)

    def _s_of(self, A):
        """eGFR 代数映射: 健存肾单位功能 × 100。"""
        return max(3.0, min(120.0, A * self.p["s_scale"]))

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 健存肾单位(生理正确: 不可再生, A 单调下降):
        #   自然老化丢失(×ASR/ag) + 超滤硬化丢失(衰竭相位门控,
        #   SGLT2i/RAS → scler_mult↓=延缓)
        scler = (p["k_scler"] * self._hill(R)
                 * self.intervention.get("scler_mult", 1.0) * self.fail_active)
        dA = -(p["k_age"] * ag + scler) * A
        # 硬化驱动负荷: 血压/代谢输入(×衰老; SGLT2i/血压管理 → 产出降)
        kB0 = p["k_B0"] * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * ag * (1.0 - B / p["B_max"]) \
             - p["d_B"] * self.intervention.get("d_B_mult", 1.0) * B
        # 超滤损伤信号(核心正环): 稀缺放大(A 越低单个超滤压越高)
        #   × 负荷 − 清除(SGLT2i/RAS → 肾小球内压↓)
        scarcity = 1.0 + 0.55 / max(A, 0.08)
        clearance = p["d_R"] + p["k_anti"] * self.intervention.get("anti_mult", 0.0)
        dR = p["alpha_R"] * (B / (B + 0.60)) * scarcity * ag \
             + (0.55 * (R * R / (1.0 + R * R)) * self.fail_active) \
             - clearance * R
        return dA, dB, dR

    def _hill(self, R):
        p = self.p
        r2 = R * R
        return r2 / (p["R50"] ** 2 + r2)

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        S = self._s_of(A)
        traj = [(0.0, A, B, S, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            S = self._s_of(A)
            if S < self.S_ON:
                self.fail_active = True     # G4: 硬化加速通道开启
            elif S > self.S_OFF:
                self.fail_active = False    # 回 G3b 上: 脱离加速通道
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.1), 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((i + 1) * dt, 2), A, B, S, R))
        return traj

    def attractor(self, t_end=8.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, S, R = tr[-1]
        return S, R, A, B


def crp_of(R):
    """蛋白尿外周读出代理: ACR (mg/g) 量级 ↔ R (UACR 30/300 临床阈)。"""
    return round(10.0 + 220.0 * max(R, 0.0), 0)


# 负荷水平扫描 → 加速下滑跳变(同构 bone/diabetes/plaque)
def find_separatrix(A_lo=0.15, A_hi=0.80, n=17, ag=2.5, years=5.0, **kw):
    """衰竭深度扫描: 起点越低 → 超滤稀缺正环越强 → 年下滑斜率越陡。

    返回 [(egfr_start, egfr_end, slope_per_year), ...]——斜率陡增处
    即"加速下滑通道"入口(CKD 相变的临床操作化: 斜率而非单点)。
    """
    out = []
    for i in range(n):
        A0 = A_lo + (A_hi - A_lo) * i / (n - 1)
        m = CKDMechanistic(A0=A0, B0=0.85, **kw)
        m.intervention["ag_mult"] = ag
        m.S_ON = -1.0            # 扫描: 强制开启硬化通道(测斜率响应)
        m.fail_active = True
        tr = m.simulate(t_end=years, dt=0.05)
        s0, s1 = tr[0][3], tr[-1][3]
        out.append((round(A0 * 100, 1), round(s1, 1),
                    round((s1 - s0) / years, 2)))
    return out


def hysteresis():
    """迟滞环: 负荷上行跌入衰竭相 → 缓解下行被加速通道记忆锁死。"""
    up, down = [], []
    b_grid = [0.35 + 0.1 * k for k in range(9)]
    S, act = 95.0, False
    for b in b_grid:                          # 负荷上行
        m = CKDMechanistic(A0=max(S, 3.0) / 100.0, B0=b, fail_active=act)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0    # 钳制 B 外生场景
        S, _, _, _ = m.attractor()
        act = m.fail_active
        up.append((round(b, 2), round(S, 2), bool(act)))
    for b in reversed(b_grid):                # 缓解下行(衰竭记忆)
        m = CKDMechanistic(A0=max(S, 3.0) / 100.0, B0=b, fail_active=True)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0
        S, _, _, _ = m.attractor()
        down.append((round(b, 2), round(S, 2), bool(m.fail_active)))
    return up, list(reversed(down))


def intervention_matrix(A0_stable=0.75, A0_fail=0.25):
    """相位×干预效应矩阵(10 年 eGFR 终态): 代偿期 vs 加速下滑期。

    CKD 语义变体: 不可逆但可延缓——衰竭相干预不能"逆转"回正常,
    但能显著减缓下滑速度(延缓=临床获益)。
    """
    IVS = {
        "none":       {},
        "SGLT2i":     {"k_B0_mult": 0.60, "anti_mult": 0.22},   # DAPA-CKD
        "RAS阻断":     {"anti_mult": 0.18},
        "血压血糖管理":  {"k_B0_mult": 0.70},
        "综合管理":     {"k_B0_mult": 0.55, "anti_mult": 0.30},
    }
    rows = []
    for phase, A0 in (("代偿期(G1-G3a)", A0_stable), ("加速下滑期(G4-G5)", A0_fail)):
        base_m = CKDMechanistic(A0=A0, B0=0.85)
        base = base_m.attractor()[0]
        row = {"phase": phase, "A0": A0, "baseline_10yr": round(base, 2),
               "fail": base_m.fail_active, "effects": {}}
        for name, iv in IVS.items():
            m = CKDMechanistic(A0=A0, B0=0.85, intervention=iv)
            S_inf, R_inf, A_inf, B_inf = m.attractor()
            slope = (S_inf - A0 * 100) / 10.0
            row["effects"][name] = {
                "eGFR_inf": round(S_inf, 2),
                "slope": round(slope, 2),           # 年均 eGFR 变化
                "still_fail": bool(m.fail_active),
                "acr_proxy": crp_of(R_inf),
            }
        rows.append(row)
    return rows


def phase_advice(egfr, age=None, acr=None):
    """KDIGO 相期判定 + 干预排序(机制层建议, 替代 eGFR 查表)。

    egfr: eGFR 测量值。acr 可选(UACR mg/g): **eGFR 不含超滤损伤活性
    信息**——衰竭相由 R 判定, 蛋白尿是其外周读出。无 acr 时相位如实
    "未定"并建议加测 UACR(机制层产出下一步检查建议)。
    """
    ag = ag_from_age(age) if age else 1.0
    A0 = max(0.05, min(1.1, float(egfr) / 100.0))
    if acr is not None:
        r0 = 0.30 + max(0.0, float(acr) - 30.0) / 300.0 * 1.2  # ACR→R 读出
        f0 = bool(A0 * 100 < 30.0 or r0 > 1.20)
    else:
        r0, f0 = 0.30, bool(A0 * 100 < 30.0)
    base_m = CKDMechanistic(A0=A0, B0=0.85, R0=r0, fail_active=f0)
    base = base_m.attractor()[0]
    base_fail = base_m.fail_active
    IVS = {
        "SGLT2i":       {"k_B0_mult": 0.60, "anti_mult": 0.22},
        "RAS阻断":       {"anti_mult": 0.18},
        "血压血糖管理":    {"k_B0_mult": 0.70},
        "综合管理":       {"k_B0_mult": 0.55, "anti_mult": 0.30},
    }
    measures = []
    for name, iv in IVS.items():
        m = CKDMechanistic(A0=A0, B0=0.85, R0=r0, fail_active=f0,
                           intervention=iv)
        S_inf, R_inf, _, _ = m.attractor()
        slope = (S_inf - egfr) / 10.0
        if slope > -1.0:
            verdict = "延缓显著(年下滑放缓至 1 以内, 接近稳定)"
        elif slope > -2.5:
            verdict = "延缓(年下滑放缓至 2.5 以内)"
        else:
            verdict = "延缓不足(仍加速下滑)"
        measures.append({"name": name, "eGFR_inf": round(S_inf, 2),
                         "slope": round(slope, 2),
                         "still_fail": bool(m.fail_active),
                         "acr_proxy": crp_of(R_inf), "verdict": verdict})
    kdigo = ("G5" if egfr < 15 else "G4" if egfr < 30 else
             "G3b" if egfr < 45 else "G3a" if egfr < 60 else
             "G2" if egfr < 90 else "G1")
    if acr is None and egfr < 60:
        headline = ("eGFR 不含超滤损伤活性信息: 建议加测 UACR(蛋白尿) "
                    "以判定衰竭相(机制层需要读出)")
    elif base_fail:
        headline = (f"加速下滑相(KDIGO {kdigo}): 不可逆但可延缓——"
                    "SGLT2i/RAS/综合管理显著放缓下滑(需医生评估)")
    else:
        headline = f"代偿相(KDIGO {kdigo}): 干预目标是延缓进入加速通道"
    phase = (f"衰竭相(G4+)" if base_fail else
             f"代偿相({kdigo})" if acr is not None else "相位未定(缺 ACR)")
    return {"phase": phase, "kdigo": kdigo, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures,
            "headline": headline,
            "note": "机制层模型推断(不可逆但可延缓), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=90, frailty=1.0, intervention=None):
    """衰老驱动肾衰竭定量链: ag ← ASR, 逐年承接(同前三条件)。"""
    A, B, R, act = 0.95, 0.40, 0.30, False
    fall_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = CKDMechanistic(A0=A, B0=B, R0=R, fail_active=act,
                           intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        S, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        act = m.fail_active
        if fall_age is None and act:
            fall_age = age
        out.append((age, round(S, 1), round(crp_of(R), 0), act))
        age += 1
    return out, fall_age


def _demo():
    print("== 1) 加速下滑通道(分期斜率扫描, ag=2.5, 5yr) ==")
    prev = None
    for eg0, eg1, slope in find_separatrix():
        mark = ""
        if prev is not None and slope < prev - 0.8:
            mark = "   <-- 进入加速通道"
        print(f"  eGFR起点={eg0:.0f} -> 5yr={eg1:.1f} 斜率={slope:+.2f}/yr{mark}")
        prev = slope

    print("\n== 2) 迟滞(负荷上行 vs 缓解下行) ==")
    up, down = hysteresis()
    for (b, s_up, au), (_, s_dn, ad) in zip(up, down):
        gap = "  <== 迟滞" if abs(s_up - s_dn) > 3 else ""
        print(f"  B={b:.2f}: 上行 eGFR={s_up:.1f}(fail={au}) / "
              f"下行 eGFR={s_dn:.1f}(fail={ad}){gap}")

    print("\n== 3) 相位×干预效应矩阵 (10yr eGFR) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] A0={row['A0']} 基线={row['baseline_10yr']}"
              f" fail={row['fail']}")
        for name, e in row["effects"].items():
            print(f"    {name:<8} eGFR∞={e['eGFR_inf']:.1f} 斜率={e['slope']:+.2f}/yr"
                  f"  ACR代理={e['acr_proxy']:.0f}")

    print("\n== 4) 衰老驱动肾衰竭定量链 (ag ← ASR, 40→90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.35, "代谢衰弱×1.35")):
        traj, fall = aging_trajectory(40, 90, frailty=frailty)
        print(f"  [{label}] 进入加速通道年龄: {fall}")
        for age, s, acr, act in traj:
            if age % 10 == 0 or (fall and age == fall):
                mark = " ◀G4" if (fall and age == fall) else ""
                print(f"    {age}岁: eGFR={s} ACR代理={acr}{' 衰竭' if act else ''}{mark}")
    print("  (同构验证: 同一 ASR 时钟驱动骨/β 细胞/斑块/肾四器官相变)")


if __name__ == "__main__":
    _demo()
