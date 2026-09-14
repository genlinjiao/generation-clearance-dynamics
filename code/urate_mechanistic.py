#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""痛风/尿酸结晶机制层 — metastable zone 相变 + 衰老时钟接通(第六条件)。

模式同构第六条件(bone→diabetes→plaque→ckd→nash→urate), 四要素不变。
本条件的物理化学基础最硬: **尿酸盐溶解度 metastable zone**(教科书级
相变滞后)——饱和点 ~6.8 mg/dL, 亚饱和溶解阈 ~5.5; 结晶核一旦形成,
血尿酸回到 6.8 以下结晶仍维持(metastable), 需降到 <5.5 才溶解——
**天然双稳态滞回**, 与 bone 滞回完全同构但物理常数可查。

生物学骨架:
  状态: A 肾排泄能力(不可再生, 随龄/肾病丢失) / B 尿酸池(组织蓄积) /
        R 结晶负荷(MSU 晶体池 0-1; DECT/关节超声外周读出) /
        S 血尿酸(mg/dL, 代数快变量=生成/排泄)
  - 成核: S>6.8 过饱和 → 结晶形成(∝过饱和度²×池)
  - 溶解: S<5.5 亚饱和 → 结晶缓慢溶解(月-年级)
  - 动员发作(临床反直觉现象模型化): 降酸初期尿酸池动员 → 结晶表面
    部分溶解触发 IL-1β → **急性发作风险先升后降**——模型可预测。
  - 衰老连接: ag → 肾排泄 A↓(肾动脉硬化/自然衰退) → S↑ → 成核。

干预机制映射:
  别嘌醇(黄嘌呤氧化酶抑制)  生成×0.55 [达标治疗 S<6]
  非布司他                  生成×0.45 (OX 抑制更强)
  苯溴马隆(促尿酸排泄)       排泄×1.45
  秋水仙碱(急性抗炎)         结晶动员发作抑制(不降酸; 与降酸并用)
达标治疗: 有结晶 S<5(溶解目标); 无结晶 S<6(预防目标)。
临床锚点: 尿酸盐饱和 6.8 / metastable zone 6.8-10+ / 达标治疗
(SGLT 尿酸管理指南) / 秋水仙碱急性期与降酸初期并用。
"""
import bone_mechanistic as _bone
from bone_mechanistic import ag_from_age, calc_asr   # 共享 ASR 衰老时钟


class UrateMechanistic:
    """尿酸结晶 metastable zone 相变模型。时间单位: 年(结晶池月-年级)。"""

    def __init__(self, params=None, A0=1.0, B0=0.52, R0=0.0,
                 intervention=None, crystal_active=None):
        p = {
            # 肾排泄能力: 随龄/肾病丢失(不可再生, ×ag)
            "k_age": 0.0080,
            # 尿酸池: 生成(饮食+内源; 别嘌醇/非布司他→gen_mult↓) − 池清除
            "k_B0": 0.55, "d_B": 0.70, "B_max": 1.30,
            # 结晶动力学: 成核(过饱和²×池) / 溶解(亚饱和差) / 抗炎清除
            "k_nuc": 0.90, "k_diss": 0.80, "nuc_S": 6.8, "diss_S": 5.5,
            "k_anti": 6.0,
            # 血尿酸代数映射(mg/dL; 定标: 健康 A=1→5.0; A=.62→8.1)
            "s_ref": 5.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        # 结晶滞回(metastable zone): S 跨过成核阈且 R 生成 → 结晶相;
        # R 归零(溶解完毕)才脱离。相位记忆=结晶池本身。
        self.S_ON, self.S_OFF = 7.2, 5.5
        if crystal_active is None:
            crystal_active = bool(R0 > 0.05)
        self.crystal_active = bool(crystal_active)

    def _s_of(self, A):
        """血尿酸代数映射(mg/dL): 生成(温和 ag 压缩)/排泄(A 承载老化)。"""
        ag = self.intervention.get("ag_mult", 1.0)
        gen = self.intervention.get("gen_mult", 1.0)
        exc = max(A, 0.05) * self.intervention.get("excr_mult", 1.0)
        s = self.p["s_ref"] * (1.0 + 0.28 * (ag - 1.0)) * gen / exc
        return max(2.5, min(14.0, s))

    def dynamics(self, t, A, B, R, S):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 肾排泄能力: 随龄丢失(×ASR/ag; 不可再生)
        dA = -p["k_age"] * (1.0 + 0.30 * (ag - 1.0)) * A
        # 尿酸池: 生成(别嘌醇/非布司他→gen_mult↓) − 池周转
        dB = p["k_B0"] * self.intervention.get("gen_mult", 1.0) \
             * (1.0 - B / p["B_max"]) \
             - p["d_B"] * self.intervention.get("d_B_mult", 1.0) * B
        # 结晶动力学: 过饱和成核(∝过饱和度×池) − 亚饱和溶解 − 抗炎清除
        over = max(0.0, (S - p["nuc_S"]) / 1.4)
        under = max(0.0, (p["diss_S"] - S) / 1.4)
        nuc = p["k_nuc"] * over * (1.0 - R) * B
        diss = p["k_diss"] * under * R
        anti = p["k_anti"] * self.intervention.get("colchicine_mult", 0.0) * R
        dR = nuc - diss - anti
        return dA, dB, dR

    def simulate(self, t_end=5.0, dt=0.005):
        A, B, R = self.A0, self.B0, self.R0
        S = self._s_of(A)
        traj = [(0.0, A, B, S, R)]
        steps = int(t_end / dt)
        for i in range(steps):
            if S > self.S_ON and R > 0.05:
                self.crystal_active = True    # 过饱和+核: 结晶相
            if R < 0.02:
                self.crystal_active = False   # 溶解完毕: 脱离结晶相
            dA, dB, dR = self.dynamics(0, A, B, R, S)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(min(R + dR * dt, 1.0), 0.0)
            S = self._s_of(A)
            traj.append((round((i + 1) * dt, 3), A, B, S, R))
        return traj

    def attractor(self, t_end=5.0, dt=0.005):
        tr = self.simulate(t_end, dt)
        _, A, B, S, R = tr[-1]
        return S, R, A, B

    def acute_risk_series(self, t_end=5.0, dt=0.005, drop_at=0.25,
                          gen_mult=0.55):
        """急性发作风险序列(降酸动员语义): 前段无干预(S 稳态高位),
        drop_at 年启动降酸 → S 快速下降 → 尿酸池动员 → 结晶表面溶解
        触发 IL-1β → **急性发作风险先升后降**(临床反直觉现象)。
        返回 [(t, S, R, acute_risk), ...]。"""
        A, B, R = self.A0, self.B0, self.R0
        S = self._s_of(A)
        out = []
        prev_S = S
        steps = int(t_end / dt)
        mobilize = 0.0
        t_now = 0.0
        for i in range(steps):
            t_now = (i + 1) * dt
            # 降酸启动: drop_at 后生成抑制生效(S 由高位快速下降)
            self.intervention["gen_mult"] = gen_mult if t_now >= drop_at else 1.0
            if S > self.S_ON and R > 0.05:
                self.crystal_active = True
            if R < 0.02:
                self.crystal_active = False
            dA, dB, dR = self.dynamics(0, A, B, R, S)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(min(R + dR * dt, 1.0), 0.0)
            S = self._s_of(A)
            # 动员: 血尿酸快速下降(降酸)且结晶存在 → 表面溶解触发 IL-1β
            dS = (prev_S - S) / dt
            mobilize = mobilize * 0.995 + (dS * R if (dS > 0 and R > 0.1) else 0.0) * dt * 12
            acute = min(1.0, mobilize) if R > 0.1 else 0.0
            out.append((round(t_now, 3), S, R, round(acute, 3)))
            prev_S = S
        return out


def crp_of(R):
    """关节超声结晶读出代理: R→结晶检出概率(%)。"""
    return round(min(100.0, R * 100.0), 0)


# 降酸轨迹扫描 → 动员发作+溶解(治疗相变, 同构系列)
def find_separatrix(gen_mult_lo=0.40, gen_mult_hi=1.0, n=9, years=3.0, **kw):
    out = []
    for i in range(n):
        gm = gen_mult_lo + (gen_mult_hi - gen_mult_lo) * i / (n - 1)
        m = UrateMechanistic(A0=0.62, B0=0.85, R0=0.60,
                             crystal_active=True,
                             intervention={"gen_mult": gm}, **kw)
        S_inf, R_inf, A_inf, B_inf = m.attractor(t_end=years)
        out.append((round(gm, 3), round(S_inf, 2), round(R_inf, 3)))
    return out


def hysteresis():
    """迟滞环(metastable zone): 血尿酸上行成核 → 下行亚饱和前结晶锁死。"""
    up, down = [], []
    S_grid = [4.5 + 0.5 * k for k in range(9)]
    R, act = 0.0, False
    for s in S_grid:                          # 上行: 过饱和成核
        m = UrateMechanistic(A0=1.0, B0=0.52, R0=R, crystal_active=act)
        m.p["k_B0"], m.p["d_B"] = 0.0, 0.0    # 钳制场景: S 由注入恒定
        # 用 S_ON 注入近似: 直接置恒定 S 场景——以 A 缩放实现 S=s
        A_eff = 5.0 * 1.0 / s
        m.A0, m.B0 = A_eff, 0.52
        _, R, _, _ = m.attractor(t_end=8.0)
        act = m.crystal_active
        up.append((round(s, 1), round(R, 3), bool(act)))
    for s in reversed(S_grid):                # 下行: metastable 结晶维持
        m = UrateMechanistic(A0=5.0 / s, B0=0.52, R0=max(R, 0.30),
                             crystal_active=True)
        _, R, _, _ = m.attractor(t_end=8.0)
        down.append((round(s, 1), round(R, 3), bool(m.crystal_active)))
    return up, list(reversed(down))


def intervention_matrix(A0_comp=1.0, A0_ckd=0.62):
    """相位×干预效应矩阵(3 年血尿酸/结晶终态)。

    核心验证: 结晶相达标治疗需强降酸(S<5 溶解); 秋水仙碱不降酸但
    抑制动员发作(与降酸并用语义)。
    """
    IVS = {
        "none":       {},
        "别嘌醇":      {"gen_mult": 0.55},
        "非布司他":     {"gen_mult": 0.45},
        "苯溴马隆":     {"excr_mult": 1.45},
        "别嘌醇+秋水仙碱": {"gen_mult": 0.55, "colchicine_mult": 0.30},
    }
    rows = []
    for phase, A0 in (("肾功能正常(A=1.0)", A0_comp), ("排泄受损(A=0.62)", A0_ckd)):
        base_m = UrateMechanistic(A0=A0, B0=0.85, R0=0.60, crystal_active=True)
        base = base_m.attractor()[0]
        row = {"phase": phase, "A0": A0, "baseline_S": round(base, 2),
               "effects": {}}
        for name, iv in IVS.items():
            m = UrateMechanistic(A0=A0, B0=0.85, R0=0.60, crystal_active=True,
                                 intervention=iv)
            S_inf, R_inf, _, _ = m.attractor(t_end=3.0)
            row["effects"][name] = {
                "S_inf": round(S_inf, 2),
                "delta": round(S_inf - base, 2),
                "on_target": bool(S_inf < 6.0),      # 达标(S<6)
                "dissolving": bool(S_inf < 5.5),     # 溶解目标(S<5.5)
                "crystal": round(R_inf, 3),
            }
        rows.append(row)
    return rows


def phase_advice(urate_mg_dl, age=None, dect_crystal=None):
    """相位判定 + 干预排序(机制层建议, 替代尿酸查表)。

    urate_mg_dl: 血尿酸(mg/dL)。dect_crystal 可选(双能 CT/关节超声
    结晶读出): **血尿酸不含结晶池信息**——同样 8.5 的血尿酸, 有无
    MSU 结晶池决定治疗目标(6.0 vs 5.0)与急性发作管理。无读出时相位
    如实"未定"并建议双能 CT/关节超声。
    """
    ag = ag_from_age(age) if age else 1.0
    if dect_crystal is not None:
        R0 = 0.60 if dect_crystal else 0.0
    else:
        # 血尿酸 ≥9 强烈提示结晶池(流行病学), 中间带不定
        R0 = 0.60 if float(urate_mg_dl) >= 9.0 else None
    A0 = max(0.10, min(1.1, 5.0 / max(float(urate_mg_dl), 2.5)))
    if R0 is None:
        return {"phase": "相位未定(缺结晶读出)",
                "A0": round(A0, 3), "ag": round(ag, 3),
                "headline": ("血尿酸不含结晶池信息: 建议双能 CT/关节超声 "
                             "判定结晶相(决定治疗目标 6.0 vs 5.0 与"
                             "急性发作管理; 机制层需要结晶读出)"),
                "note": "机制层模型推断, 仅供参考, 请遵医嘱"}
    base_m = UrateMechanistic(A0=A0, B0=0.85, R0=R0,
                              crystal_active=bool(R0 > 0.05))
    base_m.intervention["ag_mult"] = ag
    base = base_m.attractor()[0]
    base_crystal = base_m.crystal_active
    IVS = {
        "别嘌醇":         {"gen_mult": 0.55},
        "非布司他":        {"gen_mult": 0.45},
        "苯溴马隆":        {"excr_mult": 1.45},
        "别嘌醇+秋水仙碱":   {"gen_mult": 0.55, "colchicine_mult": 0.30},
    }
    measures = []
    for name, iv in IVS.items():
        m = UrateMechanistic(A0=A0, B0=0.85, R0=R0,
                             crystal_active=bool(R0 > 0.05),
                             intervention=dict(iv, ag_mult=ag))
        S_inf, R_inf, _, _ = m.attractor(t_end=3.0)
        target = 5.5 if base_crystal else 6.0
        if S_inf < target:
            verdict = "达标(溶解/预防目标内)"
        elif S_inf < 6.8:
            verdict = "接近达标(仍 metastable 带内)"
        else:
            verdict = "未达标(过饱和持续)"
        measures.append({"name": name, "S_inf": round(S_inf, 2),
                         "delta": round(S_inf - base, 2),
                         "target": target, "verdict": verdict})
    if base_crystal:
        phase = "结晶相(MSU 池存在)"
        headline = ("模型推断: 结晶相——治疗目标 S<5.5(溶解), 达标后维持 "
                    "<6.0; 降酸初期尿酸池动员可诱发急性发作, 建议降酸初期"
                    "联用秋水仙碱预防(需医生处方)")
    else:
        phase = "无结晶相(高尿酸血症)"
        headline = "无结晶池: 目标 S<6.0 预防成核(生活方式+降酸评估)"
    return {"phase": phase, "urate": urate_mg_dl, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures, "headline": headline,
            "note": "机制层模型推断(达标治疗), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=40, end_age=90, frailty=1.0, intervention=None):
    """衰老驱动痛风定量链: ag ← ASR(肾排泄衰退), 逐年承接(同前五条件)。"""
    A, B, R, act = 1.0, 0.52, 0.0, False
    fall_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = UrateMechanistic(A0=A, B0=B, R0=R, crystal_active=act,
                             intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        S, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        act = R > 0.05
        if fall_age is None and act:
            fall_age = age
        out.append((age, round(S, 2), round(crp_of(R), 0), act))
        age += 1
    return out, fall_age


def _demo():
    print("== 1) 降酸-溶解曲线(生成抑制扫描, 3yr) ==")
    for gm, S_inf, R_inf in find_separatrix():
        print(f"  gen×{gm:.2f} -> S∞={S_inf:.2f} R∞={R_inf:.3f}"
              f"{'  [溶解完毕]' if R_inf < 0.02 else ''}")

    print("\n== 2) metastable zone 迟滞(血尿酸上行/下行) ==")
    up, down = hysteresis()
    for (s, r_up, au), (_, r_dn, ad) in zip(up, down):
        gap = "  <== 迟滞" if abs(r_up - r_dn) > 0.1 else ""
        print(f"  S={s}: 上行 R={r_up:.3f}(结晶={au}) / "
              f"下行 R={r_dn:.3f}(结晶={ad}){gap}")

    print("\n== 3) 相位×干预效应矩阵 (3yr 血尿酸/结晶) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] A0={row['A0']} 基线 S={row['baseline_S']}")
        for name, e in row["effects"].items():
            tgt = " 达标" if e["on_target"] else ""
            print(f"    {name:<10} S∞={e['S_inf']:.2f} Δ={e['delta']:+.2f}{tgt}"
                  f"  结晶={e['crystal']:.3f}")

    print("\n== 4) 降酸动员发作序列(别嘌醇 0.25yr 启动, 反直觉预测) ==")
    m = UrateMechanistic(A0=0.62, B0=0.85, R0=0.60, crystal_active=True)
    series = m.acute_risk_series(t_end=3.0, drop_at=0.25)
    for t, s, r, risk in series[::60]:
        print(f"  t={t:.2f}yr S={s:.2f} R={r:.3f} 急性风险={risk}")
    peak, peak_t = 0.0, None
    for t, s, r, risk in series:
        if risk > peak:
            peak, peak_t = risk, t
    if peak_t is not None:
        print(f"  急性风险峰值 {peak:.2f} @ {peak_t:.2f}yr"
              f"(降酸动员: 先升后降, 建议秋水仙碱并用)")
    else:
        print("  无动员发作信号")

    print("\n== 5) 衰老驱动痛风定量链 (ag ← ASR, 40→90 岁) ==")
    for frailty, label in ((1.0, "健康老化"), (1.35, "代谢衰弱×1.35")):
        traj, fall = aging_trajectory(40, 90, frailty=frailty)
        print(f"  [{label}] 结晶化年龄: {fall}")
        for age, s, cry, act in traj:
            if age % 10 == 0 or (fall and age == fall):
                mark = " ◀结晶" if (fall and age == fall) else ""
                print(f"    {age}岁: 血尿酸={s} 结晶检出={cry}%"
                      f"{' 痛风' if act else ''}{mark}")
    print("  (同构验证: 同一 ASR 时钟驱动骨/β/斑块/肾/肝/尿酸六器官相变)")


if __name__ == "__main__":
    _demo()
