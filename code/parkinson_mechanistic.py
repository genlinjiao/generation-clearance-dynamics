#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""帕金森机制层 — 沉默进展 + L-dopa 蜜月期/运动并发症(第十八条件泛化)。

生物学骨架(黑质多巴胺能神经退行 + 治疗时间效应):
  状态: A 黑质多巴胺能神经元(不可再生, **沉默储备 70%**——丢失达
        ~70% 才现症状) / B α-突触核蛋白/路易体负荷(病理扩散) /
        R 运动并发症风险(L-dopa 暴露时间累积, 脉冲刺激学说)
  - UPDRS III 代数快变量: updrs = max(0, (0.35-A))*90 + 波动修正
      (A=0.35 起病阈 -> 0 分 / 0.15 -> 18 早期 / 0.05 -> 27 中期)
  - **双重事件相变**(两个都不可逆):
      ①起病事件: A<0.35(沉默期结束, 临床显现)——同青光眼沉默进展
      ②并发症事件: R>0.5(L-dopa 蜜月期结束, 异动症/开关现象)——
        **治疗诱发**: 不治疗不发生, 治疗才积累(剂量/时长依赖)。
        与放射碘治疗性相变同族但机制不同: 时间累积型 vs 剂量一次性。
  - 蜜月期定量: L-dopa 起效(updrs 大降)→ 3-5 年 R 破阈 → 并发症,
    此后症状波动(updrs 不可再单靠加量控制)。
  - 衰老连接: ag → 病理扩散加速 + 神经元丢失加速。

干预机制映射(神经保护与症状控制的分离——机制层核心诚实点):
  L-dopa            症状替代(A_eff+0.18) 但并发症 R↑   [处方]
  MAO-B 抑制剂       病理负荷 x0.80(神经保护证据有限, 如实)
  运动(高强度)        病理负荷 x0.85(唯一有 RCT 延缓证据)
  DBS(脑起搏器)      晚期(A<0.15) updrs 额外 -6         [处方]
  大剂量 L-dopa 加量  症状再多压一点但并发症加速(反例对照)

临床锚点: 黑质神经元 ~70% 丢失症状显现 / L-dopa 蜜月期 3-5 年 /
5 年运动并发症率 ~40% / Hoehn-Yahr 分期(1-5) / UPDRS III 运动评分。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class ParkinsonMechanistic:
    """沉默进展 + 蜜月期模型。时间单位: 年(神经慢变量)。"""

    def __init__(self, params=None, A0=1.0, B0=0.20, R0=0.05,
                 intervention=None, onset=False, complications=False):
        p = {
            # 黑质神经元(不可再生, 单调下降): 病理驱动丢失
            "k_B0": 0.42, "d_B": 0.55, "B_max": 1.30,
            "B50": 0.70, "k_neuro": 0.12,
            # 并发症风险: L-dopa 暴露(时长×剂量)累积, 极慢消退
            "k_ldopa": 0.07, "d_R": 0.05,
            "updrs_scale": 90.0, "A_onset": 0.35,
        }
        if params:
            p.update(params)
        self.p = p
        self.A0, self.B0, self.R0 = A0, B0, R0
        self.intervention = dict(intervention or {})
        self.onset = bool(onset or A0 < p["A_onset"])       # 起病事件
        self.complications = bool(complications or R0 > 0.5)  # 并发症事件
        self._t_on_ldopa = None   # L-dopa 起始时刻(蜜月期计时)

    def _updrs_of(self, A):
        """UPDRS III 代数映射(含 L-dopa 症状替代)。"""
        p = self.p
        a_eff = A + 0.18 * self.intervention.get("ldopa", 0.0) \
                + (6.0 / p["updrs_scale"] if self.intervention.get("dbs")
                   and A < 0.15 else 0.0)
        return max(0.0, (p["A_onset"] - a_eff)) * p["updrs_scale"]

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 病理负荷: α-syn 生成(运动 x0.85 延缓) - 清除(MAO-B x0.80)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        dB = kB0 * (1.0 - B / p["B_max"]) - p["d_B"] * B
        # 黑质神经元: 病理驱动丢失(不可逆, 单调下降)
        dA = -p["k_neuro"] * self._hill(B) * A
        # 并发症风险: L-dopa 暴露(剂量)累积; 消退极慢
        ldopa = self.intervention.get("ldopa", 0.0)
        dR = p["k_ldopa"] * ldopa * (1.0 + 0.6 * self.intervention.get(
            "ldopa", 0.0)) - p["d_R"] * R
        return dA, dB, dR

    def _hill(self, B):
        p = self.p
        b2 = B * B
        return b2 / (p["B50"] ** 2 + b2)

    def simulate(self, t_end=20.0, dt=0.02):
        A, B, R = self.A0, self.B0, self.R0
        traj = [(0.0, A, B, round(self._updrs_of(A), 1), R)]
        steps = int(t_end / dt)
        for i in range(steps):
            if self.intervention.get("ldopa") and self._t_on_ldopa is None:
                self._t_on_ldopa = (i + 1) * dt
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(A + dA * dt, 0.0)
            B = max(B + dB * dt, 0.0)
            R = max(R + dR * dt, 0.0)
            if A < self.p["A_onset"]:
                self.onset = True            # 起病事件(不可逆)
            if R > 0.5:
                self.complications = True    # 并发症事件(不可逆)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._updrs_of(A), 1), R))
        return traj

    def attractor(self, t_end=20.0, dt=0.02):
        tr = self.simulate(t_end, dt)
        _, A, B, u, R = tr[-1]
        return u, R, A, B


def honeymoon_demo(ag=2.0, years=15.0):
    """蜜月期定量演示: 自然起病 1 年 → 开始 L-dopa → 并发症时刻。"""
    # 段1: 未治疗自然起病 1 年
    m0 = ParkinsonMechanistic(A0=0.30, B0=0.75, R0=0.05)
    m0.intervention["ag_mult"] = ag
    tr0 = m0.simulate(t_end=1.0, dt=0.05)
    # 段2: 起病后开始 L-dopa(其余年份)
    m = ParkinsonMechanistic(A0=tr0[-1][1], B0=tr0[-1][2], R0=tr0[-1][4],
                             intervention={"ldopa": 1.0})
    m.intervention["ag_mult"] = ag
    tr = m.simulate(t_end=years - 1.0, dt=0.05)
    comp_t = next((t for t, _, _, _, r in tr if r > 0.5), None)
    out = {"updrs_at_onset": tr0[0][3],
           "updrs_pre_tx_1yr": tr0[-1][3],
           "updrs_honeymoon": tr[20][3],   # 治疗第 1 年
           "complication_yr": (round(comp_t + 1.0, 1) if comp_t else None),
           "updrs_end": tr[-1][3], "A_end": round(tr[-1][1], 3)}
    # 对照: 不治疗(症状差但无并发症)
    m2 = ParkinsonMechanistic(A0=0.30, B0=0.75, R0=0.05)
    m2.intervention["ag_mult"] = ag
    tr2 = m2.simulate(t_end=years, dt=0.05)
    out["no_tx_updrs_end"] = tr2[-1][3]
    out["no_tx_complications"] = bool(m2.complications)
    return out


def intervention_matrix(A0=0.28, B0=0.80, ag=2.0, years=10.0):
    """干预效应矩阵(10 年: 症状 vs 并发症 vs 神经元三轴)。"""
    IVS = {
        "none":     {},
        "L-dopa":   {"ldopa": 1.0},
        "MAO-B":    {"k_B0_mult": 0.80},
        "高强度运动":  {"k_B0_mult": 0.85},
        "L-dopa加量": {"ldopa": 1.5},          # 反例: 并发症加速
        "L-dopa+运动": {"ldopa": 1.0, "k_B0_mult": 0.85},
    }
    rows = []
    for phase, A0_, B0_ in (("早期(起病阈附近)", 0.33, 0.70),
                            ("中期(明确起病)", 0.20, 0.90)):
        base_m = ParkinsonMechanistic(A0=A0_, B0=B0_)
        base_m.intervention["ag_mult"] = ag
        row = {"phase": phase, "baseline_updrs": round(base_m._updrs_of(A0_), 1),
               "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m = ParkinsonMechanistic(A0=A0_, B0=B0_, intervention=iv)
            tr = m.simulate(t_end=years, dt=0.05)
            comp_t = next((t for t, _, _, _, r in tr if r > 0.5), None)
            row["effects"][name] = {
                "updrs_10yr": round(tr[-1][3], 1),
                "A_end": round(tr[-1][1], 3),
                "complication_yr": (round(comp_t, 1) if comp_t else "无"),
                "needs_rx": name in ("L-dopa", "MAO-B", "L-dopa加量",
                                     "L-dopa+运动", "DBS"),
            }
        rows.append(row)
    return rows


def phase_advice(updrs, ldopa_years=None, age=None):
    """帕金森相期判定 + 干预排序(机制层)。

    updrs: UPDRS III 运动评分。ldopa_years 可选(已用 L-dopa 年数):
    **症状评分不含治疗暴露信息**——并发症风险由 L-dopa 时长×剂量决定,
    是独立维度。无治疗史时并发症相位如实"未定"。
    """
    ag = ag_from_age(age) if age else 1.0
    updrs = float(updrs)
    A0 = max(0.03, min(1.0, 0.35 - updrs / 90.0))
    iv_est = {"ldopa": 1.0} if (ldopa_years is not None and ldopa_years > 0) else {}
    base_m = ParkinsonMechanistic(A0=A0, B0=0.85, intervention=dict(iv_est))
    base_m.intervention["ag_mult"] = ag
    IVS = {
        "L-dopa":    {"ldopa": 1.0},
        "MAO-B":     {"k_B0_mult": 0.80},
        "高强度运动":   {"k_B0_mult": 0.85},
        "L-dopa+运动": {"ldopa": 1.0, "k_B0_mult": 0.85},
    }
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m = ParkinsonMechanistic(A0=A0, B0=0.85, intervention=iv)
        tr = m.simulate(t_end=10.0, dt=0.05)
        comp_t = next((t for t, _, _, _, r in tr if r > 0.5), None)
        if name == "L-dopa":
            verdict = ("症状控制核心; 蜜月期后并发症风险随暴露累积"
                       "(机制层无法避免, 只能最小有效剂量)")
        elif name == "MAO-B":
            verdict = "可能延缓(神经保护证据有限, 如实)"
        elif name == "高强度运动":
            verdict = "唯一有 RCT 延缓证据的非药物干预"
        else:
            verdict = "症状控制+延缓兼顾"
        measures.append({"name": name,
                         "updrs_10yr": round(tr[-1][3], 1),
                         "complication_yr": (round(comp_t, 1) if comp_t
                                             else "10yr 内无"),
                         "needs_rx": name != "高强度运动",
                         "verdict": verdict})
    stage = ("中期" if updrs > 20 else "早期" if updrs > 4 else
             "临床前(沉默期)" if updrs > 0 else "正常")
    if ldopa_years is None and stage != "临床前(沉默期)":
        headline = ("症状评分不含治疗暴露信息: 请告知 L-dopa 使用年数"
                    "以评估运动并发症风险(蜜月期 3-5 年)")
    elif base_m.complications:
        headline = (f"运动并发症已发生({stage}): L-dopa 暴露累积所致——"
                    "最小有效剂量+DBS 评估(需医生处方)")
    elif ldopa_years is not None:
        if ldopa_years >= 3:
            headline = (f"蜜月期后段({stage}, L-dopa {ldopa_years}年): "
                        "并发症窗口临近, 高强度运动+最小剂量策略(需医生评估)")
        else:
            headline = (f"L-dopa 治疗中({stage}, {ldopa_years}年, 蜜月期): "
                        "症状控制良好期——同步开始高强度运动+维持最小剂量"
                        "(需医生处方)")
    else:
        headline = f"{stage}: 早期干预窗口(运动+MAO-B 延缓, 症状显著时 L-dopa)"
    phase = ("并发症期" if base_m.complications else
             f"{stage}" + (f"(L-dopa {ldopa_years}yr)" if ldopa_years is not None else ""))
    return {"phase": phase, "updrs_stage": stage, "A0": round(A0, 3),
            "ag": round(ag, 3), "measures": measures,
            "headline": headline,
            "note": "机制层模型推断(沉默储备/蜜月期), 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=45, end_age=85, frailty=1.0, intervention=None):
    """衰老驱动帕金森定量链: ag ← ASR, 逐年承接(起病事件年龄)。"""
    A, B, R = 1.0, 0.20, 0.05
    onset_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = ParkinsonMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        u, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        if onset_age is None and A < 0.35:
            onset_age = age
        out.append((age, round(u, 1), round(A, 3)))
        age += 1
    return out, onset_age


def _demo():
    print("== 1) 蜜月期定量演示(起病即 L-dopa, 15 年) ==")
    r = honeymoon_demo()
    print(f"  起病 updrs={r['updrs_at_onset']} → 未治 1 年={r['updrs_pre_tx_1yr']}"
          f" → L-dopa 蜜月={r['updrs_honeymoon']} → 并发症 {r['complication_yr']}年"
          f" → 15 年={r['updrs_end']}(A={r['A_end']})")
    print(f"  对照不治疗: 15 年 updrs={r['no_tx_updrs_end']}"
          f" 并发症={r['no_tx_complications']}(不治疗无此事件——治疗诱发性)")

# phase_advice 蜜月期分支细化


    print("\n== 2) 相位×干预矩阵(10 年) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] 基线 updrs={row['baseline_updrs']}")
        for name, e in row["effects"].items():
            print(f"    {name:<10} updrs={e['updrs_10yr']} A终={e['A_end']}"
                  f" 并发症={e['complication_yr']}yr")

    print("\n== 3) 衰老驱动定量链 (ag ← ASR, 45→85 岁) ==")
    traj, on = aging_trajectory(45, 85)
    print(f"  起病年龄(A<0.35 沉默期结束): {on}")
    for age, u, a in traj:
        if age % 10 == 0 or (on and age == on):
            print(f"    {age}岁: UPDRS={u} A={a}")

    print("\n== 4) phase_advice 读出 ==")
    r1 = phase_advice(16, ldopa_years=1, age=65)
    print("  UPDRS16/L-dopa 1年:", r1["phase"], "|", r1["headline"][:50])
    r2 = phase_advice(8, age=60)
    print("  UPDRS8 无治疗史:", r2["phase"])


if __name__ == "__main__":
    _demo()
