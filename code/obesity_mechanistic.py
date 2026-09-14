#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""肥胖机制层 — setpoint 代谢适应 + 反弹迟滞(第十六条件泛化)。

与前十五个条件方向相反: 唯一**行为主导+身体主动抵抗减重**的条件。
损伤不在器官, 在调节系统——setpoint 被慢性高体重上移后, 身体把
减重视为"威胁"并主动防御(瘦素↓/代谢率↓/食欲↑)。

生物学骨架(代谢适应, The Biggest Loser 研究/Leibel 定标):
  状态: A 代谢适应(0-1, 减重后代谢下调幅度; **消退极慢**) /
        B 能量正平衡负荷(慢性摄入>消耗积累) / R setpoint 重置信号
  - 体重代数快变量: W = 58 + B*32 + R*6 (kg, 165cm)
      (B=0.1 -> 61 BMI22 / 0.5 -> 74 BMI27 / 0.9 -> 87 BMI32)
  - **反弹迟滞(核心)**: 减重(B↓)驱动适应上升(k_adapt), 适应压缩
    消耗端(d_B*B 项 x(1-0.8A))——减得越猛, 消耗失效越彻底; 适应
    消退极慢(d_A=0.02/yr) → 停止干预后 W 反弹且**越过原点**。
  - setpoint 上移: 长期高体重(R 累积)永久抬高基线——减重目标应
    "维持"而非"速减"(语义: 速减=适得其反, 与全部前条件相反!)。
  - 衰老连接: ag -> 摄入调节失衡 + 适应消退更慢。

干预机制映射:
  速减饮食(极低热量)   摄入x0.30 —— 适应暴涨, 反弹最重(反例对照!)
  温和热量限制         摄入x0.70
  运动+饮食           摄入x0.65 + 适应抑制 x0.6(运动保代谢)——最优
  GLP-1(司美格鲁肽)    食欲x0.45 [处方]
  维持期行为           适应消退x3 + 摄入x0.80 (长期维持防反弹)

临床锚点: 速减 1 年反弹率 ~80% / 减重 10% 代谢率超预期降 ~15%
(Leibel 1995) / GLP-1 减重 15-20% / 反弹越点(超过起点)现象 /
BMI 分期(24-28 超重 / 28-32 肥胖I / >32 肥胖II)。
"""
from bone_mechanistic import ag_from_age   # 共享 ASR 衰老时钟


class ObesityMechanistic:
    """setpoint 适应模型。时间单位: 年(体重慢变量)。"""

    def __init__(self, params=None, B0=0.20, R0=0.0, A0=0.0,
                 intervention=None):
        p = {
            # 能量正平衡: 致胖环境输入(随龄) - 消耗(被适应 A 压缩!)
            "k_B0": 0.42, "d_B": 0.55, "B_max": 1.30,
            "adapt_block": 0.85,     # A=1 时消耗端只剩 20%
            # 代谢适应: 减重幅度驱动上升; 消退极慢(反弹记忆)
            "k_adapt": 2.20, "d_A": 0.02,
            # setpoint 重置: 长期高负荷驱动; 消退极慢(同族记忆)
            "alpha_R": 0.18, "d_R": 0.03,
            "w0": 58.0, "w_b": 32.0, "w_r": 6.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.B0, self.R0, self.A0 = B0, R0, A0
        self.intervention = dict(intervention or {})

    def _w_of(self, B, R):
        """体重代数映射 (kg, 165cm)。"""
        p = self.p
        return p["w0"] + B * p["w_b"] + R * p["w_r"]

    def dynamics(self, t, A, B, R):
        p = self.p
        ag = self.intervention.get("ag_mult", 1.0)
        # 能量正平衡: 输入(GLP-1/饮食 -> k_B0_mult↓)
        #   - 消耗(被适应压缩: 适应越深, 消耗失效越彻底 → 反弹机制核)
        kB0 = p["k_B0"] * ag * self.intervention.get("k_B0_mult", 1.0)
        consume = p["d_B"] * (1.0 - p["adapt_block"] * A) * B
        dB = kB0 * (1.0 - B / p["B_max"]) - consume
        # 代谢适应: 减重速率(dB<0)驱动上升(运动抑制适应形成);
        #   消退极慢(维持期行为 x3)
        d_adapt = -dB if dB < 0 else 0.0
        k_adapt = p["k_adapt"] * self.intervention.get("k_adapt_mult", 1.0)
        dA = k_adapt * d_adapt * (1.0 - A) \
             - p["d_A"] * self.intervention.get("d_A_mult", 1.0) * A
        # setpoint 重置: 长期高负荷(B>0.6)驱动; 消退极慢
        dR = p["alpha_R"] * max(0.0, B - 0.60) \
             - p["d_R"] * self.intervention.get("d_R_mult", 1.0) * R
        return dA, dB, dR

    def simulate(self, t_end=10.0, dt=0.01):
        A, B, R = self.A0, self.B0, self.R0
        W = self._w_of(B, R)
        traj = [(0.0, A, B, W, R)]
        steps = int(t_end / dt)
        for _ in range(steps):
            dA, dB, dR = self.dynamics(0, A, B, R)
            A = max(min(A + dA * dt, 1.0), 0.0)
            B = max(min(B + dB * dt, 1.3), 0.0)
            R = max(R + dR * dt, 0.0)
            traj.append((round((len(traj)) * dt, 2), A, B,
                         round(self._w_of(B, R), 1), R))
        return traj

    def attractor(self, t_end=10.0, dt=0.01):
        tr = self.simulate(t_end, dt)
        _, A, B, W, R = tr[-1]
        return W, R, A, B


def rebound_demo():
    """速减反弹 vs 运动+饮食维持: 反弹迟滞的核心展示(动态轨迹)。

    场景: BMI30 起点干预 2 年 → 停止干预 3 年 → 对比体重轨迹。
    速减: 适应暴涨 → 停止后反弹越过起点(经典 rebound)。
    运动+饮食: 适应被运动抑制 → 停止后轻微回升但低于起点。
    """
    out = {}
    for name, iv, years in (("速减饮食", {"k_B0_mult": 0.30}, 2.0),
                            ("运动+饮食", {"k_B0_mult": 0.65,
                                          "k_adapt_mult": 0.6}, 2.0)):
        m = ObesityMechanistic(B0=1.0, R0=0.15,
                               intervention=dict(iv))
        m.intervention["ag_mult"] = 1.5
        tr1 = m.simulate(t_end=years, dt=0.02)
        # 停止干预 3 年(适应记忆仍在)
        m2 = ObesityMechanistic(B0=tr1[-1][2], R0=tr1[-1][4],
                                A0=tr1[-1][1])
        m2.intervention["ag_mult"] = 1.5
        tr2 = m2.simulate(t_end=5.0, dt=0.02)
        out[name] = {
            "start": tr1[0][3], "end_intervention": tr1[-1][3],
            "after_stop": tr2[-1][3],
            "rebound_past_start": bool(tr2[-1][3] > tr1[0][3]),
            "adapt_at_stop": round(tr1[-1][1], 2),
        }
    return out


def intervention_matrix(B0=1.0, ag=1.5, years=5.0):
    """干预效应矩阵(5 年体重终态, 含干预后 3 年反弹)。"""
    IVS = {
        "none":      {},
        "速减饮食":    {"k_B0_mult": 0.30},
        "温和热量限制":  {"k_B0_mult": 0.70},
        "运动+饮食":   {"k_B0_mult": 0.65, "k_adapt_mult": 0.6},
        "GLP-1":     {"k_B0_mult": 0.45},     # [处方]
        "维持期行为":   {"d_A_mult": 3.0, "k_B0_mult": 0.80},
    }
    rows = []
    for phase, B0_ in (("超重(BMI27)", 0.50), ("肥胖II(BMI33)", 1.10)):
        m = ObesityMechanistic(B0=B0_)
        m.intervention["ag_mult"] = ag
        row = {"phase": phase, "baseline_w": round(m._w_of(B0_, 0.1), 1),
               "effects": {}}
        for name, iv in IVS.items():
            iv = dict(iv); iv["ag_mult"] = ag
            m1 = ObesityMechanistic(B0=B0_, R0=0.1, intervention=iv)
            tr1 = m1.simulate(t_end=years * 0.6, dt=0.05)
            m2 = ObesityMechanistic(B0=tr1[-1][2], R0=tr1[-1][4],
                                    A0=tr1[-1][1])
            m2.intervention["ag_mult"] = ag
            tr2 = m2.simulate(t_end=years * 0.4, dt=0.05)
            w_final = tr2[-1][3]
            row["effects"][name] = {
                "W_intervene": round(tr1[-1][3], 1),
                "W_final": round(w_final, 1),
                "delta_vs_start": round(w_final - row["baseline_w"], 1),
                "delta_vs_none": None,
                "needs_rx": name == "GLP-1",
            }
        base = row["effects"]["none"]["W_final"]
        for e in row["effects"].values():
            e["delta_vs_none"] = round(e["W_final"] - base, 1)
        rows.append(row)
    return rows


def phase_advice(weight_kg=None, bmi=None, height_m=1.65, age=None,
                 waist=None):
    """体重相期判定 + 干预排序(机制层; 反弹警告为独有输出)。

    bmi 优先; 无 bmi 时由 weight_kg/height_m 计算。腰围可选(腹型
    肥胖独立风险)。**与全部前条件相反**: 这里的首要警告不是"恶化"
    而是"速减适得其反"——机制层输出反弹警告。
    """
    ag = ag_from_age(age) if age else 1.0
    if bmi is None:
        bmi = weight_kg / (height_m ** 2) if weight_kg else None
    bmi = float(bmi)
    B0 = max(0.05, min(1.25, (bmi * height_m ** 2 - 58.0) / 32.0))
    IVS = {
        "速减饮食":    {"k_B0_mult": 0.30},
        "温和热量限制":  {"k_B0_mult": 0.70},
        "运动+饮食":   {"k_B0_mult": 0.65, "k_adapt_mult": 0.6},
        "GLP-1":     {"k_B0_mult": 0.45},
        "维持期行为":   {"d_A_mult": 3.0, "k_B0_mult": 0.80},
    }
    measures = []
    for name, iv in IVS.items():
        iv = dict(iv); iv["ag_mult"] = ag
        m1 = ObesityMechanistic(B0=B0, R0=0.1, intervention=iv)
        tr1 = m1.simulate(t_end=3.0, dt=0.05)
        m2 = ObesityMechanistic(B0=tr1[-1][2], R0=tr1[-1][4],
                                A0=tr1[-1][1])
        m2.intervention["ag_mult"] = ag
        tr2 = m2.simulate(t_end=2.0, dt=0.05)
        w_inf = tr2[-1][3]
        rebound = tr2[-1][3] > tr1[-1][3]
        if name == "速减饮食":
            verdict = ("反弹警告: 停止后体重回升且可能越过起点"
                       "(代谢适应记忆)——速减适得其反")
        elif name == "GLP-1":
            verdict = "显著减重" + ("(需处方; 停药反弹风险)" )
        elif name == "运动+饮食":
            verdict = "推荐: 减重且运动抑制适应, 停止后最稳"
        else:
            verdict = "温和减重"
        measures.append({"name": name, "W_inf": round(w_inf, 1),
                         "rebound_risk": rebound,
                         "needs_rx": name == "GLP-1",
                         "verdict": verdict})
    stage = ("肥胖II" if bmi >= 32 else "肥胖I" if bmi >= 28 else
             "超重" if bmi >= 24 else "正常")
    headline = (f"BMI {stage}: 机制层首要警告是'速减适得其反'——身体会"
                "用代谢适应抵抗减重并把体重拉回 setpoint; 运动+饮食+"
                "维持期行为是机制最优路径")
    if bmi >= 28:
        headline += "(GLP-1 需医生处方)"
    phase = f"{stage}(setpoint 调节)"
    return {"phase": phase, "bmi": round(bmi, 1), "ag": round(ag, 3),
            "measures": measures, "headline": headline,
            "note": "机制层模型推断, 仅供参考, 请遵医嘱"}


def aging_trajectory(start_age=30, end_age=80, frailty=1.0, intervention=None):
    """衰老驱动体重链: ag <- ASR(中年发福 = 致胖输入随龄)。"""
    A, B, R = 0.0, 0.25, 0.0
    obese_age = None
    out = []
    age = start_age
    while age <= end_age:
        m = ObesityMechanistic(A0=A, B0=B, R0=R, intervention=intervention)
        m.intervention["ag_mult"] = ag_from_age(age, frailty)
        W, R2, A2, B2 = m.attractor(t_end=1.0)
        A, B, R = A2, B2, R2
        bmi = W / (1.65 ** 2)
        if obese_age is None and bmi >= 28:
            obese_age = age
        out.append((age, round(W, 1), round(bmi, 1)))
        age += 1
    return out, obese_age


def _demo():
    print("== 1) 反弹迟滞演示(干预 2 年 → 停止 3 年) ==")
    rb = rebound_demo()
    for name, r in rb.items():
        print(f"  [{name}] 起点{r['start']}kg → 干预后{r['end_intervention']}kg"
              f" → 停 5 年后{r['after_stop']}kg"
              f" (适应{r['adapt_at_stop']}"
              f"{' ⚠反弹越过起点' if r['rebound_past_start'] else ' 稳定'})")

    print("\n== 2) 干预效应矩阵(5 年含反弹) ==")
    for row in intervention_matrix():
        print(f"  [{row['phase']}] 基线={row['baseline_w']}kg")
        for name, e in row["effects"].items():
            print(f"    {name:<8} 干预末={e['W_intervene']} 最终={e['W_final']} "
                  f"dvs={e['delta_vs_none']:+}{' [处方]' if e['needs_rx'] else ''}")

    print("\n== 3) 衰老驱动定量链 (ag <- ASR, 30->80 岁) ==")
    traj, ob = aging_trajectory(30, 80)
    print(f"  进入肥胖年龄: {ob}")
    for age, w, bmi in traj:
        if age % 10 == 0 or (ob and age == ob):
            print(f"    {age}岁: W={w}kg BMI={bmi}")

    print("\n== 4) phase_advice 读出 ==")
    r1 = phase_advice(bmi=33, age=45)
    print("  BMI 33:", r1["phase"], "|", r1["headline"][:60])
    m0 = [m for m in r1["measures"] if m["name"] == "速减饮食"][0]
    print("  速减 verdict:", m0["verdict"][:40], "rebound:", m0["rebound_risk"])


if __name__ == "__main__":
    _demo()
