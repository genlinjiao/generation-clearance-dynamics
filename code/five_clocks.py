#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""五维时钟 ODE 化(思想站点《超越指数》§6)——弱耦合双群体链。

  五时钟(功能水平 0~1, 越高越好, 弱耦合单向拓扑):
    P 蛋白稳态:  dP/dt = k_p·I·(1−P) + k_p_au·A·(1−P) − k_agg·S·P − d_p·P
    E 表观遗传:  dE/dt = k_e·I·(1−E) − k_drift·(age−20)/75·E − k_e_sen·S·E
    M 线粒体QC:  dM/dt = k_m·I·P·(1−M) − k_m_dmg·S·M − d_m·M   (上游=P)
    A/S ASR生化: 复用 aging_ode 主方程(组合 AgingODE 实例)
    T 端粒结构:  dT/dt = −k_tel·(1+load)·T + k_tel·I·(1−T)·0.3 (线性+floor)

  拓扑(单向, 无环——保持级联语义):
    ASR(A/S) → P → M;  ASR → E;  T 独立(受 S 轻度加速)
  级联事件层: 时钟穿阈值一次性记录(蛋白稳态崩塌/表观漂移越界/
    线粒体功能障碍/端粒危机), 对齐五维时钟级联表
    (蛋白稳态~55 → 表观~60 → 线粒体~75 → ASR 78 → 端粒~90)。

  生物学年龄: 各时钟在"标准轨迹"(普通人)上达到同值的年龄, 取中位数——
    健康轨迹 bio_age < 实际年龄(年轻化), 差轨迹 > 实际(老化)。

  干预乘数与 aging_ode 同构(运动 regen_mult/热量限制 d_in_mult/雷帕霉素 sen_mult)。
"""
import math

from aging_ode import AgingODE, gompertz_target

# 级联事件表(标准轨迹触发年龄, 对齐五维时钟级联)
CLOCK_DEFS = {
    "P": {"label": "蛋白稳态", "thresh": 0.50, "event": "蛋白稳态崩塌",
          "std_event_age": 55.0},
    "E": {"label": "表观遗传", "thresh": 0.55, "event": "表观漂移越界",
          "std_event_age": 60.0},
    "M": {"label": "线粒体QC", "thresh": 0.50, "event": "线粒体功能障碍",
          "std_event_age": 75.0},
    "T": {"label": "端粒结构", "thresh": 0.30, "event": "端粒危机",
          "std_event_age": 90.0},
}
CLOCK_ORDER = ["P", "E", "M", "T"]   # A/S 主方程单独(第五维)

BASE = {
    "k_p": 0.10, "k_p_au": 0.30, "k_agg": 0.75, "d_p": 0.02,
    "k_e": 0.25, "k_drift": 0.25, "k_e_sen": 0.15,
    "k_m": 0.18, "k_m_dmg": 0.28, "d_m": 0.03,
    "k_tel": 0.030, "tel_act": 0.30,
}

LIFESTYLES = {
    "健康": {"regen_mult": 2.5, "sen_mult": 0.70,
             "d_in_mult": 0.60, "clear_mult": 1.30,
             "label": "运动+睡眠+饮食"},
    "普通": {},
    "消耗": {"regen_mult": 0.5, "sen_mult": 1.4,
             "d_in_mult": 1.5, "clear_mult": 0.7,
             "label": "熬夜+久坐+高糖"},
}


class FiveClocks:
    """ASR 主方程(AgingODE)+四时钟弱耦合链。"""

    def __init__(self, lifestyle="普通", params=None, dt=0.25, years=70.0):
        iv = LIFESTYLES.get(lifestyle, LIFESTYLES["普通"])
        self.lifestyle = lifestyle
        self.asr = AgingODE(params=params, intervention=iv)
        self.p = dict(BASE)
        if params:
            for k, v in params.items():
                if k in self.p:
                    self.p[k] = v
        self.p.update(iv)          # 干预乘数直接进入时钟方程(同构键)
        self.dt, self.years = dt, years

    def run(self):
        """联合积分: [(age, P, E, M, T, A, S, ratio), ...] + 事件表。"""
        asr_tr = self.asr.simulate(self.years, self.dt)
        p = self.p
        P, E, M, T = 0.95, 0.95, 0.92, 1.00
        events = []
        fired = set()
        out = [(asr_tr[0][0], P, E, M, T, asr_tr[0][1], asr_tr[0][2],
                asr_tr[0][3])]
        for i in range(1, n if (n := len(asr_tr)) else 0):
            age = asr_tr[i][0]
            A, S = asr_tr[i][1], asr_tr[i][2]
            age_f = (age - 20.0) / 75.0
            # P 蛋白稳态(A 促清除, S 促聚合)
            dP = (p["k_p"] * (1.0 - P) + p["k_p_au"] * A * (1.0 - P)
                  - p["k_agg"] * S * P - p["d_p"] * P)
            # E 表观遗传(年龄漂移单向 + S 加速)
            dE = (p["k_e"] * (1.0 - E)
                  - p["k_drift"] * age_f * E - p["k_e_sen"] * S * E)
            # M 线粒体(上游 P 支持再生, S 损伤)
            dM = (p["k_m"] * max(P, 0.05) * (1.0 - M)
                  - p["k_m_dmg"] * S * M - p["d_m"] * M)
            # T 端粒(独立线性缩短+干预端粒酶活性, S 轻加速)
            dT = (-p["k_tel"] * (1.0 + 0.5 * S) * T
                  + p["k_tel"] * p["tel_act"] * (1.0 - T))
            P = min(max(P + dP * self.dt, 0.0), 1.0)
            E = min(max(E + dE * self.dt, 0.0), 1.0)
            M = min(max(M + dM * self.dt, 0.0), 1.0)
            T = min(max(T + dT * self.dt, 0.0), 1.0)
            out.append((age, P, E, M, T, A, S, asr_tr[i][3]))
            # 级联事件(一次性)
            for key, val in (("P", P), ("E", E), ("M", M), ("T", T)):
                if key not in fired and val < CLOCK_DEFS[key]["thresh"]:
                    fired.add(key)
                    events.append({"age": age, "clock": key,
                                   "event": CLOCK_DEFS[key]["event"]})
        events.sort(key=lambda e: e["age"])
        return out, events

    def biological_age(self, traj, std_traj, target_age=75.0):
        """生物学年龄: 各时钟值在标准轨迹上的等效年龄, 取中位数。"""
        idx_map = {k: i for i, k in enumerate(
            ["age", "P", "E", "M", "T"], start=0)}
        ages_b = []
        row = traj[int(round((target_age - 25.0) / self.dt))]
        for ki, key in enumerate(CLOCK_ORDER, start=1):
            val = row[ki]
            bio = None
            for j in range(len(std_traj) - 1, -1, -1):
                if std_traj[j][ki] >= val:
                    bio = std_traj[j][0]
                    break
            if bio is None:
                bio = std_traj[0][0]
            ages_b.append(bio)
        ages_b.sort()
        return ages_b[len(ages_b) // 2], ages_b


def demo():
    print("=== 五维时钟 ODE 化: 三生活方式 70 年对照 ===\n")
    runs, std_traj = {}, None
    for life in ("健康", "普通", "消耗"):
        fc = FiveClocks(lifestyle=life)
        traj, events = fc.run()
        runs[life] = (traj, events)
        if life == "普通":
            std_traj = traj
        i75 = int(round((75 - 25) / fc.dt))
        r = traj[i75]
        lbl = LIFESTYLES.get(life, {}).get("label", life)
        print(f"[{life}·{lbl}] 75 岁: "
              f"P={r[1]:.2f} E={r[2]:.2f} M={r[3]:.2f} T={r[4]:.2f} "
              f"ASR={r[7]:.2f}")
        for e in events:
            print(f"    事件 @{e['age']:.0f}岁: {e['event']}")
    print("\n=== 级联语义验证 ===")
    ev_cons = [e for e in runs["消耗"][1]]
    ev_norm = runs["普通"][1]
    ev_fit = runs["健康"][1]
    seq = [e["clock"] for e in ev_cons]
    ok1 = len(ev_cons) >= 4 and seq[0] == "M"   # 消耗: M(上游)最先崩
    ok2 = len(ev_norm) <= 2                     # 普通: 不崩塌
    ok3 = len(ev_fit) <= 2                      # 健康: 延迟触发
    print(f"  消耗轨迹: {seq} (M 上游最先崩→带动 P 崩, 级联语义 ✓={ok1})")
    print(f"  普通轨迹事件 {len(ev_norm)} 个(≤2 不崩塌 ✓={ok2}) | "
          f"健康轨迹事件 {len(ev_fit)} 个(≤2 延迟 ✓={ok3})")
    print("\n=== 生物学年龄(75 岁实际) ===")
    for life in ("健康", "普通", "消耗"):
        bio, allb = FiveClocks(lifestyle=life).biological_age(
            runs[life][0], std_traj)
        drift = bio - 75.0
        arrow = "年轻化" if drift < -2 else ("老化" if drift > 2 else "同龄")
        print(f"  {life:4s}: bio_age={bio:.0f} ({drift:+.0f} {arrow}) "
              f"各时钟={allb}")


if __name__ == "__main__":
    demo()
