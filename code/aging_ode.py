#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""衰老的生成-清除 ODE(思想站点《超越指数》附录 B 实施)。

  自噬储备 A:  dA/dt = k_regen·I·(1 − A) − d_age·A − k_decline·S·A
  衰老负荷 S:  dS/dt = k_sen·S·(1 + κ·S) + d_in·(1 − A) − k_clear·A

- A: 自噬/修复储备(归一), S: 衰老负荷(归一), 时间单位=年, 起始 25 岁。
- I(t): 干预(生活方式/药物), 一等公民——指数模型结构性装不下的部分。
- SASP 环: k_decline·S·A(衰老负荷压制自噬)——自加速的正环。
- 读出: ASR_ratio = A/S(定标使 25 岁 = 5.0, 与 ASR(age) 曲线同尺度)。

Gompertz 一致性校验: 无人干预(I=0)的均值轨迹须复现
ASR(age) = max(0.3, 5.0·exp(-0.06·(age-25)))——指数降级为验证基线。
平台(0.3)不是硬截断, 而是 A_floor 下清除-自增殖平衡的涌现稳态。

干预(乘数, 与全系统干预矩阵同构):
  运动(regen_mult↑) / 雷帕霉素(sen_mult↓) / 热量限制(d_in_mult↓, clear_mult↑)。
"""
import math

# Gompertz 基线(指数降级为校准目标, 非模型)
GOMP_A, GOMP_B, GOMP_FLOOR, GOMP_AGE0 = 5.0, 0.06, 0.3, 25.0


def gompertz_target(age):
    """现有 ASR 指数曲线(校准目标/对照基线)。"""
    return max(GOMP_FLOOR, GOMP_A * math.exp(-GOMP_B * (age - GOMP_AGE0)))


DEFAULTS = {
    "k_sen": 0.050,     # S 自增殖率 /年(ratio稳态 = k_sen/k_clear)
    "kappa": 0.30,      # SASP 自催化(轻微)
    "k_clear": 0.167,   # 质量作用清除(rate = k_clear·A·S; 定标 ratio*=0.3)
    "d_in": 0.010,      # 本底损伤产生(小, 保 ratio* = k_sen/k_clear 近似)
    "d_age": 0.015,     # A 年龄本底衰减 /年
    "k_decline": 0.15,  # S 压制 A 系数(SASP 环, 后期加速)
    "k0": 0.100,        # A 本底再生 /年(青年功能终生维持)
    "k_regen": 0.60,    # I 驱动的 A 再生率 /年
    "A_floor": 0.05,    # 生命维持最低自噬
}


class AgingODE:
    """衰老双群体 ODE。I(t) 经 intervention 乘数进入(缺省无人干预)。"""

    def __init__(self, params=None, intervention=None,
                 A0=0.90, S0=0.18, age_start=GOMP_AGE0):
        p = dict(DEFAULTS)
        if params:
            p.update(params)
        self.p = p
        self.A0, self.S0 = A0, S0
        self.age_start = age_start
        # I(t) 乘数(与全系统干预矩阵同构)
        iv = {"regen_mult": 0.0, "sen_mult": 1.0,
              "d_in_mult": 1.0, "clear_mult": 1.0}
        if intervention:
            iv.update(intervention)
        self.iv = iv

    def dynamics(self, A, S):
        p = self.p
        dA = ((p["k0"] + p["k_regen"] * self.iv["regen_mult"]) * (1.0 - A)
              - p["d_age"] * A
              - p["k_decline"] * S * A)
        dS = (p["k_sen"] * self.iv["sen_mult"] * S * (1.0 + p["kappa"] * S)
              + p["d_in"] * self.iv["d_in_mult"]
              - p["k_clear"] * self.iv["clear_mult"] * A * S)
        return dA, dS

    def simulate(self, years=70.0, dt=0.25):
        """年轨迹: [(age, A, S, ratio=A/S), ...]。A 有 A_floor, S 有正下限。"""
        p = self.p
        A, S = self.A0, self.S0
        out = [(self.age_start, A, S, A / max(S, 1e-6))]
        steps = int(years / dt)
        for _ in range(steps):
            dA, dS = self.dynamics(A, S)
            A = max(A + dA * dt, p["A_floor"])
            S = max(S + dS * dt, 0.01)
            age = self.age_start + len(out) * dt
            out.append((round(age, 2), A, S, A / max(S, 1e-6)))
        return out

    def ratio_at(self, age, dt=0.25):
        """给定年龄的 ASR_ratio(从 age_start 积分)。"""
        tr = self.simulate(age - self.age_start, dt)
        return tr[-1][3]


IVS = {
    "无人干预": {},
    "运动": {"regen_mult": 2.5},
    "雷帕霉素": {"sen_mult": 0.70},
    "热量限制": {"d_in_mult": 0.60, "clear_mult": 1.30},
    "联合干预": {"regen_mult": 2.5, "sen_mult": 0.70,
                 "d_in_mult": 0.60, "clear_mult": 1.30},
}


def _iter_product(lists):
    out = [[]]
    for pool in lists:
        out = [x + [v] for x in out for v in pool]
    return out


def calibrate(verbose=False):
    """Gompertz 一致性定标: 网格搜索参数使 I=0 轨迹复现指数曲线(log 空间)。

    passed 判据: 7 个年龄点 log 空间 RMSE < 0.35(形状对齐, 含平台涌现)。
    """
    ages = [25, 35, 45, 55, 65, 75, 95]
    targets = [gompertz_target(a) for a in ages]
    grid = {
        "k_sen": (0.035, 0.050, 0.070),
        "kappa": (0.10, 0.30, 0.60),
        "k_clear": (0.12, 0.167, 0.24),
        "d_in": (0.005, 0.010, 0.020),
        "d_age": (0.008, 0.015, 0.025),
        "k_decline": (0.05, 0.15, 0.30),
        "k0": (0.05, 0.10, 0.18),
    }
    keys = list(grid)
    best = None
    for combo in _iter_product([grid[k] for k in keys]):
        params = dict(zip(keys, combo))
        m = AgingODE(params=params)
        tr = m.simulate(70.0)
        idx = [int(round((a - 25) / 0.25)) for a in ages]
        model = [tr[min(i, len(tr) - 1)][3] for i in idx]
        se = sum((math.log(max(r, 1e-3)) - math.log(t)) ** 2
                 for r, t in zip(model, targets))
        rmse = math.sqrt(se / len(ages))
        if best is None or rmse < best["rmse_log"]:
            best = dict(params=params, rmse_log=rmse, model=model,
                        targets=targets, ages=ages)
    best["passed"] = bool(best["rmse_log"] < 0.35)
    if verbose:
        print(f"[calibrate] rmse_log={best['rmse_log']:.3f} "
              f"passed={best['passed']} params={best['params']}")
        for a, mm, tt in zip(best["ages"], best["model"], best["targets"]):
            print(f"  age {a:2d}: model {mm:5.2f} vs gompertz {tt:5.2f}")
    return best


def intervention_demo(best_params=None):
    """可证伪预测 1/4 的模型化展示: 干预使轨迹偏离 Gompertz 基线。"""
    params = best_params or {}
    rows = []
    for name, iv in IVS.items():
        m = AgingODE(params=params, intervention=iv)
        tr = m.simulate(50.0)
        a75 = tr[int(round(50 / 0.25))][3]     # 75 岁 ratio
        g75 = gompertz_target(75)
        rows.append({"name": name, "ratio_75": round(a75, 2),
                     "vs_gompertz": round(a75 / g75, 2),
                     "deviation": bool(a75 / g75 - 1.0 > 0.05)})
    return rows


def relapse_demo(best_params=None):
    """可证伪预测 2: 停训反弹——运动 40 年后停训, 衰老加速超基线。"""
    params = best_params or {}
    m_none = AgingODE(params=params)
    m_ex = AgingODE(params=params, intervention={"regen_mult": 2.5})
    tr_ex = m_ex.simulate(40.0, dt=0.25)          # 25→65 岁运动
    i_stop = int(round(40 / 0.25))
    A_stop, S_stop = tr_ex[i_stop][1], tr_ex[i_stop][2]
    m_stop = AgingODE(params=params, A0=A_stop, S0=S_stop)   # 65 岁停训
    tr_stop = m_stop.simulate(10.0, dt=0.25)                 # 65→75
    r_none = m_none.simulate(50.0, dt=0.25)[-1][3]           # 从未运动 75 岁
    r_stop = tr_stop[-1][3]
    return {"never_exercised_75": round(r_none, 2),
            "exerciser_at_65": round(tr_ex[i_stop][3], 2),
            "stopped_75": round(r_stop, 2),
            "rebound_below_baseline": bool(r_stop < r_none)}


def ag_bridge_demo(best_params=None):
    """阶段 1 并联: ag_from_ode(无干预) vs 指数 ag 对照。"""
    params = best_params or {}
    m = AgingODE(params=params)
    out = []
    for age in (50, 60, 70, 80):
        r_now = m.ratio_at(age)
        r_ref = m.ratio_at(50)
        ag_ode = r_ref / r_now
        ag_exp = gompertz_target(50) / gompertz_target(age)
        out.append({"age": age, "ag_ode": round(ag_ode, 2),
                    "ag_exp": round(ag_exp, 2),
                    "delta": round(ag_ode - ag_exp, 2)})
    return out


def _demo():
    print("=== Gompertz 一致性定标 ===")
    best = calibrate(verbose=True)
    print("\n=== 干预矩阵(75 岁 ratio, Gompertz 基线=%.2f) ==="
          % gompertz_target(75))
    for row in intervention_demo(best["params"]):
        dev = "偏离基线✓" if row["deviation"] else "≈基线"
        print(f"  {row['name']:8s}: {row['ratio_75']:6.2f} "
              f"({row['vs_gompertz']:.2f}x, {dev})")
    print("\n=== 停训反弹(可证伪预测 2) ===")
    print(relapse_demo(best["params"]))
    print("\n=== ag_from_ode 并联对照(无干预一致性) ===")
    for row in ag_bridge_demo(best["params"]):
        print(f"  age {row['age']}: ag_ode={row['ag_ode']:5.2f} "
              f"ag_exp={row['ag_exp']:5.2f} (Δ={row['delta']:+.2f})")


if __name__ == "__main__":
    _demo()