"""糖酵解通路最小原型 — 数字孪生细胞的第一条代谢通路。

10 步酶促反应: 葡萄糖 → 2 丙酮酸 + 2 ATP + 2 NADH
动力学: Michaelis-Menten (v = kcat·E·[S]/(KM+[S]))
参数: 文献锚点 (BRENDA/官方 KM·kcat 数据库)
每参数表面标注: KM ∝ 1/表面互补性 (互补性高→KM 低→高亲和力)

表面组映射: 每个酶 = 场景实体(活性位点补丁 + 变构位点补丁)
  底物结合 = 补丁互补性匹配
  催化 = 匹配后的化学转换(速率由几何+化学决定)
"""
import math
import os

# ── 参数 ──

# 酶浓度 (μM, 文献典型值)
E_CONC = {
    "HK": 0.5, "PGI": 2.0, "PFK": 0.3, "ALDO": 1.0, "TPI": 5.0,
    "GAPDH": 5.0, "PGK": 2.0, "PGM": 1.0, "ENO": 2.0, "PK": 1.0,
}

# 反应参数 (KM: mM, kcat: s⁻¹, 文献 BRENDA 数据库典型值)
REACTIONS = [
    {"step": 1, "enzyme": "HK",   "sub": "GLC",  "prod": ["G6P"],
     "km": 0.05, "kcat": 117, "atp": -1},
    {"step": 2, "enzyme": "PGI",  "sub": "G6P",  "prod": ["F6P"],
     "km": 0.30, "kcat": 350, "atp": 0},
    {"step": 3, "enzyme": "PFK",  "sub": "F6P",  "prod": ["F16BP"],
     "km": 0.10, "kcat": 90, "atp": -1},
    {"step": 4, "enzyme": "ALDO", "sub": "F16BP", "prod": ["DHAP", "GAP"],
     "km": 0.03, "kcat": 8, "atp": 0, "yield": 2},
    {"step": 5, "enzyme": "TPI",  "sub": "DHAP",  "prod": ["GAP"],
     "km": 0.50, "kcat": 8000, "atp": 0},
    {"step": 6, "enzyme": "GAPDH","sub": "GAP",   "prod": ["13BPG"],
     "km": 0.09, "kcat": 120, "atp": 0, "nad": 1},
    {"step": 7, "enzyme": "PGK",  "sub": "13BPG", "prod": ["3PG"],
     "km": 0.30, "kcat": 250, "atp": 1},
    {"step": 8, "enzyme": "PGM",  "sub": "3PG",   "prod": ["2PG"],
     "km": 0.20, "kcat": 800, "atp": 0},
    {"step": 9, "enzyme": "ENO",  "sub": "2PG",   "prod": ["PEP"],
     "km": 0.04, "kcat": 200, "atp": 0},
    {"step": 10, "enzyme": "PK",  "sub": "PEP",   "prod": ["PYR"],
     "km": 0.20, "kcat": 400, "atp": 1},
]

METABOLITES = ["GLC", "G6P", "F6P", "F16BP", "DHAP", "GAP",
               "13BPG", "3PG", "2PG", "PEP", "PYR"]

# 初始浓度 (mM)
INIT = {
    "GLC": 5.0,   # 生理血糖
    "G6P": 0.1, "F6P": 0.1, "F16BP": 0.05,
    "DHAP": 0.02, "GAP": 0.02, "13BPG": 0.001,
    "3PG": 0.05, "2PG": 0.01, "PEP": 0.02, "PYR": 0.1,
}

# 表面互补性标注 (KM 越低 → 互补性越高 → 亲和力越强)
def surface_annotation(step):
    r = REACTIONS[step - 1]
    km = r["km"]
    if km < 0.1:
        return "高互补性(结合面精确匹配)"
    elif km < 0.3:
        return "中互补性(结合面部分匹配)"
    return "低互补性(结合面广谱匹配)"


# ── 动力学 ──

def rate(step_idx, sub_conc):
    """Michaelis-Menten 速率: v = kcat·E·[S]/(KM+[S])。"""
    r = REACTIONS[step_idx]
    km, kcat = r["km"], r["kcat"]
    e = E_CONC[r["enzyme"]]
    return kcat * e * sub_conc / (km + sub_conc)


def derivatives(concs):
    """糖酵解 ODE 右端项。"""
    d = {m: 0.0 for m in METABOLITES}
    # 输入: 恒定葡萄糖供应
    d["GLC"] += 0.01  # mM/s 基线供应(生理范围)

    for si, r in enumerate(REACTIONS):
        sub = r["sub"]
        s_conc = max(concs.get(sub, 0.0), 0.0)
        v = rate(si, s_conc)
        d[sub] -= v
        prods = r["prod"]
        n_yield = r.get("yield", 1)
        for pr in prods:
            d[pr] += v * n_yield / len(prods)
    # 丙酮酸出口(TCA 循环消耗)
    d["PYR"] -= 0.1 * concs.get("PYR", 0.0)
    return d


def simulate(t_end=600.0, dt=0.01):
    """Euler 积分。"""
    concs = dict(INIT)
    n_steps = int(t_end / dt)
    trajectory = [{"t": 0, **{m: round(concs[m], 4) for m in METABOLITES}}]
    for step in range(n_steps):
        d = derivatives(concs)
        for m in METABOLITES:
            concs[m] = max(concs[m] + d[m] * dt, 0.0)
        if (step + 1) % int(1.0 / dt) == 0:
            trajectory.append({"t": round((step + 1) * dt, 0),
                               **{m: round(concs[m], 4) for m in METABOLITES}})
    return trajectory, concs


def steady_state_flux(concs):
    """稳态通量: 每步的速率。"""
    fluxes = []
    for si, r in enumerate(REACTIONS):
        s_conc = max(concs.get(r["sub"], 0.0), 0.0)
        fluxes.append(round(rate(si, s_conc), 3))
    return fluxes


def atp_yield(concs):
    """ATP 产量: 上下游 ATP 差。"""
    atp_consumed = (rate(0, concs["GLC"]) +
                    rate(2, concs["F6P"]))
    atp_produced = (rate(6, concs["13BPG"]) +
                    rate(9, concs["PEP"]))
    return round(atp_produced - atp_consumed, 3)
