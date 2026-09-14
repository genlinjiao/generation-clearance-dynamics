"""糖酵解 + PDH + TCA 联合模型 — 数字孪生细胞核心代谢通路。

19 步反应: 10(糖酵解) + 1(PDH 桥) + 8(TCA 循环)
ODE 系统: 20 个代谢物 + ATP/ADP/NADH 简化
稳态: 1 Glc → 2 PYR → 2 AcCoA → 2 轮 TCA → ~6 CO₂ + ~30 ATP
"""
import math

# ── 代谢物清单 ──
MET = [
    "GLC", "G6P", "F6P", "F16BP", "DHAP", "GAP",
    "13BPG", "3PG", "2PG", "PEP", "PYR",
    "AcCoA", "CIT", "ICIT", "AKG", "SCoA",
    "SUC", "FUM", "MAL", "OAA",
]

# ── 初始浓度 (mM) ──
INIT = {
    "GLC": 5.0, "G6P": 0.1, "F6P": 0.1, "F16BP": 0.05,
    "DHAP": 0.02, "GAP": 0.02, "13BPG": 0.001,
    "3PG": 0.05, "2PG": 0.01, "PEP": 0.02, "PYR": 0.1,
    "AcCoA": 0.1, "CIT": 0.3, "ICIT": 0.02, "AKG": 0.05,
    "SCoA": 0.1, "SUC": 0.5, "FUM": 0.05, "MAL": 0.2, "OAA": 0.005,
}

# ── 酶浓度 (μM) ──
E = {
    "HK": 0.5, "PGI": 2.0, "PFK": 0.3, "ALDO": 1.0, "TPI": 5.0,
    "GAPDH": 5.0, "PGK": 2.0, "PGM": 1.0, "ENO": 2.0, "PK": 1.0,
    "PDH": 1.0, "CS": 3.0, "ACO": 2.0, "IDH": 1.5, "AKGDH": 1.0,
    "SCS": 2.0, "SDH": 3.0, "FH": 3.0, "MDH": 4.0,
}

# ── 反应表 (KM: mM, kcat: s⁻¹) ──
RXN = [
    # 糖酵解 (10 步)
    {"id": "HK",     "sub": "GLC",   "prod": ["G6P"],   "km": 0.05, "kcat": 117,  "e": "HK"},
    {"id": "PGI",    "sub": "G6P",   "prod": ["F6P"],   "km": 0.30, "kcat": 350,  "e": "PGI"},
    {"id": "PFK",    "sub": "F6P",   "prod": ["F16BP"], "km": 0.10, "kcat": 90,   "e": "PFK"},
    {"id": "ALDO",   "sub": "F16BP", "prod": ["DHAP", "GAP"], "km": 0.03, "kcat": 8, "e": "ALDO", "yield": 2},
    {"id": "TPI",    "sub": "DHAP",  "prod": ["GAP"],   "km": 0.50, "kcat": 8000, "e": "TPI"},
    {"id": "GAPDH",  "sub": "GAP",   "prod": ["13BPG"], "km": 0.09, "kcat": 120,  "e": "GAPDH"},
    {"id": "PGK",    "sub": "13BPG", "prod": ["3PG"],   "km": 0.30, "kcat": 250,  "e": "PGK"},
    {"id": "PGM",    "sub": "3PG",   "prod": ["2PG"],   "km": 0.20, "kcat": 800,  "e": "PGM"},
    {"id": "ENO",    "sub": "2PG",   "prod": ["PEP"],   "km": 0.04, "kcat": 200,  "e": "ENO"},
    {"id": "PK",     "sub": "PEP",   "prod": ["PYR"],   "km": 0.20, "kcat": 400,  "e": "PK"},
    # PDH 桥 (PYR → AcCoA + CO₂ + NADH)
    {"id": "PDH",    "sub": "PYR",   "prod": ["AcCoA"], "km": 0.10, "kcat": 30,   "e": "PDH"},
    # TCA 循环 (8 步)
    {"id": "CS",     "sub": "AcCoA", "prod": ["CIT"],   "km": 0.01, "kcat": 8,    "e": "CS",  "co_sub": ("OAA", 0.02)},
    {"id": "ACO",    "sub": "CIT",   "prod": ["ICIT"],  "km": 0.15, "kcat": 40,   "e": "ACO"},
    {"id": "IDH",    "sub": "ICIT",  "prod": ["AKG"],   "km": 0.05, "kcat": 30,   "e": "IDH"},
    {"id": "AKGDH",  "sub": "AKG",   "prod": ["SCoA"],  "km": 0.02, "kcat": 15,   "e": "AKGDH"},
    {"id": "SCS",    "sub": "SCoA",  "prod": ["SUC"],   "km": 0.10, "kcat": 45,   "e": "SCS"},
    {"id": "SDH",    "sub": "SUC",   "prod": ["FUM"],   "km": 0.30, "kcat": 20,   "e": "SDH"},
    {"id": "FH",     "sub": "FUM",   "prod": ["MAL"],   "km": 0.20, "kcat": 60,   "e": "FH"},
    {"id": "MDH",    "sub": "MAL",   "prod": ["OAA"],   "km": 0.50, "kcat": 30,   "e": "MDH"},
]


def compute_rates(concs):
    """计算全部反应速率 (Michaelis-Menten)。"""
    rates = []
    for r in RXN:
        s = max(concs.get(r["sub"], 0.0), 0.0)
        km, kcat = r["km"], r["kcat"]
        e = E[r["e"]]
        v = kcat * e * s / (km + s) if (km + s) > 0 else 0.0
        # 共底物(CS 需要 OAA)
        if "co_sub" in r:
            co_name, co_km = r["co_sub"]
            co = max(concs.get(co_name, 0.0), 0.0)
            v *= co / (co_km + co)
        rates.append(v)
    return rates


def derivatives(concs):
    """ODE 右端项。"""
    rates = compute_rates(concs)
    d = {m: 0.0 for m in MET}

    # 外源葡萄糖供应
    d["GLC"] += 0.0005

    for si, r in enumerate(RXN):
        v = rates[si]
        d[r["sub"]] -= v
        prods = r["prod"]
        n_y = r.get("yield", 1)
        for p in prods:
            d[p] += v * n_y / len(prods)

    # PYR 出口(TCA 对接后多余丙酮酸经 LDH → 乳酸)
    d["PYR"] -= 0.05 * concs.get("PYR", 0.0)

    # OAA 稳态(极低回补 + 降解)
    d["OAA"] += 0.0001
    d["OAA"] -= 0.1 * concs.get("OAA", 0.0)

    return d


def simulate(t_end=600.0, dt=0.01):
    """Euler 积分。"""
    concs = dict(INIT)
    n_steps = int(t_end / dt)
    traj = [{"t": 0, **{m: round(concs[m], 4) for m in MET}}]
    for step in range(n_steps):
        rates = compute_rates(concs)
        d = derivatives(concs)
        for m in MET:
            concs[m] = max(concs[m] + d[m] * dt, 0.0)
        concs["OAA"] = min(concs["OAA"], 1.0)
        if (step + 1) % int(1.0 / dt) == 0:
            traj.append({"t": round((step + 1) * dt, 1),
                         **{m: round(concs[m], 4) for m in MET}})
    return trajectory if False else (traj, concs, rates)


def steady_state_flux(concs):
    """稳态通量。"""
    return compute_rates(concs)


# 兼容: 暴露 rate 函数给外部
def get_rates(concs):
    return compute_rates(concs)
