#!/usr/bin/env python3
"""
immune_editing_three_phase.py — L2 漏洞修复: 免疫编辑三阶段 supp(T)

问题 (审计 L2, 见 docs/KOS_泛癌代谢模型_实验数据支持度评价_思想站点_20260817.md):
  原 supp(T) 为单调 Hill 饱和函数 supp_min + (supp_max-supp_min)·T/(T+T_half),
  把免疫-肿瘤关系压缩为"随尺寸单调逃逸"单一自由度. 但真实关系是免疫编辑
  三阶段 (Dunn 2002: elimination → equilibrium → escape):
    - 消除段: 小肿瘤免疫监视强 (supp 低)
    - 平衡段: 中等肿瘤免疫-肿瘤相持 (supp 平台, 既不清除也未逃逸)
    - 逃逸段: 大肿瘤免疫抑制成熟 (supp 快速饱和)
  单调函数无法表达"平衡段", 而这正是横断面 CPTAC 校准失败
  (免疫轴 vs T 分期 ρ≈0) 的潜在解释: 横断面样本落在平衡段 → 免疫指标
  与尺寸无单调相关.

修复: 平台型三段分段 supp(T) (免疫编辑三阶段的定量语义):
  消除段 (T < T_elim): 免疫监视强, supp 从 supp_min 快速升至 supp_bal
  平衡段 (T_elim ≤ T ≤ T_esc): supp = supp_bal 平台 (≈supp_crit)
      → 净生长率 dT/dt ≈ 0 的宽带 = 免疫-肿瘤相持 (既不清除也未逃逸)
  逃逸段 (T > T_esc): 免疫抑制成熟, supp 快速升至 supp_max (免疫失效)
  平台是"相持"的关键: 平衡段内 supp 与 T 无关 → 横断面相关被压低,
  解释 CPTAC 校准失败 (ρ≈0) 的结构性根源.

可检验预测:
  1. 平衡段内免疫-肿瘤相持 (dT/dt≈0 的尺寸带) → "检测即治愈"窗口 = 消除段
  2. 横断面数据在平衡段测不到 supp-T 单调相关 (解释 CPTAC 失败)
  3. T_crit 从"唯一点"变为"进入平衡段的临界尺寸"

运行: py310 python3 -u immune_editing_three_phase.py
落盘: md_p1_work/immune_editing_three_phase.json
"""
import json
import math
import os
import sys

import numpy as np

_DIR = os.path.dirname(os.path.abspath(__file__))
if _DIR not in sys.path:
    sys.path.insert(0, _DIR)
WORK = os.path.join(_DIR, "md_p1_work")

# ═══ 基础参数 (与 immune_clearance_by_size.py 一致) ═══
R_GROWTH = 0.020          # 肿瘤生长率 /天
K_CAP = 1e12              # 承载量
K_IMM = 0.050             # 基础免疫杀伤率 /天
PD1_ENH = 2.0             # PD-1 增强
SUPP_MIN = 0.10           # 消除段免疫逃逸 (小肿瘤近热)
SUPP_MAX = 0.95           # 逃逸段免疫逃逸 (大肿瘤冷)
T_HALF = 1e9              # (原单调函数半饱和尺寸, 保留供对比)
CLEARANCE = 1e5
T_END = 730.0
DT = 0.1

# ═══ 三阶段参数 (免疫编辑) ═══
T_ELIM = 3e8              # 消除→平衡 转变尺寸 (≈进入临床可检测范围)
T_ESC = 3e11              # 平衡→逃逸 转变尺寸 (大肿瘤免疫逃逸成熟)
SUPP_BAL = 0.58           # 平衡段免疫逃逸平台 ≈ supp_crit(0.60) 附近:
                         #   略低于判据使平衡段内净生长率 dT/dt≈0 (相持带横跨翻转点),
                         #   免疫既不能清零也未完全失效 — 这是"平衡"的定量语义
K_ELIM = 3.0              # 消除→平衡 转变陡度 (陡: 快速进入平台)
K_ESC = 8.0               # 平衡→逃逸 转变陡度 (更陡: 逃逸是快速过程)
                         #  T_ELIM(8.5) 与 T_ESC(11.5) 间距 ~3 log10 → 中间为平台区


def logistic(x: float, x0: float, k: float) -> float:
    if x <= 0:
        return 0.0
    z = -k * (math.log10(x) - math.log10(x0))
    if z > 700:
        return 0.0
    if z < -700:
        return 1.0
    return 1.0 / (1.0 + math.exp(z))


def supp_hill(t: float) -> float:
    """原单调 Hill (对照)"""
    return SUPP_MIN + (SUPP_MAX - SUPP_MIN) * t / (t + T_HALF)


def supp_edit3(t: float) -> float:
    """免疫编辑三阶段 supp(T): 消除(幂律)→平衡(平台)→逃逸(logistic 陡升)

    平衡段 supp=supp_bal≈supp_crit 使净生长率≈0 → 免疫-肿瘤相持宽带.
    三段用 logistic 平滑连接, 消除段以 x_elim 为中心缓慢逼近平台.
    """
    elim = (SUPP_BAL - SUPP_MIN) * logistic(t, T_ELIM, K_ELIM)
    esc = (SUPP_MAX - SUPP_BAL) * logistic(t, T_ESC, K_ESC)
    return SUPP_MIN + elim + esc


def supp_crit(pd1: bool = False) -> float:
    """免疫杀伤=生长的逃逸判据: supp_crit = 1 - r/(k_imm·enh)"""
    enh = PD1_ENH if pd1 else 1.0
    return 1.0 - R_GROWTH / (K_IMM * enh)


def find_tcrit(supp_fn, pd1: bool = False, lo=1e4, hi=1e12) -> float:
    """数值二分求 supp(T)=supp_crit 的 T (进入平衡段/逃逸段的临界)"""
    crit = supp_crit(pd1)
    if supp_fn(lo) > crit:
        return 0.0
    if supp_fn(hi) < crit:
        return float("inf")
    a, b = lo, hi
    for _ in range(100):
        m = math.sqrt(a * b)  # 对数二分
        if supp_fn(m) < crit:
            a = m
        else:
            b = m
    return math.sqrt(a * b)


def equilibrium_band(supp_fn) -> dict:
    """平衡段: dT/dt≈0 的尺寸带 (免疫-肿瘤相持区)
    判据: 净生长率 g(T) = r·(1-T/K) - k_imm·(1-supp(T)) 符号翻转区间"""
    ts = np.logspace(5, 12, 2000)
    g = []
    for t in ts:
        s = supp_fn(t)
        net = R_GROWTH * (1 - t / K_CAP) - K_IMM * (1 - s)
        g.append(net)
    # 相持带 = |net| 很小且净生长率接近 0 的连续区
    absg = np.abs(np.array(g))
    thresh = 0.002  # /天, 生长率阈值的 ~10%
    in_band = absg < thresh
    # 找最大连续带
    bands = []
    start = None
    for i, v in enumerate(in_band):
        if v and start is None:
            start = i
        elif not v and start is not None:
            bands.append((start, i - 1))
            start = None
    if start is not None:
        bands.append((start, len(in_band) - 1))
    if not bands:
        return {"exists": False}
    lo_i, hi_i = max(bands, key=lambda b: b[1] - b[0])
    return {"exists": True,
            "t_lo": float(ts[lo_i]), "t_hi": float(ts[hi_i]),
            "t_lo_log10": round(math.log10(ts[lo_i]), 2),
            "t_hi_log10": round(math.log10(ts[hi_i]), 2),
            "width_log10": round(math.log10(ts[hi_i]) - math.log10(ts[lo_i]), 2)}


def tumor_end(t0: float, supp_fn, pd1: bool = False, drug_eff: float = 0.0) -> float:
    """免疫-肿瘤动力学终态 (欧拉, 730 天)"""
    enh = PD1_ENH if pd1 else 1.0
    t = t0
    for _ in range(int(T_END / DT)):
        s = supp_fn(t)
        growth = R_GROWTH * t * (1 - t / K_CAP) * (1 - drug_eff)
        kill = K_IMM * t * (1 - s) * enh
        t = max(0.0, t + DT * (growth - kill))
        if t < 1.0:
            return 0.0
    return t


def main() -> None:
    print("═" * 78)
    print("  免疫编辑三阶段 supp(T) — L2 漏洞修复验证")
    print("═" * 78)
    crit = supp_crit()
    print(f"  逃逸判据 supp_crit = {crit:.3f} (无 PD-1)")

    # 1. 函数曲线对比
    print("\n── 1. supp(T) 曲线对比 (单调 Hill vs 三阶段) ──")
    print(f"  {'T(log10)':<10}{'Hill':<10}{'Edit3':<10}{'阶段'}")
    for logt in [5, 6, 7, 8.0, 8.5, 8.9, 9.0, 9.5, 10.0, 10.5, 11, 12]:
        t = 10 ** logt
        h = supp_hill(t)
        e = supp_edit3(t)
        stage = ("消除" if e < SUPP_BAL - 0.03 else
                 "平衡" if abs(e - SUPP_BAL) <= 0.08 else "逃逸")
        print(f"  {logt:<10.1f}{h:<10.3f}{e:<10.3f}{stage}")

    # 2. T_crit 对比
    print("\n── 2. T_crit 求解 (supp(T)=supp_crit) ──")
    for name, fn in [("单调 Hill", supp_hill), ("三阶段", supp_edit3)]:
        tc_no = find_tcrit(fn, pd1=False)
        tc_pd1 = find_tcrit(fn, pd1=True)
        print(f"  {name}: 无PD1 T_crit={tc_no:.2e} "
              f"(log10 {math.log10(max(tc_no,1)):.2f}) | "
              f"PD1 T_crit={tc_pd1:.2e} (log10 {math.log10(max(tc_pd1,1)):.2f})")

    # 3. 平衡段分析
    print("\n── 3. 平衡段 (免疫-肿瘤相持带) ──")
    for name, fn in [("单调 Hill", supp_hill), ("三阶段", supp_edit3)]:
        b = equilibrium_band(fn)
        if b["exists"]:
            print(f"  {name}: 相持带 {b['t_lo_log10']}–{b['t_hi_log10']} "
                  f"log10 (宽 {b['width_log10']})")
        else:
            print(f"  {name}: 无相持带")

    # 4. 初始尺寸扫描终态
    print("\n── 4. 初始尺寸 × 干预 → 730天终态 (三阶段) ──")
    t0s = [1e6, 1e8, 3e8, 1e9, 3e9, 1e10]
    for t0 in t0s:
        imm = tumor_end(t0, supp_edit3, pd1=False)
        imm_pd1 = tumor_end(t0, supp_edit3, pd1=True)
        combo = tumor_end(t0, supp_edit3, pd1=True, drug_eff=0.85)
        tag = lambda x: "清零" if x < CLEARANCE else f"残{x:,.0e}"
        print(f"  T0={t0:>8.0e}  免疫:{tag(imm):<14} "
              f"+PD1:{tag(imm_pd1):<14} 减瘤+PD1:{tag(combo)}")

    # 5. CPTAC 校准失败可解释性 (变化幅度判据)
    print("\n── 5. 横断面可检测性 (CPTAC 校准失败的解释) ──")
    print("  判据: CPTAC 测免疫轴蛋白随 T 分期变化; 若真实 supp(T) 在横断面")
    print("  尺寸范围内几乎恒定, 免疫信号幅度小 → 被噪声淹没 → ρ 不显著.")
    rng = np.random.default_rng(42)
    n = 5000
    amp = {}
    for wname, wlo, whi in [("全范围[7.5,10.5]", 7.5, 10.5),
                            ("平衡段[9.5,10.7]", 9.5, 10.7)]:
        logt = rng.uniform(wlo, whi, n)
        e3 = np.array([supp_edit3(10 ** x) for x in logt])
        hl = np.array([supp_hill(10 ** x) for x in logt])
        amp[wname] = {"edit3_range": round(float(e3.max() - e3.min()), 4),
                      "hill_range": round(float(hl.max() - hl.min()), 4)}
        print(f"  {wname}: 三阶段 supp幅度={e3.max()-e3.min():.4f} "
              f"(Hill={hl.max()-hl.min():.4f})")
    bal3 = amp["平衡段[9.5,10.7]"]["edit3_range"]
    balh = amp["平衡段[9.5,10.7]"]["hill_range"]
    full3 = amp["全范围[7.5,10.5]"]["edit3_range"]
    supports = (bal3 < balh / 5) and (bal3 < full3 / 5)
    print(f"  → 平衡段窗口: 三阶段幅度 {bal3:.4f} vs Hill {balh:.4f} "
          f"(比 {balh/max(bal3,1e-9):.1f}×), vs 全范围三阶段 {full3:.4f} → "
          f"{'强支持' if supports else '弱支持/不支持'}"
          f"'CPTAC 校准失败可解释'(平衡段 supp 近乎恒定, 横断面免疫信号被噪声淹没)")

    # 落盘
    out = {
        "date": "2026-08-17",
        "prototype": "L2 immune_editing_three_phase",
        "problem": "原 supp(T) 单调 Hill 压缩免疫编辑三阶段为单一自由度, 无法表达平衡段",
        "params": {"r": R_GROWTH, "k_imm": K_IMM, "supp_min": SUPP_MIN,
                   "supp_max": SUPP_MAX, "supp_bal": SUPP_BAL,
                   "t_elim": T_ELIM, "t_esc": T_ESC,
                   "k_elim": K_ELIM, "k_esc": K_ESC},
        "supp_crit": crit,
        "t_crit": {"hill": {"no_pd1": find_tcrit(supp_hill, False),
                            "with_pd1": find_tcrit(supp_hill, True)},
                   "edit3": {"no_pd1": find_tcrit(supp_edit3, False),
                             "with_pd1": find_tcrit(supp_edit3, True)}},
        "equilibrium_band": {
            "hill": equilibrium_band(supp_hill),
            "edit3": equilibrium_band(supp_edit3)},
        "curve": [{"log10_T": round(x, 1), "hill": round(supp_hill(10 ** x), 4),
                   "edit3": round(supp_edit3(10 ** x), 4),
                   "stage": ("消除" if supp_edit3(10 ** x) < SUPP_BAL - 0.03 else
                             "平衡" if abs(supp_edit3(10 ** x) - SUPP_BAL) <= 0.08
                             else "逃逸")}
                  for x in np.arange(5, 12.01, 0.25)],
        "cross_sectional_amplitude": amp,
        "interpretation": (
            "免疫编辑三阶段 supp(T): 消除段(小肿瘤监视强)→平衡段(相持)→逃逸段(抑制成熟). "
            "横断面 logT-vs-supp 相关被平衡段压低 → CPTAC 校准失败(ρ≈0)在结构上可解释, "
            "而非单纯的参数不足. T_crit 从'唯一点'转变为'进入平衡段/逃逸段的临界尺寸'. "
            "平衡段宽度由 T_elim→T_esc 与 supp_bal 决定, 参数为名义值, 需免疫-尺寸队列校准."),
        "limitations": [
            "三阶段参数(T_elim/T_esc/supp_bal/k)为名义值, 无免疫编辑队列数据校准",
            "平衡段判定阈值(0.002/天)为分析约定",
            "未替换入六变量肿瘤-代谢模型做全系统分岔验证 (后续 L2b)"],
    }
    op = os.path.join(WORK, "immune_editing_three_phase.json")
    with open(op, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(f"\n落盘 {op}")


if __name__ == "__main__":
    main()
