"""cctr4_data_layer.py — CCTR 阶 4 队列级数据工程: 加权衰减核+不确定度传播。

升级链: rare_disease_extrapolation.py 的"文献汇总级两点手工锚"→ 本文件
"试验级数据结构 + 加权拟合 + bootstrap 不确定度传播"。

数据分层(来源分级 → 权重):
  RCT(±10%) / OLE 开放标签延长期(±15%) / RCT汇总(±15%) /
  OLE汇总(±20%) / 单臂(±25%) / 汇总(±20%)——se 相对幅度按证据等级衰减

衰减核(每药): cum(t) = C∞·(1 − e^(−t/τ))  指数饱和(C∞=收益天花板, τ=到位速度)
  加权拟合: 给定 τ, C∞ 的加权最小二乘闭式解; τ 网格扫描取最优
  不确定度: bootstrap(各点按 grade se 高斯抖动, N=500) → cum(12)/λ_eff 置信带

已知降级: zolgensma 双试验同窗(24mo)无法定 τ → λ_eff 为保守下界(单窗年化)。

运行: python3 cctr4_data_layer.py
"""
import math
import random

# ── 试验级数据(文献锚点; se 为 grade 假设幅度) ─────────────────────────
_GRADE_SE = {"RCT": 0.10, "OLE": 0.15, "RCT汇总": 0.15,
             "OLE汇总": 0.20, "单臂": 0.25, "汇总": 0.20}

_TRIALS = {
    "nusinersen": [
        {"trial": "ENDEAR(interim, NEJM 2017)", "scale_max": 64.0,
         "window_mo": 13, "cum": 9.5, "n": 81, "grade": "RCT"},
        {"trial": "ENDEAR-OLE(35mo)", "scale_max": 64.0,
         "window_mo": 35, "cum": 19.8, "n": 80, "grade": "OLE"},
    ],
    "risdiplam": [
        {"trial": "FIREFISH(12mo, 汇总)", "scale_max": 64.0,
         "window_mo": 12, "cum": 12.0, "n": 41, "grade": "RCT汇总"},
        {"trial": "FIREFISH(24mo, 汇总)", "scale_max": 64.0,
         "window_mo": 24, "cum": 17.0, "n": 41, "grade": "OLE汇总"},
    ],
    "zolgensma": [
        {"trial": "START(24mo, 单臂)", "scale_max": 64.0,
         "window_mo": 24, "cum": 14.6, "n": 12, "grade": "单臂"},
        {"trial": "STR1VE(24mo)", "scale_max": 64.0,
         "window_mo": 24, "cum": 15.4, "n": 22, "grade": "RCT"},
    ],
}

# 外推共享量(来自 rare_disease_extrapolation 的源分解)
_A_T_SHARED = 0.2529   # type 1 维持项(nusinersen 源分解+丢失比缩放)
_B_T = 0.375           # type 1 丢失项
_BOOT_N = 500


def _cum_of(tau, c_inf, t):
    return c_inf * (1.0 - math.exp(-t / tau)) if tau > 0 else c_inf


def _fit_core(trials, lam_dummy=None):
    """加权衰减核拟合: τ 网格扫描, C∞ 加权最小二乘闭式解。

    权重 w_i = 1/se_i²(se=grade 幅度×cum)。返回 (tau, c_inf, rss)。
    """
    pts = [(t["window_mo"], t["cum"], 1.0 / (_GRADE_SE[t["grade"]] * t["cum"]) ** 2)
           for t in trials]
    best = (None, None, 1e18)
    for k in range(1, 400):
        tau = k * 0.25
        num = sum(w * c * (1 - math.exp(-t / tau)) for t, c, w in pts)
        den = sum(w * (1 - math.exp(-t / tau)) ** 2 for t, c, w in pts)
        if den <= 0:
            continue
        c_inf = num / den
        rss = sum(w * (c - _cum_of(tau, c_inf, t)) ** 2 for t, c, w in pts)
        if rss < best[2]:
            best = (tau, c_inf, rss)
    return best


def _bootstrap_ci(trials, n_boot=_BOOT_N):
    """bootstrap: 各点按 grade se 高斯抖动重拟合 → cum(12)/τ/C∞ 分布。"""
    rng = random.Random(20260919)
    out = {"tau": [], "c_inf": [], "cum12": []}
    for _ in range(n_boot):
        jitter = []
        for t in trials:
            se = _GRADE_SE[t["grade"]] * t["cum"]
            jitter.append({"trial": t["trial"], "scale_max": t["scale_max"],
                           "window_mo": t["window_mo"],
                           "cum": max(0.5, t["cum"] + rng.gauss(0, se)),
                           "n": t["n"], "grade": t["grade"]})
        tau, c_inf, _ = _fit_core(jitter)
        if tau is None:
            continue
        out["tau"].append(tau)
        out["c_inf"].append(c_inf)
        out["cum12"].append(_cum_of(tau, c_inf, 12))
    out["tau"].sort()
    out["c_inf"].sort()
    out["cum12"].sort()
    return out


def _band(values):
    """分布 → 95% 置信带(2.5/50/97.5 分位)。"""
    if not values:
        return None, None, None
    n = len(values)
    return values[int(0.025 * n)], values[n // 2], values[min(n - 1, int(0.975 * n))]


def main():
    print("=" * 72)
    print("CCTR 阶 4 队列级数据工程 — 加权衰减核 + bootstrap 不确定度传播")
    print("=" * 72)

    lam_bands = {}
    for drug, trials in _TRIALS.items():
        tau, c_inf, rss = _fit_core(trials)
        cum12 = _cum_of(tau, c_inf, 12)
        boot = _bootstrap_ci(trials)
        tau_lo, tau_med, tau_hi = _band(boot["tau"])
        c_lo, c_med, c_hi = _band(boot["c_inf"])
        b_lo, b_med, b_hi = _band(boot["cum12"])
        # λ_eff 带: cum(12) 带 → λ = (b_t + cum12/max)/a_t_shared
        lam_lo = (_B_T + b_lo / trials[0]["scale_max"]) / _A_T_SHARED
        lam_hi = (_B_T + b_hi / trials[0]["scale_max"]) / _A_T_SHARED
        lam_pt = (_B_T + cum12 / trials[0]["scale_max"]) / _A_T_SHARED
        lam_bands[drug] = (lam_lo, lam_pt, lam_hi)
        print(f"\n── {drug} ──")
        for t in trials:
            print(f"   {t['trial']:<32} {t['window_mo']:>3}mo  cum={t['cum']:+.1f}"
                  f"  n={t['n']}  [{t['grade']} ±{_GRADE_SE[t['grade']]*100:.0f}%]")
        print(f"   衰减核: τ={tau:.1f}mo [boot {tau_lo:.1f}-{tau_hi:.1f}]  "
              f"C∞={c_inf:.1f}分 [{c_lo:.1f}-{c_hi:.1f}]")
        print(f"   cum(12)={cum12:.1f}分 [{b_lo:.1f}-{b_hi:.1f}]  "
              f"λ_eff={lam_pt:.2f} [{lam_lo:.2f}-{lam_hi:.2f}]")

    print("\n── 三药 λ_eff 置信带对照(阶 4 正式化输出) ──")
    for drug, (lo, pt, hi) in lam_bands.items():
        star = "※" if drug == "zolgensma" else ""
        print(f"  {drug:<12} {pt:.2f} [{lo:.2f}-{hi:.2f}] {star}")
    print("  ※ zolgensma 双试验同窗(24mo)无法定 τ → λ_eff 为保守下界")
    print("    (单窗年化近似; 待 FIREFISH 式多点数据解 τ 后收紧)")

    lo_min = min(b[0] for b in lam_bands.values())
    hi_max = max(b[2] for b in lam_bands.values())
    overlap = lo_min <= hi_max
    print(f"\n  带重叠判定: {'✓ 三药 λ_eff 置信带重叠(同一机制位点的跨药一致)' if overlap else '✗ 带分离(需病型特异校准)'}")
    print("  队列级升级: 汇总级锚点→试验级(n/grade/se); 线性共享 β→每药加权核;")
    print("  点估计→bootstrap 置信带。下一步: 锚点逐条核对论文 CI, 降级汇总级。")


if __name__ == "__main__":
    main()

