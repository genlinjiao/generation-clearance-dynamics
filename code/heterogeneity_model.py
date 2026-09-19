"""heterogeneity_model.py — 个体异质性建模预研(阶 5 前置): 随机效应/分层速率。

问题: cognitive_mci natural 是确定性单一轨迹(−0.69/yr 恒定), 无法预测
"多少人会恶化"(分布级)——ADNI 实测恶化率 25.7% 反映人群异质性。

方法(预研级三步):
  1. 个体斜率提取: ADNI 每人 MMSE 纵向 → 每人年化斜率(≥2 点)
  2. 分带分布: 基线带(正常≥27/MCI 24-26.9/痴呆<24) × 斜率分布
     (mean/std/skew/分位数——正态性目检)
  3. 随机效应模型: rate_i ~ N(μ_band, σ_band) 加性正态(预研级) →
     解析恶化率 P(rate < −tol/yr) vs ADNI 实际恶化率对表——
     若吻合, 分布级预测 MVP 成立。

运行: python3 heterogeneity_model.py
"""
import os
import sys
import math

_HERE = os.path.dirname(os.path.abspath(__file__))
_DATA = os.path.join(_HERE, "..", "..", "..", "..", "data", "adni")

import pandas as pd

_DIAG_NAME = {1: "CN", 2: "MCI", 3: "AD"}
_TOL_YR = 0.5          # 恶化判定: MMSE 下降 ≥0.5 分/年
_YEARS = 2             # 标准随访窗(与 progression_twin 对齐)


def norm_cdf(x, mu, sigma):
    return 0.5 * (1 + math.erf((x - mu) / (sigma * math.sqrt(2))))


def extract_slopes():
    """每人 MMSE 斜率(分/yr) + 基线分带。≥3 点用最小二乘, 2 点用端点差。"""
    df = pd.read_csv(os.path.join(_DATA, "DXSUM_19Sep2026.csv"), low_memory=False)
    mm = pd.read_csv(os.path.join(_DATA, "MMSE_19Sep2026.csv"), low_memory=False)
    dx = df[["RID", "VISCODE2", "DIAGNOSIS"]].copy()
    dx["DIAGNOSIS"] = pd.to_numeric(dx["DIAGNOSIS"], errors="coerce")
    dx = dx[dx["DIAGNOSIS"].isin([1, 2, 3])]
    dx = dx.rename(columns={"DIAGNOSIS": "diag"})
    mm = mm.rename(columns={"MMSCORE": "mmse"})
    merged = dx.merge(mm[["RID", "VISCODE2", "mmse"]], on=["RID", "VISCODE2"],
                      how="inner")
    merged["mmse"] = pd.to_numeric(merged["mmse"], errors="coerce")
    merged = merged.dropna(subset=["mmse"])
    vmap = {"bl": 0, "m06": 0.5, "m12": 1, "m18": 1.5, "m24": 2, "m36": 3,
            "m48": 4, "m60": 5, "m72": 6, "m96": 8}
    merged["t"] = merged["VISCODE2"].map(vmap)
    merged = merged.dropna(subset=["t"])
    out = []
    for rid, g in merged.groupby("RID"):
        g = g.sort_values("t")
        pts = g[["t", "mmse"]].drop_duplicates("t").values
        if len(pts) < 2 or pts[-1][0] - pts[0][0] < 1.0:
            continue
        if len(pts) >= 3:
            n = len(pts)
            sx = sum(p[0] for p in pts)
            sy = sum(p[1] for p in pts)
            sxx = sum(p[0] ** 2 for p in pts)
            sxy = sum(p[0] * p[1] for p in pts)
            denom = n * sxx - sx ** 2
            slope = (n * sxy - sx * sy) / denom if denom else None
        else:
            dt = pts[1][0] - pts[0][0]
            slope = (pts[1][1] - pts[0][1]) / dt if dt else None
        if slope is None:
            continue
        s0 = float(pts[0][1])
        band = ("正常带" if s0 >= 27 else "MCI 带" if s0 >= 24 else "痴呆带")
        out.append({"rid": rid, "band": band, "slope": slope})
    return pd.DataFrame(out)


def main():
    print("=" * 72)
    print("个体异质性建模预研 — 随机效应/分层速率(阶 5 前置)")
    print("=" * 72)
    df = extract_slopes()
    print(f"\n个体斜率提取: {len(df)} 人(随访≥1 年)")

    print("\n── 分带斜率分布(分/yr, 负=恶化) ──")
    stats = {}
    for band in ("正常带", "MCI 带", "痴呆带"):
        s = df[df["band"] == band]["slope"]
        if len(s) < 10:
            continue
        mu, sigma = s.mean(), s.std()
        skew = ((s - mu) ** 3).mean() / sigma ** 3 if sigma else 0
        qs = s.quantile([0.1, 0.25, 0.5, 0.75, 0.9])
        worse = (s < -_TOL_YR).mean() * 100
        stats[band] = {"mu": mu, "sigma": sigma, "n": len(s)}
        print(f"  {band}  n={len(s):>4}  μ={mu:+.2f}  σ={sigma:.2f}  "
              f"偏度={skew:+.2f}")
        print(f"    分位(10/25/50/75/90): "
              + "/".join(f"{q:+.2f}" for q in qs))
        print(f"    实际恶化率(<−{_TOL_YR}/yr): {worse:.1f}%")

    print("\n── 随机效应模型: rate ~ N(μ_band, σ_band) → 恶化率解析 ──")
    print(f"  {'带':<10} {'μ':>7} {'σ':>7} {'P(恶化) 解析':>12} "
          f"{'实际':>7} {'判定':>6}")
    ok_all = True
    for band, st in stats.items():
        mu, sigma = st["mu"], st["sigma"]
        if sigma <= 0:
            continue
        p_model = norm_cdf(-_TOL_YR, mu, sigma) * 100
        actual = (df[df["band"] == band]["slope"] < -_TOL_YR).mean() * 100
        dev = abs(p_model - actual)
        ok = dev < 5
        ok_all = ok_all and ok
        print(f"  {band:<10} {mu:>+7.2f} {sigma:>7.2f} {p_model:>11.1f}% "
              f"{actual:>6.1f}% {'✓' if ok else '✗':>6}")

    print("\n── 对个体孪生的语义(阶 5 分布级预测 MVP) ──")
    print("  个体轨迹 = cognitive_mci_model(s0) × 随机乘数")
    print("  乘数抽样: λ_i ~ 1 + N(0, σ_λ), σ_λ = σ_band/|μ_band|(变异系数)")
    for band, st in stats.items():
        cv = st["sigma"] / abs(st["mu"]) if st["mu"] else 0
        print(f"    {band}  变异系数 CV={cv:.2f}"
              f"({'高异质性' if cv > 1 else '中' if cv > 0.5 else '低'})")
    print("\n── 结论 ──")
    print("  随机效应正态模型 vs ADNI 实测恶化率: "
          + ("全部偏差 <5pp → 分布级预测 MVP 成立(阶 5 前置就绪)。"
             if ok_all else "部分带偏差 ≥5pp → 需偏态/混合分布精化(见偏度列)。"))
    print("  个体斜率分布即'人群异质性的实证'——individual_twin 的 λ_i 抽样")
    print("  接口(λ_i ~ 分布)由此预研奠基。")


if __name__ == "__main__":
    main()
