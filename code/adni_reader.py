"""adni_reader.py — ADNI 纵向队列 → 神经认知轴批量孪生(CN→MCI→AD 转化率)。

数据: ADNI 2017-2018 式精选表(DXSUM/MMSE/ADAS/CDR/PTDEMOG, data/adni/)。
链路: 多表合并(RID+VISCODE) → DIAGNOSIS 分层(1=CN 2=MCI 3=AD) → MMSE 纵向
      → obs_mmse 反演 → 认知进展五态分布(对接批量孪生三级校准域语义)。

运行: python3 adni_reader.py
"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_DATA = os.path.join(_HERE, "..", "..", "..", "..", "data", "adni")

import pandas as pd

_DIAG_NAME = {1: "CN", 2: "MCI", 3: "AD"}


def build_longitudinal():
    """多表合并 → 纵向长表(RID, VISCODE2, DIAGNOSIS, MMSCORE, MONTHS)。"""
    dx = pd.read_csv(os.path.join(_DATA, "DXSUM_19Sep2026.csv"), low_memory=False)
    mm = pd.read_csv(os.path.join(_DATA, "MMSE_19Sep2026.csv"), low_memory=False)
    demo = pd.read_csv(os.path.join(_DATA, "PTDEMOG_19Sep2026.csv"), low_memory=False)

    dx = dx[["RID", "PTID", "VISCODE2", "DIAGNOSIS", "EXAMDATE"]].copy()
    dx = dx.rename(columns={"DIAGNOSIS": "diag"})
    mm = mm[["RID", "VISCODE2", "MMSCORE"]].copy()
    mm = mm.rename(columns={"MMSCORE": "mmse"})
    demo_cols = [c for c in ["RID", "PTGENDER", "PTEDUCAT", "AGE"] if c in demo.columns]
    demo = demo[["RID"] + demo_cols[1:]].drop_duplicates("RID")

    df = dx.merge(mm, on=["RID", "VISCODE2"], how="left")
    df = df.merge(demo, on="RID", how="left")
    df["diag"] = pd.to_numeric(df["diag"], errors="coerce")
    df["mmse"] = pd.to_numeric(df["mmse"], errors="coerce")
    df = df[df["diag"].isin([1, 2, 3])]   # 过滤 ADNI4 扩展编码(如 10)
    return df.dropna(subset=["diag"])


def progression(df, years=1):
    """纵向进展: 每人首末访视 → 诊断转换(CN→MCI→AD) + MMSE 变化。

    真转化率(ADNI 纵向优势 vs NHANES 横截面): 基线诊断 → 末次诊断迁移。
    """
    out = {"n_subjects": 0, "transitions": {}, "mmse_traj": [],
           "by_baseline": {}}
    from collections import defaultdict
    by_base = defaultdict(lambda: {"n": 0, "convert": 0, "mmse_pairs": []})
    for rid, g in df.groupby("RID"):
        g = g.dropna(subset=["diag"]).sort_values("VISCODE2")
        if len(g) < 2:
            continue
        d0, d1 = int(g["diag"].iloc[0]), int(g["diag"].iloc[-1])
        _m = g["mmse"].dropna()
        m0, m1 = (float(_m.iloc[0]), float(_m.iloc[-1])) if len(_m) else (None, None)
        out["n_subjects"] += 1
        base = _DIAG_NAME.get(d0, f"?{d0}")
        by_base[base]["n"] += 1
        trans = f"{_DIAG_NAME.get(d0)}->{_DIAG_NAME.get(d1)}"
        out["transitions"][trans] = out["transitions"].get(trans, 0) + 1
        if d1 > d0:
            by_base[base]["convert"] += 1
        if pd.notna(m0) and pd.notna(m1):
            by_base[base]["mmse_pairs"].append((float(m0), float(m1)))
    # 转化率
    for base, v in by_base.items():
        n = v["n"]
        v["progression_rate"] = round(v["convert"] / n * 100, 1) if n else 0.0
        pairs = v.pop("mmse_pairs")
        v["mmse_change_mean"] = round(sum(m1 - m0 for m0, m1 in pairs) / len(pairs), 2) if pairs else None
        out["by_baseline"][base] = v
    return out




def twin_comparison(df, years=2):
    """逐带对表: ADNI 实际随访 vs cognitive_mci ODE 预测。

    三级校准域(down 方向): 正常带 MMSE≥27 / 前期带 24-26.9(MCI 带) /
    疾病带 <24。全部 natural 场景(ADNI 自然史; 少量用药诚实标注混杂)。
    模型: cognitive_mci_model(s0, natural) 同窗 ODE 轨迹 → 预测变化。
    对表: 每带 实际年化 vs 模型预测年化(MMSE 分/年, 负=恶化)。
    """
    import two_population_balance as t2b
    from collections import defaultdict
    bands = [("正常带(≥27)", lambda s: s >= 27),
             ("MCI 带(24-26.9)", lambda s: 24 <= s < 27),
             ("痴呆带(<24)", lambda s: s < 24)]
    rows = []
    for rid, g in df.groupby("RID"):
        g = g.dropna(subset=["mmse", "diag"]).sort_values("VISCODE2")
        if len(g) < 2:
            continue
        s0 = float(g["mmse"].iloc[0])
        s1 = float(g["mmse"].iloc[-1])
        rows.append({"rid": rid, "s0": s0, "s1": s1})
    agg = defaultdict(lambda: {"n": 0, "actual": [], "model": []})
    for r in rows:
        band = next(name for name, cond in bands if cond(r["s0"]))
        m = t2b.cognitive_mci_model(s0=r["s0"])
        tr = m.simulate(t_end=365 * years, dt=1)
        model_d = tr[-1][3] - tr[0][3]
        actual_d = r["s1"] - r["s0"]
        a = agg[band]
        a["n"] += 1
        a["actual"].append(actual_d / years)
        a["model"].append(model_d / years)
    print("\n── 模型 vs ADNI 实际: MMSE 年化变化(自然史, 分/年) ──")
    print(f"  {'带':<14} {'n':>5} {'模型':>7} {'实际':>7} {'偏差':>7}")
    out = {}
    for name, cond in bands:
        a = agg.get(name)
        if not a or not a["n"]:
            continue
        mc = sum(a["model"]) / a["n"]
        ac = sum(a["actual"]) / a["n"]
        dev = abs(mc - ac)
        out[name] = {"n": a["n"], "model_yr": round(mc, 3), "actual_yr": round(ac, 3)}
        print(f"  {name:<14} {a['n']:>5} {mc:>+7.2f} {ac:>+7.2f} {dev:>7.2f}")
    print("  (自然史发表锚点: 正常老化 −0.3~−1/年, MCI −1~−2.5/年)")
    return out




def apoe_comparison(df):
    """APOE4 拷贝数 × MMSE 年化 × 转化率三向矩阵(遗传调制轴)。

    可检验预测: APOE4 拷贝数(0/1/2)与 MMSE 衰减/转化率呈单调梯度
    (文献: APOE4 携带者 MCI→AD 转化约 2 倍, 衰减加速)。
    """
    import os as _os
    apoe = pd.read_csv(_os.path.join(_DATA, "APOERES_19Sep2026.csv"),
                       low_memory=False)
    apoe = apoe[["RID", "GENOTYPE"]].dropna().drop_duplicates("RID")
    apoe["apoe4"] = apoe["GENOTYPE"].apply(lambda g: str(g).count("4"))
    apoe = apoe[apoe["apoe4"] <= 2]
    merged = df.merge(apoe[["RID", "apoe4"]], on="RID", how="inner")
    from collections import defaultdict
    out = {}
    for n4, g in merged.groupby("apoe4"):
        base_map = defaultdict(lambda: {"n": 0, "convert": 0, "mmse_d": []})
        for rid, gg in g.groupby("RID"):
            gg = gg.dropna(subset=["diag"]).sort_values("VISCODE2")
            if len(gg) < 2:
                continue
            d0, d1 = int(gg["diag"].iloc[0]), int(gg["diag"].iloc[-1])
            base = _DIAG_NAME.get(d0)
            base_map[base]["n"] += 1
            if d1 > d0:
                base_map[base]["convert"] += 1
            _m = gg["mmse"].dropna()
            if len(_m) >= 2:
                base_map[base]["mmse_d"].append(float(_m.iloc[-1] - _m.iloc[0]))
        for base, v in base_map.items():
            n = v["n"]
            md = (sum(v["mmse_d"]) / len(v["mmse_d"]) if v["mmse_d"] else None)
            out[(n4, base)] = {"n": n, "convert_rate": round(v["convert"] / n * 100, 1) if n else 0,
                               "mmse_yr": round(md, 2) if md is not None else None}
    print("\n── APOE4 遗传调制轴: 拷贝数 × 基线分层 ──")
    for base in ("CN", "MCI", "AD"):
        print(f"  基线 {base}:")
        for n4 in (0, 1, 2):
            v = out.get((n4, base))
            if not v or not v["n"]:
                continue
            md = f"{v['mmse_yr']:+.2f}" if v["mmse_yr"] is not None else "—"
            print(f"    APOE4={n4}  n={v['n']:>4}  转化率 {v['convert_rate']:>5}%"
                  f"  MMSE 变化 {md} 分/随访")
    return out


def main():
    print("=" * 72)
    print("ADNI 纵向队列 — 神经认知轴批量孪生(CN→MCI→AD 转化率虚拟队列)")
    print("=" * 72)
    df = build_longitudinal()
    n_sub = df["RID"].nunique()
    print(f"\n── 队列: {len(df)} 访视, {n_sub} 受试者 ──")
    print("\n── 诊断分布(全部访视) ──")
    print(df["diag"].value_counts().rename(index=_DIAG_NAME).to_string())

    prog = progression(df)
    print(f"\n── 纵向进展(≥2 次访视, n={prog['n_subjects']}) ──")
    for trans, cnt in sorted(prog["transitions"].items(),
                             key=lambda x: -x[1])[:10]:
        print(f"  {trans:<10} {cnt}")
    print("\n── 基线分层 × 转化率(随访) ──")
    for base, v in sorted(prog["by_baseline"].items()):
        print(f"  {base:<5} n={v['n']:>4}  转化 {v['convert']:>3} "
              f"({v['progression_rate']}%)  MMSE 年变化 {v['mmse_change_mean']}")
    twin_comparison(df)
    apoe_comparison(df)


if __name__ == "__main__":
    main()
