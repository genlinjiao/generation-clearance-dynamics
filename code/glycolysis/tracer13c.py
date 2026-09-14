"""13C 同位素精校准 — [1,2-13C]葡萄糖示踪的乳酸同位素体模拟与反演。

经典 13C 测定法(MFA 的同位素层): [1,2-13C2]葡萄糖示踪下,
乳酸同位素体分布直接量化糖酵解与氧化 PPP 的通量分配:
  - m+2 乳酸: C1,C2 双标记经糖酵解直达(每葡萄糖 1 个)
  - m+1 乳酸: C1 在氧化 PPP 脱羒丢失后(C2 单标记)经 TKT 回流再出
  m+1/m+2 比单调于 PPP/糖酵解通量比 → 可由测得的同位素体反推 f_ppp。

正向模型: 多轮迭代。每轮 1 分子 F6P:
  - (1-f) 走醛缩酶裂解 → 2 个 PYR(位置映射: DHAP 半反转)
  - f 走氧化 PPP: C1→CO2, C2-C6→Ru5P; TKT 3 Ru5P→2 F6P+1 GAP 回流
回流 F6P/GAP 标记按均值均匀分布(位置混乱的最简假设, 真实 TKT/TAL
有位置保真——对本模型的单示踪结论影响见 identifiability 容差)。

反演: 给定观测 m+1/m+2 → 二分法解 f_ppp → G6PD 酶量
("13C 数据替代名义参数"的可计算形式)。
"""
import math


def pyr_iso3(a, b, c):
    """3 碳位独立标记概率 (a,b,c) → PYR 同位素体 [m+0,m+1,m+2,m+3]。"""
    p0 = (1 - a) * (1 - b) * (1 - c)
    p1 = (a * (1 - b) * (1 - c) + b * (1 - a) * (1 - c)
          + c * (1 - a) * (1 - b))
    p2 = (a * b * (1 - c) + a * c * (1 - b) + b * c * (1 - a))
    p3 = a * b * c
    return [p0, p1, p2, p3]


def lactate_iso(f_ppp, passes=80):
    """[1,2-13C2]葡萄糖下乳酸同位素体分布(归一化)。

    f_ppp: 每轮 F6P 流量走氧化 PPP 的份额(= G6PD/HK)。
    返回 [m+0, m+1, m+2, m+3]。
    """
    iso = [0.0, 0.0, 0.0, 0.0]
    w = 1.0                       # 本轮 F6P 流量权重
    L = [1.0, 1.0, 0.0, 0.0, 0.0, 0.0]  # F6P 各碳位标记概率
    for _ in range(passes):
        if w < 1e-14:
            break
        gly = 1.0 - f_ppp
        # 裂解: DHAP 半 (C3,C2,C1 ← L[0:3] 反转经 TPI) → PYR_a
        iso = [i + w * gly * j for i, j in
               zip(iso, pyr_iso3(L[2], L[1], L[0]))]
        # 裂解: GAP 半 (C4,C5,C6 直达) → PYR_b
        iso = [i + w * gly * j for i, j in
               zip(iso, pyr_iso3(L[3], L[4], L[5]))]
        # 氧化 PPP: C1→CO2, C2-C6→Ru5P C1-C5; TKT 3:2:1 回流
        m_r = sum(L[1:6]) / 5.0
        iso = [i + w * f_ppp * (1.0 / 3.0) * j for i, j in
               zip(iso, pyr_iso3(m_r, m_r, m_r))]  # 回流 GAP → PYR
        w *= f_ppp * (2.0 / 3.0)                    # 回流 F6P 进下一轮
        L = [m_r] * 6
    total = sum(iso)
    return [x / total for x in iso]


def invert_ppp(ratio_obs, lo=0.0, hi=0.95, tol=1e-6):
    """由观测 m+1/m+2 反演 f_ppp(单调递增, 二分法)。"""
    def ratio(f):
        iso = lactate_iso(f)
        return iso[1] / iso[2] if iso[2] else float("inf")
    if ratio_obs <= ratio(lo):
        return 0.0
    if ratio_obs >= ratio(hi):
        return hi
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if ratio(mid) < ratio_obs:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def g6pd_for_ppp(f_ppp, hk, g6p):
    """给定目标 f_ppp(=G6PD/HK)反推 G6PD 酶浓度(μM)。"""
    # G6PD v = kcat*E/1000 * G6P/(0.1+G6P) = f_ppp*hk  →  E 解析解
    return f_ppp * hk * 1000.0 * (0.10 + g6p) / (300.0 * g6p)


def calibrate_from_ratio(ratio_obs, hk, g6p):
    """完整反演链: 观测 m+1/m+2 → f_ppp → G6PD 酶浓度。"""
    f = invert_ppp(ratio_obs)
    return {"f_ppp": f, "g6pd_uM": g6pd_for_ppp(f, hk, g6p)}


# ── 实测数据接入(schema 校验 + 数据集级反演) ──

_REQ_FIELDS = {"id", "source", "cell", "condition", "tracer",
               "value", "units", "example_only"}


def load_measurements(path):
    """加载并校验实测数据文件。

    返回 (real, examples): real 参与校准, examples(example_only=true)
    仅演示 schema 不参与。校验失败(缺字段/非法值)抛 ValueError。
    """
    with open(path) as f:
        import json
        data = json.load(f)
    real, examples, bad = [], [], []
    for i, m in enumerate(data.get("measurements", [])):
        missing = _REQ_FIELDS - set(m)
        if missing:
            bad.append((i, f"缺字段 {sorted(missing)}"))
            continue
        v = m["value"]
        if not (isinstance(v, (int, float)) and math.isfinite(v) and v > 0):
            bad.append((i, f"value 非法: {v!r}"))
            continue
        (examples if m.get("example_only") else real).append(m)
    if bad:
        raise ValueError(f"measurements 校验失败: {bad}")
    return real, examples


def calibrate_dataset(path, hk=0.0478, g6p=0.0167):
    """数据集级校准: 逐条反演 + 聚合(中位数/均值/极差)。

    返回 dict: calibrated=False 表示文件里暂无实测条目(仅示例),
    此时仍返回 n_examples 供诚实上报。
    """
    real, examples = load_measurements(path)
    if not real:
        return {"calibrated": False, "n_real": 0,
                "n_examples": len(examples),
                "reason": "无实测条目(仅示例)——实测到手填入 JSON 后重跑"}
    results = []
    for m in real:
        r = calibrate_from_ratio(m["value"], hk, g6p)
        results.append({"id": m["id"], "source": m["source"],
                        "cell": m.get("cell", ""),
                        "ratio": m["value"], **r})
    f_vals = sorted(r["f_ppp"] for r in results)
    n = len(f_vals)
    median = (f_vals[n // 2] if n % 2
              else (f_vals[n // 2 - 1] + f_vals[n // 2]) / 2)
    return {"calibrated": True, "n": n, "results": results,
            "f_ppp_median": median, "f_ppp_mean": sum(f_vals) / n,
            "f_ppp_range": (f_vals[0], f_vals[-1])}


if __name__ == "__main__":
    import sys

    if "--data" in sys.argv:
        path = sys.argv[sys.argv.index("--data") + 1]
        rep = calibrate_dataset(path)
        print(f"=== 13C 实测数据集校准({path}) ===")
        print(f"实测条目: {rep.get('n', rep.get('n_real', 0))} | "
              f"示例排除: {rep.get('n_examples', 0)}")
        if rep.get("calibrated"):
            for r in rep["results"]:
                print(f"  [{r['id']}] {r['source']}: m+1/m+2={r['ratio']:.3f}"
                      f" → f_ppp={r['f_ppp']:.3f} → G6PD={r['g6pd_uM']:.3f} μM")
            print(f"聚合: f_ppp 中位数 {rep['f_ppp_median']:.3f} | "
                  f"均值 {rep['f_ppp_mean']:.3f} | "
                  f"极差 {rep['f_ppp_range'][0]:.3f}-{rep['f_ppp_range'][1]:.3f}")
        else:
            print(f"未校准: {rep.get('reason')}")
        sys.exit(0)

    print("=== 正向: 校准后模型的乳酸同位素体预测 ===")
    # 校准后模型: f_ppp = G6PD/HK = 22.5%
    f_model = 0.225
    iso = lactate_iso(f_model)
    m0, m1, m2, m3 = iso
    print(f"f_ppp = {f_model:.1%}")
    print(f"乳酸 m+0 = {m0:.3f} | m+1 = {m1:.3f} | m+2 = {m2:.3f} | m+3 = {m3:.4f}")
    print(f"m+1/m+2 = {m1/m2:.3f}")

    print("\n=== 可辨识性: 合成数据反演(已知 f → 恢复) ===")
    for f_true in (0.05, 0.15, 0.225, 0.35):
        i = lactate_iso(f_true)
        r_obs = i[1] / i[2]
        f_rec = invert_ppp(r_obs)
        print(f"  f_true={f_true:.3f} → m+1/m+2={r_obs:.3f} → 反演 f={f_rec:.4f}"
              f" (误差 {abs(f_rec-f_true)/f_true*100:.2f}%)")

    print("\n=== 反演链: 观测 m+1/m+2 → 所需 G6PD 酶量(替代名义参数) ===")
    hk, g6p = 0.0478, 0.0167  # 校准后模型基线
    for r_obs in (0.20, 0.30, 0.40, 0.50):
        r = calibrate_from_ratio(r_obs, hk, g6p)
        print(f"  观测 m+1/m+2={r_obs:.2f} → f_ppp={r['f_ppp']:.3f}"
              f" → G6PD E={r['g6pd_uM']:.3f} μM")