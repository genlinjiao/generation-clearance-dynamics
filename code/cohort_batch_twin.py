"""cohort_batch_twin.py — NHANES 全量批量个体孪生 → 群体级多病进展分布。

两段式:
  A. 现状分布   — ir 反演(ADAG 公式, 零拟合) → ir 分层 × 四病患病率 + 多病共病计数
  B. 进展分布   — 全量 individual_twin(有效观测者) → 每人 5 年机制 ODE 轨迹
                  → 群体级进展率(终点分期迁移) + ir 分层进展梯度

ir = (eAG 对应血糖 mM − 5)/6, 钳位 [0,1] — 与 individual_twin/virtual_cohort 同源。
进展语义: individual_twin 场景选择器 — ir>=0.5 走 natural 恶化场景, ir<0.5 走
intervention 控制场景(仅 ir 敏感条件), 未敏感条件维持 spec 场景。

CCTR 阶 5 第二块拼图(个体孪生 → 虚拟队列 → 本文件批量进展分布)。

运行: python3 cohort_batch_twin.py
输出: stdout 汇总 + output/cohort_batch_twin_results.json
"""
import os
import sys
import time
import json
import math
from collections import Counter, defaultdict

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.abspath(os.path.join(_HERE, "..", "..", "..", ".."))
sys.path.insert(0, _HERE)

import pandas as pd


def ir_from_hba1c(hba1c):
    """ADAG 反解析: hba1c(%) → eAG(mg/dL) → 血糖(mM) → ir(0-1)。"""
    eag = 28.7 * hba1c - 46.7
    glc_mm = eag / 18.0
    return round(max(0.0, min(1.0, (glc_mm - 5.0) / 6.0)), 3)


def ir_from_glucose(glu_mg_dl):
    glc_mm = glu_mg_dl / 18.0
    return round(max(0.0, min(1.0, (glc_mm - 5.0) / 6.0)), 3)


def _tier(ir):
    return "normal" if ir < 0.17 else "prediabetic" if ir < 0.5 else "ir_full"


def _hdl_low(sex, hdl):
    """低 HDL-C (ATP III): 男<40 / 女<50 mg/dL。"""
    return bool(hdl and ((sex == 1 and hdl < 40) or (sex == 2 and hdl < 50)))


def _ldl_of(row):
    """LDL-C 提取: 官方 LBDLDL 优先, Friedewald(TC−HDL−TG/5)兜底(仅 TG<400)。"""
    ldl = _num(row, "LBDLDL")
    if ldl is None:
        tc, hd, tg = _num(row, "LBXTC"), _num(row, "LBDHDD"), _num(row, "LBXTR")
        if tc and hd and tg and tg < 400:
            ldl = tc - hd - tg / 5.0
    return ldl if (ldl and 20 < ldl < 400) else None


def build_cohort():
    """合并 NHANES 2017-2018 XPT → 单一 DataFrame。"""
    nh = os.path.join(_ROOT, "data", "nhanes")
    tables = {}
    for name in ["DEMO_J", "GHB_J", "GLU_J", "BPX_J", "BMX_J",
                 "CBC_J", "HDL_J", "TCHOL_J", "TRIGLY_J", "HSCRP_J", "ALB_CR_J"]:
        path = os.path.join(nh, name + ".xpt")
        if os.path.isfile(path):
            try:
                tables[name] = pd.read_sas(path, format="xport")
            except Exception:
                pass
    if not tables:
        return None
    merged = None
    for name, df in tables.items():
        if merged is None:
            merged = df
        else:
            new_cols = [c for c in df.columns if c not in merged.columns or c == "SEQN"]
            merged = merged.merge(df[new_cols], on="SEQN", how="outer")
    return merged


def _num(row, col):
    v = row.get(col)
    if v is None or pd.isna(v) or v <= 0:
        return None
    return float(v)


def _avg_sbp(row):
    """BPXSY1-4 有效读数平均(第 1 读常偏高, 2-4 优先)。"""
    vals = [_num(row, f"BPXSY{i}") for i in (2, 3, 4, 1)]
    vals = [v for v in vals if v is not None]
    return round(sum(vals) / len(vals), 1) if vals else None


def status_analysis(cohort):
    """A. 现状分布: ir 反演 + 分层患病率 + 多病共病(成人口径 ≥18)。"""
    irs, conds = [], []
    tiers = Counter()
    n_valid = 0
    n_minor = 0
    for _, row in cohort.iterrows():
        age = _num(row, "RIDAGEYR")
        if age is not None and age < 18:
            n_minor += 1
            continue                          # 儿科观测判读不适用成人阈值
        hba1c = _num(row, "LBXGH")
        glu = _num(row, "LBXGLU")
        if hba1c and hba1c > 3:
            ir = ir_from_hba1c(hba1c)
        elif glu and glu > 20:
            ir = ir_from_glucose(glu)
        else:
            continue
        n_valid += 1
        irs.append(ir)
        tiers[_tier(ir)] += 1

        c = set()
        if hba1c and hba1c >= 6.5:
            c.add("DM")
        sbp = _avg_sbp(row)
        if sbp and sbp >= 130:
            c.add("HTN")
        bmi = _num(row, "BMXBMI")
        if bmi and bmi >= 30:
            c.add("肥胖")
        hdl = _num(row, "LBDHDD")
        if _hdl_low(row.get("RIAGENDR"), hdl) or (_ldl_of(row) or 0) >= 160:
            c.add("DLP")          # 复合口径: 低 HDL ∪ LDL≥160 (ATP III)
        conds.append((ir, c))

    print(f"  有效 ir: {n_valid}/{len(cohort)} ({n_valid/len(cohort)*100:.1f}%, "
          f"成人口径 ≥18; 未成年人 {n_minor} 不入模)")
    if irs:
        s = pd.Series(irs)
        print(f"  ir 分布: 均值 {s.mean():.3f}  中位 {s.median():.3f}")
    for name in ["normal", "prediabetic", "ir_full"]:
        n = tiers[name]
        if n:
            print(f"    {name:<11} {n:>5} ({n/n_valid*100:.1f}%)")

    print("\n── ir 分层 × 疾病患病率(现状) ──")
    print("  (DLP=血脂异常复合口径: 低 HDL[男<40/女<50] ∪ LDL≥160, ATP III)")
    for tname, lo, hi in [("正常(ir<0.17)", 0, 0.17),
                          ("前驱(0.17-0.5)", 0.17, 0.5),
                          ("IR 完全(ir>=0.5)", 0.5, 1.01)]:
        sub = [(ir, c) for ir, c in conds if lo <= ir < hi]
        n = len(sub)
        if not n:
            continue
        pct = lambda k: sum(1 for _, c in sub if k in c) / n * 100
        print(f"  {tname:<18} n={n:>4}  DM {pct('DM'):.1f}%  HTN {pct('HTN'):.1f}%"
              f"  肥胖 {pct('肥胖'):.1f}%  DLP {pct('DLP'):.1f}%")

    print("\n── 多病共病分布(现状) ──")
    combo = Counter(len(c) for _, c in conds)
    for k in sorted(combo):
        print(f"  {k} 个条件: {combo[k]:>5} ({combo[k]/n_valid*100:.1f}%)")

    return {"n_total": len(cohort), "n_valid": n_valid,
            "ir_mean": round(float(pd.Series(irs).mean()), 3),
            "tiers": dict(tiers),
            "tier_prevalence": {t: {k: round(v, 1) for k, v in row.items()}
                                for t, row in _tier_prevalence(conds).items()},
            "comorbidity": {str(k): v for k, v in sorted(combo.items())}}


def _tier_prevalence(conds):
    out = {}
    for tname, lo, hi in [("normal", 0, 0.17), ("prediabetic", 0.17, 0.5), ("ir_full", 0.5, 1.01)]:
        sub = [(ir, c) for ir, c in conds if lo <= ir < hi]
        n = len(sub)
        if not n:
            continue
        out[tname] = {k: sum(1 for _, c in sub if k in c) / n * 100
                      for k in ["DM", "HTN", "肥胖", "DLP"]}
        out[tname]["n"] = n
    return out


# 进展判定协议: 三级校准域纪律。
#   正常带(< pre_lo)      → 维持 + 期望新发(conv_norm, 文献年转化率)
#   前期带([pre_lo, hi))  → 不跑 ODE(治疗稳态定标适用域是疾病人群, 外推到
#                            前期会把人拉向病态设定点), 期望新发(conv_pre)
#   疾病带(>= hi)         → individual_twin ODE(natural/ir>=0.5, intervention/ir<0.5)
#                            状态: 恶化进展(远离正常带)/稳定/改善(跨回正常带)
# 每条件独立判定模拟(不受其它条件观测连带)。
_PROG_BANDS = {
    "diabetes":     {"pre_lo": 5.7, "hi": 6.5, "tol": 0.3, "normal_hi": 6.5,
                     "conv_pre": 0.08, "conv_norm": 0.015},   # ADA: 前期年转化 ~5-10%
    "hypertension": {"pre_lo": 120, "hi": 130, "tol": 3.0, "normal_hi": 130,
                     "conv_pre": 0.05, "conv_norm": 0.01},
    "obesity":      {"pre_lo": 25, "hi": 30, "tol": 5.0, "normal_hi": 100,
                     "conv_pre": 0.026, "conv_norm": 0.003,   # 超重→肥胖 ~2.6%/yr(NHANES 纵向)
                     # BMI 判带 → VAT cm² 模型状态(与 obs_bmi 同式)
                     "to_model": lambda b: 50.0 + 8.75 * (b - 22.0)},
    "dyslipidemia": {"pre_lo": 130, "hi": 160, "tol": 10.0, "normal_hi": 130,
                     "conv_pre": 0.02, "conv_norm": 0.003},   # LDL-C 边缘偏高→高
    # down 方向: 低 HDL 为病(二分, 无前期带), 改善=升回性别阈上
    "low_hdl":      {"down": True, "thresh_by_sex": {1: 40.0, 2: 50.0},
                     "tol": 2.0, "conv_norm": 0.02},          # 名义新发率(无强文献)
    # down 方向: 认知下降为病(固定阈, 无前期带); conv_norm=CN→MCI 年转化
    # (ADNI 实测随访校准: CN 4.8%/随访期≈年化 ~3%)
    "cognitive_mci": {"down": True, "thresh_fixed": 27.0,
                      "tol": 1.0, "conv_norm": 0.03},
}

_MEAS_KEY = {"diabetes": "hba1c_pct", "hypertension": "sbp_mmhg",
             "obesity": "bmi_kgm2", "dyslipidemia": "ldlc_mg_dl",
             "low_hdl": "hdl_mg_dl"}


def _p5yr(rate, years=5):
    """年转化率 → 5 年累计概率。"""
    return 1.0 - (1.0 - rate) ** years


def _wilson(k, n, z=1.96):
    """Wilson score 95% 置信区间(比例 p̂=k/n; k 可为期望成功数)。"""
    if not n or n <= 0:
        return None, None
    p = k / n
    denom = 1 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return max(0.0, center - half), min(1.0, center + half)


def _age_band(age):
    """成人三组(流行病学标准)。"""
    if age is None:
        return None
    return "18-39" if age < 40 else "40-59" if age < 60 else "60+"


def progression_analysis(cohort, years=5):
    """B. 进展分布: 三级校准域 → 群体级跨带迁移聚合(成人口径+亚组交叉)。"""
    from individual_twin import individual_twin

    n_sim_people, n_skip, n_minor = 0, 0, 0
    agg = defaultdict(lambda: {"n": 0, "states": Counter(), "dS": [], "hdl_low": 0})
    cells = defaultdict(lambda: {"n": 0, "prog": 0.0, "states": Counter()})
    errors = Counter()

    def bump(cell, k, sname, cnt=1.0):
        cells[cell]["states"][(k, sname)] += cnt

    for _, row in cohort.iterrows():
        age = _num(row, "RIDAGEYR")
        if age is not None and age < 18:
            n_minor += 1
            continue                          # 儿科观测判读不适用成人算子锚点
        hba1c = _num(row, "LBXGH")
        sbp = _avg_sbp(row)
        bmi = _num(row, "BMXBMI")
        ldl = _ldl_of(row)
        hdl = _num(row, "LBDHDD")
        hba1c = hba1c if (hba1c and hba1c > 3) else None
        if hba1c is None and sbp is None and bmi is None and ldl is None and hdl is None:
            n_skip += 1
            continue
        t = _tier(ir_from_hba1c(hba1c)) if hba1c else "normal"
        sex = int(row.get("RIAGENDR") or 1)
        sex_name = "男" if sex == 1 else "女"
        ab = _age_band(age)
        hdl_low = _hdl_low(sex, hdl)
        my_cells = [("ir", "all", t), ("age", ab, t), ("sex", sex_name, t),
                    ("sexage", f"{sex_name}|{ab}", t)]
        s0s = {"diabetes": hba1c, "hypertension": sbp,
               "obesity": bmi, "dyslipidemia": ldl, "low_hdl": hdl}
        sim_conds = []
        person_ps = []                        # 逐人各条件进展概率
        for k, s0 in s0s.items():
            if s0 is None:
                continue
            b = _PROG_BANDS[k]
            a = agg[k]
            a["n"] += 1
            if k == "dyslipidemia" and hdl_low:
                a["hdl_low"] += 1                   # 复合口径阳性中低 HDL 型标注
            if b.get("down"):
                th = b.get("thresh_fixed") or b["thresh_by_sex"].get(sex, 45.0)
                is_dis = s0 < th
                conv = b["conv_norm"]               # 二分: 无前期带
            else:
                is_dis = s0 >= b["hi"]
                conv = b["conv_pre"] if s0 >= b["pre_lo"] else b["conv_norm"]
            if is_dis:                              # 疾病带 → ODE
                sim_conds.append((k, s0))
            else:                                   # 正常带 → 文献期望
                expect = _p5yr(conv, years)
                a["states"]["新发(文献期望)"] += expect
                a["states"]["维持"] += 1 - expect
                for c in my_cells:
                    bump(c, k, "新发(文献期望)", expect)
                    bump(c, k, "维持", 1 - expect)
                person_ps.append(expect)            # 新发跨带概率
        if not sim_conds:
            p_any = 1.0
            for p in person_ps:
                p_any *= (1.0 - p)
            prog = 1.0 - p_any
            for c in my_cells:
                cells[c]["n"] += 1
                cells[c]["prog"] += prog
            continue
        meas = {}
        for k, s0 in sim_conds:
            meas[_MEAS_KEY[k]] = s0
        try:
            rep = individual_twin(f"nhanes_{int(row.get('SEQN', 0))}", meas, years=years)
            n_sim_people += 1
        except Exception as e:
            errors[type(e).__name__] += 1
            continue
        for ent in rep["conditions"]:
            k = ent["cond"]
            if k not in s0s or s0s[k] is None or "error" in ent:
                if "error" in ent:
                    errors[ent["error"].split(":")[0]] += 1
                continue
            b = _PROG_BANDS[k]
            s0m = b["to_model"](s0s[k]) if "to_model" in b else s0s[k]
            s5 = s0m + (ent.get("rate_1yr") or 0.0)
            natural = ent.get("scene") == "IR 恶化场景"
            if b.get("down"):
                th = b.get("thresh_fixed") or b["thresh_by_sex"].get(sex, 45.0)
                if s5 >= th and not natural:
                    state = "改善"                 # 升回性别阈上(干预)
                elif s5 < s0m - b["tol"]:
                    state = "恶化进展"             # 继续下降
                else:
                    state = "稳定"                 # 带内回归不冒充改善
            else:
                if s5 > s0m + b["tol"]:
                    state = "恶化进展"
                elif s5 < b["normal_hi"] and not natural:
                    state = "改善"                 # 干预场景跨回正常带
                else:
                    state = "稳定"
            a = agg[k]
            a["states"][state] += 1
            a["dS"].append(s5 - s0m)
            for c in my_cells:
                bump(c, k, state)
            person_ps.append(1.0 if state == "恶化进展" else 0.0)
        p_any = 1.0
        for p in person_ps:
            p_any *= (1.0 - p)
        prog = 1.0 - p_any
        for c in my_cells:
            cells[c]["n"] += 1
            cells[c]["prog"] += prog

    print(f"\n── 全量进展层({years} 年, 三级校准域语义, 成人口径) ──")
    print(f"  ODE 模拟 {n_sim_people} 人(疾病带), 文献期望(正常/前期带), "
          f"未成年人 {n_minor}(不入模), 跳过 {n_skip}, 错误 {sum(errors.values())}")
    for cond in sorted(agg):
        a = agg[cond]
        st = a["states"]
        n = a["n"]
        dS = pd.Series(a["dS"]) if a["dS"] else None
        parts = "  ".join(f"{s} {st[s]:.0f}({st[s]/n*100:.1f}%)" for s in
                          ["新发(文献期望)", "恶化进展", "稳定", "改善", "维持"] if st[s] > 0.5)
        mean_s = f"ΔS 均值 {dS.mean():+.2f}  " if dS is not None and len(dS) else ""
        hdl_s = (f"  其中低HDL型 {a['hdl_low']}({a['hdl_low']/n*100:.0f}%)"
                 if cond == "dyslipidemia" and a.get("hdl_low") else "")
        print(f"  {cond:<14} n={n:>4}  {mean_s}{parts}{hdl_s}")

    def cell_rate(dim, val, tname):
        c = cells.get((dim, val, tname))
        if not c or not c["n"]:
            return None
        lo, hi = _wilson(c["prog"], c["n"])
        return c["prog"] / c["n"] * 100, c["n"], (round(lo, 4), round(hi, 4))

    tiers = ["normal", "prediabetic", "ir_full"]
    print("\n── 年龄×ir 交叉: 任一条件 5 年进展期望比例(独立近似) ──")
    hdr = "  年龄组    " + "  ".join(f"{t:>16}" for t in tiers)
    print(hdr)
    for ab in ["18-39", "40-59", "60+"]:
        row_s = f"  {ab:<8}"
        for t in tiers:
            r = cell_rate("age", ab, t)
            row_s += f"  {r[0]:>6.1f}% (n={r[1]:<4})" if r else f"  {'—':>16}"
        print(row_s)

    print("\n── 性别×ir 交叉: 任一条件 5 年进展期望比例(独立近似) ──")
    print(hdr.replace("年龄组", "性别  "))
    for sn in ["男", "女"]:
        row_s = f"  {sn:<8}"
        for t in tiers:
            r = cell_rate("sex", sn, t)
            row_s += f"  {r[0]:>6.1f}% (n={r[1]:<4})" if r else f"  {'—':>16}"
        print(row_s)

    print("\n── 性别×年龄×ir 全交叉(36 格): 进展期望比例 [95% CI] ──")
    for sn in ["男", "女"]:
        for ab in ["18-39", "40-59", "60+"]:
            row_s = f"  {sn} {ab:<6}"
            for t in tiers:
                r = cell_rate("sexage", f"{sn}|{ab}", t)
                row_s += (f"  {r[0]:>5.1f}% [{r[2][0]*100:.0f}-{r[2][1]*100:.0f}]"
                          f"(n={r[1]})" if r else f"  {'—':>20}")
            print(row_s)

    print("\n── ir 分层 × 5 年进展(逐条件) ──")
    for tname in tiers:
        c = cells.get(("ir", "all", tname))
        if not c:
            continue
        by_cond = defaultdict(Counter)
        for (k, s), v in c["states"].items():
            by_cond[k][s] = v
        for k in sorted(by_cond):
            st = by_cond[k]
            tot = sum(st.values())
            parts = "  ".join(f"{s} {st[s]:.0f}({st[s]/tot*100:.0f}%)" for s in
                              ["新发(文献期望)", "恶化进展", "稳定", "改善", "维持"] if st[s] > 0.5)
            print(f"  {tname:<11} {k:<14} {parts}")

    subgroups = {}
    for cell, c in cells.items():
        dim, val, tname = cell
        by_cond = defaultdict(Counter)
        for (k, s), v in c["states"].items():
            by_cond[k][s] = v
        _lo, _hi = _wilson(c["prog"], c["n"])
        subgroups.setdefault(dim, {}).setdefault(str(val), {})[tname] = {
            "n": c["n"], "prog_rate": round(c["prog"] / c["n"], 4) if c["n"] else None,
            "ci95": [round(_lo, 4) if _lo is not None else None,
                     round(_hi, 4) if _hi is not None else None],
            "conditions": {k: {s: round(cnt, 1) for s, cnt in st.items()}
                           for k, st in by_cond.items()}}

    return {"n_sim_people": n_sim_people, "n_skip": n_skip, "n_minor": n_minor,
            "errors": dict(errors),
            "bands": {k: {kk: vv for kk, vv in b.items() if kk != "to_model"}
                      for k, b in _PROG_BANDS.items()},
            "conditions": {k: {"n": v["n"],
                               "dS_mean": round(float(pd.Series(v["dS"]).mean()), 3) if v["dS"] else None,
                               "hdl_low": v["hdl_low"],
                               "states": {s: round(c, 1) for s, c in v["states"].items()}}
                           for k, v in agg.items()},
            "subgroups": subgroups}


def main():
    print("=" * 72)
    print("CCTR 批量个体孪生 — NHANES 全量 → ir 反演 → 群体级多病进展分布")
    print("=" * 72)
    t0 = time.time()

    print("\n── 加载 NHANES ──")
    cohort = build_cohort()
    if cohort is None:
        print("  未找到 NHANES 数据")
        return
    print(f"  合并后: {len(cohort)} 行 × {len(cohort.columns)} 列 ({time.time()-t0:.1f}s)")

    status = status_analysis(cohort)
    prog = progression_analysis(cohort, years=5)

    out = {"status": status, "progression_5yr": prog,
           "generated": time.strftime("%Y-%m-%d %H:%M:%S")}
    out_dir = os.path.join(_HERE, "output")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "cohort_batch_twin_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, default=str)
    print(f"\n  结果已保存: {os.path.relpath(out_path, _ROOT)}")
    print(f"\n── 总耗时: {time.time()-t0:.1f}s ──")


if __name__ == "__main__":
    main()
