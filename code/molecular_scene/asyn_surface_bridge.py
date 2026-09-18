"""asyn_surface_bridge.py — α-synuclein 表面互补错误粘附 → 帕金森跨层闭环(2026-09-18)

表面组视角的帕金森机制(表面组思想: 一切分子交互=表面互补):
  生理态 α-syn(突触囊泡膜结合四聚体): NAC 区包埋, 无自粘附面
  错误态 α-syn(β-sheet 淀粉样): NAC 外露 → 自补性↑(聚集) + 线粒体膜粘附↑
  闭环: 错误态寡聚体-线粒体膜粘附 → 复合体 I 损伤(c1↓) → 氧化应激↑
        → 更多错误折叠(f↑) → 更多寡聚体 → 正反馈 → 进行性退化涌现

三层: 表面(补丁互补) → 细胞(c1 能量轴, 复用帕金森桥) → 器官(UPDRS 1/c1 映射)
运行: python3 asyn_surface_bridge.py
"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from surface_interaction import PatchInteractionPredictor  # noqa: E402

# ── α-syn 两态表面补丁(type/area 语义与 surface_interaction 同系统) ──
_PATCHES_PHYSIO = [
    {"patch": "膜结合螺旋(N端)", "type": "hydrophobic", "area": 45},   # 朝囊泡膜, 功能性
    {"patch": "酸性C尾",         "type": "negative",     "area": 30},   # 亲水外露
    {"patch": "NAC区(包埋)",     "type": "polar",        "area": 10},   # 内核不可及
]
_PATCHES_AMYLOID = [
    {"patch": "NAC外露(粘性核心)", "type": "hydrophobic", "area": 28},  # 错误暴露!
    {"patch": "β片层边缘",         "type": "polar",       "area": 20},
    {"patch": "酸性C尾",           "type": "negative",    "area": 30},
]
# 线粒体内膜补丁(心磷脂富集区——α-syn 寡聚体的损伤靶点)
_PATCHES_MITO = [
    {"patch": "心磷脂膜面", "type": "hydrophobic", "area": 40},
    {"patch": "磷酸基团",   "type": "negative",    "area": 12},
]


def _self_adhesion(patches, label):
    """自粘附倾向: 同组补丁互补矩阵的最高分与平均分。"""
    n = len(patches)
    scores = []
    for i in range(n):
        for j in range(i + 1, n):
            pred = PatchInteractionPredictor([patches[i]], [patches[j]], "a", "b")
            m = pred.complementarity_matrix()
            scores.append(m[0][0]["score"])
    return {"label": label, "max": max(scores), "mean": round(sum(scores) / len(scores), 3)}


def cross_adhesion(patches_a, patches_b, label=""):
    """异源粘附: 两组表面最佳互补分。"""
    pred = PatchInteractionPredictor(patches_a, patches_b, "a", "b")
    m = pred.complementarity_matrix()
    best = max(cell["score"] for row in m for cell in row)
    return {"label": label, "best": best}


def closed_loop(years=20, misfold_scale=1.0, clearance_scale=1.0):
    """正反馈闭环演化: 错误折叠 f × 复合体活性 c1 × UPDRS。

    update 规则(名义动力学, 文献语义锚定):
      misfold 增速 = base(0.02/yr) × (1 + 2.0·(1−c1))    —— 氧化应激加速错误折叠
      c1 损伤     = f × 0.30/yr                          —— 寡聚体-线粒体膜粘附
      c1 修复     = 0.05/yr(基线)
      UPDRS       = 6.0 × (1/c1 − 1) / (1/0.6 − 1)       —— 归一到中期 PD(复用帕金森桥)
    """
    f = 0.05          # 初始错误折叠比例
    c1 = 1.0          # 复合体 I 活性
    base = 0.02 * misfold_scale
    hist = []
    for yr in range(years + 1):
        updrs = 6.0 * max((1.0 / c1 - 1.0), 0.0) / (1.0 / 0.6 - 1.0)
        hist.append({"yr": yr, "f": round(f, 3), "c1": round(c1, 3),
                     "updrs": round(updrs, 1)})
        f = min(f + base * (1 + 2.0 * (1 - c1)) * f * 0.6 + 0.005, 1.0) \
            if f > 0.01 else min(f + 0.005 * misfold_scale, 1.0)
        f = max(f * (0.98 ** clearance_scale), 0.0)     # 清除(免疫/自噬)
        c1 = max(c1 - f * 0.30 + 0.05 * (1 - c1), 0.05)  # 损伤 vs 基线修复
    return hist


def interventions_comparison(years=20):
    """干预对比: 无/聚集稳定化(Anle138b 类)/免疫清除(Prasinezumab 类)/联合。"""
    out = {}
    out["无干预"] = closed_loop(years, misfold_scale=1.0, clearance_scale=1.0)
    out["聚集稳定化"] = closed_loop(years, misfold_scale=0.5, clearance_scale=1.0)
    out["免疫清除"] = closed_loop(years, misfold_scale=1.0, clearance_scale=2.0)
    out["联合"] = closed_loop(years, misfold_scale=0.5, clearance_scale=2.0)
    return out


def main():
    print("=" * 72)
    print("α-syn 表面互补错误粘附 → 帕金森跨层闭环(表面组思想实例)")
    print("=" * 72)

    print("\n[1] 自粘附倾向(同源聚集)——生理态 vs 错误态")
    sp = _self_adhesion(_PATCHES_PHYSIO, "生理态(NAC包埋)")
    sa = _self_adhesion(_PATCHES_AMYLOID, "错误态(NAC外露)")
    print(f"    {sp['label']:<20} max={sp['max']:+.3f} mean={sp['mean']:+.3f}")
    print(f"    {sa['label']:<20} max={sa['max']:+.3f} mean={sa['mean']:+.3f}")
    print(f"    → 聚集倾向比 = {sa['max'] / max(sp['max'], 0.01):.1f}x"
          f"  (NAC 外露使自粘附面出现)")

    print("\n[2] 异源粘附(线粒体膜损伤靶点)")
    ca = cross_adhesion(_PATCHES_AMYLOID, _PATCHES_MITO, "错误态-线粒体膜")
    cp = cross_adhesion(_PATCHES_PHYSIO, _PATCHES_MITO, "生理态-线粒体膜")
    print(f"    {cp['label']:<18} best={cp['best']:+.3f}")
    print(f"    {ca['label']:<18} best={ca['best']:+.3f}  → 寡聚体-心磷脂粘附=复合体 I 损伤入口")

    print("\n[3] 正反馈闭环 — f(错误折叠)/c1(复合体)/UPDRS 20 年演化")
    hist = closed_loop(20)
    for h in hist[::4]:
        print(f"    yr{h['yr']:>3}  f={h['f']:.3f}  c1={h['c1']:.3f}  UPDRS≈{h['updrs']:>5.1f}")

    print("\n[4] 干预对比(20 年终点 UPDRS)")
    comp = interventions_comparison(20)
    for name, h in comp.items():
        print(f"    {name:<12} 终点 UPDRS {h[-1]['updrs']:>5.1f}"
              f"  (c1={h[-1]['c1']:.2f}, f={h[-1]['f']:.2f})")
    print("    → 表面互补错误(分子)→能量缺陷(细胞)→进行性退化(器官):")
    print("      正反馈闭环使 PD 的'进行性'成为模型输出而非假设")
    print("      干预在闭环上游(稳定化/清除)比下游(症状替代)改变轨道")


if __name__ == "__main__":
    main()
