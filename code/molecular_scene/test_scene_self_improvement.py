"""场景自提升内核验证: 多循环运行 + 差分检测 + 知识沉淀"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "molecular_scene"))
from scene_self_improvement import SceneSelfImprovementKernel
from molecular_scene import MolecularScene

passed, failed = 0, 0


def check(name, cond):
    global passed, failed
    if cond:
        passed += 1
        print(f"  PASS {name}")
    else:
        failed += 1
        print(f"  FAIL {name}")


# 初始化
k = SceneSelfImprovementKernel("/tmp/test_ssi")
print("[1] 初始化")
check("cycle_count=0", k.cycle_count == 0)

# 循环 1: 健康分子场景 → 全过
print("[2] 健康循环(理想螺旋)")
h = MolecularScene(MolecularScene.ideal_helix_ca(20))
ss_str = "".join(h.secondary_structure())
h_frac = sum(1 for c in ss_str if c == 'H') / max(len(ss_str), 1)
r1 = k.run_cycle({"type": "molecular", "ideal": "helix", "n": 20,
                  "data": {"ss": ss_str,
                           "rg": round(h.rg(), 2),
                           "contacts": len(h.contacts()),
                           "h_frac": round(h_frac, 3)}})
check(f"健康循环 all_pass={r1['verdict_all_pass']}", r1["verdict_all_pass"])
check(f"零差分 (diffs={r1['diffs']})", r1["diffs"] == 0)

# 循环 2-4: 有缺陷的场景 → 差分检测 → 知识沉淀
print("[3] 缺陷循环(残基覆盖不足)")
for i in range(3):
    # Simulating a defect: low helix fraction (strand ideal) and reduced contacts
    r_defect = k.run_cycle({"type": "molecular", "ideal": "strand", "n": 20,
                            "data": {"ss": "C" * 20,
                                     "rg": 15.0,
                                     "contacts": 5,
                                     "h_frac": 0.0}})
    if i == 0:
        r2 = r_defect
    elif i == 1:
        r3 = r_defect
    else:
        r4 = r_defect

st = k.status()
check(f"循环数 {st['cycles']}==4", st["cycles"] == 4)
kb = st["knowledge_base"]
check(f"知识库非空: {list(kb.keys())}", len(kb) > 0)
# 检查是否检测到了具体缺陷类型
has_issue = any("coverage" in k or "non_empty" in k for k in kb)
check(f"检测到具体缺陷类型: {list(kb.keys())}", has_issue)

# 循环 5: 改善后 → 差分减少
print("[4] 改善后循环")
good = MolecularScene(MolecularScene.ideal_helix_ca(20))
ss_str_good = "".join(good.secondary_structure())
h_frac_good = sum(1 for c in ss_str_good if c == 'H') / max(len(ss_str_good), 1)
r5 = k.run_cycle({"type": "molecular", "ideal": "helix", "n": 20,
                  "data": {"ss": ss_str_good,
                           "rg": round(good.rg(), 2),
                           "contacts": len(good.contacts()),
                           "h_frac": round(h_frac_good, 3)}})
check(f"改善后 all_pass={r5['verdict_all_pass']}", r5["verdict_all_pass"])

print(f"\n=== {passed} PASS / {failed} FAIL ===")
sys.exit(1 if failed else 0)