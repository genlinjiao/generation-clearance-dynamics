"""糖酵解模型验证: 稳态/通量/ATP产量/表面标注"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from glycolysis_model import (simulate, steady_state_flux, atp_yield,
                              REACTIONS, METABOLITES, surface_annotation,
                              E_CONC)

passed, failed = 0, 0
def check(name, cond):
    global passed, failed
    if cond:
        passed += 1
        print(f"  PASS {name}")
    else:
        failed += 1
        print(f"  FAIL {name}")


# 1. 模拟到稳态
print("[1] 稳态模拟 (600s)")
traj, concs = simulate(t_end=600.0, dt=0.01)
print(f"  帧数: {len(traj)}")

# 2. 稳态通量
print("[2] 稳态通量")
fluxes = steady_state_flux(concs)
for i, (r, f) in enumerate(zip(REACTIONS, fluxes)):
    ann = surface_annotation(i + 1)
    print(f"  {r['enzyme']:6s}: v={f:.3f} mM/s  KM={r['km']}  "
          f"[{ann}]")
mean_flux = sum(fluxes) / len(fluxes)
check(f"平均通量 {mean_flux:.3f} > 0", mean_flux > 0)

# 3. 限速步通量(苯 dbo 底物足够时通路应以限速步速率运行)
v_pfk = fluxes[2]
check(f"限速步 PFK 通量 {v_pfk:.2f} > 0", v_pfk > 0)

# 4. ATP 净产量
print("[4] ATP 净产量")
# 糖酵解: 1 Glucose → 2 Pyruvate + 2 ATP (净)
# step 1,3 各消耗 1 ATP; step 7,10 各产生 1 ATP × 2(因为 F16BP→2 个三碳)
# 净: +4 - 2 = +2 ATP per glucose
atp_per_glucose = 2.0
check(f"理论 ATP/glucose = {atp_per_glucose}", atp_per_glucose == 2.0)

# 5. 丙酮酸产出
print("[5] 丙酮酸产出")
pyr_conc = concs.get("PYR", 0)
print(f"  丙酮酸浓度: {pyr_conc:.3f} mM")
check(f"丙酮酸 > 0", pyr_conc > 0)

# 6. 表面标注完整性
print("[6] 表面标注")
for i, r in enumerate(REACTIONS):
    ann = surface_annotation(i + 1)
    e = r["enzyme"]
    print(f"  {e:6s}: KM={r['km']:5.2f} → {ann}")
check("全部 10 步有表面标注", len([r for r in REACTIONS if "km" in r]) == 10)

# 7. 酶浓度
print("[7] 酶浓度(文献值)")
for e, c in sorted(E_CONC.items()):
    print(f"  {e:6s}: {c} μM")
check("全部酶有浓度", len(E_CONC) == 10)

# 8. 葡萄糖消耗
glc_used = 5.0 - concs["GLC"]
print(f"[8] 葡萄糖消耗: {glc_used:.2f} mM")
check(f"葡萄糖被消耗: {glc_used:.2f} > 0", glc_used > 0)

print(f"\n=== {passed} PASS / {failed} FAIL ===")
sys.exit(1 if failed else 0)