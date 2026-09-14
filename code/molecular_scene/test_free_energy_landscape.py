"""自由能景观测试: 合成两态体系 + 真实 2DG 轨迹"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from molecular_scene import MolecularScene
from free_energy_landscape import FreeEnergyLandscape

passed, failed = 0, 0


def check(name, cond):
    global passed, failed
    if cond:
        passed += 1
        print(f"  PASS {name}")
    else:
        failed += 1
        print(f"  FAIL {name}")


# 1. 合成两态体系: 螺旋态(低 Rg, 高 h_frac) vs 折叠态(高 Rg, 零 h_frac)
print("[1] 合成两态景观")
states = []
for _ in range(40):
    h = MolecularScene(MolecularScene.ideal_helix_ca(20)).scene_state()
    states.append(h)
for _ in range(40):
    s = MolecularScene(MolecularScene.ideal_strand_ca(20)).scene_state()
    states.append(s)

land = FreeEnergyLandscape(states, x_key="rg", y_key="h_frac", bins=10)
basins = land.basins(cutoff=8.0)
check(f"两态 → 2 盆 (实测 {len(basins)})", len(basins) == 2)
check(f"B1 population {basins[0]['population']} (深盆在先)",
      basins[0]["population"] >= basins[1]["population"])

# 2. 逐帧盆归属 + 转变
print("[2] 逐帧归属与转变")
seq = land.frame_basins()
check(f"全部归属 ({sum(1 for x in seq if x)}/80)", all(x for x in seq))
trans = land.transitions()
check(f"转变 1 次 (实测 {len(trans)})", len(trans) == 1)
t_at, f_b, t_b = trans[0]
check(f"转变位置 t={t_at} ∈ [38,42]", 38 <= t_at <= 42)
check(f"方向 {f_b} → {t_b}", f_b != t_b)

# 3. 能量地形: 深盆中心 F < 边缘
print("[3] 能量地形")
fmin = min(min((f for f in row if f is not None), default=1e9) for row in land.F)
check(f"F_min = {fmin} ≤ 0", fmin <= 0.01)
ascii_map = land.render_ascii()
check("ASCII 渲染非空", len(ascii_map) > 0)

# 4. 真实 2DG 轨迹景观
print("[4] 真实 2DG 轨迹 (mdtraj)")
import mdtraj as md
SC = "/Users/jiaogenlin/Projects/ai-half/exploratory_dev_platform/backend/services/scene_code/md_p1_work"
traj = md.load(f"{SC}/refine_2dg/2DG/2DG_pbc.dcd",
               top=f"{SC}/refine_2dg/2DG/2DG_complex_water.pdb")
traj.image_molecules(inplace=True)
ca_idx = traj.topology.select("name CA and not resname HOH")
real_states = []
for t in range(traj.n_frames):
    sc = MolecularScene(traj.xyz[t][ca_idx] * 10.0)
    real_states.append(sc.scene_state())
rland = FreeEnergyLandscape(real_states, x_key="rg", y_key="h_frac", bins=8)
rbasins = rland.basins(cutoff=8.0)
rtrans = rland.transitions()
check(f"真实景观: {len(rbasins)} 盆 / {len(rtrans)} 转变",
      len(rbasins) >= 1 and len(rtrans) < 60)
check(f"真实逐帧全归属 {sum(1 for x in rland.frame_basins() if x)}/{len(real_states)}",
      all(rland.frame_basins()))
print(f"  ASCII 景观({len(rbasins)} 盆):")
for line in rland.render_ascii().splitlines():
    print("   ", line)

print(f"\n=== {passed} PASS / {failed} FAIL ===")
sys.exit(1 if failed else 0)
