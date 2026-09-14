"""分子场景几何最小原型验证: 判定/接触/转变事件/凝练度/PDB 解析"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from molecular_scene import MolecularScene, frames_to_timeline

passed, failed = 0, 0


def check(name, cond):
    global passed, failed
    if cond:
        passed += 1
        print(f"  PASS {name}")
    else:
        failed += 1
        print(f"  FAIL {name}")


# 1. 理想螺旋 → 全 H 判定
print("[1] 螺旋判定")
helix = MolecularScene.ideal_helix_ca(20)
h = MolecularScene(helix, "helix")
d3_0 = h.dn(0, 3)
ss = h.secondary_structure()
check(f"d3={d3_0:.2f} ∈ [4.8,5.8]", 4.8 <= d3_0 <= 5.8)
check(f"螺旋区 16 残基全 H (实测 {set(ss[:16])})", set(ss[:16]) == {"H"})

# 2. 理想折叠 → 全 S 判定
print("[2] 折叠判定")
strand = MolecularScene.ideal_strand_ca(20)
s = MolecularScene(strand, "strand")
d3_s = s.dn(0, 3)
ss_s = s.secondary_structure()
check(f"d3={d3_s:.2f} ∈ [9.0,10.8]", 9.0 <= d3_s <= 10.8)
check(f"折叠区 16 残基全 S (实测 {set(ss_s[:16])})", set(ss_s[:16]) == {"S"})

# 3. 接触图区分度
print("[3] 接触图")
hc = h.contacts()
sc = s.contacts()
check(f"螺旋链内接触 {len(hc)} > 0", len(hc) > 0)
check(f"扩展链接触 0 (实测 {len(sc)})", len(sc) == 0)
check("螺旋 Rg < 折叠 Rg", h.rg() < s.rg())

# 4. 凝练场景状态
print("[4] 凝练状态")
st = h.scene_state()
check(f"游程编码 H16-C4 (实测 {st['ss']})", st["ss"] == "H16-C4")
check(f"rg={st['rg']} > 0", st["rg"] > 0)

# 5. 合成构象转变轨迹 → 时间线 + 转变事件
print("[5] 轨迹凝练与转变事件")
frames = [MolecularScene(MolecularScene.ideal_helix_ca(20), f"helix_{t}")
          for t in range(20)]
frames += [MolecularScene(MolecularScene.ideal_strand_ca(20), f"strand_{t}")
           for t in range(20)]
tl = frames_to_timeline(frames, title="helix_to_strand")
events = tl.events_between(0, 40)
transitions = [e for e in events if e["type"] == "secondary_structure_transition"]
check(f"转变事件 1 次 (实测 {len(transitions)})", len(transitions) == 1)
if transitions:
    t_at = transitions[0]["t"]
    payload = transitions[0]["payload"]
    check(f"转变发生在 frame {t_at} == 20", t_at == 20)
    check(f"payload from={payload['from']} to={payload['to']}",
          payload["from"] == "H8-S0-C2" and payload["to"] == "H0-S8-C2")

# 6. 凝练度: 原子坐标浮点数 vs 时间线符号
print("[6] 凝练度")
atom_floats = 20 * 3 * 40          # 40 帧 × 20 残基 × 3 坐标
symbol_count = len(frames) * len(str(st["ss"]))   # 每帧一个状态串
ratio = atom_floats / max(symbol_count, 1)
check(f"凝练比 {ratio:.0f}x > 5", ratio > 5)

# 7. PDB 文本解析
print("[7] PDB 解析")
pdb_lines = []
for i, (x, y, z) in enumerate(MolecularScene.ideal_helix_ca(10), start=1):
    pdb_lines.append(
        f"ATOM  {i:5d}  CA  ALA A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C")
mp = MolecularScene.from_pdb_text("\n".join(pdb_lines))
check(f"解析 10 个 CA (实测 {len(mp.ca)})", len(mp.ca) == 10)
ca10 = MolecularScene.ideal_helix_ca(10)
ok = all(abs(mp.ca[i][k] - ca10[i][k]) < 1e-3 for i in range(10) for k in range(3))
check(f"解析坐标与生成坐标一致: {ok}", ok)

print(f"\n=== {passed} PASS / {failed} FAIL ===")
sys.exit(1 if failed else 0)
