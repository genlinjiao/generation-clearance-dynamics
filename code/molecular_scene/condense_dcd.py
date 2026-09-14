"""真实 MD 轨迹(.dcd) → 场景时间线凝练。

用法: python3 condense_dcd.py <trajectory.dcd> <topology.pdb> [every_n]
依赖: mdtraj(读轨迹), 其余同 molecular_scene。
输出: 逐采样帧的结构场景状态、构象转变事件、凝练比。
"""
import sys

import mdtraj as md

from molecular_scene import MolecularScene, frames_to_timeline


def main(dcd_path, top_path, every_n=5):
    traj = md.load(dcd_path, top=top_path)
    traj.image_molecules(inplace=True)          # 修正 PBC 跨盒镜像
    ca_idx = traj.topology.select("name CA and not resname HOH")
    frames = []
    for t in range(0, traj.n_frames, every_n):
        ca_ang = traj.xyz[t][ca_idx] * 10.0     # nm → Å
        frames.append(MolecularScene(ca_ang, name=f"frame_{t}"))
    n_ca = len(ca_idx)

    tl = frames_to_timeline(frames, title=dcd_path)
    states = tl._states.get("protein", [])
    events = tl.events_between(0, traj.n_frames)

    print(f"轨迹: {dcd_path}")
    print(f"总帧数 {traj.n_frames}, 采样 {len(frames)} 帧, CA {n_ca} 个")
    print(f"凝练表示: {len(states)} 个状态符号(替代 {traj.n_frames * n_ca * 3} 个坐标浮点)")
    print(f"构象转变事件: {len(events)}")
    for e in events[:8]:
        print(f"  t={e['t']} {e['payload'].get('from')} → {e['payload'].get('to')}")
    # 前几个状态抽样
    for tt, st in states[:4]:
        print(f"  帧{tt}: ss={st['ss']} rg={st['rg']} contacts={st['contacts']}")
    return 0


if __name__ == "__main__":
    dcd = sys.argv[1] if len(sys.argv) > 1 else \
        "2DG_pbc.dcd"
    top = sys.argv[2] if len(sys.argv) > 2 else dcd.replace("_pbc.dcd", "_complex_water.pdb")
    every = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    sys.exit(main(dcd, top, every))
