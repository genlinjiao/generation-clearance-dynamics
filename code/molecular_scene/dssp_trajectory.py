"""DSSP 基自由能景观 — 逐帧 mini-DSSP → 双景观对照(CA vs DSSP 纵轴)。

接续: 自由能景观的纵轴从 CA 窗口 h_frac 升级为 DSSP 氢键层 h_frac
(H 键能量法, 物理本源)。对比两条景观的一致性与分歧。
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dssp_mini import dssp_labels
from free_energy_landscape import FreeEnergyLandscape
from molecular_scene import MolecularScene


def frames_from_dcd(dcd_path, top_path, every_n=1):
    """mdtraj 读 .dcd → (逐帧链结构, n_frames)。

    每帧: {chain_idx: [(resseq, {atom_name: (x,y,z) Å})]}。
    """
    import mdtraj as md
    traj = md.load(dcd_path, top=top_path)
    traj.image_molecules(inplace=True)
    bb = traj.top.select("backbone and not resname HOH")
    per_res = {}
    for idx in bb:
        a = traj.top.atom(idx)
        key = (a.residue.chain.index, a.residue.resSeq)
        per_res.setdefault(key, {})[a.name] = idx
    chains = {}
    for (ci, resseq) in sorted(per_res):
        chains.setdefault(ci, []).append((resseq, per_res[(ci, resseq)]))
    frames = []
    xyz = traj.xyz
    for t in range(traj.n_frames):
        if t % every_n:
            continue
        frame = {}
        for ci in sorted(chains):
            res_list = []
            for resseq, atoms in chains[ci]:
                res_list.append((resseq, {a: tuple(xyz[t][i] * 10.0)
                                          for a, i in atoms.items()}))
            frame[ci] = res_list
        frames.append(frame)
    return frames, traj.n_frames


def per_frame_states(frame_list):
    """逐帧计算: Rg + CA h_frac + DSSP h_frac。"""
    states = []
    for frame in frame_list:
        rg_vals, ca_vals, d_vals = [], [], []
        for ci in sorted(frame):
            res_list = frame[ci]
            ca_atoms = [(rr, a["CA"]) for rr, a in res_list if "CA" in a]
            if not ca_atoms:
                continue
            scene = MolecularScene([p for _, p in ca_atoms])
            st = scene.scene_state()
            rg_vals.append(st["rg"])
            ca_vals.append(st["h_frac"])
            ss = dssp_labels(res_list)
            nh = sum(1 for x in ss if x == "H")
            d_vals.append(round(nh / max(len(ss), 1), 3))
        if rg_vals:
            states.append({
                "rg": round(sum(rg_vals) / len(rg_vals), 2),
                "ca_h_frac": round(sum(ca_vals) / len(ca_vals), 3),
                "dssp_h_frac": round(sum(d_vals) / len(d_vals), 3),
            })
    return states


if __name__ == "__main__":
    dcd = sys.argv[1] if len(sys.argv) > 1 else None
    top = sys.argv[2] if len(sys.argv) > 2 else None
    if not dcd:
        print("用法: python3 dssp_trajectory.py <dcd> <top.pdb>")
        sys.exit(1)

    frame_list, n_frames = frames_from_dcd(dcd, top)
    states = per_frame_states(frame_list)
    print(f"帧数 {n_frames} | 逐帧状态 {len(states)} 条")

    # 双景观: 纵轴分别为 CA h_frac 与 DSSP h_frac
    for y_key, label in [("ca_h_frac", "CA 窗口"), ("dssp_h_frac", "DSSP 氢键层")]:
        land = FreeEnergyLandscape(states, x_key="rg", y_key=y_key, bins=8)
        basins = land.basins(cutoff=8.0)
        trans = land.transitions()
        print(f"\n--- 景观: F(rg, {label}) ---")
        print(f"  盆: {len(basins)} | 迁移事件: {len(trans)}")
        for b in basins:
            print(f"    {b['label']}: population={b['population']} "
                  f"min_F={b['min_F']}")
        print(f"  ASCII:")
        print(land.render_ascii())

    # h_frac 序列对照
    ca_s = [s["ca_h_frac"] for s in states]
    d_s = [s["dssp_h_frac"] for s in states]
    diff = [abs(a - b) for a, b in zip(ca_s, d_s)]
    mean_diff = sum(diff) / max(len(diff), 1)
    print(f"\nCA vs DSSP h_frac 平均偏差: {mean_diff:.3f}")
    print(f"最大偏差: {max(diff):.3f}")