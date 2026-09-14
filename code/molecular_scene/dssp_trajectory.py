"""DSSP 基自由能景观 — 逐帧 mini-DSSP → DSSP 状态的景观表示。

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


def dssp_h_frac_series(frame_list):
    """逐帧 mini-DSSP → (CA 窗口 h_frac 序列, DSSP h_frac 序列)。"""
    ca_s, d_s = [], []
    for frame in frame_list:
        ca_vals, d_vals = [], []
        for ci in sorted(frame):
            res_list = frame[ci]
            ca_atoms = [(rr, a["CA"]) for rr, a in res_list if "CA" in a]
            scene = MolecularScene([p for _, p in ca_atoms])
            ca_vals.append(scene.scene_state()["h_frac"])
            ss = dssp_labels(res_list)
            nh = sum(1 for x in ss if x == "H")
            d_vals.append(round(nh / max(len(ss), 1), 3))
        ca_s.append(round(sum(ca_vals) / max(len(ca_vals), 1), 3))
        d_s.append(round(sum(d_vals) / max(len(d_vals), 1), 3))
    return ca_s, d_s


if __name__ == "__main__":
    dcd = sys.argv[1] if len(sys.argv) > 1 else None
    top = sys.argv[2] if len(sys.argv) > 2 else None
    if not dcd:
        print("用法: python3 dssp_trajectory.py <dcd> <top.pdb>")
        sys.exit(1)
    frame_list, n_frames = frames_from_dcd(dcd, top)
    ca_s, d_s = dssp_h_frac_series(frame_list)
    print(f"帧数 {n_frames} | CA h_frac 前8: {ca_s[:8]}")
    print(f"            | DSSP h_frac 前8: {d_s[:8]}")
    land = FreeEnergyLandscape(
        [{"rg": x, "h_frac": y} for x, y in zip(ca_s, d_s)],
        x_key="rg", y_key="h_frac", bins=8)
    print("景观 (rg × dssp_h_frac):")
    print(land.render_ascii())