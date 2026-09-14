"""MD 轨迹表面动态 — 逐帧 SASA → 表面组成时间序列 → 表面事件检测。

接续: 分子场景几何从静态(PDB 单帧)扩展到动态(MD 轨迹逐帧)。
表面动态 = 蛋白质表面在构象变化过程中的重塑——
疏水补丁暴露 = 聚集信号, 极性/带电变化 = 功能转换信号。

依赖: mdtraj(内置 Shrake-Rupley C 实现, 比纯 Python 快 100x)。
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from surface_sasa import SurfaceSASA


def surface_trajectory(dcd_path, top_path, every_n=1):
    """逐帧表面分析 → 表面动态时间序列。

    Returns:
        timeline: [{frame, total_sasa, exposed_n, frac_*, roughness, ...}]
        events:   [{frame, event, detail}] 表面事件
    """
    import mdtraj as md
    traj = md.load(dcd_path, top=top_path)
    traj.image_molecules(inplace=True)

    # 仅蛋白(去水)
    protein = traj.remove_solvent()
    n_atoms = protein.n_atoms
    n_res = protein.n_residues

    # 逐帧 Shrake-Rupley SASA(mdtraj 内置, 单位 nm²)
    sasa_nm2 = md.shrake_rupley(protein, probe_radius=0.14,
                                n_sphere_points=256)
    sasa_a2 = sasa_nm2 * 100.0                                # nm² → Å²

    # 残基映射: 逐残基 SASA 聚合 + 化学分类
    res_info = []
    for res in protein.top.residues:
        res_info.append((res.resSeq, res.name))

    # 逐原子 → 逐残基 SASA
    n_res = protein.n_residues
    res_sasa = [[0.0] * n_res for _ in range(protein.n_frames)]
    atom_to_res = [a.residue.index for a in protein.top.atoms]
    for t in range(protein.n_frames):
        for ai in range(n_atoms):
            res_sasa[t][atom_to_res[ai]] += sasa_a2[t][ai]

    # 逐残基相对 SASA(用 Tien & Meyer 近似最大值)
    from surface_sasa import _MAX_ASA
    res_names = [res.name for res in protein.top.residues]

    # 逐帧表面组成
    timeline = []
    for t in range(protein.n_frames):
        exposed_n = 0
        frac = {"hydrophobic": 0, "positive": 0,
                "negative": 0, "polar": 0, "unknown": 0}
        total_frame_sasa = 0.0
        for ri in range(n_res):
            sasa = res_sasa[t][ri]
            name = res_names[ri]
            max_a = _MAX_ASA.get(name, 200)
            rel = sasa / max(max_a, 1)
            if rel > 0.25:
                exposed_n += 1
                cls = SurfaceSASA.classify(name)
                frac[cls] = frac.get(cls, 0) + 1
            total_frame_sasa += sasa
        n_exposed_res = max(sum(1 for ri in range(n_res)
                                if res_sasa[t][ri] / max(
                                    _MAX_ASA.get(res_names[ri], 200), 1)
                                > 0.25), 1)
        comp_frac = {k: round(v / max(n_exposed_res, 1), 3)
                     for k, v in frac.items() if k != "unknown"}
        # 粗糙度
        rel_all = [res_sasa[t][ri] / max(_MAX_ASA.get(res_names[ri], 200), 1)
                   for ri in range(n_res)]
        mean_rel = sum(rel_all) / n_res
        roughness = round(math.sqrt(
            sum((v - mean_rel) ** 2 for v in rel_all) / n_res), 3)

        timeline.append({
            "frame": t,
            "total_sasa": round(sum(sasa_a2[t]), 1),
            "exposed_n": exposed_n,
            "frac_hydrophobic": comp_frac.get("hydrophobic", 0),
            "frac_positive": comp_frac.get("positive", 0),
            "frac_negative": comp_frac.get("negative", 0),
            "frac_polar": comp_frac.get("polar", 0),
            "roughness": roughness,
        })

    # 表面事件检测
    events = []
    for t in range(1, len(timeline)):
        prev, cur = timeline[t - 1], timeline[t]
        d_sasa = cur["total_sasa"] - prev["total_sasa"]
        if abs(d_sasa) > 200:
            events.append({"frame": t, "event": "sasa_jump",
                           "delta": round(d_sasa, 1)})
        d_hydro = cur["frac_hydrophobic"] - prev["frac_hydrophobic"]
        if abs(d_hydro) > 0.05:
            events.append({"frame": t, "event": "hydrophobic_shift",
                           "delta": round(d_hydro, 3)})

    return timeline, events


if __name__ == "__main__":
    dcd = sys.argv[1] if len(sys.argv) > 1 else None
    top = sys.argv[2] if len(sys.argv) > 2 else None
    every = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    if not dcd:
        print("用法: python3 surface_trajectory.py <dcd> <top.pdb> [every_n]")
        sys.exit(1)
    timeline, events = surface_trajectory(dcd, top, every)
    print(f"帧: {len(timeline)} | 表面事件: {len(events)}")
    for e in events[:10]:
        print(f"  frame {e['frame']}: {e['event']} delta={e.get('delta', '')}")
    # 前 5 帧表面状态
    for entry in timeline[:5]:
        print(f"  frame {entry['frame']}: sasa={entry['total_sasa']} "
              f"hydro={entry['frac_hydrophobic']:.3f} "
              f"rough={entry['roughness']:.3f}")
