"""pdbbind_surface_validation.py — PDBbind 5316 复合物表面互补验证

方法论: 对每个蛋白-配体复合物, 从 3D 坐标提取表面补丁(疏水/正电/负电/极性),
  计算配体-口袋互补分数 → 与实测 -log(Kd/Ki) 对照 → Spearman ρ。

分层互补模型(基于酶-底物表面化学):
  配体疏水面 × 蛋白疏水面   → 互补高(范德华/疏水效应)
  配体正电面 × 蛋白负电面   → 互补高(静电)
  配体极性面 × 蛋白极性面   → 互补中(氢键)
  同电面                   → 排斥

运行: python3 pdbbind_surface_validation.py [N_sample]
"""
import os
import sys
import math
import random

_ROOT = "/Users/jiaogenlin/Projects/ai-half"
REFINED = os.path.join(_ROOT, "data", "refined-set")
INDEX = os.path.join(REFINED, "index", "INDEX_refined_data.2020")


# ── PDB 原子解析(蛋白质 pocket.pdb) ──
def parse_pdb_atoms(path):
    """PDB → [(x, y, z, element, charge_proxy)]"""
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        el = line[76:78].strip() if len(line) > 78 else line[12:16].strip()[0]
        try:
            x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        atoms.append((x, y, z, el))
    return atoms


# ── Mol2 配体解析(原子+部分电荷) ──
def parse_mol2_atoms(path):
    """Mol2 → [(x, y, z, atom_type, charge)]"""
    atoms = []
    in_atom = False
    for line in open(path):
        if line.startswith("@<TRIPOS>ATOM"):
            in_atom = True
            continue
        if in_atom:
            if line.startswith("@<TRIPOS>") or not line.strip():
                break
            parts = line.split()
            if len(parts) >= 8:
                try:
                    x, y, z = (float(parts[2]), float(parts[3]), float(parts[4]))
                    atype = parts[5]
                    charge = float(parts[8])
                    atoms.append((x, y, z, atype, charge))
                except (ValueError, IndexError):
                    continue
    return atoms


# ── 表面补丁提取(简化: 网格化表面原子聚类) ──
def extract_patches(atoms, patch_radius=4.0):
    """原子 → 补丁列表(type, area_proxy)。

    补丁 = 空间上相近的同性质原子聚簇。
    type = 主导原子性质的补丁标签(hydro/positive/negative/polar)。
    area = 补丁内原子数(面积代理)。
    """
    # 分类原子
    hydro, pos, neg, pol = [], [], [], []
    for a in atoms:
        x, y, z = a[0], a[1], a[2]
        el = str(a[3]).upper()
        # PDB 元素分类
        if el in ("C",):
            hydro.append(a)
        elif el in ("N",) or el.startswith("N"):
            # 赖氨酸/精氨酸 N 末端→正; 酰胺 N→极性
            # 简化: N 默认极性, 正电由 mol2 charge 判定
            if len(a) >= 5 and isinstance(a[4], float):
                if a[4] > 0.15:
                    pos.append(a)
                else:
                    pol.append(a)
            else:
                pol.append(a)
        elif el in ("O",):
            if len(a) >= 5 and isinstance(a[4], float):
                if a[4] < -0.15:
                    neg.append(a)
                else:
                    pol.append(a)
            else:
                pol.append(a)
        elif el in ("S",):
            hydro.append(a)
        else:
            pol.append(a)
    # Mol2 原子类型分类
    for a in atoms:
        if len(a) >= 5 and isinstance(a[4], str):
            at = a[4].lower()
            x, y, z = a[0], a[1], a[2]
            if at.startswith("c") and "o" not in at and "n" not in at:
                hydro.append(a)
            elif at.startswith("n") and a[4] if False else False:
                pass
    patches = []
    for group, ptype in [(hydro, "hydro"), (pos, "positive"),
                          (neg, "negative"), (pol, "polar")]:
        if not group:
            patches.append({"type": ptype, "area": 0, "center": (0, 0, 0)})
            continue
        # 简化聚类: 按空间近邻分桶(网格化)
        grid = {}
        for a in group:
            key = (int(a[0] / patch_radius), int(a[1] / patch_radius),
                   int(a[2] / patch_radius))
            grid.setdefault(key, []).append(a)
        for key, cluster in grid.items():
            cx = sum(a[0] for a in cluster) / len(cluster)
            cy = sum(a[1] for a in cluster) / len(cluster)
            cz = sum(a[2] for a in cluster) / len(cluster)
            patches.append({"type": ptype, "area": len(cluster),
                            "center": (cx, cy, cz)})
    return patches


def _pairwise_comp(p_type_l, p_type_p):
    """配体-蛋白补丁互补查表。"""
    table = {
        ("hydro", "hydro"): 0.8, ("hydro", "polar"): 0.2,
        ("hydro", "positive"): 0.1, ("hydro", "negative"): 0.1,
        ("polar", "polar"): 0.5, ("polar", "positive"): 0.3,
        ("polar", "negative"): 0.3, ("positive", "negative"): 0.9,
        ("positive", "positive"): -0.3, ("negative", "negative"): -0.3,
    }
    key = (p_type_l, p_type_p) if (p_type_l, p_type_p) in table \
        else (p_type_p, p_type_l)
    return table.get(key, 0.0)


def surface_complement(ligand_patches, pocket_patches):
    """配体-口袋补丁互补分数(加权最大匹配)。"""
    if not ligand_patches or not pocket_patches:
        return 0.0
    total_score = 0.0
    total_area = 0.0
    for lp in ligand_patches:
        if lp["area"] == 0:
            continue
        candidates = [(_pairwise_comp(lp["type"], pp["type"]) *
                       min(lp["area"], pp["area"]) /
                       max(lp["area"], pp["area"], 1))
                      for pp in pocket_patches if pp["area"] > 0]
        if candidates:
            best_score = max(candidates)
            total_score += best_score * lp["area"]
            total_area += lp["area"]
    return total_score / max(total_area, 1)


# ── index 解析 → {pdb_id: -log(Kd/Ki)} ──
def parse_index():
    result = {}
    for line in open(INDEX):
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        if len(parts) >= 5:
            pdb_id = parts[0]
            try:
                log_val = float(parts[3])
                result[pdb_id] = log_val
            except ValueError:
                continue
    return result


def main(n_sample=200):
    print("=" * 72)
    print("PDBbind 表面互补验证 — 配体-口袋补丁互补 vs -log(Kd/Ki)")
    print(f"抽样: {n_sample} 复合物 | refined-set v2020")
    print("=" * 72)

    index = parse_index()
    all_pdbs = sorted(index.keys())
    random.seed(42)
    sample = random.sample(all_pdbs, min(n_sample, len(all_pdbs)))
    print(f"PDBbind 总复合物: {len(index)} | 抽样: {len(sample)}")

    results = []   # (pdb_id, comp_score, neg_log_kd, kd_str)
    skipped = 0
    for i, pdb_id in enumerate(sample):
        base = os.path.join(REFINED, pdb_id)
        prot_path = os.path.join(base, f"{pdb_id}_pocket.pdb")
        lig_path = os.path.join(base, f"{pdb_id}_ligand.mol2")
        if not os.path.isfile(prot_path) or not os.path.isfile(lig_path):
            skipped += 1
            continue
        try:
            prot_atoms = parse_pdb_atoms(prot_path)
            lig_atoms = parse_mol2_atoms(lig_path)
            if not prot_atoms or not lig_atoms:
                skipped += 1
                continue
            lig_patches = extract_patches(lig_atoms)
            pocket_patches = extract_patches(prot_atoms)
            comp = surface_complement(lig_patches, pocket_patches)
            neg_log = index[pdb_id]
            results.append((pdb_id, comp, neg_log))
        except Exception:
            skipped += 1
        if (i + 1) % 50 == 0:
            print(f"  进度: {i+1}/{len(sample)}")

    print(f"\n有效复合物: {len(results)} | 跳过: {skipped}")
    if len(results) < 10:
        print("样本不足, 无法统计")
        return

    comps = [r[1] for r in results]
    neg_logs = [r[2] for r in results]

    # Spearman
    from surfaceome_enzyme_bridge import spearman
    rho = spearman(comps, neg_logs)
    print(f"\n── 量化链验证 ──")
    print(f"  表面互补分数 vs -log(Kd/Ki): Spearman ρ = {rho:.3f}")
    if rho > 0.15:
        print(f"  ✓ 正相关显著——表面互补是结合亲和力的一阶代理(数据坐实)")
    elif rho > 0.05:
        print(f"  △ 弱正相关——方向正确但需补丁精化")
    else:
        print(f"  ✗ 无相关——表面互补在此精度下不预测亲和力(诚实标注)")

    # 分箱: 高互补 vs 低互补的平均 -logKd
    sorted_r = sorted(results, key=lambda x: x[1])
    n3 = len(sorted_r) // 3
    low = sorted_r[:n3]
    mid = sorted_r[n3:2*n3]
    high = sorted_r[2*n3:]
    print(f"\n  三分位: 低互补 mean(-logKd)={sum(r[2] for r in low)/len(low):.2f}")
    print(f"           中互补 mean(-logKd)={sum(r[2] for r in mid)/len(mid):.2f}")
    print(f"           高互补 mean(-logKd)={sum(r[2] for r in high)/len(high):.2f}")
    if high and low:
        delta = (sum(r[2] for r in high) - sum(r[2] for r in low)) / len(high)
        print(f"  高-低差: {delta:+.2f} log units")


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    main(n)
