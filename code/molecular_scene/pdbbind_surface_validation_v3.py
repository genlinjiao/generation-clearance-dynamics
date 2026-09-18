"""pdbbind_surface_validation_v3.py — v3 连续表面场(每原子四维物理向量) 2026-09-18

v2 升级: 4 类离散标签 → 每原子连续四维物理向量 (charge, hydro, hbd, hba)
互补分数 = 近邻原子对的加权互补(非查表) → 捕获电荷分布空间模式。

v1(v2) 4 类标签: ρ=-0.111(+aromatic 后 +0.121) → v3 预期 ρ>0.3

运行: python3 pdbbind_surface_validation_v3.py [N_sample]
"""
import os
import sys
import math
import random

_ROOT = "/Users/jiaogenlin/Projects/ai-half"
REFINED = os.path.join(_ROOT, "data", "refined-set")
INDEX = os.path.join(REFINED, "index", "INDEX_refined_data.2020")

# ── 氨基酸原子→连续特征查表 ──
# (charge, hydrophobicity, hbond_donor, hbond_acceptor) 各 0-1
_RES_ATOM_FEATURES = {
    # 主链
    ("N",): (0.3, 0.0, 0.6, 0.3), ("CA",): (0.0, 0.3, 0.0, 0.0),
    ("C",): (0.3, 0.3, 0.0, 0.5), ("O",): (-0.3, 0.0, 0.0, 0.8),
    ("OXT",): (-0.5, 0.0, 0.0, 0.8),
    # 侧链通用(按氨基酸覆盖)
}

# 残基→侧链特征(按原子名)
_SIDECHAIN_FEATURES = {
    "ALA": {"CB": (0.0, 0.5, 0.0, 0.0)},
    "ARG": {"CB": (0.0, 0.3, 0.0, 0.0), "CG": (0.0, 0.3, 0.0, 0.0),
            "CD": (0.1, 0.3, 0.0, 0.0), "NE": (0.3, 0.0, 0.7, 0.0),
            "CZ": (0.2, 0.0, 0.0, 0.3), "NH1": (0.4, 0.0, 0.8, 0.0),
            "NH2": (0.4, 0.0, 0.8, 0.0)},
    "ASN": {"CB": (0.0, 0.2, 0.0, 0.0), "CG": (0.3, 0.0, 0.0, 0.6),
            "OD1": (-0.4, 0.0, 0.0, 0.8), "ND2": (0.3, 0.0, 0.7, 0.0)},
    "ASP": {"CB": (0.0, 0.2, 0.0, 0.0), "CG": (0.3, 0.0, 0.0, 0.0),
            "OD1": (-0.5, 0.0, 0.0, 0.8), "OD2": (-0.5, 0.0, 0.0, 0.8)},
    "CYS": {"CB": (0.0, 0.5, 0.2, 0.2), "SG": (-0.2, 0.6, 0.2, 0.4)},
    "GLN": {"CB": (0.0, 0.2, 0.0, 0.0), "CG": (0.0, 0.2, 0.0, 0.0),
            "CD": (0.3, 0.0, 0.0, 0.6), "OE1": (-0.4, 0.0, 0.0, 0.8),
            "NE2": (0.3, 0.0, 0.7, 0.0)},
    "GLU": {"CB": (0.0, 0.2, 0.0, 0.0), "CG": (0.0, 0.2, 0.0, 0.0),
            "CD": (0.3, 0.0, 0.0, 0.0), "OE1": (-0.5, 0.0, 0.0, 0.8),
            "OE2": (-0.5, 0.0, 0.0, 0.8)},
    "GLY": {},
    "HIS": {"CB": (0.0, 0.2, 0.0, 0.0), "CG": (0.1, 0.2, 0.0, 0.0),
            "ND1": (0.1, 0.0, 0.5, 0.5), "CD2": (0.1, 0.2, 0.0, 0.3),
            "CE1": (0.1, 0.2, 0.0, 0.3), "NE2": (0.2, 0.0, 0.5, 0.5)},
    "ILE": {"CB": (0.0, 0.5, 0.0, 0.0), "CG1": (0.0, 0.6, 0.0, 0.0),
            "CG2": (0.0, 0.6, 0.0, 0.0), "CD1": (0.0, 0.7, 0.0, 0.0)},
    "LEU": {"CB": (0.0, 0.4, 0.0, 0.0), "CG": (0.0, 0.6, 0.0, 0.0),
            "CD1": (0.0, 0.7, 0.0, 0.0), "CD2": (0.0, 0.7, 0.0, 0.0)},
    "LYS": {"CB": (0.0, 0.3, 0.0, 0.0), "CG": (0.0, 0.4, 0.0, 0.0),
            "CD": (0.1, 0.4, 0.0, 0.0), "CE": (0.2, 0.4, 0.0, 0.0),
            "NZ": (0.5, 0.0, 0.8, 0.0)},
    "MET": {"CB": (0.0, 0.4, 0.0, 0.0), "CG": (0.0, 0.5, 0.0, 0.0),
            "SD": (-0.1, 0.7, 0.0, 0.3), "CE": (0.0, 0.5, 0.0, 0.0)},
    "PHE": {"CB": (0.0, 0.3, 0.0, 0.0), "CG": (0.0, 0.3, 0.0, 0.0),
            "CD1": (0.0, 0.5, 0.0, 0.0), "CD2": (0.0, 0.5, 0.0, 0.0),
            "CE1": (0.0, 0.5, 0.0, 0.0), "CE2": (0.0, 0.5, 0.0, 0.0),
            "CZ": (0.0, 0.5, 0.0, 0.0)},
    "PRO": {"CB": (0.0, 0.4, 0.0, 0.0), "CG": (0.0, 0.4, 0.0, 0.0),
            "CD": (0.1, 0.4, 0.0, 0.0)},
    "SER": {"CB": (0.0, 0.2, 0.3, 0.3), "OG": (0.2, 0.0, 0.5, 0.6)},
    "THR": {"CB": (0.0, 0.3, 0.2, 0.0), "OG1": (0.2, 0.0, 0.5, 0.6),
            "CG2": (0.0, 0.5, 0.0, 0.0)},
    "TRP": {"CB": (0.0, 0.3, 0.0, 0.0), "CG": (0.0, 0.3, 0.0, 0.0),
            "CD1": (0.0, 0.3, 0.3, 0.3), "CD2": (0.0, 0.4, 0.0, 0.0),
            "NE1": (0.2, 0.0, 0.7, 0.0), "CE2": (0.0, 0.3, 0.0, 0.3),
            "CE3": (0.0, 0.4, 0.0, 0.3), "CZ2": (0.0, 0.4, 0.0, 0.3),
            "CZ3": (0.0, 0.4, 0.0, 0.0), "CH2": (0.0, 0.4, 0.0, 0.0)},
    "TYR": {"CB": (0.0, 0.3, 0.0, 0.0), "CG": (0.0, 0.3, 0.0, 0.0),
            "CD1": (0.0, 0.4, 0.0, 0.0), "CD2": (0.0, 0.4, 0.0, 0.0),
            "CE1": (0.0, 0.4, 0.0, 0.0), "CE2": (0.0, 0.4, 0.0, 0.0),
            "CZ": (0.1, 0.3, 0.2, 0.5), "OH": (0.2, 0.0, 0.5, 0.6)},
    "VAL": {"CB": (0.0, 0.4, 0.0, 0.0), "CG1": (0.0, 0.6, 0.0, 0.0),
            "CG2": (0.0, 0.6, 0.0, 0.0)},
}


def _atom_features(resname, atom_name, element):
    """氨基酸原子 → (charge, hydro, hbd, hba) 四维向量。"""
    if resname in _SIDECHAIN_FEATURES and atom_name in _SIDECHAIN_FEATURES[resname]:
        return _SIDECHAIN_FEATURES[resname][atom_name]
    # 主链/通用回退
    if element == "N":
        return (0.2, 0.0, 0.5, 0.3)
    if element == "O":
        return (-0.3, 0.0, 0.0, 0.7)
    if element == "S":
        return (-0.1, 0.6, 0.1, 0.3)
    if element == "C":
        return (0.0, 0.3, 0.0, 0.0)
    return (0.0, 0.2, 0.0, 0.0)


def _mol2_atom_features(atom_type, charge):
    """Mol2 原子类型 → 四维向量(归一化)。"""
    at = atom_type.lower()
    charge_n = max(-1.0, min(charge, 1.0))  # clamp
    if "ar" in at:
        return (charge_n, 0.5, 0.0, 0.2)     # 芳香: 疏水平面
    if at.startswith("c"):
        hydro = 0.5 if ".3" in at else 0.3
        return (charge_n, hydro, 0.0, 0.0)
    if at.startswith("n"):
        hbd = 0.6 if ".3" in at or ".2" in at else 0.0
        return (charge_n, 0.0, hbd, 0.2)
    if at.startswith("o"):
        hba = 0.8 if "co2" in at or ".2" in at else 0.6
        hbd = 0.4 if "oh" in at else 0.0
        return (charge_n, 0.0, hbd, hba)
    if at.startswith("s"):
        return (charge_n, 0.5, 0.0, 0.3)
    if at.startswith("h"):
        return (0.1, 0.0, 0.5, 0.0)
    return (charge_n, 0.2, 0.0, 0.0)


# ── PDB 蛋白原子解析(v3 连续特征) ──
def parse_pdb_v3(path):
    """PDB → [(x,y,z, charge,hydro,hbd,hba)]"""
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        el = line[76:78].strip() if len(line) > 78 else line[12:16].strip()[0]
        resname = line[17:20].strip()
        atom_name = line[12:16].strip()
        try:
            x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        feat = _atom_features(resname, atom_name, el)
        atoms.append((x, y, z) + feat)
    return atoms


# ── Mol2 配体原子解析(v3 连续特征) ──
def parse_mol2_v3(path):
    """Mol2 → [(x,y,z, charge,hydro,hbd,hba)]"""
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
                    feat = _mol2_atom_features(atype, charge)
                    atoms.append((x, y, z) + feat)
                except (ValueError, IndexError):
                    continue
    return atoms


# ── 互补计算(连续向量点积/距离) ──
def surface_complement_v3(lig_atoms, prot_atoms, cutoff=5.0):
    """近邻原子对的四维向量互补加权平均。

    互补: charge 相反吸引 / hydro 匹配 / hbd-hba 互补。
    """
    total_score = 0.0
    total_weight = 0.0
    for lx, ly, lz, *lf in lig_atoms:
        best_pair = 0.0
        for px, py, pz, *pf in prot_atoms:
            dist_sq = (lx - px) ** 2 + (ly - py) ** 2 + (lz - pz) ** 2
            if dist_sq > cutoff ** 2:
                continue
            dist = math.sqrt(dist_sq)
            if dist < 0.1:
                continue
            # 互补分量
            charge_comp = -(lf[0] * pf[0])           # 电荷相反→正
            hydro_comp = 1.0 - abs(lf[1] - pf[1])    # 疏水匹配
            hbd_hba = lf[2] * pf[3] + lf[3] * pf[2]  # 供体-受体互补
            pair_score = 0.3 * charge_comp + 0.3 * hydro_comp + 0.4 * hbd_hba
            # 距离衰减
            decay = max(1.0 - dist / cutoff, 0.0)
            best_pair = max(best_pair, pair_score * decay)
        total_score += best_pair
        total_weight += 1
    return total_score / max(total_weight, 1)


# ── index/Spearman/主流程(复用) ──
def parse_index():
    result = {}
    for line in open(INDEX):
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        if len(parts) >= 5:
            try:
                result[parts[0]] = float(parts[3])
            except ValueError:
                continue
    return result


def _rank(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    ranks = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman(a, b):
    ra, rb = _rank(a), _rank(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    cov = sum((ra[i] - ma) * (rb[i] - mb) for i in range(n))
    va = sum((ra[i] - ma) ** 2 for i in range(n)) ** 0.5
    vb = sum((rb[i] - mb) ** 2 for i in range(n)) ** 0.5
    return cov / (va * vb) if va * vb > 0 else 0.0


def main(n_sample=200):
    print("=" * 72)
    print("PDBbind 表面互补验证 v3 — 连续四维物理向量(每原子)")
    print("=" * 72)

    index = parse_index()
    all_pdbs = sorted(index.keys())
    random.seed(42)
    sample = random.sample(all_pdbs, min(n_sample, len(all_pdbs)))

    results = []
    skipped = 0
    for i, pdb_id in enumerate(sample):
        base = os.path.join(REFINED, pdb_id)
        prot_path = os.path.join(base, f"{pdb_id}_pocket.pdb")
        lig_path = os.path.join(base, f"{pdb_id}_ligand.mol2")
        if not os.path.isfile(prot_path) or not os.path.isfile(lig_path):
            skipped += 1
            continue
        try:
            prot = parse_pdb_v3(prot_path)
            lig = parse_mol2_v3(lig_path)
            if not prot or not lig:
                skipped += 1
                continue
            comp = surface_complement_v3(lig, prot, cutoff=5.0)
            neg_log = index[pdb_id]
            results.append((pdb_id, comp, neg_log))
        except Exception:
            skipped += 1
        if (i + 1) % 50 == 0:
            print(f"  进度: {i+1}/{len(sample)}")

    print(f"\n有效: {len(results)} | 跳过: {skipped}")
    if len(results) < 10:
        print("样本不足")
        return

    comps = [r[1] for r in results]
    neg_logs = [r[2] for r in results]
    rho = spearman(comps, neg_logs)
    print(f"\n── 量化链验证 ──")
    print(f"  v3 连续表面场 vs -log(Kd/Ki): Spearman ρ = {rho:.3f}")
    print(f"  (v1 4 类标签 ρ=-0.111 / v2 +aromatic ρ=+0.121)")
    if rho > 0.3:
        print(f"  ✓✓ 显著正相关——v3 连续场大幅改善(数据坐实)")
    elif rho > 0.15:
        print(f"  ✓ 正相关——v3 改善但需 v4(ML)精化")
    else:
        print(f"  △ 仍弱——需要 v4(ML)或物理力场参数")


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    main(n)