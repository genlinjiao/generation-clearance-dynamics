"""pdbbind_ml_validation.py — ML 增强结合亲和力验证(CCTR 阶 4 预研) 2026-09-18

特征工程(~45 维) → RandomForest/GradientBoosting → 5-fold CV → R²/RMSE/ρ
对比纯几何互补分数 → ML 增量信息量。

运行: python3 pdbbind_ml_validation.py [N_sample]
"""
import os
import sys
import math
import random
import time

_ROOT = "/Users/jiaogenlin/Projects/ai-half"
REFINED = os.path.join(_ROOT, "data", "refined-set")
INDEX = os.path.join(REFINED, "index", "INDEX_refined_data.2020")
sys.path.insert(0, os.path.join(_ROOT, "scene_mathematics", "extended", "molecular_scene"))

import numpy as np
from scipy.spatial.distance import cdist
from surface_interaction import _COMPLEMENT


def parse_pdb_atoms(path):
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        el = line[76:78].strip() if len(line) > 78 else line[12:16].strip()[0]
        resname = line[17:20].strip()
        try:
            x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            bf = float(line[60:66]) if len(line) > 66 else 20.0
        except ValueError:
            continue
        atoms.append((x, y, z, el, resname, bf))
    return atoms


def parse_mol2_atoms(path):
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


def _pairwise_comp(t1, t2):
    table = {
        ("hydro", "hydro"): 0.6, ("hydro", "polar"): 0.1,
        ("hydro", "positive"): 0.05, ("hydro", "negative"): 0.05,
        ("hydro", "aromatic"): 0.4, ("aromatic", "aromatic"): 0.8,
        ("aromatic", "positive"): 0.6, ("aromatic", "polar"): 0.2,
        ("aromatic", "negative"): 0.05,
        ("polar", "polar"): 0.5, ("polar", "positive"): 0.3,
        ("polar", "negative"): 0.3, ("positive", "negative"): 0.9,
        ("positive", "positive"): -0.3, ("negative", "negative"): -0.3,
    }
    key = (t1, t2) if (t1, t2) in table else (t2, t1)
    return table.get(key, 0.0)


def _atom_surf_type(el, atype="", charge=0.0):
    at = atype.lower() if atype else el.lower()
    if ".ar" in at or at in ("cg", "cd1", "cd2", "ce1", "ce2", "cz", "ce3", "cz2", "cz3"):
        return "aromatic"
    if el == "C":
        return "hydro"
    if el == "S":
        return "hydro"
    if el == "N":
        if charge > 0.2:
            return "positive"
        return "polar"
    if el == "O":
        if charge < -0.3:
            return "negative"
        return "polar"
    return "polar"


def extract_patches(atoms, patch_radius=4.0):
    groups = {}
    for a in atoms:
        st = _atom_surf_type(a[3], a[4] if len(a) > 4 else "", a[4] if len(a) > 4 and isinstance(a[4], float) else 0.0)
        groups.setdefault(st, []).append(a)
    patches = []
    for st, group in groups.items():
        grid = {}
        for a in group:
            key = (int(a[0] / patch_radius), int(a[1] / patch_radius), int(a[2] / patch_radius))
            grid.setdefault(key, []).append(a)
        for key, cluster in grid.items():
            cx = sum(a[0] for a in cluster) / len(cluster)
            cy = sum(a[1] for a in cluster) / len(cluster)
            cz = sum(a[2] for a in cluster) / len(cluster)
            patches.append({"type": st, "area": len(cluster), "center": (cx, cy, cz)})
    return patches


def surface_complement(lig_patches, pocket_patches):
    total_score = 0.0
    total_area = 0.0
    for lp in lig_patches:
        if lp["area"] == 0:
            continue
        best = max((_pairwise_comp(lp["type"], pp["type"]) *
                    min(lp["area"], pp["area"]) /
                    max(lp["area"], pp["area"], 1))
                   for pp in pocket_patches if pp["area"] > 0)
        total_score += best * lp["area"]
        total_area += lp["area"]
    return total_score / max(total_area, 1)


def extract_features(prot_atoms, lig_atoms):
    feats = {}
    prot_els = [a[3] for a in prot_atoms]
    n_prot = len(prot_atoms)
    feats["prot_n_atoms"] = n_prot
    for el in ("C", "N", "O", "S"):
        feats[f"prot_n_{el}"] = sum(1 for e in prot_els if e == el)
    feats["prot_bf_mean"] = np.mean([a[5] for a in prot_atoms]) if prot_atoms else 0
    feats["prot_bf_std"] = np.std([a[5] for a in prot_atoms]) if prot_atoms else 0
    resnames = set(a[4] for a in prot_atoms)
    feats["prot_n_residues"] = len(resnames)

    lig_coords = np.array([(a[0], a[1], a[2]) for a in lig_atoms])
    prot_coords = np.array([(a[0], a[1], a[2]) for a in prot_atoms])
    n_lig = len(lig_atoms)

    if n_lig > 0 and n_prot > 0:
        dist_mat = cdist(lig_coords, prot_coords)
        contact_mask = dist_mat < 5.0
        contact_prot = contact_mask.any(axis=0)
        contact_lig = contact_mask.any(axis=1)
        feats["n_contact_prot"] = int(contact_prot.sum())
        feats["n_contact_lig"] = int(contact_lig.sum())
        contact_els = [prot_els[i] for i in range(n_prot) if contact_prot[i]]
        for el in ("C", "N", "O", "S"):
            feats[f"contact_n_{el}"] = contact_els.count(el)
        feats["contact_frac_polar"] = (contact_els.count("N") + contact_els.count("O")) / max(len(contact_els), 1)
        min_dists = dist_mat.min(axis=1)
        for lo, hi in [(0, 2), (2, 3.5), (3.5, 5), (5, 8), (8, 12)]:
            feats[f"dist_bin_{lo}_{hi}"] = int(((min_dists >= lo) & (min_dists < hi)).sum())
        feats["mean_min_dist"] = float(min_dists.mean())
        feats["min_min_dist"] = float(min_dists.min())
        feats["max_min_dist"] = float(min_dists.max())
        hydro_c = sum(1 for i in range(n_prot) if contact_prot[i] and prot_els[i] == "C")
        polar_c = sum(1 for i in range(n_prot) if contact_prot[i] and prot_els[i] in ("N", "O"))
        feats["hydro_polar_ratio"] = hydro_c / max(polar_c, 1)
        feats["pairs_4A"] = int((dist_mat < 4.0).sum())
        feats["pairs_6A"] = int((dist_mat < 6.0).sum())
        feats["buried_area_proxy"] = feats["pairs_6A"] / max(feats["pairs_4A"], 1)
    else:
        for k in ["n_contact_prot", "n_contact_lig", "contact_frac_polar", "mean_min_dist",
                  "min_min_dist", "max_min_dist", "hydro_polar_ratio", "pairs_4A",
                  "pairs_6A", "buried_area_proxy"]:
            feats[k] = 0.0
        for el in ("C", "N", "O", "S"):
            feats[f"contact_n_{el}"] = 0
        for lo, hi in [(0, 2), (2, 3.5), (3.5, 5), (5, 8), (8, 12)]:
            feats[f"dist_bin_{lo}_{hi}"] = 0

    feats["lig_n_atoms"] = n_lig
    if n_lig > 0:
        lig_types = [a[3] for a in lig_atoms]
        lig_charges = [a[4] for a in lig_atoms]
        feats["lig_n_aromatic"] = sum(1 for t in lig_types if ".ar" in t.lower())
        feats["lig_n_hydro"] = sum(1 for t in lig_types if t.lower().startswith("c") and ".ar" not in t.lower())
        feats["lig_n_n"] = sum(1 for t in lig_types if t.lower().startswith("n"))
        feats["lig_n_o"] = sum(1 for t in lig_types if t.lower().startswith("o"))
        feats["lig_charge_mean"] = float(np.mean(lig_charges))
        feats["lig_charge_std"] = float(np.std(lig_charges))
        feats["lig_charge_min"] = min(lig_charges)
        feats["lig_charge_max"] = max(lig_charges)
        feats["lig_n_neg"] = sum(1 for c in lig_charges if c < -0.2)
        feats["lig_n_pos"] = sum(1 for c in lig_charges if c > 0.2)
        feats["lig_mw_proxy"] = sum(
            12.0 if t.lower().startswith("c") else
            14.0 if t.lower().startswith("n") else
            16.0 if t.lower().startswith("o") else
            32.0 if t.lower().startswith("s") else 1.0
            for t in lig_types)
    else:
        for k in ["lig_n_aromatic", "lig_n_hydro", "lig_n_n", "lig_n_o",
                  "lig_charge_mean", "lig_charge_std", "lig_charge_min",
                  "lig_charge_max", "lig_n_neg", "lig_n_pos", "lig_mw_proxy"]:
            feats[k] = 0.0
    return feats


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


def main(n_sample=0, test_frac=0.15):
    """全量训练+独立测试集验证。

    n_sample=0 → 全部 5316 复合物
    test_frac → 留出独立测试集比例(15%)
    其余 85% 5-fold CV 训练
    """
    print("=" * 72)
    print("ML 增强结合亲和力验证 — 特征工程→RandomForest→5-fold CV")
    print(f"抽样: {n_sample} 复合物 | PDBbind refined-set v2020")
    print("=" * 72)

    index = parse_index()
    all_pdbs = sorted(index.keys())
    random.seed(42)
    if n_sample > 0:
        sample = random.sample(all_pdbs, min(n_sample, len(all_pdbs)))
    else:
        sample = all_pdbs

    X, y, ids = [], [], []
    t0 = time.time()
    errors = 0
    for i, pdb_id in enumerate(sample):
        base = os.path.join(REFINED, pdb_id)
        prot_path = os.path.join(base, f"{pdb_id}_pocket.pdb")
        lig_path = os.path.join(base, f"{pdb_id}_ligand.mol2")
        if not os.path.isfile(prot_path) or not os.path.isfile(lig_path):
            continue
        try:
            prot = parse_pdb_atoms(prot_path)
            lig = parse_mol2_atoms(lig_path)
            if not prot or not lig:
                continue
            feats = extract_features(prot, lig)
            X.append(list(feats.values()))
            y.append(index[pdb_id])
            ids.append(pdb_id)
        except Exception as e:
            errors += 1
            if errors <= 3:
                print(f"  ERROR {pdb_id}: {type(e).__name__}: {e}")
        if (i + 1) % 100 == 0:
            print(f"  进度: {i+1}/{len(sample)} ({time.time()-t0:.0f}s)")

    print(f"\n特征提取完成: {len(X)} 复合物 × {len(X[0]) if X else 0} 特征 | 错误: {errors}")
    if len(X) == 0:
        print("无有效数据")
        return

    X_arr = np.array(X)
    y_arr = np.array(y)

    # 独立测试集留出(15%)
    from sklearn.model_selection import train_test_split
    X_train, X_test, y_train, y_test, ids_train, ids_test = train_test_split(
        X_arr, y_arr, ids, test_size=test_frac, random_state=42)
    print(f"训练集: {len(X_train)} | 测试集: {len(X_test)}")

    from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
    from sklearn.model_selection import cross_val_predict, KFold
    from sklearn.metrics import r2_score, mean_squared_error

    for model_name, model in [
        ("RandomForest", RandomForestRegressor(n_estimators=300, max_depth=18, random_state=42, n_jobs=-1)),
        ("GradientBoosting", GradientBoostingRegressor(n_estimators=300, max_depth=8, learning_rate=0.08, random_state=42)),
    ]:
        # 5-fold CV(训练集)
        kf = KFold(n_splits=5, shuffle=True, random_state=42)
        y_pred = cross_val_predict(model, X_train, y_train, cv=kf)
        r2 = r2_score(y_train, y_pred)
        rmse = math.sqrt(mean_squared_error(y_train, y_pred))
        rho = spearman(y_train.tolist(), y_pred.tolist())
        print(f"  {model_name} CV: R²={r2:.3f}  RMSE={rmse:.3f}  ρ={rho:.3f}")
        # 独立测试集
        model.fit(X_train, y_train)
        y_test_pred = model.predict(X_test)
        r2_test = r2_score(y_test, y_test_pred)
        rmse_test = math.sqrt(mean_squared_error(y_test, y_test_pred))
        rho_test = spearman(y_test.tolist(), y_test_pred.tolist())
        print(f"  {model_name} 独立测试: R²={r2_test:.3f}  RMSE={rmse_test:.3f}  ρ={rho_test:.3f}")

    # ── 纯几何互补对照 ──
    print("\n── 纯几何互补分数对照(相同样本) ──")
    geo_comps, geo_negs = [], []
    for pdb_id in ids_test[:100]:
        base = os.path.join(REFINED, pdb_id)
        try:
            pa = parse_pdb_atoms(os.path.join(base, f"{pdb_id}_pocket.pdb"))
            la = parse_mol2_atoms(os.path.join(base, f"{pdb_id}_ligand.mol2"))
            lp = extract_patches(la)
            pp = extract_patches(pa)
            geo_comps.append(surface_complement(lp, pp))
            geo_negs.append(index[pdb_id])
        except Exception:
            continue
    if len(geo_comps) > 10:
        rho_geo = spearman(geo_comps, geo_negs)
        print(f"  纯几何互补 Spearman ρ = {rho_geo:.3f} (n={len(geo_comps)})")

    # ── 特征重要性 ──
    rf = RandomForestRegressor(n_estimators=300, max_depth=18, random_state=42, n_jobs=-1)
    rf.fit(X_train, y_train)
    importances = rf.feature_importances_
    feat_names = list(extract_features(
        parse_pdb_atoms(os.path.join(REFINED, ids[0], ids[0] + "_pocket.pdb")),
        parse_mol2_atoms(os.path.join(REFINED, ids[0], ids[0] + "_ligand.mol2"))
    ).keys()) if ids else []
    ranked = sorted(zip(feat_names, importances), key=lambda x: -x[1])[:10]
    print("\n── Top 10 特征重要性 ──")
    for name, imp in ranked:
        print(f"  {name:<28} {imp:.4f}")

    print(f"\n── 总耗时: {time.time()-t0:.0f}s ──")


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    main(n)