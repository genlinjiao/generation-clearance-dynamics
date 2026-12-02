#!/usr/bin/env python3
"""几何仪器校准：生物大分子相互作用三级可判域测定
冻结来源: biomolecular_interaction_calibration_freeze.json (2026-12-01)
思想站点: docs/KOS_生物大分子相互作用可计算化_思想站点_20261201.md §4.3

四档仪器变体（冻结配置，禁止逐对调参）:
  V1 纯形状        contact 求和 1/d, 归一 sqrt(nQ*nT)
  V2 化学标签补丁   供体-受体 +2 / 疏水-疏水 +1 / 同号电荷 -2 / 异号 +2 / 其它 0.1
  V3 氢键几何势     D..A<=3.5A 且 C-D..A 角>=120°, 每 sqrt(nQ*nT) 归一计数
  V4 粗静电        -sum(q_a*q_b*332/(4r)) (r<=12A), 归一 sqrt(nQ*nT)
姿态协议: seed=20261201, N=200 随机刚体位姿, 得分=位姿最大分
"""
import json, math, os, random, glob
import numpy as np
from scipy.spatial import cKDTree

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, 'calib_data')
FREEZE = json.load(open(os.path.join(BASE, 'biomolecular_interaction_calibration_freeze.json')))
SEED = 20261201
N_POSE = 200
VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'P': 1.80, 'S': 1.80}
DNA_RES = {'DA': 'A', 'DT': 'T', 'DG': 'G', 'DC': 'C'}
RNA_RES = {'A', 'U', 'G', 'C'}
# 碱基主沟识别原子性质 (name -> (donor, acceptor))
BASE_ATOMS = {
    'A': {'N6': (1, 0), 'N1': (0, 1), 'N7': (0, 1)},
    'T': {'N3': (1, 0), 'O4': (0, 1), 'O2': (0, 1)},
    'G': {'N2': (1, 0), 'N1': (0, 1), 'N7': (0, 1), 'O6': (0, 1)},
    'C': {'N4': (1, 0), 'N3': (0, 1), 'O2': (0, 1)},
}
CHARGED_RES = {'ARG': 1, 'LYS': 1, 'ASP': -1, 'GLU': -1}


def parse_pdb(path):
    """极简 PDB 解析: 返回 chain -> [atom dicts]"""
    chains = {}
    for line in open(path, errors='ignore'):
        if not line.startswith(('ATOM  ', 'HETATM')):
            continue
        if len(line) < 60:
            continue
        resn = line[17:20].strip()
        if resn in ('HOH', 'WAT', 'SO4', 'PO4'):
            continue
        el = line[76:78].strip()
        if not el:
            el = ''.join(c for c in line[12:16] if c.isalpha())[:1]
        ch = line[21]
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            resseq = int(line[22:26])
        except ValueError:
            continue
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            continue
        name = line[12:16].strip()
        chains.setdefault(ch, []).append(
            dict(res=resn, seq=resseq, name=name, el=el,
                 xyz=(x, y, z), het=line.startswith('HETATM')))
    return chains


def chain_type(atoms):
    has_dna = any(a['res'] in DNA_RES for a in atoms)
    has_rna = any(a['res'] in RNA_RES and any(
        b['name'] == 'P' and b['seq'] == a['seq'] for b in atoms) for a in atoms)
    if has_dna and not has_rna:
        return 'dna'
    if has_rna:
        return 'rna'
    return 'protein'


def atom_props(a):
    """(donor, acceptor, charge, hydrophobic)——冻结口径"""
    el = a['el']
    res = a['res']
    if res in DNA_RES or res in RNA_RES:
        if a['name'] == 'P':
            return (0, 0, -1.0, 0)
        if el == 'N':
            return (1, 1, 0.0, 0)
        if el == 'O':
            return (0, 1, 0.0, 0)
        return (0, 0, 0.0, 1 if el == 'C' else 0)
    if el == 'N':
        d, acc = 1, 0 if res in ('PRO',) else 1
        q = CHARGED_RES.get(res, 0.0)
        return (d, acc, q, 0)
    if el == 'O':
        return (0, 1, 0.0, 0)
    if el in ('C',):
        return (0, 0, 0.0, 1)
    if el == 'S':
        return (1, 1, 0.0, 1)
    return (0, 0, 0.0, 0)


class Chain:
    def __init__(self, atoms, cid):
        self.cid = cid
        self.atoms = atoms
        self.xyz = np.array([a['xyz'] for a in atoms])
        self.props = [atom_props(a) for a in atoms]
        self.el = [a['el'] for a in atoms]
        self.res = [a['res'] for a in atoms]
        self.name = [a['name'] for a in atoms]
        self.seq = [a['seq'] for a in atoms]
        self.chg = np.array([p[2] for p in self.props])
        # 表面原子 = 至少一个探针方向无近邻 (Shrake-Rupley 简化, 42 探针)
        self.surface_mask = self._surface_mask()
        self.surf_xyz = self.xyz[self.surface_mask]
        self.surf_idx = np.where(self.surface_mask)[0]
        self._precompute_alt()

    def _surface_mask(self):
        """Shrake-Rupley 简化: 每原子 42 探针 (半径 vdW_i+1.4); 探针点被掩埋=
        与任一其它原子中心距离 < vdW_j+1.4; 存活探针数>=1 → 表面暴露"""
        tree = cKDTree(self.xyz)
        probes = _fib_sphere(42)
        n = len(self.xyz)
        occ_r = np.array([VDW.get(e, 1.7) + 1.4 for e in self.el])
        mask = np.zeros(n, dtype=bool)
        for p in probes:
            pts = self.xyz + p * (np.array([VDW.get(e, 1.7) for e in self.el]) + 1.4)[:, None]
            cand = tree.query_ball_point(pts, 3.4)
            for i, lst in enumerate(cand):
                if mask[i]:
                    continue
                buried = False
                for j in lst:
                    if j == i:
                        continue
                    d = np.linalg.norm(pts[i] - self.xyz[j])
                    if d < occ_r[j]:
                        buried = True
                        break
                if not buried:
                    mask[i] = True
        return mask

    def _precompute_alt(self):
        """每原子最近同残基其它重原子索引 (H 键角 C-D..A 的 C 参考近似)"""
        self.alt = []
        by_res = {}
        for k, a in enumerate(self.atoms):
            if a['el'] in ('N', 'O', 'C', 'S'):
                by_res.setdefault((a['seq'], a['res']), []).append(k)
        for k, a in enumerate(self.atoms):
            cands = by_res.get((a['seq'], a['res']), [])
            best, bd = None, 1e9
            for k2 in cands:
                if k2 == k:
                    continue
                d = float(np.linalg.norm(self.xyz[k] - self.xyz[k2]))
                if d < bd:
                    bd, best = d, k2
            self.alt.append(best)


def _fib_sphere(n):
    pts = []
    golden = math.pi * (3 - math.sqrt(5))
    for i in range(n):
        y = 1 - (i / (n - 1)) * 2
        r = math.sqrt(max(0, 1 - y * y))
        th = golden * i
        pts.append((math.cos(th) * r, math.sin(th) * r, y))
    return np.array(pts)


def random_quat(rng):
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    q = [math.sqrt(1 - u1) * math.sin(2 * math.pi * u2),
         math.sqrt(1 - u1) * math.cos(2 * math.pi * u2),
         math.sqrt(u1) * math.sin(2 * math.pi * u3),
         math.sqrt(u1) * math.cos(2 * math.pi * u3)]
    w, x, y, z = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


def pair_scores(idx_q, idx_t, q: Chain, t: Chain, max_r=4.5):
    """给定两链的原子索引子集, 返回接触原子对 (V1..V4 分量)"""
    xyz_q = q.xyz[idx_q]
    xyz_t = t.xyz[idx_t]
    tq = cKDTree(xyz_q)
    tt = cKDTree(xyz_t)
    pairs = tq.query_ball_tree(tt, max_r)
    rows, cols, dists = [], [], []
    for i, lst in enumerate(pairs):
        for j in lst:
            rows.append(i)
            cols.append(j)
            dists.append(np.linalg.norm(xyz_q[i] - xyz_t[j]))
    return np.array(rows), np.array(cols), np.array(dists)


def score_pair(q: Chain, t: Chain, variant, rng, posed=True):
    """查询链 q 对目标链 t 打分. posed=True 走姿态协议 (surface 原子); False 用当前坐标."""
    if posed:
        surf_xyz = q.surf_xyz
        centroid = surf_xyz.mean(axis=0)
        lo, hi = t.xyz.min(axis=0), t.xyz.max(axis=0)
        best = None
        tp = cKDTree(t.surf_xyz)
        for _ in range(N_POSE):
            R = random_quat(rng)
            off = lo + np.array([rng.random() for _ in range(3)]) * (hi - lo)
            # macOS Accelerate dgemm 伪浮点标志怪癖: 结果实测正确, 局部抑制,
            # isfinite 守卫保留为真安全网
            with np.errstate(all='ignore'):
                xyz_p = (surf_xyz - centroid) @ R.T + off
                posed_all = (q.xyz - centroid) @ R.T + off
            if not np.all(np.isfinite(xyz_p)) or not np.all(np.isfinite(posed_all)):
                continue
            surf_posed = posed_all[q.surf_idx]
            pairs = cKDTree(xyz_p).query_ball_tree(tp, 4.5)
            n = sum(len(p) for p in pairs)
            if n == 0:
                continue
            c = _pose_score(xyz_p, pairs, q, t, variant, posed_all)
            if best is None or c > best:
                best = c
        return best if best is not None else 0.0
    return _contact_variant_coords(q, t, variant)


def _pose_score(xyz_p, pairs, q: Chain, t: Chain, variant, posed_all):
    """位姿上的接触打分 (i 为 surf 子集索引; posed_all 供氢键角参考原子坐标)"""
    n = sum(len(p) for p in pairs)
    if n == 0:
        return 0.0
    s = 0.0
    for i, lst in enumerate(pairs):
        i_s = q.surf_idx[i]
        for j in lst:
            if variant == 'V1':
                s += 1.0 / max(1.0, np.linalg.norm(xyz_p[i] - t.surf_xyz[j]))
            elif variant == 'V2':
                s += _label_w(q.props[i_s], t.props[t.surf_idx[j]])
            elif variant == 'V4':
                s += -(q.chg[i_s] * t.chg[t.surf_idx[j]] * 332.0 /
                       max(2.0, 4.0 * np.linalg.norm(xyz_p[i] - t.surf_xyz[j])))
    if variant == 'V3':
        s = _hbond_count_posed(posed_all, xyz_p, pairs, q, t) * 1.0
    if variant in ('V1', 'V2'):
        s /= math.sqrt(max(1, len(q.surf_idx) * len(t.surf_idx))) ** 0.25
    return s


def _contact_variant(xyz_p, q, t, variant):
    """保留兼容旧签名 (不再使用)"""
    return _pose_score(xyz_p, None, q, t, variant, None)


def _hbond_count_posed(posed_all, surf_posed, pairs, q: Chain, t: Chain):
    """跨界面氢键计数 (posed 帧): surf 对内 D..A<=3.5A + C-D..A 角>=120°
    (C=同残基最近其它重原子 q.alt, 位姿坐标取 posed_all)"""
    cnt = 0
    for i, lst in enumerate(pairs):
        i_s = q.surf_idx[i]
        if q.el[i_s] not in ('N', 'O'):
            continue
        d0, acc0, _, _ = q.props[i_s]
        ai = q.alt[i_s]
        if ai is None:
            continue
        for j in lst:
            j_s = t.surf_idx[j]
            d1, acc1, _, _ = t.props[j_s]
            if not ((d0 and acc1) or (d1 and acc0)):
                continue
            if np.linalg.norm(surf_posed[i] - t.surf_xyz[j]) > 3.5:
                continue
            v1 = posed_all[ai] - surf_posed[i]
            v2 = t.surf_xyz[j] - surf_posed[i]
            cang = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9)
            if cang >= math.cos(math.radians(120)):
                cnt += 1
    return cnt


def _label_w(pq, pt):
    d0, a0, c0, h0 = pq
    d1, a1, c1, h1 = pt
    if (d0 and a1) or (d1 and a0):
        return 2.0
    if c0 and c1:
        return 2.0 if c0 * c1 < 0 else -2.0
    if h0 and h1:
        return 1.0
    return 0.1


def _contact_variant_coords(q: Chain, t: Chain, variant):
    """原生坐标打分 (SET-C 用): 全表面原子 KD 树"""
    tq = cKDTree(q.surf_xyz)
    tt = cKDTree(t.surf_xyz)
    pairs = tq.query_ball_tree(tt, 4.5)
    n = sum(len(p) for p in pairs)
    if n == 0:
        return 0.0
    if variant == 'V1':
        s = sum(1.0 for p in pairs for _ in p)
        return s / math.sqrt(max(1, len(q.surf_idx) * len(t.surf_idx))) ** 0.25
    s = 0.0
    for i, lst in enumerate(pairs):
        for j in lst:
            if variant == 'V2':
                s += _label_w(q.props[q.surf_idx[i]], t.props[t.surf_idx[j]])
            elif variant == 'V4':
                s += -(q.chg[q.surf_idx[i]] * t.chg[t.surf_idx[j]] * 332.0 /
                       max(2.0, 4.0 * np.linalg.norm(q.surf_xyz[i] - t.surf_xyz[j])))
    if variant == 'V3':
        return _hbond_count_native(q, t) * 1.0
    s /= math.sqrt(max(1, len(q.surf_idx) * len(t.surf_idx))) ** 0.25
    return s


def _hbond_count_native(q: Chain, t: Chain):
    """原生坐标跨界面氢键 (全原子 KD 树; 性质一律读 Chain.props——重标注必须生效)"""
    tq = cKDTree(q.xyz)
    tt = cKDTree(t.xyz)
    pairs = tq.query_ball_tree(tt, 3.5)
    cnt = 0
    for i, lst in enumerate(pairs):
        if q.el[i] not in ('N', 'O'):
            continue
        d0, acc0, _, _ = q.props[i]
        for j in lst:
            if t.el[j] not in ('N', 'O'):
                continue
            d1, acc1, _, _ = t.props[j]
            if not ((d0 and acc1) or (d1 and acc0)):
                continue
            ai = q.alt[i]
            if ai is None:
                continue
            v1 = q.xyz[ai] - q.xyz[i]
            v2 = t.xyz[j] - q.xyz[i]
            cang = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9)
            if cang >= math.cos(math.radians(120)):
                cnt += 1
    return cnt


def auroc(pos_scores, neg_scores):
    """秩法 AUROC (Mann-Whitney)"""
    if not pos_scores or not neg_scores:
        return None
    allv = [(s, 1) for s in pos_scores] + [(s, 0) for s in neg_scores]
    allv.sort(key=lambda x: x[0])
    n_pos = sum(1 for _, l in allv if l)
    n_neg = len(allv) - n_pos
    rank_sum = 0.0
    i = 0
    while i < len(allv):
        j = i
        while j < len(allv) and allv[j][0] == allv[i][0]:
            j += 1
        avg_rank = (i + j + 1) / 2.0
        for k in range(i, j):
            if allv[k][1] == 1:
                rank_sum += avg_rank
        i = j
    return (rank_sum - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)


def b_form_dna(seq):
    """参数化 B-DNA 双链 (简化表示: 每核苷酸 = P 原子(-1) + 碱基性质点)"""
    rise, twist, radius = 3.32, math.radians(34.3), 10.0
    chains = {'X': [], 'Y': []}
    for i, base in enumerate(seq):
        ang = i * twist
        for cid, sign in (('X', 1), ('Y', -1)):
            px, py = sign * radius * math.cos(ang), sign * radius * math.sin(ang)
            pz = i * rise + (2.5 if sign < 0 else 0)
            chains[cid].append(dict(res='D' + base if cid == 'X' else
                                    {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}[base],
                                    seq=i, name='P', el='P',
                                    xyz=(px, py, pz), het=False))
            # 碱基识别点 (沿径向外推)
            bx, by = sign * (radius - 6.0) * math.cos(ang), sign * (radius - 6.0) * math.sin(ang)
            bz = pz + 1.2 * sign
            chains[cid].append(dict(res='D' + base if cid == 'X' else
                                    {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}[base],
                                    seq=i, name='BASE', el='N',
                                    xyz=(bx, by, bz), het=False))
    return chains


# ---------------- DNA 碱基重标注 (SET-C) ----------------

BASE_PROP_SETS = {
    'A': [(1, 0), (0, 1), (0, 1)],
    'T': [(1, 0), (0, 1), (0, 1)],
    'G': [(1, 0), (0, 1), (0, 1), (0, 1)],
    'C': [(1, 0), (0, 1), (0, 1)],
}
BASE_ATOM_NAMES = set(n for b in BASE_ATOMS.values() for n in b)


def relabel_dna(chain: Chain, new_bases):
    """固定坐标上碱基身份重标注: 同残基的 base 区原子按目标碱基性质集逐位替换"""
    import copy
    c = copy.deepcopy(chain)
    by_res = {}
    for k, a in enumerate(c.atoms):
        if a['res'] in DNA_RES and a['name'] in BASE_ATOM_NAMES:
            by_res.setdefault(a['seq'], []).append(k)
    for i, resseq in enumerate(sorted(by_res)):
        tgt = new_bases[i % len(new_bases)]
        props = BASE_PROP_SETS[tgt]
        ks = sorted(by_res[resseq])
        for j, k in enumerate(ks):
            d, a = props[j % len(props)]
            c.props[k] = (d, a, c.props[k][2], c.props[k][3])
    return c


def dna_letters(chain: Chain):
    """复合物中 DNA 链的碱基字母序列 (按残基序)"""
    seen = {}
    for k, a in enumerate(chain.atoms):
        if a['res'] in DNA_RES:
            seen[a['seq']] = DNA_RES[a['res']]
    return [seen[s] for s in sorted(seen)]


# ---------------- SET 执行器 ----------------

VARIANTS = ['V1', 'V2', 'V3', 'V4']


def load_bm5(subdir, n_max):
    """BM5.5 结合构象: 返回 [(complex_id, receptor_chain, ligand_chain)]"""
    out = []
    for f in sorted(glob.glob(os.path.join(DATA, 'bm5', 'benchmark5.5', 'structures', f'*_l_b.pdb'))):
        cid = os.path.basename(f)[:4]
        rec_f = f.replace('_l_b', '_r_b')
        if not os.path.exists(rec_f):
            continue
        lig_chains = parse_pdb(f)
        rec_chains = parse_pdb(rec_f)
        lig_atoms = [a for cl in lig_chains.values() for a in cl]
        rec_atoms = [a for cl in rec_chains.values() for a in cl]
        if not lig_atoms or not rec_atoms:
            continue
        out.append((cid, Chain(rec_atoms, cid + '_r'), Chain(lig_atoms, cid + '_l')))
        if n_max and len(out) >= n_max:
            break
    return out


def load_tfdna(n_max):
    """TF-DNA 复合物: 本地 PDB 后过滤 (有 DNA, 无 RNA; <1k 残缺文件跳过)。
    DNA 链一律重标注到自身碱基 (对称口径: cognate 与 shuffle 同在
    碱基特异性质下打分——修复首轮 cognate 身份盲/shuffle 特异的
    不对称比较 artifact)"""
    out = []
    for f in sorted(glob.glob(os.path.join(DATA, 'tfdna', '*.pdb'))):
        try:
            if os.path.getsize(f) < 1000:
                continue
            chains = parse_pdb(f)
        except Exception:
            continue
        prot, dna = [], []
        for cid, atoms in chains.items():
            t = chain_type(atoms)
            if t == 'protein':
                prot.extend(atoms)
            elif t == 'dna':
                dna.extend(atoms)
        if not prot or not dna or len(dna) < 40:
            continue
        D = Chain(dna, 'D')
        D = relabel_dna(D, dna_letters(D))  # 对称口径: 重标注到自身碱基
        out.append((os.path.basename(f)[:4], Chain(prot, 'P'), D))
        if n_max and len(out) >= n_max:
            break
    return out


def load_negatives(n_max, bm5):
    """负样本: BM5 蛋白链 (非 DNA 结合对照; 纯度以 BM5 类别先验近似) + PDBbind 蛋白"""
    negs = []
    for cid, rec, lig in bm5[:80]:
        negs.append(rec)
        if len(negs) >= n_max // 2:
            break
    prot_pdbs = sorted(glob.glob('/Users/jiaogenlin/Projects/ai-half/data/refined-set/*/*_protein.pdb'))
    for f in prot_pdbs:
        if len(negs) >= n_max:
            break
        try:
            chains = parse_pdb(f)
            atoms = [a for cl in chains.values() for a in cl]
            if 100 < len(atoms) < 8000 and chain_type(atoms) == 'protein':
                negs.append(Chain(atoms, os.path.basename(f)[:8]))
        except Exception:
            pass
    return negs


def run_set_a(complexes, rng, out):
    """伙伴级: native 对 vs 跨复合物随机对 (姿态协议)"""
    n = len(complexes)
    pos_scores = {v: [] for v in VARIANTS}
    neg_scores = {v: [] for v in VARIANTS}
    pos_pairs = [(r, l) for _, r, l in complexes]
    decoy_pairs = []
    for i in range(n):
        j = (i + 7) % n
        if j != i:
            decoy_pairs.append((complexes[i][1], complexes[j][2]))
    decoy_pairs = decoy_pairs[:n]
    for tag, pairs in (('pos', pos_pairs), ('neg', decoy_pairs)):
        for k, (r, l) in enumerate(pairs):
            for v in VARIANTS:
                s = score_pair(l, r, v, rng, posed=True)
                (pos_scores if tag == 'pos' else neg_scores)[v].append(s)
            if k % 40 == 0:
                print(f'  SET-A {tag} {k}/{len(pairs)}', flush=True)
    out['SET-A'] = {'pos': pos_scores, 'neg': neg_scores,
                    'n_pos': len(pos_pairs), 'n_neg': len(decoy_pairs)}


def run_set_b(tfdna, negatives, rng, out, n_cap=60):
    """功能级: TF-DNA 蛋白 vs 参数化 B-DNA (posed); 负样本同协议"""
    dna_seq = 'ATGCGGATCGTAACCGGTTACAGCTAGGC'  # 27bp 固定冻结序列
    import itertools
    chs = b_form_dna(dna_seq)
    dna_chain = Chain(chs['X'] + chs['Y'], 'BDNA')
    pos_scores = {v: [] for v in VARIANTS}
    neg_scores = {v: [] for v in VARIANTS}
    for k, (cid, prot, dna) in enumerate(tfdna[:n_cap]):
        for v in VARIANTS:
            pos_scores[v].append(score_pair(prot, dna_chain, v, rng, posed=True))
        if k % 20 == 0:
            print(f'  SET-B pos {k}/{min(len(tfdna), n_cap)}', flush=True)
    for k, neg in enumerate(negatives[:n_cap]):
        for v in VARIANTS:
            neg_scores[v].append(score_pair(neg, dna_chain, v, rng, posed=True))
        if k % 20 == 0:
            print(f'  SET-B neg {k}/{min(len(negatives), n_cap)}', flush=True)
    out['SET-B'] = {'pos': pos_scores, 'neg': neg_scores,
                    'n_pos': min(len(tfdna), n_cap), 'n_neg': min(len(negatives), n_cap)}


def run_set_c(tfdna, rng, out, n_cap=60, n_shuf=30):
    """motif 级: 原生位姿, 认知序列 vs 同组成洗牌 (V1 几何不变=0.5 按构造, 记录)"""
    per_complex = []
    for k, (cid, prot, dna) in enumerate(tfdna[:n_cap]):
        bases = dna_letters(dna)
        if len(bases) < 4:
            continue
        scores_cog = {v: [] for v in VARIANTS if v != 'V1'}
        scores_shuf = {v: [] for v in VARIANTS if v != 'V1'}
        s = {v: score_pair(prot, dna, v, rng, posed=False) for v in scores_cog}
        for v in scores_cog:
            scores_cog[v].append(s[v])
        for m in range(n_shuf):
            shuf = bases[:]
            rng.shuffle(shuf)
            d2 = relabel_dna(dna, shuf)
            for v in ('V2', 'V3', 'V4'):
                scores_shuf[v].append(score_pair(prot, d2, v, rng, posed=False))
        res = {}
        for v in ('V2', 'V3', 'V4'):
            res[v] = auroc(scores_cog[v], scores_shuf[v])
        per_complex.append({'complex': cid, 'n_bases': len(bases),
                            'auroc': res,
                            'cog_scores': {v: scores_cog[v][0] for v in scores_cog}})
        if k % 10 == 0:
            print(f'  SET-C {k}/{min(len(tfdna), n_cap)}', flush=True)
    out['SET-C'] = {'per_complex': per_complex}


def aggregate(out):
    """12 格表 + 可判域边界"""
    table = {}
    levels = [('SET-A', '伙伴级'), ('SET-B', '功能级'), ('SET-C', 'motif级')]
    crit = FREEZE['criteria_pre_registered']
    for setk, name in levels:
        if setk not in out:
            continue
        d = out[setk]
        if setk in ('SET-A', 'SET-B'):
            for v in VARIANTS:
                a = auroc(d['pos'][v], d['neg'][v])
                if a is None:
                    continue
                pos, neg = np.array(d['pos'][v]), np.array(d['neg'][v])
                thr = np.quantile(pos, 0.95) if len(pos) else 0
                ef5 = (sum(1 for s in neg if s >= thr) / max(1, len(neg))) / 0.05 if len(neg) else None
                lvl = {'SET-A': '伙伴级', 'SET-B': '功能级'}[setk]
                table[f'{name}|{v}'] = {'auroc': round(a, 3), 'EF5': round(ef5, 1) if ef5 else None}
        else:
            for v in ('V2', 'V3', 'V4'):
                aucs = [c['auroc'][v] for c in d['per_complex'] if c['auroc'][v] is not None]
                if aucs:
                    table[f'motif级|{v}'] = {'median_auroc': round(float(np.median(aucs)), 3),
                                             'n_complex': len(aucs)}
    return table


def label_permutation_control(tfdna, rng, n=10):
    """随机对照: 打乱补丁标签 → SET-B 打分应趋近 0 分化 (占位对照冒烟)"""
    res = []
    for cid, prot, dna in tfdna[:n]:
        p2 = deepcopy_prot(prot)
        rng.shuffle(p2.props)
        res.append(score_pair(p2, prot, 'V2', rng, posed=False))
    return res


import copy as _copy


def deepcopy_prot(chain):  # 深拷贝助手
    return _copy.deepcopy(chain)


def main():
    rng = random.Random(SEED)
    ckpt_path = os.path.join(DATA, 'calibration_checkpoint.json')
    out = {}
    if os.path.exists(ckpt_path):
        out = json.load(open(ckpt_path))
        print(f'[checkpoint] 已有集合: {list(out.keys())}', flush=True)
    print('[SET-A] BM5.5 采集与打分...', flush=True)
    bm5 = load_bm5(None, None)
    print(f'  complexes: {len(bm5)}', flush=True)
    if 'SET-A' not in out:
        run_set_a(bm5, rng, out)
        json.dump(out, open(ckpt_path, 'w'))
        print('  [checkpoint] SET-A 落盘', flush=True)
    print('[SET-B] TF-DNA 采集与功能级打分...', flush=True)
    tfdna = load_tfdna(None)
    print(f'  complexes: {len(tfdna)}', flush=True)
    negatives = load_negatives(60, bm5)
    print(f'  negatives: {len(negatives)}', flush=True)
    if 'SET-B' not in out:
        run_set_b(tfdna, negatives, rng, out)
        json.dump(out, open(ckpt_path, 'w'))
        print('  [checkpoint] SET-B 落盘', flush=True)
    print('[SET-C] motif 级重标注打分...', flush=True)
    if 'SET-C' not in out:
        run_set_c(tfdna, rng, out)
        json.dump(out, open(ckpt_path, 'w'))
        print('  [checkpoint] SET-C 落盘', flush=True)
    table = aggregate(out)
    verdict = {}
    crit = FREEZE['criteria_pre_registered']
    for key, m in table.items():
        a = m.get('auroc') or m.get('median_auroc')
        lvl = key.split('|')[0]
        v = key.split('|')[1]
        c = crit.get(lvl, {})
        if lvl == '功能级':
            g = 'pass' if a >= 0.70 else ('partial' if a >= 0.60 else 'fail')
        elif lvl == '伙伴级':
            ef = m.get('EF5')
            g = ('pass' if (a >= 0.65 and ef and ef >= 5) else
                 ('partial' if a >= 0.55 else 'fail'))
        else:
            g = ('pass' if a >= 0.65 else ('weak_partial' if a >= 0.55 else 'fail'))
        verdict[key] = {'grade': g, **m}
    result = {'probe': FREEZE['probe'], 'date': '2026-12-01',
              'freeze': 'biomolecular_interaction_calibration_freeze.json',
              'table': table, 'verdict': verdict, 'raw': out,
              'note': 'V1 在 SET-C 按构造 =0.5 (无标签, 几何不变) 不入 motif 判定'}
    fp = os.path.join(BASE, 'biomolecular_interaction_calibration_result.json')
    json.dump(result, open(fp, 'w'), ensure_ascii=False, indent=1)
    print('12 格判定:', json.dumps(verdict, ensure_ascii=False, indent=1))
    print('written:', fp)


if __name__ == '__main__':
    main()
