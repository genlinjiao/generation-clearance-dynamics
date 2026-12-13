#!/usr/bin/env python3
"""geom_gap_common.py — 几何缺口三检验的公共工具(冻结: geom_gap_freeze.json)。

本模块只做确定性的几何计算: 不读任何结果文件, 不调用模型, 不写文件。
单位统一为 Å; 曲率单位 1/Å; 表面法向一律指向溶剂(凸为正曲率)。
"""
import math

import numpy as np
from scipy.spatial import cKDTree

VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'P': 1.80}
PROBE = 1.4
BACKBONE = ('N', 'CA', 'C')
WATER_LIG = ('HOH', 'WAT', 'SO4', 'GOL', 'EDO', 'ACE', 'NH2', 'PO4')
AA3TO1 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G',
          'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S',
          'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V', 'MSE': 'M', 'SEC': 'U', 'PYL': 'O'}


def sphere_points(n=92):
    """斐波那契球面点(与 masif_v5.SPHERE 同一算法)。"""
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


SPHERE = sphere_points(92)


def parse_pdb(path):
    """读全部 ATOM 行 → [dict(xyz, el, chain, resseq, resn, aa, name, b)]。

    只取空白或 A 的替代构象; 跳过氢原子; 元素取第 77–78 列, 缺失时由原子名推断。
    """
    out = []
    for line in open(path, errors='replace'):
        if not line.startswith('ATOM') or len(line) < 54:
            continue
        if line[16] not in (' ', 'A'):
            continue
        name = line[12:16].strip()
        el = line[76:78].strip() if len(line) >= 78 else ''
        if not el:
            core = name.lstrip('0123456789')
            el = core[0] if core else 'C'
        el = el.upper()
        if el == 'H':
            continue
        try:
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            resseq = int(line[22:26])
        except ValueError:
            continue
        resn = line[17:20].strip()
        b = float(line[60:66]) if line[60:66].strip() else 0.0
        out.append(dict(xyz=xyz, el=el, chain=line[21], resseq=resseq, resn=resn,
                        aa=AA3TO1.get(resn, 'X'), name=name, b=b))
    return out


def is_protein_chain(atoms, chain):
    names = {a['resn'] for a in atoms if a['chain'] == chain}
    aa = sum(1 for n in names if n in AA3TO1)
    return bool(names) and aa >= len(names) * 0.5


def sas_points(atoms):
    """Shrake-Rupley 溶剂可及表面点(与 masif_v5.surface_points 同一算法)。

    atoms: [dict(xyz, el)]。返回 (表面点, 法向, 所属原子下标); 法向 = 从所属原子中心指向表面点
    (该点在溶剂可及面上, 局部边界就是所属原子的球面, 所以这是解析正确的表面法向)。
    """
    if not atoms:
        return None, None, None
    centers = np.array([a['xyz'] for a in atoms])
    radii = np.array([VDW.get(a['el'], 1.70) + PROBE for a in atoms])
    n = len(atoms)
    pts = (np.repeat(centers, 92, axis=0)
           + np.tile(SPHERE, (n, 1)) * np.repeat(radii[:, None], 92, axis=0))
    owner = np.repeat(np.arange(n), 92)
    tree = cKDTree(centers)
    dd, jj = tree.query(pts, k=min(8, n))
    cover = np.full(len(pts), np.inf)
    for k in range(dd.shape[1]):
        j = jj[:, k]
        dj = np.where(j == owner, np.inf, dd[:, k])
        cover = np.minimum(cover, dj - radii[j])
    keep = cover > 0
    if not keep.any():
        return None, None, None
    sp = pts[keep]
    sa = owner[keep]
    vec = sp - centers[sa]
    sn = vec / np.linalg.norm(vec, axis=1, keepdims=True)
    return sp, sn, sa


# ── 曲率 ────────────────────────────────────────────────────────────

def _tangent(n):
    a = np.array([0.0, 0.0, 1.0]) if abs(n[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    t1 = np.cross(n, a)
    t1 /= np.linalg.norm(t1)
    return t1, np.cross(n, t1)


def curvature_normals(sp, sn, r, max_angle_deg=70.0, min_nb=6):
    """法向回归形状算子(冻结 test1.instrument)。

    以解析法向建切平面; 邻域 = 半径 r 内且法向夹角 < max_angle 的点; 高斯核权 w=exp(-d²/(2(r/2)²));
    对邻点取 (x,y)=切平面坐标, (a,b)=法向在切平面上的分量; M=argmin Σw‖[a;b]-M[x;y]‖²;
    主曲率 k1≥k2 = M 的特征值(凸为正)。无法估计的点记 nan。
    """
    n = len(sp)
    k1 = np.full(n, np.nan)
    k2 = np.full(n, np.nan)
    tree = cKDTree(sp)
    cos_lim = math.cos(math.radians(max_angle_deg))
    sig2 = 2.0 * (r / 2.0) ** 2
    for i in range(n):
        idx = tree.query_ball_point(sp[i], r)
        if len(idx) < min_nb + 1:
            continue
        nb = np.fromiter((j for j in idx if j != i), dtype=int)
        with np.errstate(all='ignore'):       # 本机加速库对向量内积会误报浮点标志; 有限性由调用方核查
            nb = nb[(sn[nb] @ sn[i]) > cos_lim]
        if len(nb) < min_nb:
            continue
        t1, t2 = _tangent(sn[i])
        dp = sp[nb] - sp[i]
        x = dp @ t1
        y = dp @ t2
        w = np.exp(-(x * x + y * y) / sig2)
        X = np.stack([x, y], axis=1)
        Y = np.stack([sn[nb] @ t1, sn[nb] @ t2], axis=1)
        XtW = X.T * w
        A = XtW @ X + np.eye(2) * 1e-6
        try:
            M = np.linalg.solve(A, XtW @ Y)
        except np.linalg.LinAlgError:
            continue
        M = 0.5 * (M + M.T)                 # 形状算子是自伴的, 取对称部分
        ev = np.linalg.eigvalsh(M)
        k1[i] = float(ev[1])
        k2[i] = float(ev[0])
    return k1, k2


def curvature_old(sp, knn=12):
    """旧估计器的原样复刻(masif_mads_tier2.principal_curvature): k 近邻位置二次拟合,
    法向用 sp[j]/|sp[j]|(相对坐标原点的方向)——只用于记录它在校准面上的表现。"""
    n = len(sp)
    si = np.zeros(n)
    cmag = np.zeros(n)
    tree = cKDTree(sp)
    for j in range(n):
        dd, jj = tree.query(sp[j], k=knn + 1)
        nb = jj[1:]
        pts = sp[nb] - sp[j]
        nvec = sp[j] / (np.linalg.norm(sp[j]) + 1e-12)
        t1 = np.cross(nvec, [0, 0, 1.0])
        if np.linalg.norm(t1) < 1e-6:
            t1 = np.cross(nvec, [0, 1.0, 0])
        t1 /= np.linalg.norm(t1)
        t2 = np.cross(nvec, t1)
        loc = np.stack([pts @ t1, pts @ t2, pts @ nvec], axis=1)
        x, y, z = loc[:, 0], loc[:, 1], loc[:, 2]
        A = np.stack([x * x, y * y, x * y, x, y, np.ones_like(x)], axis=1)
        try:
            coef, *_ = np.linalg.lstsq(A, z, rcond=None)
            a, b, c = coef[0], coef[1], coef[2]
            ev = np.linalg.eigvalsh(np.array([[2 * a, c], [c, 2 * b]]))
            k1_, k2_ = float(ev[0]), float(ev[1])
            si[j] = np.clip((2 / np.pi) * np.arctan2(k1_ + k2_, k1_ - k2_), -1, 1)
            cmag[j] = float(np.hypot(k1_, k2_))
        except Exception:
            pass
    return si, cmag


def shape_index(k1, k2):
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.clip((2 / np.pi) * np.arctan2(k1 + k2, k1 - k2), -1.0, 1.0)


# ── 合成面(校准用) ──────────────────────────────────────────────────

def fib_sphere(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


def analytic_surface(kind, R, center, spacing):
    """返回 (点, 法向, 真实主曲率 (k1, k2))。"""
    c = np.asarray(center, dtype=float)
    if kind == 'sphere':
        n = max(60, int(round(4 * math.pi * R * R / (spacing * spacing))))
        nrm = fib_sphere(n)
        return nrm * R + c, nrm, (1.0 / R, 1.0 / R)
    if kind == 'plane':
        side = 60.0
        m = int(side / spacing) + 1
        g = (np.arange(m) - (m - 1) / 2.0) * spacing
        gx, gy = np.meshgrid(g, g)
        p = np.stack([gx.ravel() + c[0], gy.ravel() + c[1], np.full(gx.size, c[2])], axis=1)
        return p, np.tile([0.0, 0.0, 1.0], (len(p), 1)), (0.0, 0.0)
    if kind == 'cylinder':
        L = 60.0
        n = max(60, int(round(2 * math.pi * R * L / (spacing * spacing))))
        ng = max(24, int(round(2 * math.pi * R / spacing)))
        nz = max(24, int(n / ng))
        ang = np.arange(ng) * 2 * math.pi / ng
        zz = (np.arange(nz) - (nz - 1) / 2.0) * (L / (nz - 1))
        A, Z = np.meshgrid(ang, zz)
        A = A.ravel()
        Z = Z.ravel()
        nrm = np.stack([np.cos(A), np.sin(A), np.zeros_like(A)], axis=1)
        p = nrm * R + np.array([c[0], c[1], 0.0]) + np.stack([np.zeros_like(A), np.zeros_like(A), Z], axis=1)
        return p, nrm, (1.0 / R, 0.0)
    raise ValueError(kind)


# ── 统计工具 ────────────────────────────────────────────────────────

def auroc(scores, labels):
    """scores 越大越像正例。labels: 0/1 数组。"""
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels).astype(bool)
    ok = ~np.isnan(scores)
    scores, labels = scores[ok], labels[ok]
    n_pos, n_neg = int(labels.sum()), int((~labels).sum())
    if n_pos == 0 or n_neg == 0:
        return float('nan')
    r = np.argsort(np.argsort(scores, kind='mergesort'), kind='mergesort').astype(float) + 1.0
    # 并列取平均秩
    order = np.argsort(scores, kind='mergesort')
    s_sorted = scores[order]
    i = 0
    while i < len(s_sorted):
        j = i
        while j + 1 < len(s_sorted) and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        if j > i:
            r[order[i:j + 1]] = (i + j + 2) / 2.0
        i = j + 1
    return float((r[labels].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def bh_fdr(pvals):
    """{键: p} → {键: {'p': p, 'p_bh': q, 'sig': q<0.05}}(Benjamini–Hochberg)。"""
    items = sorted(pvals.items(), key=lambda kv: kv[1])
    m = len(items)
    out, prev = {}, 1.0
    for rank_i in range(m - 1, -1, -1):
        key, p = items[rank_i]
        rank = rank_i + 1
        q = min(prev, p * m / rank)
        prev = q
        out[key] = {'p': p, 'p_bh': q, 'sig': q < 0.05}
    return out


def greedy_patches(sp, radius=9.0, seed=0):
    """与既有脚本相同的 9 Å 贪心聚类(同种子同顺序 → 同补丁)。"""
    tree = cKDTree(sp)
    remaining = set(range(len(sp)))
    patches = []
    order = list(range(len(sp)))
    np.random.seed(seed)
    np.random.shuffle(order)
    for j in order:
        if j not in remaining:
            continue
        idx = [i for i in tree.query_ball_point(sp[j], radius) if i in remaining]
        if len(idx) < 4:
            remaining.difference_update(idx)
            continue
        patches.append(idx)
        remaining.difference_update(idx)
    return patches


# ── 叠合与比较 ──────────────────────────────────────────────────────

def kabsch(P, Q):
    """求 (R, t) 使 P@R.T + t 最接近 Q。"""
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    Pc, Qc = P.mean(0), Q.mean(0)
    H = (P - Pc).T @ (Q - Qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, Qc - Pc @ R.T


def apply(xyz, R, t):
    return np.asarray(xyz, dtype=float) @ R.T + t


def interface_residues(atA, atB, cutoff=4.5):
    """两组原子间重原子接触 ≤ cutoff 的残基键集合 (chain, resseq)。"""
    if not atA or not atB:
        return set(), set()
    xa = np.array([a['xyz'] for a in atA])
    xb = np.array([a['xyz'] for a in atB])
    ta, tb = cKDTree(xa), cKDTree(xb)
    hit_a, hit_b = set(), set()
    pairs = ta.query_ball_tree(tb, cutoff)
    for i, js in enumerate(pairs):
        if js:
            hit_a.add((atA[i]['chain'], atA[i]['resseq']))
            for j in js:
                hit_b.add((atB[j]['chain'], atB[j]['resseq']))
    return hit_a, hit_b


# ── 穿透与刚体接近 ──────────────────────────────────────────────────

def _radii(atoms):
    return np.array([VDW.get(a['el'], 1.70) for a in atoms])


def penetration(xa, ra, xb, rb, ta=None):
    """两组原子间的最大范德华穿透 = max(r_i + r_j − d_ij); 无接触记 0。ta 可传入 xa 的预建搜索树。"""
    if len(xa) == 0 or len(xb) == 0:
        return 0.0
    if ta is None:
        ta = cKDTree(xa)
    best = 0.0
    pairs = ta.query_ball_tree(cKDTree(xb), 4.0)
    for i, js in enumerate(pairs):
        if not js:
            continue
        d = np.linalg.norm(xb[js] - xa[i], axis=1)
        m = float((ra[i] + rb[js] - d).max())
        if m > best:
            best = m
    return best


def rotation(axis, ang):
    """绕单位轴旋转的旋转矩阵(Rodrigues)。"""
    a = np.asarray(axis, dtype=float)
    a = a / np.linalg.norm(a)
    c, s = math.cos(ang), math.sin(ang)
    x, y, z = a
    return np.array([[c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
                     [y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s],
                     [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)]])


def radius_of_gyration(x):
    x = np.asarray(x, dtype=float)
    return float(np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean()))


def ball_atoms(center, radius, spacing=1.5):
    """球内立方格点上的伪原子(每个半径 1.7 Å)。返回 (坐标, 半径)。"""
    n = int(math.ceil(radius / spacing))
    g_ = np.arange(-n, n + 1) * spacing
    G = np.stack(np.meshgrid(g_, g_, g_, indexing='ij'), axis=-1).reshape(-1, 3)
    G = G[np.linalg.norm(G, axis=1) <= radius + 1e-9] + np.asarray(center, dtype=float)
    return G, np.full(len(G), 1.7)


def tube_atoms(radius, half_len, spacing=1.3):
    """圆管壁上的伪原子(轴为 z): 角向与轴向间距约 spacing。返回 (坐标, 半径)。"""
    ng = max(8, int(round(2 * math.pi * radius / spacing)))
    nz = int(round(2 * half_len / spacing)) + 1
    ang = np.arange(ng) * 2 * math.pi / ng
    zz = np.linspace(-half_len, half_len, nz)
    A, Z = np.meshgrid(ang, zz)
    P = np.stack([radius * np.cos(A).ravel(), radius * np.sin(A).ravel(), Z.ravel()], axis=1)
    return P, np.full(len(P), 1.7)


def contact_count(xa, xb, cutoff=5.0):
    if len(xa) == 0 or len(xb) == 0:
        return 0
    return int(sum(len(js) for js in cKDTree(xa).query_ball_tree(cKDTree(xb), cutoff)))


def fib_directions(k):
    return fib_sphere(k)


def approach_scan(xa, ra, xb_bound, rb, u, d_far, n_steps=120, ta=None):
    """配体朝向固定, 沿方向 u 从远处直线移到结合位置(位置 = 结合位置 + s·u, s 从 d_far 到 0)。

    两团原子不可能接触的路段(质心距超过两团各自的最大原子半径之和)直接跳过, 但步长仍按全程 120 步计。
    返回 (途中最大穿透, 终点穿透, 首次接触时的 s, 实际计算的步数)。
    """
    if ta is None:
        ta = cKDTree(xa)
    xa = np.asarray(xa, dtype=float)
    xb_bound = np.asarray(xb_bound, dtype=float)
    u = np.asarray(u, dtype=float)
    r_max_a = float(np.sqrt(((xa - xa.mean(0)) ** 2).sum(1).max()))
    r_max_b = float(np.sqrt(((xb_bound - xb_bound.mean(0)) ** 2).sum(1).max()))
    gap0 = np.linalg.norm(xb_bound.mean(0) - xa.mean(0))
    s_no_contact = r_max_a + r_max_b - gap0            # 超过它就不可能接触
    pb = penetration(xa, ra, xb_bound, rb, ta)
    first = None
    pmax = 0.0
    n_done = 0
    for s in np.linspace(d_far, 0.0, n_steps + 1)[:-1]:
        if s > s_no_contact:
            continue
        p = penetration(xa, ra, xb_bound + s * u, rb, ta)
        n_done += 1
        if first is None and p > 0.0:
            first = float(s)
        if p > pmax:
            pmax = p
    return pmax, pb, first, n_done


def push_apart(xa, ra, xb, rb, nrm, max_shift=20.0, step=0.5):
    """沿 nrm 方向把配体推远, 直到穿透 ≤ 0.5 Å 或推到上限。返回 (新坐标, 位移)。"""
    xb = np.asarray(xb, dtype=float)
    shift = 0.0
    while shift < max_shift and penetration(xa, ra, xb, rb) > 0.5:
        xb = xb + step * np.asarray(nrm, dtype=float)
        shift += step
    return xb, shift


def surface_complementarity(atA, atB, sigma=1.5, cutoff=5.0):
    """表面互补性统计量(冻结 test2.B.SC)。两条链各算一次后取平均。"""
    def one(X, Y):
        sp, sn, _ = sas_points(X)
        if sp is None:
            return float('nan'), 0
        sp2, sn2, _ = sas_points(Y)
        if sp2 is None:
            return float('nan'), 0
        xy = np.array([a['xyz'] for a in Y])
        near = cKDTree(xy).query(sp)[0] <= cutoff
        if near.sum() < 10:
            return float('nan'), int(near.sum())
        d, j = cKDTree(sp2).query(sp[near])
        ali = -np.sum(sn[near] * sn2[j], axis=1)
        return float((np.maximum(0.0, ali) * np.exp(-d * d / (2.0 * sigma * sigma))).mean()), int(near.sum())
    a, na = one(atA, atB)
    b, nb = one(atB, atA)
    val = (a + b) / 2.0 if (a == a and b == b) else (a if a == a else b)
    return float(val), na + nb


def surface_complementarity_v2(atA, atB, sigma=1.5):
    """互补性统计量第二版(事后诊断用): 只在该链"形成复合物后被埋藏"的表面点上计算。

    埋藏点 = 探针中心落入对方任一重原子的(范德华半径 + 探针半径)球内; 每个埋藏点取对方最近的表面点 q,
    贡献 = max(0, −n_p·n_q)·exp(−d²/(2σ²))。两条链各算一次后取平均; 同时返回埋藏点数。
    """
    def one(X, Y):
        sp, sn, _ = sas_points(X)
        sp2, sn2, _ = sas_points(Y)
        if sp is None or sp2 is None:
            return float('nan'), 0
        d, j = cKDTree(np.array([a['xyz'] for a in Y])).query(sp)
        buried = d < (_radii(Y)[j] + PROBE)
        nb = int(buried.sum())
        if nb < 10:
            return float('nan'), nb
        dd, jj = cKDTree(sp2).query(sp[buried])
        ali = -np.sum(sn[buried] * sn2[jj], axis=1)
        return float((np.maximum(0.0, ali) * np.exp(-dd * dd / (2.0 * sigma * sigma))).mean()), nb
    a, na = one(atA, atB)
    b, nb_ = one(atB, atA)
    vals = [v for v in (a, b) if v == v]
    return (float(np.mean(vals)) if vals else float('nan')), na + nb_


def rotation_between(a, b):
    """把单位方向 a 转到 b 的旋转矩阵。"""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a /= np.linalg.norm(a)
    b /= np.linalg.norm(b)
    v = np.cross(a, b)
    c = float(a @ b)
    if np.linalg.norm(v) < 1e-8:
        if c > 0:
            return np.eye(3)
        axis = np.cross(a, [1.0, 0.0, 0.0])
        if np.linalg.norm(axis) < 1e-8:
            axis = np.cross(a, [0.0, 1.0, 0.0])
        return rotation(axis, math.pi)
    K = np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])
    return np.eye(3) + K + K @ K / (1.0 + c)


def rotate_sidechains(atoms, deltas, pivot_of):
    """把指定残基的侧链原子绕各自的 CA→CB 轴旋转。

    deltas: {残基键: 旋转角(弧度)}; pivot_of: {残基键: (CA 坐标, 单位轴向量)};
    无 CB 的残基(如 GLY)跳过。返回新的原子列表(不改输入)。
    """
    out = [dict(a) for a in atoms]
    cache = {}
    for a in out:
        k = (a['chain'], a['resseq'])
        if k not in deltas or a['name'] in ('N', 'CA', 'C', 'O', 'OXT'):
            continue
        c = pivot_of.get(k)
        if c is None:
            continue
        if k not in cache:
            ca, axis = c
            cache[k] = (ca, axis, math.cos(deltas[k]), math.sin(deltas[k]))
        ca, axis, cs, sn_ = cache[k]
        v = a['xyz'] - ca
        para = (v @ axis) * axis
        perp = v - para
        a['xyz'] = ca + para + perp * cs + np.cross(axis, perp) * sn_
    return out


def pivot_map(atoms):
    """{残基键: (CA, 由 CA 指向 CB 的单位向量)}。"""
    by = {}
    for a in atoms:
        by.setdefault((a['chain'], a['resseq']), {})[a['name']] = a['xyz']
    out = {}
    for k, d in by.items():
        if 'CA' in d and 'CB' in d:
            axis = d['CB'] - d['CA']
            nrm = np.linalg.norm(axis)
            if nrm > 1e-6:
                out[k] = (d['CA'], axis / nrm)
    return out


def max_contact_pair(atoms, cutoff=4.5):
    """蛋白链对中界面残基接触最多的一对 → (链 1, 链 2, 界面残基数)。"""
    chains = sorted({a['chain'] for a in atoms if is_protein_chain(atoms, a['chain'])})
    best = (None, None, -1)
    for i, c1 in enumerate(chains):
        for c2 in chains[i + 1:]:
            a1 = [a for a in atoms if a['chain'] == c1]
            a2 = [a for a in atoms if a['chain'] == c2]
            s1, s2 = interface_residues(a1, a2, cutoff)
            if len(s1) + len(s2) > best[2]:
                best = (c1, c2, len(s1) + len(s2))
    return best
