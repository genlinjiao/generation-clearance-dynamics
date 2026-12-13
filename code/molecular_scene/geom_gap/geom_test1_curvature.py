#!/usr/bin/env python3
"""geom_test1_curvature.py — 检验一: 曲面-曲面(冻结 geom_gap_freeze.json 的 test1)。

顺序: C1 校准 → 通过才做 J1(界面指纹) → J2(强标签增益, 先核对管线保真)。
无论结果方向如何都如实写入 output/geom_gap_test1_output.json。
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np
from scipy import stats as sps
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import geom_gap_common as g                                   # noqa: E402
from masif_v5 import parse_atoms_v5, surface_points as sas_v5  # noqa: E402
from masif_mads_tier2 import principal_curvature              # noqa: E402
import masif_auxarf_test as mx                                 # noqa: E402

OUT = os.path.join(HERE, 'output', 'geom_gap_test1_output.json')
CENTER = np.array([30.0, 12.0, -21.0])
SCALES = (3.0, 6.0, 9.0)
STRUCTS = {
    '4OX0': os.path.join(HERE, 'pdb_cache', '4OX0.pdb'),
    '8CRA': os.path.join(HERE, 'pdb_cache', '8CRA.pdb'),
    '6L5K': os.path.join(HERE, 'pdb_cache', 'pb1', '6L5K.pdb'),
}
PATCH_FEATS = ['K_mean', 'H_mean', 'SI_mean', 'abs_si_mean', 'curv_mag_mean',
               'frac_flat', 'frac_concave', 'k1_mean', 'k2_mean']
FEATS11 = ['x_rel', 'y_rel', 'z_rel', 'normal_z', 'neigh_dist_mean', 'neigh_dist_std',
           'frac_C', 'frac_N', 'frac_O', 'frac_S', 'shell_density']
OLD4 = ['si_mean', 'abs_si_mean', 'curv_mag_mean', 'frac_flat']
EXT2 = ['K_mean', 'H_mean']


def log(msg):
    print(msg, flush=True)


# ── C1 校准 ────────────────────────────────────────────────────────

def point_spacing():
    """SEP3(4OX0 链 A)溶剂可及表面点的最近邻距离中位数。"""
    at = [a for a in g.parse_pdb(STRUCTS['4OX0']) if a['chain'] == 'A']
    sp, _, _ = g.sas_points(at)
    d, _ = cKDTree(sp).query(sp, k=2)
    return float(np.median(d[:, 1])), len(sp)


def calibrate(s0):
    cases = [('sphere', 10.0, (3.0, 6.0)), ('sphere', 4.0, (3.0,)),
             ('plane', 0.0, (3.0, 6.0, 9.0)), ('cylinder', 4.0, (3.0, 6.0))]
    recs = []
    for kind, R, scales in cases:
        p, nrm, truth = g.analytic_surface(kind, R, CENTER, s0)
        si_old, cm_old = principal_curvature(p, cKDTree(p))
        true_mag = float(np.hypot(truth[0], truth[1]))
        for r in scales:
            k1, k2 = g.curvature_normals(p, nrm, r)
            valid = ~np.isnan(k1)
            k1m, k2m = float(np.nanmedian(k1)), float(np.nanmedian(k2))
            hm = (k1m + k2m) / 2.0
            if kind == 'sphere':
                err = abs(hm - 1.0 / R) * R
                ok = err <= 0.20
            elif kind == 'plane':
                err = max(abs(k1m), abs(k2m))
                ok = err <= 0.02
            else:
                err = abs(k1m - 1.0 / R) * R
                ok = err <= 0.25 and abs(k2m) <= 0.25 / R
            recs.append(dict(kind=kind, R=R, r=r, n_points=len(p), frac_valid=round(float(valid.mean()), 4),
                             k1_med=round(k1m, 5), k2_med=round(k2m, 5), H_med=round(hm, 5),
                             k_true=list(truth), error=round(float(err), 5), passed=bool(ok),
                             old_cmag_med=round(float(np.median(cm_old)), 5),
                             old_si_med=round(float(np.median(si_old)), 5),
                             true_cmag=round(true_mag, 5)))
    # 旧估计器的对照: 同一个球放到坐标原点
    p, nrm, truth = g.analytic_surface('sphere', 10.0, (0.0, 0.0, 0.0), s0)
    si_old, cm_old = principal_curvature(p, cKDTree(p))
    k1, k2 = g.curvature_normals(p, nrm, 6.0)
    origin = dict(kind='sphere_at_origin', R=10.0, old_cmag_med=round(float(np.median(cm_old)), 5),
                  new_H_med=round(float(np.nanmedian((k1 + k2) / 2.0)), 5), true_cmag=0.1)
    c1a = all(x['passed'] for x in recs if x['kind'] == 'sphere')
    c1b = all(x['passed'] for x in recs if x['kind'] == 'plane')
    c1c = all(x['passed'] for x in recs if x['kind'] == 'cylinder')
    return dict(point_spacing_A=round(s0, 4), cases=recs, old_estimator_sphere_at_origin=origin,
                C1a=bool(c1a), C1b=bool(c1b), C1c=bool(c1c), C1_pass=bool(c1a and c1b and c1c))


# ── J1 界面指纹 ────────────────────────────────────────────────────

def structure_patches(path):
    """每条有伙伴接触的蛋白链: 单链表面 + 曲率(3 个尺度) + 9 Å 补丁。"""
    raw = g.parse_pdb(path)
    prot = [a for a in raw if g.is_protein_chain(raw, a['chain'])]
    out = []
    for c in sorted({a['chain'] for a in prot}):
        at_c = [a for a in prot if a['chain'] == c]
        others = [a for a in prot if a['chain'] != c]
        s1, _ = g.interface_residues(at_c, others, 4.5)
        if not s1:
            continue
        sp, sn, sa = g.sas_points(at_c)
        xo = np.array([a['xyz'] for a in others])
        ro = g._radii(others)
        d, j = cKDTree(xo).query(sp)
        buried = d < (ro[j] + g.PROBE - 0.25)
        res_key = [(at_c[i]['chain'], at_c[i]['resseq']) for i in sa]
        contact = np.array([k in s1 for k in res_key])
        curv = {r: g.curvature_normals(sp, sn, r) for r in SCALES}
        out.append(dict(chain=c, n_atoms=len(at_c), sp=sp, buried=buried, contact=contact,
                        curv=curv, patches=g.greedy_patches(sp, 9.0, 0)))
    return out


def patch_table(chains):
    """补丁级特征表 + 点级数组。"""
    rows = []
    pts = {r: dict(K=[], SI=[], buried=[], contact=[]) for r in SCALES}
    for ch in chains:
        for r in SCALES:
            k1, k2 = ch['curv'][r]
            si = g.shape_index(k1, k2)
            pts[r]['K'].append(k1 * k2)
            pts[r]['SI'].append(si)
            pts[r]['buried'].append(ch['buried'])
            pts[r]['contact'].append(ch['contact'])
        for idx in ch['patches']:
            rec = dict(n_pts=len(idx), frac_buried=float(ch['buried'][idx].mean()),
                       frac_contact=float(ch['contact'][idx].mean()))
            for r in SCALES:
                k1, k2 = ch['curv'][r]
                a, b = k1[idx], k2[idx]
                ok = ~np.isnan(a)
                if ok.sum() >= 3:
                    kk, bb = a[ok], b[ok]
                    s = g.shape_index(kk, bb)
                    vals = [float(np.mean(kk * bb)), float(np.mean((kk + bb) / 2.0)), float(np.mean(s)),
                            float(np.mean(np.abs(s))), float(np.mean(np.hypot(kk, bb))),
                            float(np.mean(np.abs(s) < 0.25)), float(np.mean(kk * bb < 0.0)),
                            float(np.mean(kk)), float(np.mean(bb))]
                else:
                    vals = [np.nan] * len(PATCH_FEATS)
                for fn, v in zip(PATCH_FEATS, vals):
                    rec['%s@%d' % (fn, int(r))] = v
            rows.append(rec)
    pt = {r: {k: np.concatenate(v) for k, v in pts[r].items()} for r in SCALES}
    return rows, pt


def interface_test():
    per = {}
    for name, path in STRUCTS.items():
        t = time.time()
        chains = structure_patches(path)
        rows, pt = patch_table(chains)
        lab = np.array([r['frac_buried'] >= 0.5 for r in rows])
        rec = dict(chains=[dict(chain=c['chain'], n_atoms=c['n_atoms'], n_pts=int(len(c['sp'])),
                                n_patches=len(c['patches'])) for c in chains],
                   n_patches=len(rows), n_interface_patches=int(lab.sum()),
                   frac_points_buried=round(float(pt[6.0]['buried'].mean()), 4))
        # 完整性: 每个尺度上成功估计的点所占比例, 以及是否存在非有限值(矩阵乘法警告的实际核查)
        rec['frac_points_valid'] = {str(int(r)): round(float(np.mean(~np.isnan(pt[r]['K']))), 4) for r in SCALES}
        rec['nonfinite_curvature_values'] = int(sum(np.sum(~np.isfinite(pt[r]['K'][~np.isnan(pt[r]['K'])]))
                                                    for r in SCALES))
        # 主/次特征(埋藏标签)
        rec['primary'] = {}
        rec['secondary'] = {}
        for tag, fn in (('primary', 'K_mean@6'), ('secondary', 'SI_mean@6')):
            v = np.array([r[fn] for r in rows], dtype=float)
            ok = ~np.isnan(v)
            vi, vn = v[ok & lab], v[ok & ~lab]
            res = dict(median_interface=round(float(np.median(vi)), 5),
                       median_non_interface=round(float(np.median(vn)), 5))
            if len(vi) > 2 and len(vn) > 2:
                res['mwu_less_p'] = float(sps.mannwhitneyu(vi, vn, alternative='less')[1])
            res['auc_patch_interface_higher'] = round(g.auroc(v[ok], lab[ok]), 4)
            rec[tag].update(res)
        kp = pt[6.0]['K']
        okp = ~np.isnan(kp)
        rec['primary']['auc_point_interface_higher'] = round(g.auroc(kp[okp], pt[6.0]['buried'][okp]), 4)
        # 次标签(残基接触)对照
        lab2 = np.array([r['frac_contact'] >= 0.5 for r in rows])
        v = np.array([r['K_mean@6'] for r in rows], dtype=float)
        ok = ~np.isnan(v)
        rec['contact_label_K_mean@6'] = dict(
            n_interface_patches=int(lab2.sum()),
            median_interface=round(float(np.median(v[ok & lab2])), 5) if (ok & lab2).any() else None,
            median_non_interface=round(float(np.median(v[ok & ~lab2])), 5),
            mwu_less_p=float(sps.mannwhitneyu(v[ok & lab2], v[ok & ~lab2], alternative='less')[1])
            if (ok & lab2).sum() > 2 else None)
        # 支持性: 全部特征 × 全部尺度(补丁级 AUROC, 界面更高为正方向; 双侧 p)
        sup = {}
        for r in SCALES:
            for fn in PATCH_FEATS:
                key = '%s@%d' % (fn, int(r))
                v = np.array([x[key] for x in rows], dtype=float)
                ok = ~np.isnan(v)
                if (ok & lab).sum() > 2 and (ok & ~lab).sum() > 2:
                    sup[key] = dict(auc=round(g.auroc(v[ok], lab[ok]), 4),
                                    p_two_sided=float(sps.mannwhitneyu(v[ok & lab], v[ok & ~lab],
                                                                       alternative='two-sided')[1]))
        rec['supporting_patch_level'] = sup
        rec['seconds'] = round(time.time() - t, 1)
        per[name] = rec
        log('  %s: 补丁 %d(界面 %d) | 主特征 K_mean@6 界面中位 %.4f vs 非界面 %.4f, 单侧 p=%.3g, '
            '补丁 AUROC(界面更高)=%.3f, 点 AUROC=%.3f | %.0fs' % (
                name, rec['n_patches'], rec['n_interface_patches'],
                rec['primary']['median_interface'], rec['primary']['median_non_interface'],
                rec['primary'].get('mwu_less_p', float('nan')), rec['primary']['auc_patch_interface_higher'],
                rec['primary']['auc_point_interface_higher'], rec['seconds']))
    # BH: 族 = 2 个特征 × 3 个结构
    fam = {'%s|%s' % (n, t): per[n][t].get('mwu_less_p', 1.0) for n in per for t in ('primary', 'secondary')}
    bh = g.bh_fdr(fam)
    for key, v in bh.items():
        n, t = key.split('|')
        per[n][t]['p_bh'] = round(v['p_bh'], 6)
        per[n][t]['sig_bh'] = bool(v['sig'])
    n_sig_primary = sum(1 for n in per if per[n]['primary'].get('sig_bh'))
    n_sig_secondary = sum(1 for n in per if per[n]['secondary'].get('sig_bh'))
    n_auc = sum(1 for n in per if (1.0 - per[n]['primary']['auc_point_interface_higher']) >= 0.70)
    return dict(per_structure=per, J1a_structures_sig_primary=n_sig_primary,
                J1a_structures_sig_secondary=n_sig_secondary, J1a=bool(n_sig_primary >= 2),
                J1b_structures_point_auc_ge_070=n_auc, J1b=bool(n_auc >= 2),
                note='AUROC 以"界面更高"为正方向记; 主特征预登记方向为界面更低, 所以判据用 1 − 该值')


# ── J2 强标签增益 ──────────────────────────────────────────────────

def gene_window(path):
    """复现 b6b 的窗口补丁管线, 并在同一批补丁上给出新旧曲率。"""
    atoms = parse_atoms_v5(path)
    if len(atoms) < 100:
        return None
    L = max(a[2][1] for a in atoms)
    lo_r = int(L * 0.60) + 1
    atoms_w = [a for a in atoms if a[2][1] >= lo_r]
    if len(atoms_w) < 50:
        return None
    sp, sn, sa = sas_v5(atoms_w)
    if sp is None or len(sp) < 50:
        return None
    tree_a = cKDTree(np.array([a[0] for a in atoms_w]))
    tree_sp = cKDTree(sp)
    remaining = set(range(len(sp)))
    patches = []
    order = list(range(len(sp)))
    np.random.seed(0)
    np.random.shuffle(order)
    for j in order:
        if j not in remaining:
            continue
        idx = [i for i in tree_sp.query_ball_point(sp[j], 9.0) if i in remaining]
        if len(idx) < 4:
            remaining.difference_update(idx)
            continue
        patches.append(idx)
        remaining.difference_update(idx)
    si_old, cm_old = principal_curvature(sp, tree_sp)
    k1, k2 = g.curvature_normals(sp, sn, 6.0)
    si_new = g.shape_index(k1, k2)
    cm_new = np.hypot(k1, k2)
    K_new = k1 * k2
    H_new = (k1 + k2) / 2.0
    r11, rold, rnew, rext = [], [], [], []
    for idx in patches:
        center = sp[idx[len(idx) // 2]]
        agg = []
        for si in idx:
            a0 = atoms_w[sa[si]][0]
            rel = sp[si] - center
            dd, _ = tree_a.query(a0.reshape(1, -1), k=7)
            nb = tree_a.query_ball_point(a0, 6.0)
            els = [atoms_w[j][1] for j in nb]
            n = max(1, len(els))
            agg.append([rel[0], rel[1], rel[2], sn[si][2], float(dd[0][1:].mean()), float(dd[0][1:].std()),
                        els.count('C') / n, els.count('N') / n, els.count('O') / n, els.count('S') / n,
                        len(nb) / 100.0])
        r11.append(np.mean(agg, axis=0))
        so, co = si_old[idx], cm_old[idx]
        rold.append([so.mean(), np.abs(so).mean(), co.mean(), (np.abs(so) < 0.25).mean()])
        a, b = k1[idx], k2[idx]
        ok = ~np.isnan(a)
        if ok.sum() >= 2:
            s = g.shape_index(a[ok], b[ok])
            rnew.append([s.mean(), np.abs(s).mean(), np.hypot(a[ok], b[ok]).mean(), (np.abs(s) < 0.25).mean()])
            rext.append([np.mean(K_new[idx][ok]), np.mean(H_new[idx][ok])])
        else:
            rnew.append([np.nan] * 4)
            rext.append([np.nan] * 2)
    if not r11:
        return None
    return dict(f11=np.array(r11), f_old=np.array(rold), f_new=np.array(rnew), f_ext=np.array(rext),
                n_pts=len(sp), n_patch=len(patches))


def strong_label():
    spec = importlib.util.spec_from_file_location('b3b', os.path.join(mx.CB, 'b3b_sflc_test.py'))
    b3b = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(b3b)
    sflc = b3b.parse_s1()
    data = {}
    fid_max = 0.0
    n_nan = 0
    for gene in mx.ALL_GENES:
        p = os.path.join(mx.AFD, 'AF-%s.pdb' % gene)
        if not os.path.exists(p):
            continue
        d = gene_window(p)
        if d is None:
            continue
        ref = mx.window_patches(p)
        if ref is not None and ref.shape[0] >= 3:
            fid_max = max(fid_max, float(np.max(np.abs(ref - d['f11']))) if ref.shape == d['f11'].shape else 9.9)
        for blk in ('f_new', 'f_ext'):
            arr = d[blk]
            for c in range(arr.shape[1]):
                col = arr[:, c]
                if np.isnan(col).any():
                    n_nan += int(np.isnan(col).sum())
                    fill = np.nanmedian(col) if (~np.isnan(col)).any() else 0.0
                    col[np.isnan(col)] = fill
        data[gene] = d
    keep = {k: v for k, v in data.items() if v['f11'].shape[0] >= 3}

    def zblock(cols):
        allv = np.vstack([np.hstack([v[c] for c in cols]) for v in keep.values()])
        mu, sd = allv.mean(0), allv.std(0) + 1e-9
        return {k: (np.hstack([v[c] for c in cols]) - mu) / sd for k, v in keep.items()}

    def gp(zp, ga, gb, dims):
        A, B = zp[ga][:, dims], zp[gb][:, dims]
        return float(np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2).mean())

    nh = [dict(arf=a, iaa=i, sflc=l) for (a, i), l in sflc.items()
          if a in mx.NONHUB and a in keep and i in keep]
    labs = [r['sflc'] for r in nh]
    z_old = zblock(['f11', 'f_old'])
    z_new = zblock(['f11', 'f_new'])
    z_ext = zblock(['f11', 'f_new', 'f_ext'])

    def rho(zp, dims):
        vals = [gp(zp, r['arf'], r['iaa'], dims) for r in nh]
        rr, pp = sps.spearmanr(vals, labs)
        return float(rr), float(pp)

    r11, p11 = rho(z_new, list(range(11)))
    r_old, p_old = rho(z_old, list(range(15)))
    r_new, p_new = rho(z_new, list(range(15)))
    r_ext, p_ext = rho(z_ext, list(range(17)))
    names15 = FEATS11 + OLD4
    per_dim_new = {}
    for di, fn in enumerate(names15):
        rr, pp = rho(z_new, [di])
        per_dim_new[fn] = dict(rho=round(rr, 4), p=pp)
    per_dim_old = {}
    for di, fn in enumerate(OLD4):
        rr, pp = rho(z_old, [11 + di])
        per_dim_old[fn] = dict(rho=round(rr, 4), p=pp)
    for fn in ('K_mean', 'H_mean'):
        rr, pp = rho(z_ext, [15 + EXT2.index(fn)])
        per_dim_new[fn] = dict(rho=round(rr, 4), p=pp)
    bh_new = g.bh_fdr({k: v['p'] for k, v in per_dim_new.items()})
    bh_old = g.bh_fdr({k: v['p'] for k, v in per_dim_old.items()})
    for k, v in per_dim_new.items():
        v['p_bh'] = round(bh_new[k]['p_bh'], 6)
        v['sig_bh'] = bool(bh_new[k]['sig'])
    for k, v in per_dim_old.items():
        v['p_bh'] = round(bh_old[k]['p_bh'], 6)
    carriers = [k for k, v in per_dim_new.items() if k in OLD4 + EXT2 and abs(v['rho']) >= 0.25 and v['sig_bh']]
    j2a = abs(r11 - (-0.4346)) <= 0.02 and abs(r_old - (-0.5761)) <= 0.02
    gain = abs(r_new) - abs(r11)
    return dict(n_pairs=len(nh), n_genes=len(keep), fidelity_max_abs_diff_11dim=round(fid_max, 8),
                nan_filled=n_nan,
                merged=dict(rho_11dim=round(r11, 4), p_11=p11, rho_15dim_old=round(r_old, 4), p_15_old=p_old,
                            rho_15dim_new=round(r_new, 4), p_15_new=p_new, rho_17dim_new=round(r_ext, 4),
                            p_17_new=p_ext),
                J2a_fidelity=bool(j2a), J2b_gain=round(float(gain), 4), J2b=bool(j2a and gain >= 0.05),
                per_dim_new_curvature=per_dim_new, per_dim_old_curvature=per_dim_old,
                carriers_new=carriers,
                point_stats=dict(median_pts_per_gene=float(np.median([v['n_pts'] for v in keep.values()])),
                                 median_patches_per_gene=float(np.median([v['n_patch'] for v in keep.values()]))))


def main():
    t0 = time.time()
    log('== 检验一: 曲面-曲面(冻结 geom_gap_freeze.json / test1) ==')
    log('[C1] 校准')
    s0, npts = point_spacing()
    log('  SEP3(4OX0 链 A)表面点 %d 个, 最近邻距离中位 %.3f Å' % (npts, s0))
    cal = calibrate(s0)
    for x in cal['cases']:
        log('  %-8s R=%-4s r=%d | 可估计 %.3f | k1 %.5f k2 %.5f (真值 %s) | 通过 %s | 旧估计器曲率幅值中位 %.3f(真值 %.3f)' % (
            x['kind'], x['R'], int(x['r']), x['frac_valid'], x['k1_med'], x['k2_med'], x['k_true'],
            x['passed'], x['old_cmag_med'], x['true_cmag']))
    o = cal['old_estimator_sphere_at_origin']
    log('  旧估计器对照(球 R=10 放在坐标原点): 曲率幅值中位 %.3f(真值 0.1); 同一球放在 (%.0f,%.0f,%.0f): %.3f' % (
        o['old_cmag_med'], CENTER[0], CENTER[1], CENTER[2],
        [x for x in cal['cases'] if x['kind'] == 'sphere' and x['R'] == 10.0 and int(x['r']) == 6][0]['old_cmag_med']))
    log('  C1: a=%s b=%s c=%s → 通过=%s' % (cal['C1a'], cal['C1b'], cal['C1c'], cal['C1_pass']))
    out = dict(freeze='geom_gap_freeze.json', test='test1', runtime='/usr/bin/python3', calibration=cal)
    if cal['C1_pass']:
        log('[J1] 界面指纹(单链表面, 埋藏标签)')
        out['interface'] = interface_test()
        log('  J1a=%s(主特征显著结构 %d 个; 次特征 %d 个) | J1b=%s(点级 AUROC≥0.70 的结构 %d 个)' % (
            out['interface']['J1a'], out['interface']['J1a_structures_sig_primary'],
            out['interface']['J1a_structures_sig_secondary'], out['interface']['J1b'],
            out['interface']['J1b_structures_point_auc_ge_070']))
        log('[J2] 强标签增益(non-hub 60 对)')
        out['strong_label'] = strong_label()
        s = out['strong_label']
        m = s['merged']
        log('  管线保真: 11 维最大绝对差 %.2g; ρ_11维=%.4f(原 −0.4346) ρ_旧15维=%.4f(原 −0.5761) → J2a=%s' % (
            s['fidelity_max_abs_diff_11dim'], m['rho_11dim'], m['rho_15dim_old'], s['J2a_fidelity']))
        log('  ρ_新15维=%.4f |ρ_17维=%.4f | 增益 %.4f → J2b=%s | 新曲率承载维 %s' % (
            m['rho_15dim_new'], m['rho_17dim_new'], s['J2b_gain'], s['J2b'], s['carriers_new']))
        if s['J2a_fidelity'] and (out['interface']['J1a'] or s['J2b']):
            verdict = 'representation-gap-supported'
        elif s['J2a_fidelity']:
            verdict = 'negative-stands'
        else:
            verdict = 'fidelity-failed-no-conclusion'
    else:
        verdict = 'instrument-not-ready'
    out['verdict'] = verdict
    out['seconds'] = round(time.time() - t0, 1)
    json.dump(out, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    log('判定: %s | 用时 %.0fs | 已写 %s' % (verdict, out['seconds'], os.path.basename(OUT)))


if __name__ == '__main__':
    main()
