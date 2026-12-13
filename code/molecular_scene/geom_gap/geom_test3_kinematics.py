#!/usr/bin/env python3
"""geom_test3_kinematics.py — 检验三: 运动学干涉(冻结 geom_gap_freeze.json 的 test3)。

顺序: C1 校准(两个原子球 / 圆管加堵头) → 通过才做 J3(真实复合物的无碰撞方向比例)
     → J4(探索性: 天然姿势与 30 个仍接触的错误姿势, 比较两种几何量的排名)。
"""
import json
import os
import sys
import time

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import geom_gap_common as g               # noqa: E402

OUT = os.path.join(HERE, 'output', 'geom_gap_test3_output.json')
SEED = 20261213
K_MAIN, K_EXPLORE, N_STEPS = 64, 32, 120
CRY = {
    '6L5K': os.path.join(HERE, 'pdb_cache', 'pb1', '6L5K.pdb'),
    '4OX0': os.path.join(HERE, 'pdb_cache', '4OX0.pdb'),
    '8CRA': os.path.join(HERE, 'pdb_cache', '8CRA.pdb'),
}


def log(msg):
    print(msg, flush=True)


def protein_atoms(path):
    raw = g.parse_pdb(path)
    return [a for a in raw if g.is_protein_chain(raw, a['chain'])]


def f_free(xa, ra, xb_bound, rb, k):
    """朝向固定, k 个方向直线接近; 返回无碰撞方向比例及明细。"""
    xa = np.asarray(xa, dtype=float)
    xb_bound = np.asarray(xb_bound, dtype=float)
    ta = cKDTree(xa)
    u0 = xb_bound.mean(0) - xa.mean(0)
    u0 /= np.linalg.norm(u0)
    d_far = g.radius_of_gyration(xa) + g.radius_of_gyration(xb_bound) + 25.0
    p_bound = g.penetration(xa, ra, xb_bound, rb, ta)
    tau = p_bound + 0.5
    recs = []
    for u in g.fib_directions(k):
        pmax, _, first, n_done = g.approach_scan(xa, ra, xb_bound, rb, u, d_far, N_STEPS, ta)
        cosang = float(u @ u0)
        recs.append(dict(p_max=round(pmax, 3), first_contact_s=(None if first is None else round(first, 2)),
                         cos_to_centroid_axis=round(cosang, 3), clash_free=bool(pmax <= tau), n_steps_evaluated=n_done))
    axial = min(recs, key=lambda r: abs(r['cos_to_centroid_axis'] - 1.0))
    return dict(f_free=round(sum(1 for r in recs if r['clash_free']) / len(recs), 4), p_bound=round(p_bound, 3),
                tau=round(tau, 3), d_far_A=round(d_far, 2), n_directions=k,
                axial_direction=axial,
                n_directions_clashing_by_more_than_2A=sum(1 for r in recs if r['p_max'] > tau + 2.0)), recs


def calibrate():
    rec, rrec = g.ball_atoms((0.0, 0.0, 0.0), 5.0)
    lig, rlig = g.ball_atoms((12.0, 0.0, 0.0), 5.0)
    easy, _ = f_free(rec, rrec, lig, rlig, K_MAIN)
    tube, rt = g.tube_atoms(6.0, 6.0)
    plug, rp = g.ball_atoms((0.0, 0.0, 0.0), 2.0)
    lock, _ = f_free(tube, rt, plug, rp, K_MAIN)
    return dict(PC_easy=dict(easy, passed=bool(easy['f_free'] >= 0.9)),
                PC_lock=dict(lock, passed=bool(lock['f_free'] <= 0.35)))


def real_cases():
    out = {}
    p6 = protein_atoms(CRY['6L5K'])
    out['6L5K'] = ('A', 'B', p6)
    for name in ('4OX0', '8CRA'):
        prot = protein_atoms(CRY[name])
        c1, c2, n = g.max_contact_pair(prot, 4.5)
        out[name] = (c1, c2, prot)
    return out


def random_in_contact_poses(xr, rr, xl, rl, rng, n=30):
    """配体绕自身质心随机旋转(30°–180°)后沿"受体指向配体"的方向推到穿透 ≤ 0.5 Å, 须仍有接触。"""
    c = xl.mean(0)
    nrm = c - xr.mean(0)
    nrm /= np.linalg.norm(nrm)
    out = []
    tries = 0
    while len(out) < n and tries < 400:
        tries += 1
        axis = rng.normal(size=3)
        axis /= np.linalg.norm(axis)
        R = g.rotation(axis, rng.uniform(np.radians(30.0), np.radians(180.0)))
        x2 = (xl - c) @ R.T + c
        x2, shift = g.push_apart(xr, rr, x2, rl, nrm, max_shift=15.0)
        if g.penetration(xr, rr, x2, rl) > 0.5 or g.contact_count(xr, x2) < 10:
            continue
        out.append(x2)
    return out, tries


def main():
    t0 = time.time()
    log('== 检验三: 运动学干涉(冻结 geom_gap_freeze.json / test3) ==')
    log('[C1] 校准')
    cal = calibrate()
    log('  两个原子球(易): 无碰撞方向比例 %.3f(要求 ≥ 0.9) → %s' % (cal['PC_easy']['f_free'], cal['PC_easy']['passed']))
    log('  圆管加堵头(锁): 无碰撞方向比例 %.3f(要求 ≤ 0.35) → %s' % (cal['PC_lock']['f_free'], cal['PC_lock']['passed']))
    cal['C1_pass'] = bool(cal['PC_easy']['passed'] and cal['PC_lock']['passed'])
    out = dict(freeze='geom_gap_freeze.json', test='test3', seed=SEED, K_main=K_MAIN, K_explore=K_EXPLORE,
               n_steps=N_STEPS, calibration=cal)
    if not cal['C1_pass']:
        out['verdict'] = 'instrument-not-ready'
    else:
        log('[J3] 真实复合物的无碰撞方向比例')
        rng = np.random.RandomState(SEED)
        j3, j4 = {}, {}
        for name, (cr, cl, prot) in real_cases().items():
            t = time.time()
            rec = [a for a in prot if a['chain'] == cr]
            lig = [a for a in prot if a['chain'] == cl]
            xr = np.array([a['xyz'] for a in rec])
            xl = np.array([a['xyz'] for a in lig])
            rr, rl = g._radii(rec), g._radii(lig)
            res, _ = f_free(xr, rr, xl, rl, K_MAIN)
            cls = '非限制' if res['f_free'] >= 0.5 else ('中度限制' if res['f_free'] >= 0.15 else '强限制')
            j3[name] = dict(receptor_chain=cr, ligand_chain=cl, n_atoms_rec=len(rec), n_atoms_lig=len(lig), **res, class_=cls)
            log('  %s(%s–%s): 无碰撞方向 %d/%d = %.3f → %s | 结合姿势穿透 %.2f Å, 阈值 %.2f | 质心轴方向: 途中最大穿透 %.2f(无碰撞=%s) | %.0fs' % (
                name, cr, cl, round(res['f_free'] * res['n_directions']), res['n_directions'], res['f_free'], cls,
                res['p_bound'], res['tau'], res['axial_direction']['p_max'], res['axial_direction']['clash_free'],
                time.time() - t))
            # J4 探索性: 天然与 30 个仍接触的错误姿势
            t = time.time()
            poses, tries = random_in_contact_poses(xr, rr, xl, rl, rng)
            rows = []
            nat32, _ = f_free(xr, rr, xl, rl, K_EXPLORE)
            sc, nb = g.surface_complementarity_v2(rec, lig)
            rows.append(dict(pose='native', f_free=nat32['f_free'], p_bound=nat32['p_bound'], SC_v2=sc,
                             buried_points=nb, contacts=g.contact_count(xr, xl)))
            for i, x2 in enumerate(poses):
                fr, _ = f_free(xr, rr, x2, rl, K_EXPLORE)
                sc, nb = g.surface_complementarity_v2(rec, [dict(a, xyz=x2[j]) for j, a in enumerate(lig)])
                rows.append(dict(pose='decoy_%02d' % i, f_free=fr['f_free'], p_bound=fr['p_bound'], SC_v2=sc,
                                 buried_points=nb, contacts=g.contact_count(xr, x2)))
            ranks = {}
            for key in ('SC_v2', 'buried_points', 'f_free', 'contacts'):
                vals = sorted([(r[key], r['pose']) for r in rows if r[key] == r[key]], reverse=True)
                ranks[key] = dict(native_rank=int([x[1] for x in vals].index('native') + 1), n_poses=len(vals))
            dec = [r for r in rows if r['pose'] != 'native']
            j4[name] = dict(n_poses=len(rows), n_tries=tries, native=rows[0],
                            decoy_means={key: round(float(np.mean([r[key] for r in dec])), 4) for key in ('SC_v2', 'buried_points', 'f_free', 'contacts')},
                            native_rank=ranks,
                            decoys_with_f_free_ge_native=sum(1 for r in dec if r['f_free'] >= rows[0]['f_free']),
                            decoys_with_SC_ge_native=sum(1 for r in dec if r['SC_v2'] >= rows[0]['SC_v2']),
                            decoys_with_buried_ge_native=sum(1 for r in dec if r['buried_points'] >= rows[0]['buried_points']),
                            poses=rows[1:], seconds=round(time.time() - t, 1))
            log('    探索性: %d 个姿势 | 天然排名 埋藏点 %d/%d, 接触 %d/%d, 互补性 %d/%d, 无碰撞方向比例 %d/%d | 错误姿势中埋藏点不少于天然的 %d 个, 无碰撞比例不低于天然的 %d 个 | %.0fs' % (
                len(rows), ranks['buried_points']['native_rank'], ranks['buried_points']['n_poses'],
                ranks['contacts']['native_rank'], ranks['contacts']['n_poses'],
                ranks['SC_v2']['native_rank'], ranks['SC_v2']['n_poses'],
                ranks['f_free']['native_rank'], ranks['f_free']['n_poses'],
                j4[name]['decoys_with_buried_ge_native'], j4[name]['decoys_with_f_free_ge_native'], j4[name]['seconds']))
        out['J3'] = j3
        out['J4_exploratory'] = j4
        cls = [v['class_'] for v in j3.values()]
        if all(c == '非限制' for c in cls):
            out['verdict'] = 'kinematics-not-binding'
        elif any(c == '强限制' for c in cls):
            out['verdict'] = 'kinematics-is-a-candidate'
        else:
            out['verdict'] = 'intermediate'
    out['seconds'] = round(time.time() - t0, 1)
    json.dump(out, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    log('判定: %s | 用时 %.0fs | 已写 %s' % (out['verdict'], out['seconds'], os.path.basename(OUT)))


if __name__ == '__main__':
    main()
