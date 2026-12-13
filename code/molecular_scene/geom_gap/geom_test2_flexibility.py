#!/usr/bin/env python3
"""geom_test2_flexibility.py — 检验二: 柔性体(冻结 geom_gap_freeze.json 的 test2)。

A. 结合态(晶体结构) vs 游离态代理(单体预测模型)的构象差异        —— 冻结设计
B. 互补性打分对侧链构象的敏感度(扰动幅度 / 天然与错误安排之差)   —— 冻结设计; 诱饵得分不低于天然时记"不可评估"
B′. 事后诊断(未冻结, 明确标注): 打分仪器本身能否分辨天然姿势与明显错误的安排
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import geom_gap_common as g               # noqa: E402
import masif_auxarf_test as mx            # noqa: E402

OUT = os.path.join(HERE, 'output', 'geom_gap_test2_output.json')
SEED = 20261213
CRY = {
    '6L5K': os.path.join(HERE, 'pdb_cache', 'pb1', '6L5K.pdb'),
    '4OX0': os.path.join(HERE, 'pdb_cache', '4OX0.pdb'),
    '8CRA': os.path.join(HERE, 'pdb_cache', '8CRA.pdb'),
}
MODELS = ('SEP3', 'AG', 'ARF5', 'IAA17')
SIDE_EXCLUDE = ('N', 'CA', 'C', 'O', 'OXT')


def log(msg):
    print(msg, flush=True)


def protein_atoms(path):
    raw = g.parse_pdb(path)
    return [a for a in raw if g.is_protein_chain(raw, a['chain'])]


def load_models():
    return {gene: g.parse_pdb(os.path.join(mx.AFD, 'AF-%s.pdb' % gene)) for gene in MODELS}


def best_alignment(chain_atoms, model):
    """按残基名搜索最佳编号偏移: 模型残基号 = 晶体残基号 + 偏移。返回 (偏移, 一致率, 共同残基数)。"""
    sm, sc = {}, {}
    for a in model:
        sm.setdefault(a['resseq'], a['resn'])
    for a in chain_atoms:
        sc.setdefault(a['resseq'], a['resn'])
    best = (0, -1.0, 0)
    for off in range(-260, 261):
        common = [(n, sm[n + off]) for n in sc if n + off in sm]
        if len(common) < 20:
            continue
        ok = sum(1 for n, mn in common if sc[n] == mn)
        frac = ok / len(common)
        if frac > best[1]:
            best = (off, frac, len(common))
    return best


def assign_chains(prot, models):
    out = []
    for c in sorted({a['chain'] for a in prot}):
        at = [a for a in prot if a['chain'] == c]
        best = None
        scores = {}
        for gene in MODELS:
            off, frac, ncom = best_alignment(at, models[gene])
            scores[gene] = round(frac, 3)
            if best is None or frac > best[2]:
                best = (gene, off, frac, ncom)
        out.append(dict(chain=c, protein=best[0], offset=best[1], identity=round(best[2], 3),
                        n_common_residues=best[3], identity_by_model=scores,
                        included=bool(best[2] > 0.90), _atoms=at))
    return out


def compare_chain(cry, model, iface_resseq, offset):
    """模型叠合到晶体后, 逐残基的主链偏差与侧链质心偏差(模型残基号 = 晶体残基号 + offset)。"""
    cb, mb = {}, {}
    for a in cry:
        cb.setdefault(a['resseq'], []).append(a)
    for a in model:
        mb.setdefault(a['resseq'], []).append(a)
    common = [r for r in cb if (r + offset) in mb and cb[r][0]['resn'] == mb[r + offset][0]['resn']]
    P, Q = [], []
    for r in common:
        cd = {a['name']: a['xyz'] for a in cb[r]}
        md = {a['name']: a['xyz'] for a in mb[r + offset]}
        for nm in g.BACKBONE:
            if nm in cd and nm in md:
                P.append(md[nm])
                Q.append(cd[nm])
    if len(P) < 20:
        return None, None
    R, t = g.kabsch(np.array(P), np.array(Q))
    fit_rmsd = float(np.sqrt(np.mean(np.sum((g.apply(np.array(P), R, t) - np.array(Q)) ** 2, axis=1))))
    rows = []
    for r in common:
        cd = {a['name']: a for a in cb[r]}
        md = {a['name']: a for a in mb[r + offset]}
        bb = [np.linalg.norm(g.apply(md[nm]['xyz'], R, t) - cd[nm]['xyz']) for nm in g.BACKBONE
              if nm in cd and nm in md]
        sc_c = [a['xyz'] for a in cb[r] if a['name'] not in SIDE_EXCLUDE]
        sc_m = [a['xyz'] for a in mb[r + offset] if a['name'] not in SIDE_EXCLUDE]
        sc_dev = float(np.linalg.norm(g.apply(np.mean(sc_m, axis=0), R, t) - np.mean(sc_c, axis=0))) \
            if (sc_c and sc_m) else float('nan')
        rows.append(dict(resseq=r, interface=bool(r in iface_resseq),
                         bb_dev=float(np.mean(bb)) if bb else float('nan'), sc_dev=sc_dev,
                         plddt=float(np.mean([a['b'] for a in mb[r + offset]])),
                         bfac=float(np.mean([a['b'] for a in cb[r]]))))
    return rows, fit_rmsd


def part_a():
    models = load_models()
    per = {}
    for name, path in CRY.items():
        t = time.time()
        prot = protein_atoms(path)
        assign = assign_chains(prot, models)
        rows_all, chain_rec = [], []
        for item in assign:
            base = {k: v for k, v in item.items() if k != '_atoms'}
            if not item['included']:
                base['reason'] = '与四个单体预测模型的残基名一致率都不超过 0.90'
                chain_rec.append(base)
                continue
            iface, _ = g.interface_residues([a for a in prot if a['chain'] == item['chain']],
                                            [a for a in prot if a['chain'] != item['chain']], 4.5)
            iface_rs = {r for (_, r) in iface}
            rows, rmsd = compare_chain(item['_atoms'], models[item['protein']], iface_rs, item['offset'])
            if rows is None:
                base.update(included=False, reason='共同残基不足')
                chain_rec.append(base)
                continue
            rows_all += rows
            it = [r for r in rows if r['interface']]
            ni = [r for r in rows if not r['interface']]

            def m(key, grp):
                return round(float(np.nanmean([r[key] for r in grp])), 3) if grp else None

            base.update(included=True, n_common=len(rows), fit_backbone_rmsd=round(rmsd, 3), n_interface=len(it),
                        bb_dev_interface=m('bb_dev', it), bb_dev_non_interface=m('bb_dev', ni),
                        sc_dev_interface=m('sc_dev', it), sc_dev_non_interface=m('sc_dev', ni),
                        plddt_interface=m('plddt', it), plddt_non_interface=m('plddt', ni),
                        bfac_interface=m('bfac', it), bfac_non_interface=m('bfac', ni))
            chain_rec.append(base)
        it = [r for r in rows_all if r['interface']]
        ni = [r for r in rows_all if not r['interface']]

        def mean(key, grp):
            return float(np.nanmean([r[key] for r in grp])) if grp else float('nan')

        rec = dict(chains=chain_rec, n_residues=len(rows_all), n_interface=len(it),
                   backbone=dict(interface_mean=round(mean('bb_dev', it), 3), non_interface_mean=round(mean('bb_dev', ni), 3)),
                   sidechain=dict(interface_mean=round(mean('sc_dev', it), 3), non_interface_mean=round(mean('sc_dev', ni), 3)),
                   plddt=dict(interface=round(mean('plddt', it), 1), non_interface=round(mean('plddt', ni), 1)),
                   crystal_B=dict(interface=round(mean('bfac', it), 1), non_interface=round(mean('bfac', ni), 1)),
                   seconds=round(time.time() - t, 1))
        rec['excess_backbone'] = round(rec['backbone']['interface_mean'] - rec['backbone']['non_interface_mean'], 3)
        rec['excess_sidechain'] = round(rec['sidechain']['interface_mean'] - rec['sidechain']['non_interface_mean'], 3)
        per[name] = rec
        used = [c for c in chain_rec if c['included']]
        log('  %s: 纳入链 %s | 共同残基 %d(界面 %d) | 主链偏差 界面 %.2f vs 非界面 %.2f Å | 侧链质心偏差 界面 %.2f vs 非界面 %.2f Å '
            '| 整体叠合偏差 %s Å | %.0fs' % (
                name, ['%s=%s' % (c['chain'], c['protein']) for c in used], rec['n_residues'], rec['n_interface'],
                rec['backbone']['interface_mean'], rec['backbone']['non_interface_mean'],
                rec['sidechain']['interface_mean'], rec['sidechain']['non_interface_mean'],
                sorted({c['fit_backbone_rmsd'] for c in used}), rec['seconds']))
        for c in chain_rec:
            if not c['included']:
                log('     未纳入: 链 %s(各模型一致率 %s)' % (c['chain'], c['identity_by_model']))
    n_a = sum(1 for v in per.values() if v['excess_backbone'] >= 0.3)
    n_b = sum(1 for v in per.values() if v['excess_sidechain'] >= 0.5)
    return dict(per_complex=per, J1a_structures=n_a, J1a=bool(n_a >= 2), J1b_structures=n_b, J1b=bool(n_b >= 2))


def cases():
    prot4 = protein_atoms(CRY['4OX0'])
    c1, c2, n = g.max_contact_pair(prot4, 4.5)
    return [('6L5K', 'A', 'B'), ('4OX0', c1, c2)]


def decoy_set(rec, lig, ir, il, rng, extra=False):
    """诱饵姿势。冻结设计: 绕界面法线转 90°/180° + 界面平面内平移 8 Å×5。
    extra(事后诊断追加): 翻面 180°×1 + 受体表面随机位点×5。每个姿势都沿法线推到穿透 ≤ 0.5 Å。"""
    xr = np.array([a['xyz'] for a in rec])
    xl = np.array([a['xyz'] for a in lig])
    rr, rl = g._radii(rec), g._radii(lig)
    ci_r = np.mean([a['xyz'] for a in rec if (a['chain'], a['resseq']) in ir], axis=0)
    ci_l = np.mean([a['xyz'] for a in lig if (a['chain'], a['resseq']) in il], axis=0)
    nrm = ci_l - ci_r
    nrm /= np.linalg.norm(nrm)
    out = []
    discarded = 0
    for ang in (90, 180):
        Rm = g.rotation(nrm, math.radians(ang))
        x2 = g.apply(xl, Rm, ci_l - ci_l @ Rm.T)
        x2, shift = g.push_apart(xr, rr, x2, rl, nrm)
        if g.penetration(xr, rr, x2, rl) > 0.5:
            discarded += 1
            continue
        out.append(('rotate_%d_about_normal' % ang, x2, shift))
    a = np.array([1.0, 0.0, 0.0]) if abs(nrm[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(nrm, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(nrm, e1)
    for k in range(5):
        th = rng.uniform(0, 2 * np.pi)
        x2 = xl + 8.0 * (math.cos(th) * e1 + math.sin(th) * e2)
        x2, shift = g.push_apart(xr, rr, x2, rl, nrm)
        if g.penetration(xr, rr, x2, rl) > 0.5:
            discarded += 1
            continue
        out.append(('slide_8A_%d' % k, x2, shift))
    if extra:
        Rm = g.rotation(e1, math.pi)
        x2 = g.apply(xl, Rm, ci_l - ci_l @ Rm.T)
        x2, shift = g.push_apart(xr, rr, x2, rl, nrm)
        if g.penetration(xr, rr, x2, rl) > 0.5:
            discarded += 1
        else:
            out.append(('flip_180_in_plane', x2, shift))
        sp_r, sn_r, _ = g.sas_points(rec)
        c_lig = xl.mean(0)
        v = ci_l - c_lig
        v /= np.linalg.norm(v)
        tries = 0
        while sum(1 for o in out if o[0].startswith('random_site')) < 5 and tries < 200:
            tries += 1
            k = rng.randint(len(sp_r))
            p, n = sp_r[k], sn_r[k]
            if np.linalg.norm(p - ci_r) < 10.0:
                continue
            Rm = g.rotation_between(v, -n)
            Rs = g.rotation(n, rng.uniform(0, 2 * np.pi))
            Rm = Rs @ Rm
            ci2 = (ci_l - c_lig) @ Rm.T
            x2 = (xl - c_lig) @ Rm.T + (p + 3.0 * n - ci2)
            x2, shift = g.push_apart(xr, rr, x2, rl, n)
            if g.penetration(xr, rr, x2, rl) > 0.5 or g.contact_count(xr, x2) < 10:
                discarded += 1
                continue
            out.append(('random_site_%d' % (tries), x2, shift))
    return out, discarded


def pose_metrics(rec, lig, x2):
    lig2 = [dict(a, xyz=x2[i]) for i, a in enumerate(lig)]
    sc1, _ = g.surface_complementarity(rec, lig2)
    sc2, nbur = g.surface_complementarity_v2(rec, lig2)
    return dict(SC_v1=round(sc1, 4), SC_v2=round(sc2, 4), buried_points=nbur,
                contacts=g.contact_count(np.array([a['xyz'] for a in rec]), x2))


def part_b_frozen():
    rng = np.random.RandomState(SEED)
    out = {}
    for name, cr, cl in cases():
        t = time.time()
        prot = protein_atoms(CRY[name])
        rec = [a for a in prot if a['chain'] == cr]
        lig = [a for a in prot if a['chain'] == cl]
        SC0, npts = g.surface_complementarity(rec, lig)
        ir, il = g.interface_residues(rec, lig)
        piv_r, piv_l = g.pivot_map(rec), g.pivot_map(lig)
        pert = {}
        for tag, amp in (('pm90', np.pi / 2), ('pm30', np.pi / 6), ('pm150', 5 * np.pi / 6)):
            vals, clash = [], []
            for _ in range(20):
                r2 = g.rotate_sidechains(rec, {k: rng.uniform(-amp, amp) for k in sorted(ir)}, piv_r)
                l2 = g.rotate_sidechains(lig, {k: rng.uniform(-amp, amp) for k in sorted(il)}, piv_l)
                v, _ = g.surface_complementarity(r2, l2)
                vals.append(abs(SC0 - v))
                clash.append(g.penetration(np.array([a['xyz'] for a in r2]), g._radii(r2),
                                           np.array([a['xyz'] for a in l2]), g._radii(l2)))
            pert[tag] = dict(S_flex=round(float(np.mean(vals)), 4), sd=round(float(np.std(vals)), 4),
                             mean_penetration_after=round(float(np.mean(clash)), 3))
        decoys = {}
        dk_list, dk_disc = decoy_set(rec, lig, ir, il, rng, extra=False)
        for tag, x2, shift in dk_list:
            m = pose_metrics(rec, lig, x2)
            m['push_shift_A'] = round(shift, 2)
            decoys[tag] = m
        native = pose_metrics(rec, lig, np.array([a['xyz'] for a in lig]))
        dvals = [v['SC_v1'] for v in decoys.values() if v['SC_v1'] == v['SC_v1']]
        G = SC0 - float(np.mean(dvals))
        if G > 0:
            R = pert['pm90']['S_flex'] / G
            cls = '一阶' if R >= 0.5 else ('中间' if R >= 0.2 else '二阶')
        else:
            R = float('nan')
            cls = '不可评估: 诱饵平均得分不低于天然'
        out[name] = dict(receptor_chain=cr, ligand_chain=cl, native=native, n_interface_residues=len(ir) + len(il),
                         perturbation=pert, decoys=decoys, decoy_SC_v1_mean=round(float(np.mean(dvals)), 4),
                         G=round(G, 4), ratio_R=(round(float(R), 4) if R == R else None), class_=cls,
                         decoys_discarded_unresolved_clash=dk_disc, seconds=round(time.time() - t, 1))
        log('  %s(%s–%s): 天然 %s | 侧链±90° 的平均影响 %.4f | 诱饵平均得分 %.4f | G=%.4f → %s | %.0fs' % (
            name, cr, cl, native, pert['pm90']['S_flex'], float(np.mean(dvals)), G, cls, out[name]['seconds']))
    ok = [v for v in out.values() if v['class_'] in ('一阶', '中间', '二阶')]
    if not ok:
        cls = '不可评估'
    elif any(v['class_'] == '一阶' for v in ok):
        cls = '一阶'
    elif all(v['class_'] == '二阶' for v in ok):
        cls = '二阶'
    else:
        cls = '中间'
    return dict(per_complex=out, rule='至少一个复合物 R≥0.5 记"一阶"; 全部 R<0.2 记"二阶"; 其余"中间"; '
                                      '诱饵平均得分不低于天然(G≤0)时 R 无定义, 记"不可评估"', J2_class=cls)


def part_b_diagnostic():
    """事后诊断(未冻结): 打分仪器能否分辨天然姿势与明显错误的安排。"""
    rng = np.random.RandomState(SEED)
    out = {}
    for name, cr, cl in cases():
        t = time.time()
        prot = protein_atoms(CRY[name])
        rec = [a for a in prot if a['chain'] == cr]
        lig = [a for a in prot if a['chain'] == cl]
        ir, il = g.interface_residues(rec, lig)
        native = pose_metrics(rec, lig, np.array([a['xyz'] for a in lig]))
        poses = {}
        dk_list, dk_disc = decoy_set(rec, lig, ir, il, rng, extra=True)
        for tag, x2, shift in dk_list:
            m = pose_metrics(rec, lig, x2)
            m['push_shift_A'] = round(shift, 2)
            poses[tag] = m
        ranks = {}
        for key in ('SC_v1', 'SC_v2'):
            vals = [(v[key], 'native') for v in [native]] + [(v[key], k) for k, v in poses.items()]
            vals = sorted([x for x in vals if x[0] == x[0]], reverse=True)
            ranks[key] = {'native_rank': int([x[1] for x in vals].index('native') + 1), 'n_poses': len(vals),
                          'best_pose': vals[0][1], 'best_value': vals[0][0]}
        groups = {}
        for k, v in poses.items():
            grp = 'random_site' if k.startswith('random_site') else ('flip' if k.startswith('flip') else 'frozen_decoy')
            groups.setdefault(grp, []).append(v)
        out[name] = dict(receptor_chain=cr, ligand_chain=cl, native=native, decoys=poses, native_rank=ranks,
                         decoys_discarded_unresolved_clash=dk_disc,
                         decoy_group_means={grp: {key: round(float(np.mean([x[key] for x in lst])), 4) for key in ('SC_v1', 'SC_v2', 'contacts', 'buried_points')}
                                            for grp, lst in groups.items()}, seconds=round(time.time() - t, 1))
        log('  %s: 天然 SC_v1=%.4f SC_v2=%.4f(埋藏点 %d, 接触 %d) | 天然排名: v1 第 %d/%d, v2 第 %d/%d | 诱饵组均值 %s | %.0fs' % (
            name, native['SC_v1'], native['SC_v2'], native['buried_points'], native['contacts'],
            ranks['SC_v1']['native_rank'], ranks['SC_v1']['n_poses'], ranks['SC_v2']['native_rank'], ranks['SC_v2']['n_poses'],
            {k: (v['SC_v1'], v['SC_v2']) for k, v in out[name]['decoy_group_means'].items()}, out[name]['seconds']))
    top1 = all(v['native_rank']['SC_v2']['native_rank'] == 1 for v in out.values())
    return dict(label='事后诊断, 未冻结; 诱饵集在冻结设计之外追加了翻面与随机位点两类', per_complex=out,
                SC_v2_ranks_native_first_in_all=bool(top1))


def main():
    t0 = time.time()
    log('== 检验二: 柔性体(冻结 geom_gap_freeze.json / test2) ==')
    log('[A] 结合态 vs 游离态代理')
    a = part_a()
    log('  J1a=%s(≥0.3 Å 的复合物 %d 个) | J1b=%s(≥0.5 Å 的复合物 %d 个)' % (
        a['J1a'], a['J1a_structures'], a['J1b'], a['J1b_structures']))
    log('[B] 互补性打分的敏感度(冻结设计)')
    b = part_b_frozen()
    log('  J2: %s' % b['J2_class'])
    log("[B′] 事后诊断: 打分仪器能否分辨天然姿势")
    d = part_b_diagnostic()
    j1a, j1b, k = a['J1a'], a['J1b'], b['J2_class']
    if k == '不可评估':
        verdict = 'A 部分: 刚体近似在此尺度够用(J1a、J1b 都不成立); B 部分: 不可评估(诱饵得分不低于天然)'
    elif (j1a or j1b) and k == '一阶':
        verdict = 'rigid-body-insufficient'
    elif (not j1a and j1b) or k == '中间':
        verdict = 'side-chain-level-only'
    elif (not j1a and not j1b) and k == '二阶':
        verdict = 'rigid-body-adequate-at-this-scale'
    else:
        verdict = 'unmapped-in-freeze: 结合态与游离态有差异但打分不敏感'
    out = dict(freeze='geom_gap_freeze.json', test='test2', seed=SEED, A=a, B=b, B_diagnostic=d, verdict=verdict,
               seconds=round(time.time() - t0, 1))
    json.dump(out, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    log('判定: %s | 用时 %.0fs | 已写 %s' % (verdict, out['seconds'], os.path.basename(OUT)))


if __name__ == '__main__':
    main()