#!/usr/bin/env python3
"""cogene_test10 40 基因级 K 区差分：BioGRID 58 互作对 vs 随机 60 无记录对照（Compara r116）"""
import json, os, sys, itertools, random
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
R116 = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology_r116')
WITHIN = os.path.join(HERE, 'output', 'biogrid_cache40_within_pairs.json')
OUT = os.path.join(HERE, 'output', 'cogene_test10_40gene.json')

SYM2AT = {
 'SHY2':'AT1G04240','AXR3':'AT1G04250','SEP3':'AT1G24260','TCP24':'AT1G30210','ARF6':'AT1G30330',
 'PHV':'AT1G30490','KAN2':'AT1G32240','TCP3':'AT1G53230','TCP1':'AT1G67260','AP1':'AT1G69120',
 'TCP15':'AT1G69690','AGL12':'AT1G71692','VND7':'AT1G71930','PIN1':'AT1G73590','SEP4':'AT2G03710',
 'WUS':'AT2G17950','SVP':'AT2G22540','ETT':'AT2G33860','PHB':'AT2G34710','AGL20':'AT2G45660',
 'MUTE':'AT3G06120','TCP4':'AT3G15030','IAA1':'AT4G14560','AG':'AT4G18960','KNAT1':'AT4G08150',
 'AP2':'AT4G36920','TFL1':'AT5G03840','TCP17':'AT5G08070','FLC':'AT5G10140','SEP1':'AT5G15800',
 'KAN':'AT5G16560','PI':'AT5G20240','IAA28':'AT5G25890','ARF8':'AT5G37020','SPCH':'AT5G53210',
 'REV':'AT5G60690','LFY':'AT5G61850',}
AT2SYM = {v: k for k, v in SYM2AT.items()}

def read_r116(gene):
    fp = os.path.join(R116, f'homology_{gene}.json')
    if not os.path.exists(fp):
        return {}
    data = json.load(open(fp)).get('data', [])
    seqs = {}
    for grp in data:
        for h in grp.get('homologies', []):
            s0 = h.get('source', {}).get('align_seq')
            if s0:
                seqs['arabidopsis_thaliana'] = (s0.replace('-', ''), 100.0)
                break
        if 'arabidopsis_thaliana' in seqs:
            break
    for grp in data:
        for h in grp.get('homologies', []):
            t = h.get('target', {})
            sp = t.get('species'); al = t.get('align_seq')
            if not sp or not al: continue
            if not h.get('type', '').startswith('ortholog'): continue
            seq = al.replace('-', '')
            if sp not in seqs or t.get('perc_id', 0) > seqs[sp][1]:
                seqs[sp] = (seq, t.get('perc_id', 0))
    return {sp: s for sp, (s, _) in seqs.items()}

def k_slice(a):
    at = a.get('arabidopsis_thaliana')
    if at is None: return None
    aa = 0; lo = hi = None
    for c in range(len(at)):
        if at[c] != '-':
            aa += 1
            if aa == 58: lo = c
            if aa == 180: hi = c; break
    if lo is None: return None
    hi = hi + 1 if hi is not None else len(at)
    return {k: v[lo:hi] for k, v in a.items()}

def main():
    cat = json.load(open(WITHIN))
    inter = []
    for kstr in cat:
        a, b = kstr.split(' × ') if ' × ' in kstr else kstr.split('; ')
        g1, g2 = SYM2AT[a], SYM2AT[b]
        inter.append((g1, g2, f'{a}×{b}'))
    genes = sorted(set(AT2SYM))  # 39 有缓存基因
    allp = {frozenset((a, b)) for a, b in itertools.combinations(genes, 2)}
    inter_set = {frozenset((g1, g2)) for g1, g2, _ in inter}
    ctrl_pool = sorted(allp - inter_set, key=sorted)
    rng = random.Random(20261205)
    ctrl_sample = rng.sample(ctrl_pool, min(60, len(ctrl_pool)))
    print(f'互作 {len(inter)} 对 | 对照抽 {len(ctrl_sample)}/{len(ctrl_pool)}', flush=True)

    seq_cache, results = {}, []
    inter_vals, ctrl_vals = [], []
    todo = [(g1, g2, 'interacting', lab) for g1, g2, lab in inter] + \
           [(g1, g2, 'control', '') for g1, g2 in ctrl_sample]
    for i, (g1, g2, grp, lab) in enumerate(todo):
        for g in (g1, g2):
            if g not in seq_cache:
                seq_cache[g] = read_r116(g)
        s1, s2 = seq_cache[g1], seq_cache[g2]
        common = sorted(set(s1) & set(s2))
        if len(common) < 15:
            results.append({'g1': g1, 'g2': g2, 'group': grp, 'skipped': f'n={len(common)}'})
            continue
        a1 = t1.mafft({sp: s1[sp] for sp in common})
        a2 = t1.mafft({sp: s2[sp] for sp in common})
        k1 = k_slice(a1); k2 = k_slice(a2)
        if k1 is None or k2 is None:
            results.append({'g1': g1, 'g2': g2, 'group': grp, 'skipped': 'no K region'})
            continue
        M1k = t1.encode(k1, sorted(k1)); M2k = t1.encode(k2, sorted(k2))
        APC, _ = t1.cross_mi_apc(M1k, M2k)
        kk = min(20, APC.size)
        obs = float(np.partition(APC.ravel(), -kk)[-kk:].mean())
        sym = f'{AT2SYM.get(g1, g1)}×{AT2SYM.get(g2, g2)}'
        r = {'g1': g1, 'g2': g2, 'group': grp, 'sym': sym,
             'n_species': len(common), 'obs_kapc': round(obs, 4), 'label': lab}
        results.append(r)
        (inter_vals if grp == 'interacting' else ctrl_vals).append(obs)
        print(f'[{i+1}/{len(todo)}] {sym:>12s} [{grp:11s}] n={len(common):3d} K-APC={obs:.4f}', flush=True)

    u, p_mw = sps.mannwhitneyu(inter_vals, ctrl_vals, alternative='greater')
    med = float(np.median(ctrl_vals))
    j1 = sum(1 for v in inter_vals if v > med)
    verdict = ('SUPPORTED' if (j1 >= len(inter_vals)*2/3 and p_mw < 0.05) else
               'MIXED/PARTIAL' if (j1 >= len(inter_vals)/2 or p_mw < 0.10) else
               'NOT-REPRODUCED')
    print(f'\nJ1 {j1}/{len(inter_vals)} | 对照中位 {med:.4f} | J2 p={p_mw:.4f} | 判定: {verdict}')
    json.dump({'meta': {'n_inter': len(inter_vals), 'n_ctrl': len(ctrl_vals),
                        'ctrl_median': round(med,4), 'source': 'Compara r116, 40-gene level'},
               'results': results,
               'criteria': {'J1': f'{j1}/{len(inter_vals)}', 'J2_p': round(float(p_mw),4)},
               'verdict': verdict},
              open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('产物:', OUT)

if __name__ == '__main__':
    main()
