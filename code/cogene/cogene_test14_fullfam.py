#!/usr/bin/env python3
"""cogene_test10b 家族分层 K 区差分：39 基因 × Compara r116 面板（test10 对集 + test9 K 口径）"""
import json, os, sys, itertools, random
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
R116 = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology_r116')
WITHIN = os.path.join(HERE, 'output', 'biogrid_cache40_within_pairs.json')
OUT = os.path.join(HERE, 'output', 'cogene_test14_fullfam.json')

SYM2AT = {
 'SHY2':'AT1G04240','AXR3':'AT1G04250','SEP3':'AT1G24260','TCP24':'AT1G30210','ARF6':'AT1G30330',
 'PHV':'AT1G30490','KAN2':'AT1G32240','TCP3':'AT1G53230','TCP1':'AT1G67260','AP1':'AT1G69120',
 'TCP15':'AT1G69690','AGL12':'AT1G71692','VND7':'AT1G71930','PIN1':'AT1G73590','SEP4':'AT2G03710',
 'WUS':'AT2G17950','SVP':'AT2G22540','ETT':'AT2G33860','PHB':'AT2G34710','AGL20':'AT2G45660',
 'MUTE':'AT3G06120','TCP4':'AT3G15030','IAA1':'AT4G14560','AG':'AT4G18960','KNAT1':'AT4G08150',
 'AP2':'AT4G36920','TFL1':'AT5G03840','TCP17':'AT5G08070','FLC':'AT5G10140','SEP1':'AT5G15800',
 'KAN':'AT5G16560','PI':'AT5G20240','IAA28':'AT5G25890','ARF8':'AT5G37020','SPCH':'AT5G53210',
 'REV':'AT5G60690','LFY':'AT5G61850',
}
FAM = {}
for s in SYM2AT:
    if s.startswith('TCP'): FAM[s] = 'TCP'
    elif s.startswith('IAA') or s in ('SHY2', 'AXR3'): FAM[s] = 'Aux/IAA'
    elif s.startswith('ARF') or s == 'ETT': FAM[s] = 'ARF'
    elif s in ('SEP1','SEP3','SEP4','AP1','AG','AP3','PI','SVP','FLC','SOC1','AGL12'): FAM[s] = 'MADS'
    elif s in ('PHB','PHV','REV','HB-8'): FAM[s] = 'HD-ZIP3'
    elif s.startswith('KAN'): FAM[s] = 'KANADI'
    else: FAM[s] = 'OTHER'
AT2SYM = {v: k for k, v in SYM2AT.items()}
AT2FAM = {v: FAM[k] for k, v in SYM2AT.items()}

def read_r116(gene):
    fp = os.path.join(R116, f'homology_{gene}.json')
    if not os.path.exists(fp): return {}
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

def k_slice_strings(a):
    """字符串层 K 区裁剪（test9 正确实现）——返回 (at_row, 切片后的 dict)"""
    at = a.get('arabidopsis_thaliana')
    if at is None: return None, None
    aa = 0; lo = hi = None
    for c in range(len(at)):
        if at[c] != '-':
            aa += 1
            if aa == 58: lo = c
            if aa == 180: hi = c; break
    if lo is None: return at, None
    hi = hi + 1 if hi is not None else len(at)
    return at, {k: v[lo:hi] for k, v in a.items()}

def main():
    cat = json.load(open(WITHIN))
    inter = []
    for kstr in cat:
        if ' × ' in kstr:
            a, b = kstr.split(' × ')
        else:
            a, b = kstr.split('; ')
        g1, g2 = SYM2AT[a], SYM2AT[b]
        inter.append((g1, g2, f'{a}×{b}'))
    genes = sorted(set(AT2SYM))
    allp = {frozenset((a, b)) for a, b in itertools.combinations(genes, 2)}
    inter_set = {frozenset((g1, g2)) for g1, g2, _ in inter}
    ctrl_pool = sorted(allp - inter_set, key=sorted)
    # 家族内配对对照设计：每家族互作 vs 该家族全部零记录对照（分层抽样保家族匹配）
    # 家族标签：AT2FAM；家族内零记录 = 两基因同家族且组合无 BioGRID 记录
    from collections import defaultdict
    inter_sym = set()
    for g1, g2, _ in inter:
        inter_sym.add(frozenset((AT2SYM[g1], AT2SYM[g2])))
    sym_pool = defaultdict(list)
    for p in ctrl_pool:
        s1, s2 = AT2SYM[list(p)[0]], AT2SYM[list(p)[1]]
        fam_pair = tuple(sorted((FAM[s1], FAM[s2])))
        sym_pool[fam_pair].append(p)
    # 分层抽样：每家族组合层抽至多 15 对，seed 固定
    # 家族内配对对照设计（可信条件内置）：同家族组合全取，跨家族抽 30
    ctrl_sample = []
    for fam_pair, plist in sorted(sym_pool.items()):
        fa, fb = fam_pair
        if fa == fb:
            ctrl_sample.extend(plist)  # 同家族零记录全取
        else:
            rng2 = random.Random(hash(str(fam_pair)) % 100000)
            ctrl_sample.extend(rng2.sample(plist, min(30, len(plist))))
    print(f'互作 {len(inter)} | 对照分层抽 {len(ctrl_sample)}/{len(ctrl_pool)}', flush=True)
    print('对照家族组合分布:', {f'{a}/{b}': len(v) for (a, b), v in sorted(sym_pool.items())}, flush=True)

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
        at1, k1 = k_slice_strings(a1)
        at2, k2 = k_slice_strings(a2)
        if k1 is None or k2 is None:
            results.append({'g1': g1, 'g2': g2, 'group': grp, 'skipped': 'no K region'})
            continue
        M1k = t1.encode(k1, sorted(k1)); M2k = t1.encode(k2, sorted(k2))
        APC, _ = t1.cross_mi_apc(M1k, M2k)
        kk = min(20, APC.size)
        obs = float(np.partition(APC.ravel(), -kk)[-kk:].mean())
        fam1, fam2 = AT2FAM[g1], AT2FAM[g2]
        sym = f'{AT2SYM[g1]}×{AT2SYM[g2]}'
        r = {'g1': g1, 'g2': g2, 'group': grp, 'sym': sym, 'fam': f'{fam1}/{fam2}',
             'n_species': len(common), 'obs_kapc': round(obs, 4), 'label': lab}
        results.append(r)
        (inter_vals if grp == 'interacting' else ctrl_vals).append(obs)
        print(f'[{i+1}/{len(todo)}] {sym:>12s} [{fam1}/{fam2}] [{grp:11s}] n={len(common):3d} K-APC={obs:.4f}', flush=True)

    # 家族分层判定
    u, p_mw = sps.mannwhitneyu(inter_vals, ctrl_vals, alternative='greater')
    med = float(np.median(ctrl_vals))
    j1 = sum(1 for v in inter_vals if v > med)
    fams = sorted(set(r['fam'] for r in results if 'obs_kapc' in r))
    fam_stat = {}
    for f in fams:
        iv = [r['obs_kapc'] for r in results if 'obs_kapc' in r and r['fam'] == f and r['group'] == 'interacting']
        cv = [r['obs_kapc'] for r in results if 'obs_kapc' in r and r['fam'] == f and r['group'] == 'control']
        if iv and cv:
            try:
                _, fp = sps.mannwhitneyu(iv, cv, alternative='greater')
            except Exception:
                fp = None
            fam_stat[f] = {'n_inter': len(iv), 'n_ctrl': len(cv),
                           'inter_med': round(float(np.median(iv)), 4),
                           'ctrl_med': round(float(np.median(cv)), 4),
                           'p_fam': round(float(fp), 4) if fp is not None else None}
    print(f'\n整体: J1 {j1}/{len(inter_vals)} | 对照中位 {med:.4f} | J2 p={p_mw:.4f}')
    for f, st in fam_stat.items():
        print(f'  {f}: {st}')
    json.dump({'meta': {'n_inter': len(inter_vals), 'n_ctrl': len(ctrl_vals),
                        'ctrl_median': round(med, 4),
                        'overall_J1': f'{j1}/{len(inter_vals)}',
                        'overall_J2_p': round(float(p_mw), 4)},
               'fam_stat': fam_stat, 'results': results, 'verdict_note': '家族分层=唯一正确判读形态'},
              open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('产物:', OUT)

if __name__ == '__main__':
    main()
