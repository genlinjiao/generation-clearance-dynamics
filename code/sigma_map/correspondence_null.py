#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""correspondence_null.py — correspondence 零对照（按 correspondence_null_freeze.json 预注册执行）。

N1 草带不对称零对照：重建聚类的随机跨带 OG 的 BOP/PACMAD 拷贝中位数比分布，
   与 charter 33 OG 同口径比率比较——量化 charter 扩张不对称是否特殊。
N2 Rosaceae 对应零对照：malus 随机基因家族的 Maleae/姊妹类群拷贝比分布，
   量化 Maleae WGD 乘客家族的背景对应率（>=2x，手稿 Rosaceae 行操作阈值）。
"""
import csv
import json
import math
import os
import random
import subprocess
import sys
import time
import urllib.request
from statistics import median

HERE = os.path.dirname(os.path.abspath(__file__))
WD = os.path.join(HERE, 'all40_v3', 'OrthoFinder', 'Results_Oct23', 'WorkingDirectory')
TSV = os.path.join(WD, 'OrthoFinder', 'Results_Oct28_1', 'Orthogroups', 'Orthogroups.tsv')
SEQ_IDS = os.path.join(WD, 'SequenceIDs.txt')
SP_IDS = os.path.join(WD, 'SpeciesIDs.txt')
FREEZE = json.load(open(os.path.join(HERE, 'correspondence_null_freeze.json'), encoding='utf-8'))
OUTDIR = os.path.join(HERE, 'correspondence_null')
CACHE = os.path.join(OUTDIR, 'rest_cache')
os.makedirs(CACHE, exist_ok=True)

from charter_v3_stats import band_of_name  # noqa: E402


def wilson(k, n, z=1.96):
    if n == 0:
        return None
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(c - h, 3), round(c + h, 3)]


# ─────────────────── N1 ───────────────────
def load_species_seqmap():
    spfa = {}
    with open(SP_IDS, encoding='utf-8') as f:
        for line in f:
            if ':' in line:
                n, name = line.split(':', 1)
                spfa[n.strip()] = name.strip()
    seqmap = {}
    with open(SEQ_IDS, encoding='utf-8') as f:
        for line in f:
            if ':' in line:
                k, v = line.split(':', 1)
                first = v.strip().split()[0] if v.strip() else ''
                if first:
                    seqmap[first] = k.strip()
                    seqmap[first.replace(':', '_')] = k.strip()
    return spfa, seqmap


def run_n1():
    spfa, seqmap = load_species_seqmap()
    charter = {g['og'] for g in json.load(
        open(os.path.join(HERE, 'charter_v3_locate.json'), encoding='utf-8'))['groups']}
    fmctl = set(json.load(
        open(os.path.join(HERE, 'family_matched_control_ogs.json'), encoding='utf-8')).values())
    pool = {}
    with open(TSV, newline='', encoding='utf-8') as f:
        rd = csv.reader(f, delimiter='\t')
        next(rd)
        for row in rd:
            og = row[0]
            if og in charter or og in fmctl:
                continue
            per_sp = {}
            for cell in row[1:]:
                if not cell:
                    continue
                for t in cell.split(', '):
                    nn = seqmap.get(t) or (seqmap.get(t[:-4]) if t.endswith('_cds') else None)
                    if nn:
                        sp = spfa.get(nn.split('_')[0])
                        if sp:
                            per_sp[sp] = per_sp.get(sp, 0) + 1
            bop = [v for s, v in per_sp.items() if band_of_name(s) == 'BOP']
            pac = [v for s, v in per_sp.items() if band_of_name(s) == 'PAC']
            if len(bop) >= 6 and len(pac) >= 6:
                pool[og] = (median(bop), median(pac))
    rng = random.Random(FREEZE['seed'])
    keys = sorted(pool)
    sample = rng.sample(keys, min(200, len(keys)))
    ratios = {}
    for og in sample:
        mb, mp = pool[og]
        ratios[og] = mp / mb if mb else None   # PACMAD / BOP（与 charter per_og_ratios 同向）
    ratios = {k: v for k, v in ratios.items() if v}
    vals = sorted(ratios.values())
    n_bop_heavy = sum(1 for v in vals if v <= 0.5)   # r<=0.5: BOP 侧 >=2x
    n_pac_heavy = sum(1 for v in vals if v >= 2.0)   # r>=2: PACMAD 侧 >=2x
    # charter 比较
    stats = json.load(open(os.path.join(HERE, 'charter_v3_stats.json'), encoding='utf-8'))
    cratios = list(stats['bootstrap_ci']['per_og_ratios'].values())
    c_bop_heavy = sum(1 for v in cratios if v <= 0.5)
    c_pac_heavy = sum(1 for v in cratios if v >= 2.0)
    cmed = median(cratios)
    pct = 100.0 * sum(1 for v in vals if v <= cmed) / len(vals)
    return {
        'n_pool': len(pool), 'n_sample': len(vals),
        'null_median_pac_over_bop': round(median(vals), 3),
        'null_BOP_expansion_r_le_0.5': {'k': n_bop_heavy, 'n': len(vals),
                                        'rate': round(n_bop_heavy / len(vals), 3), 'wilson95': wilson(n_bop_heavy, len(vals))},
        'null_PACMAD_expansion_r_ge_2': {'k': n_pac_heavy, 'n': len(vals),
                                         'rate': round(n_pac_heavy / len(vals), 3), 'wilson95': wilson(n_pac_heavy, len(vals))},
        'charter_median': round(cmed, 3),
        'charter_median_percentile_in_null': round(pct, 1),
        'charter_BOP_expansion_r_le_0.5': {'k': c_bop_heavy, 'n': len(cratios), 'rate': round(c_bop_heavy / len(cratios), 3)},
        'charter_PACMAD_expansion_r_ge_2': {'k': c_pac_heavy, 'n': len(cratios), 'rate': round(c_pac_heavy / len(cratios), 3)},
        'null_ratios_sample': {k: round(v, 3) for k, v in list(sorted(ratios.items()))[:20]},
    }


# ─────────────────── N2 ───────────────────
def rest_get(url, cache_key):
    cp = os.path.join(CACHE, cache_key + '.json')
    if os.path.exists(cp) and os.path.getsize(cp) > 2:
        return json.load(open(cp, encoding='utf-8'))
    for attempt in (1, 2, 3):
        r = subprocess.run(['curl', '-s', '--max-time', '60', '-H',
                            'Content-Type: application/json', url],
                           capture_output=True, text=True)
        try:
            data = json.loads(r.stdout)
        except Exception:
            data = {'_error': 'bad json: ' + r.stdout[:100]}
        if '_error' not in data:
            with open(cp, 'w', encoding='utf-8') as f:
                json.dump(data, f)
            return data
        if attempt == 3:
            return data
        time.sleep(1.5 * attempt)
    return {'_error': 'unreachable'}


def run_n2():
    sp = 'malus_domestica_golden'
    maleae = set(FREEZE['N2_rosaceae_correspondence']['rosaceae_species']['maleae'])
    sister = sorted(FREEZE['N2_rosaceae_correspondence']['rosaceae_species']['sister'])
    asm = rest_get('https://rest.ensembl.org/info/assembly/%s?content-type=application/json' % sp,
                   'assembly')
    if '_error' in asm:
        return {'_error': asm['_error']}
    chroms = [t['name'] for t in asm.get('top_level_region', [])
              if t.get('coord_system') == 'chromosome']
    rng = random.Random(FREEZE['seed'])
    # 确定性窗口列表（采样序列与 freeze 一致；并发只影响抓取顺序）
    windows = []
    for t_i in range(240):
        ch = rng.choice(chroms)
        clen = next(t['length'] for t in asm['top_level_region'] if t['name'] == ch)
        if clen < 400000:
            continue
        s = rng.randrange(1, clen - 200000)
        windows.append('%s:%d-%d' % (ch, s, s + 200000))
        if len(windows) >= 240:
            break

    from concurrent.futures import ThreadPoolExecutor
    def fetch_window(wn):
        genes = rest_get('https://rest.ensembl.org/overlap/region/%s/%s?feature=gene;content-type=application/json'
                         % (sp, wn), 'win_' + wn.replace(':', '_').replace(',', '_'))
        if '_error' in genes or not isinstance(genes, list):
            return None
        g = next((x for x in genes if x.get('biotype') == 'protein_coding' and x.get('id')), None)
        return g['id'] if g else None

    with ThreadPoolExecutor(max_workers=4) as ex:
        gene_ids = [g for g in ex.map(fetch_window, windows[:240]) if g]
    gene_ids = list(dict.fromkeys(gene_ids))[:80]

    def fetch_hom(gid):
        cnt = {k: 0 for k in maleae | set(sister)}
        got = False
        for typ in ('orthologues', 'paralogues'):
            hom = rest_get('https://rest.ensembl.org/homology/id/%s/%s?type=%s;content-type=application/json'
                           % (sp, gid, typ), 'hom_%s_%s' % (gid, typ))
            if '_error' in hom:
                continue
            data = hom.get('data') or []
            homs = data[0].get('homologies') or data[0].get('homologues') if data else None
            if homs is None:
                continue
            got = True
            for h in homs:
                t = (h.get('target') or {}).get('species') or ''
                if t in cnt:
                    cnt[t] += 1
        return (gid, cnt) if got else (gid, None)

    with ThreadPoolExecutor(max_workers=4) as ex:
        hom_pairs = list(ex.map(fetch_hom, gene_ids))

    results, seed_genes = [], []
    for gid, cnt in hom_pairs:
        if cnt is None:
            continue
        maleae_n = cnt.get(sp, 0) + 1   # 自身 + malus 种内旁系
        sis = [cnt[s2] for s2 in sister]
        msis = median(sis)
        if msis < 1:
            continue
        r = maleae_n / msis
        results.append({'gene': gid, 'maleae_n': maleae_n, 'sister': dict(zip(sister, sis)),
                        'r': round(r, 3)})
        seed_genes.append(gid)
    tries = len(windows)
    nq = len(results)
    k_up = sum(1 for x in results if x['r'] >= 2.0)
    k_dn = sum(1 for x in results if x['r'] <= 0.5)
    return {
        'n_seed_tries': tries, 'n_qualifying': nq,
        'median_r': round(median([x['r'] for x in results]), 3) if results else None,
        'Maleae_expansion_r_ge_2': {'k': k_up, 'n': nq, 'rate': round(k_up / nq, 3),
                                    'wilson95': wilson(k_up, nq)} if nq else None,
        'reverse_r_le_0.5': {'k': k_dn, 'n': nq, 'rate': round(k_dn / nq, 3),
                             'wilson95': wilson(k_dn, nq)} if nq else None,
        'results': results,
    }


def main():
    out = {'note': 'correspondence 零对照结果（设计见 correspondence_null_freeze.json，先于运行冻结）',
           'seed': FREEZE['seed']}
    print('N1 草带不对称零对照...', flush=True)
    out['N1_grass_asymmetry'] = run_n1()
    print('  null 中位 r=%s | charter 中位 r=%s（百分位 %s）'
          % (out['N1_grass_asymmetry']['null_median_pac_over_bop'],
             out['N1_grass_asymmetry']['charter_median'],
             out['N1_grass_asymmetry']['charter_median_percentile_in_null']), flush=True)
    print('N2 Rosaceae 对应零对照（REST）...', flush=True)
    out['N2_rosaceae_correspondence'] = run_n2()
    n2 = out['N2_rosaceae_correspondence']
    if '_error' not in n2 and n2.get('Maleae_expansion_r_ge_2'):
        print('  合格家族 n=%s | Maleae>=2x 背景率=%s' % (n2['n_qualifying'],
                                                          n2['Maleae_expansion_r_ge_2']['rate']), flush=True)
    else:
        print('  N2 失败: %s' % json.dumps(n2)[:200], flush=True)
    p = os.path.join(OUTDIR, 'correspondence_null_results.json')
    with open(p, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('已写入', p, flush=True)


if __name__ == '__main__':
    main()
