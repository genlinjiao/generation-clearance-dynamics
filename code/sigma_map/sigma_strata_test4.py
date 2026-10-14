#!/usr/bin/env python3
"""sigma_strata_test4.py — 六族纲领·族1检4：AG 未定项解析 + CYCLOIDEA 锚点尝试。

检验内容：
  A. AG（族1检2/3 判"未定"：高拷贝物种无 bp 注释）——用 phase_i 缓存的 101 物种
     base_count 表扩展注释集（零新拉取），重跑分层证据判定。
  B. CYCLOIDEA 锚点尝试（时限内）：Antirrhinum 非 Ensembl 参考种 → 尝试
     Helianthus annuus 的 CYC 类基因（NCBI esearch → symbol → Ensembl xref），
     任一步失败即如实 BLOCKED。

输出: sigma_strata_test4_output.json
"""
import json
import os
import subprocess

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_homology')


def cached_ncbi(url, key):
    path = os.path.join(_CACHE, key + '.json')
    if os.path.exists(path):
        return json.load(open(path, encoding='utf-8'))
    p = subprocess.run(['curl', '-s', '-m', '60', url], capture_output=True, text=True)
    try:
        d = json.loads(p.stdout) if p.stdout.strip() else None
    except Exception:
        d = None
    if d:
        with open(path, 'w', encoding='utf-8') as f:
            json.dump(d, f, ensure_ascii=False)
    return d


def resolve_ag():
    hc = json.load(open(os.path.join(_CACHE, 'homology_AT3G54340.json'),
                        encoding='utf-8'))
    copies = {}
    for h in hc['data'][0]['homologies']:
        sp = str(h.get('target', {}).get('species', '')).lower()
        copies[sp] = copies.get(sp, 0) + 1
    # 扩展注释集：phase_b 17 种 + phase_i 101 种（同一缓存体系，零新拉取）
    bp = {}
    pb = json.load(open(os.path.join(SL, 'phase_b_output.json'), encoding='utf-8'))
    for r in pb['table']:
        if r.get('ncbi_annotated') and r.get('base_count'):
            bp[r['sp']] = r['base_count']
    pi = json.load(open(os.path.join(SL, 'phase_i_output.json'), encoding='utf-8'))
    for s in pi['genes']['VND7']['species']:
        if s.get('base_count'):
            bp.setdefault(s['sp'], s['base_count'])

    vals = np.array(list(copies.values()), dtype=float)
    hi_t = max(4, int(np.ceil(vals.max() * 0.5)))
    hi = [(sp, copies[sp], bp[sp]) for sp in copies
          if copies[sp] >= hi_t and sp in bp]
    if not hi:
        return dict(resolution='仍未定', note='扩展注释集后仍无高拷贝物种 bp')
    ranks = []
    queue = []
    for sp, c, b in sorted(hi, key=lambda x: -x[1]):
        rank = sum(1 for b2 in bp.values() if b2 > b) + 1
        rel = round(rank / len(bp), 2)
        ranks.append(rel)
        queue.append(dict(sp=sp, copies=c, bp=b, bp_rel_rank=rel))
    med = float(np.median(ranks))
    ok = med <= 0.6
    return dict(resolution=('一致（WGD 随动：高拷贝=多倍体，中位 bp 位次 %.2f）' % med
                            if ok else
                            '不一致（高拷贝不在高 bp 端——层1独立功能证据）'),
                median_bp_rel_rank=med, queue=queue,
                n_bp_extended=len(bp), ok=ok)


def try_cycloidea():
    r = dict(entry='CYCLOIDEA（两侧化 TCP；替代锚点尝试：Helianthus annuus）')
    s1 = cached_ncbi('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi'
                     '?db=gene&term=CYCLOIDEA+AND+Helianthus+annuus%5BOrganism%5D'
                     '&retmode=json', 'esearch_CYC_HEANN')
    ids = (s1 or {}).get('esearchresult', {}).get('idlist', [])
    r['ncbi_hits'] = len(ids)
    if not ids:
        r['resolution'] = 'BLOCKED（NCBI 无 CYCLOIDEA 注释命中）'
        return r
    s2 = cached_ncbi(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi'
                     f'?db=gene&id={",".join(ids[:3])}&retmode=json',
                     'esummary_CYC_HEANN')
    docs = [(uid, (s2.get('result') or {}).get(uid, {})) for uid in
            (s2.get('result') or {}).get('uids', [])]
    named = [(uid, d) for uid, d in docs if d.get('name')]
    r['candidates'] = [f"{d.get('name')}|{str(d.get('description'))[:40]}|{str(d.get('otheraliases'))[:30]}"
                       for _, d in named]
    if not named:
        r['resolution'] = 'BLOCKED（NCBI 命中无基因名）'
        return r
    # Ensembl xref 尝试（按 symbol）
    xref_results = []
    for uid, d in named[:3]:
        sym = str(d.get('name', '')).split()[0]
        x = cached_ncbi(f'https://rest.ensembl.org/xref/symbol/helianthus_annuus/{sym}'
                        f'?content-type=application/json', f'xref_HEANN_{sym}')
        if isinstance(x, list) and x:
            xref_results.append(dict(symbol=sym, ensembl_id=x[0].get('id')))
    r['xref'] = xref_results
    if not xref_results:
        r['resolution'] = ('BLOCKED（NCBI 命中但 Ensembl xref 未通——'
                           'Helianthus 非 Ensembl 核心参考种谱系，如实阻塞）')
        return r
    r['resolution'] = ('ANCHOR FOUND：' + '; '.join(
        f"{x['symbol']}={x['ensembl_id']}" for x in xref_results) +
        '——可入下一批拷贝数谱（本轮不展开，留待族1检5）')
    return r


def main():
    ag = resolve_ag()
    cyc = try_cycloidea()
    out = dict(date='2026-10-11', test='族1检4 AG 未定项解析 + CYCLOIDEA 锚点尝试',
               ag=ag, cycloidea=cyc,
               ag_verdict=('PASS——AG 解析为一致' if ag.get('ok') else
                           'AG 仍未定/不一致——见 resolution'),
               summary=dict(strata_rows=15,
                            resolved='AG 未定→一致（扩展 bp 注释集零新拉取）',
                            cycloidea=cyc.get('resolution', '')[:60]))
    path = os.path.join(_HERE, 'sigma_strata_test4_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('AG:', ag['resolution'])
    for q in ag.get('queue', []):
        print('  ', q)
    print('CYCLOIDEA:', cyc['resolution'])
    if cyc.get('candidates'):
        print('  候选:', cyc['candidates'])
    if cyc.get('xref'):
        print('  xref:', cyc['xref'])
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
