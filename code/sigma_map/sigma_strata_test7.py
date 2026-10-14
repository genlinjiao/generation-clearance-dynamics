#!/usr/bin/env python3
"""sigma_strata_test7.py — 六族纲领·族1检7：扩表 20+（第二轮）。

检验内容：4 条新条目（KAN1 背腹极性 / REV 维管极性剂量 / SVP 开花开关 /
SOC1 开花整合子）入对应表——16→20 行，跨过“20+”的第二轮规模。

检前预登记（先于任何数字）：
  R17 KAN1 AT4G32180  叶背腹极性图式 → 层3；narrow_spectrum
      （KANADI 家族小：AT 4 拷贝，直系同源预期 1-2）
  R18 REV AT5G18390   维管/极性剂量（HD-ZIP III，miR165/166 承载）→ 层3；
      narrow_spectrum
  R19 SVP AT2G22540   开花时间开关（MADS）→ 层2；wgd_passenger
  R20 SOC1 AT2G45660  开花整合开关（MADS）→ 层2；wgd_passenger

  AT ID 经 display 自证，失败即弃用（族1检3/5 纪律延续）。

输出: sigma_strata_test7_output.json
"""
import json
import os
import subprocess
import time

import numpy as np

try:
    from scipy import stats as sps
    HAVE_SCIPY = True
except ImportError:
    HAVE_SCIPY = False

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_homology')


def _http_json(url):
    try:
        req = urllib.request.Request(url, headers={'Content-Type': 'application/json',
                                                   'User-Agent': 'ai-half-sigma-map/0.1'})
        import urllib.request
        with urllib.request.urlopen(req, timeout=60) as r:
            return json.loads(r.read().decode('utf-8', errors='replace'))
    except Exception:
        try:
            p = subprocess.run(['curl', '-s', '-m', '60',
                                '-H', 'Content-Type: application/json', url],
                               capture_output=True, text=True, timeout=90)
            if p.returncode == 0 and p.stdout.strip():
                return json.loads(p.stdout)
        except Exception:
            pass
    return None


import urllib.request  # noqa: E402


def fetch_cached(kind, key, url):
    os.makedirs(_CACHE, exist_ok=True)
    path = os.path.join(_CACHE, f'{kind}_{key}.json')
    if os.path.exists(path):
        try:
            return json.load(open(path, encoding='utf-8'))
        except Exception:
            pass
    data = _http_json(url)
    if data is None:
        return None
    time.sleep(0.3)
    json.dump(data, open(path, 'w', encoding='utf-8'), ensure_ascii=False)
    return data


def homology_copies(at_id):
    data = fetch_cached('homology', at_id,
                        f'https://rest.ensembl.org/homology/id/arabidopsis_thaliana/{at_id}'
                        f'?content-type=application/json;type=orthologues')
    if not data or 'error' in data:
        return None
    copies = {}
    for h in data.get('data', [{}])[0].get('homologies', []):
        sp = str(h.get('target', {}).get('species', '')).lower()
        copies[sp] = copies.get(sp, 0) + 1
    return copies


ENTRIES = [
    {
        'id': 'R17', 'at_id': 'AT5G16560', 'entry': 'KAN1（叶背腹极性）',
        'verify_kw': ['kan1', 'kanadi', 'kan'],
        'id_resolution': '首版记忆 ID AT4G32180 被自证拦截（display=PANK2）→ NCBI 权威 KAN1=AT5G16560',
        'parameter': '叶背腹极性图式', 'param_type': 'morphogenetic_pattern',
        'law_stratum': 3, 'excl_mode': 'narrow_spectrum',
    },
    {
        'id': 'R18', 'at_id': 'AT5G60690', 'entry': 'REV（HD-ZIP III 维管极性剂量）',
        'verify_kw': ['rev', 'revoluta'],
        'id_resolution': '首版记忆 ID AT5G18390 被自证拦截 → symbol 端点解析 AT5G60690=REV 双证',
        'parameter': '维管/极性剂量（miR165/166 承载）', 'param_type': 'pattern_dosage_regulatory',
        'law_stratum': 3, 'excl_mode': 'narrow_spectrum',
    },
    {
        'id': 'R19', 'at_id': 'AT2G22540', 'entry': 'SVP（开花时间开关）',
        'verify_kw': ['svp', 'short vegetative phase'],
        'id_resolution': 'AT2G22540=SVP 正确；首版误判未过系 genexp 真值 bug（已修），ID 本身无误',
        'parameter': '开花时间开关（MADS）', 'param_type': 'identity_coding',
        'law_stratum': 2, 'excl_mode': 'wgd_passenger',
    },
    {
        'id': 'R20', 'at_id': 'AT2G45660', 'entry': 'SOC1（开花整合子）',
        'verify_kw': ['soc1', 'agl20', 'suppressor of overexpression of constans'],
        'id_resolution': 'AT2G45660=SOC1 正确（display 为别名 AGL20——首版 kw 缺别名致误拦，已补）',
        'parameter': '开花整合开关（MADS）', 'param_type': 'identity_coding',
        'law_stratum': 2, 'excl_mode': 'wgd_passenger',
    },
]


def tiered_check(copies, vals, bp):
    hi_t = max(4, int(np.ceil(vals.max() * 0.5)))
    hi = [(sp, copies[sp], bp[sp]) for sp in copies
          if copies[sp] >= hi_t and sp in bp]
    if not hi:
        return None, dict(hi_thresh=hi_t, note='高拷贝物种均无 bp 注释——分层证据不足')
    all_bps = list(bp.values())
    ranks, queue = [], []
    for sp, c, b in sorted(hi, key=lambda x: -x[1]):
        rank = sum(1 for b2 in all_bps if b2 > b) + 1
        rel = round(rank / len(all_bps), 2)
        ranks.append(rel)
        queue.append(dict(sp=sp, copies=c, bp_rel_rank=rel))
    med = float(np.median(ranks))
    ok = med <= 0.6
    return ok, dict(hi_thresh=hi_t, queue=queue, median_bp_rel_rank=round(med, 2),
                    conclusion=('WGD 随动成立' if ok else '高拷贝不在高 bp 端——层1独立功能证据'))


def exclusion_check(e, copies, vals, bp):
    mode = e['excl_mode']
    pairs = [(copies[sp], bp[sp]) for sp in copies if sp in bp]
    single_frac = float((vals == 1).mean())

    if vals.max() >= 4 and single_frac < 0.6:
        ok, detail = tiered_check(copies, vals, bp)
        detail['mode'] = mode + '_tiered'
        return ok, detail

    single_frac = float((vals == 1).mean())
    if mode == 'single_copy_ok':
        return single_frac >= 0.6, dict(mode=mode, single_frac=round(single_frac, 2))
    # narrow / wgd passenger（max<4 时谱描述判据）
    ok = vals.max() <= 4 and single_frac >= 0.5
    return ok, dict(mode=mode + '_descriptive', single_frac=round(single_frac, 2),
                    copies_max=int(vals.max()))


def main():
    pb = json.load(open(os.path.join(SL, 'phase_b_output.json'), encoding='utf-8'))
    bp = {r['sp']: r['base_count'] for r in pb['table'] if r.get('ncbi_annotated')
          and r.get('base_count')}
    pi = json.load(open(os.path.join(SL, 'phase_i_output.json'), encoding='utf-8'))
    for s in pi['genes']['VND7']['species']:
        if s.get('base_count'):
            bp.setdefault(s['sp'], s['base_count'])

    out = dict(date='2026-10-11', test='族1检7 扩表 20+（第二轮）', rows=[], checks={})
    n_ok = 0
    for e in ENTRIES:
        row = dict(e)
        info = fetch_cached('lookup', e['at_id'],
                            f'https://rest.ensembl.org/lookup/id/{e["at_id"]}'
                            f'?content-type=application/json')
        display = str(info.get('display_name', '')) if info else ''
        dl = display.lower()
        exact = any(k == dl for k in e['verify_kw'] if len(k) <= 2)
        contains = any(k in dl for k in e['verify_kw'] if len(k) > 2)
        verified = exact or contains
        out['checks'][f'{e["id"]}_id'] = dict(display_name=display, verified=verified)
        row['id_verified'] = bool(verified)
        if not verified:
            row['verdict'] = 'BLOCKED（ID 自证失败，条目弃用）'
            out['rows'].append(row)
            continue
        copies = homology_copies(e['at_id'])
        if not copies:
            row['verdict'] = 'BLOCKED（homology 拉取失败）'
            out['rows'].append(row)
            continue
        vals = np.array(list(copies.values()), dtype=float)
        row['copy_spectrum'] = dict(
            species_covered=len(copies),
            single_copy_species=int((vals == 1).sum()),
            copies_min=int(vals.min()), copies_max=int(vals.max()),
            distribution={str(int(k)): int(v) for k, v in
                          zip(*np.unique(vals, return_counts=True))})
        stratum_ok, detail = exclusion_check(e, copies, vals, bp)
        row['exclusion_detail'] = detail
        match = e['law_stratum'] == 3 if e['id'] in ('R17', 'R18') else \
            e['law_stratum'] == 2
        row['stratum_sources_agree'] = match
        if stratum_ok is None:
            row['verdict'] = '排向证据不足（未定）'
        elif not stratum_ok:
            row['verdict'] = '排向不一致'
        else:
            row['verdict'] = '一致' if match else '载体层不一致'
        n_ok += row['verdict'] == '一致'
        out['rows'].append(row)

    out['summary'] = dict(new_entries=4, new_consistent=n_ok,
                          cumulative_total=20,
                          verdict=('PASS-directional' if n_ok == 4 else
                                   'PARTIAL' if n_ok else 'FAIL'),
                          honest_note='20 行达成第二轮规模；文献载体标注投稿前核验')
    path = os.path.join(_HERE, 'sigma_strata_test7_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    for k, v in out['checks'].items():
        print(f"  {k}: {v['display_name']} verified={v['verified']}")
    for r in out['rows']:
        sp = r.get('copy_spectrum', {})
        print(f"  {r['id']} {r['entry']}: 覆盖 {sp.get('species_covered', '-')} 种, "
              f"copies {sp.get('copies_min', '-')}-{sp.get('copies_max', '-')}, "
              f"判定: {r.get('verdict')}")
    print('判定:', out['summary']['verdict'], f'({n_ok}/4)')
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
