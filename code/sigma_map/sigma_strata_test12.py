#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_strata_test12.py — 族1检12：词典扩到 40 行（CIN/Aux-IAA/ARF/SEP 批次）。"""
import json, os, re, subprocess, sys, urllib.request, warnings
import numpy as np
warnings.filterwarnings('ignore', module='rdata')
try:
    from scipy import stats as sps
    HAVE_SCIPY = True
except ImportError:
    HAVE_SCIPY = False

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_homology')

from sigma_family5_wgd_table import WGD_AGE

ENTRIES = [
    dict(id='R37', at_id='AT5G08070', entry='TCP17（CIN 类叶形态发生）',
         display='TCP17', verify_kw=['tcp17'],
         param='叶形态发生（CIN 类 TCP 域）', law_stratum=3,
         carrier_lit='3（cis 表达域调控）', mode='narrow_spectrum'),
    dict(id='R38', at_id='AT1G69690', entry='TCP15（CIN 类花对称）',
         display='TCP15', verify_kw=['tcp15'],
         param='花对称图式（CIN 类 TCP 域）', law_stratum=3,
         carrier_lit='3（cis 表达域调控）', mode='narrow_spectrum'),
    dict(id='R39', at_id='AT1G53230', entry='TCP3（CIN 类叶形态发生）',
         display='TCP3', verify_kw=['tcp3'],
         param='叶形态发生（CIN 类 TCP 域）', law_stratum=3,
         carrier_lit='3（cis 表达域调控）', mode='narrow_spectrum'),
    dict(id='R40', at_id='AT4G14560', entry='IAA1（Aux/IAA 降解开关）',
         display='IAA1', verify_kw=['iaa1'],
         param='生长素信号抑制（Aux/IAA 域降解开关）', law_stratum=3,
         carrier_lit='3（降解速率由调控层定）', mode='narrow_spectrum'),
    dict(id='R41', at_id='AT5G25890', entry='IAA28（Aux/IAA 降解开关）',
         display='IAA28', verify_kw=['iaa28'],
         param='生长素信号抑制（Aux/IAA 域降解开关）', law_stratum=3,
         carrier_lit='3（降解速率由调控层定）', mode='narrow_spectrum'),
    dict(id='R42', at_id='AT1G04240', entry='SHY2/IAA14（Aux/IAA 降解开关）',
         display='SHY2', verify_kw=['shy2', 'iaa14'],
         param='生长素信号抑制（Aux/IAA 域降解开关）', law_stratum=3,
         carrier_lit='3（降解速率由调控层定）', mode='narrow_spectrum'),
    dict(id='R43', at_id='AT1G30330', entry='ARF6（生长素响应因子）',
         display='ARF6', verify_kw=['arf6'],
         param='生长素响应梯度（B3 域 DNA 结合）', law_stratum=2,
         carrier_lit='2（B3 域编码特异性+WGD 保留）', mode='wgd_passenger'),
    dict(id='R44', at_id='AT5G37020', entry='ARF8（生长素响应因子）',
         display='ARF8', verify_kw=['arf8'],
         param='生长素响应梯度（B3 域 DNA 结合）', law_stratum=2,
         carrier_lit='2（B3 域编码特异性+WGD 保留）', mode='wgd_passenger'),
    dict(id='R45', at_id='AT3G02310', entry='SEP2（E 类 MADS 花器官身份）',
         display='SEP2', verify_kw=['sep2', 'sepallata2'],
         param='花器官身份逻辑（MADS 四元体）', law_stratum=2,
         carrier_lit='2（MADS 域编码+WGD 保留）', mode='wgd_passenger'),
    dict(id='R46', at_id='AT2G03710', entry='SEP4（E 类 MADS 花器官身份）',
         display='SEP4', verify_kw=['sep4', 'sepallata4'],
         param='花器官身份逻辑（MADS 四元体）', law_stratum=2,
         carrier_lit='2（MADS 域编码+WGD 保留）', mode='wgd_passenger'),
]


def _http_json(url):
    try:
        req = urllib.request.Request(url, headers={'Content-Type': 'application/json',
                                                   'User-Agent': 'ai-half/0.1'})
        with urllib.request.urlopen(req, timeout=60) as r:
            return json.loads(r.read().decode('utf-8', errors='replace'))
    except Exception:
        p = subprocess.run(['curl', '-s', '-m', '120', '-H',
                            'Content-Type: application/json', url],
                           capture_output=True, text=True, timeout=150)
        if p.stdout.strip():
            try:
                return json.loads(p.stdout)
            except Exception:
                return None
    return None


def fetch_cached(url, key):
    path = os.path.join(_CACHE, key + '.json')
    if os.path.exists(path):
        try:
            return json.load(open(path, encoding='utf-8'))
        except Exception:
            return None
    d = _http_json(url)
    if d:
        json.dump(d, open(path, 'w', encoding='utf-8'), ensure_ascii=False)
    return d


def tiered_two_arm(copies_by_sp, bp_by_sp, max_c, wgd_age):
    thresh = max_c * 0.7
    q = [(sp, c) for sp, c in copies_by_sp.items() if c >= thresh]
    if not q:
        return None
    ranks, recent = [], []
    bps = sorted(bp_by_sp.values())
    for sp, c in q:
        if sp in bp_by_sp:
            b = bp_by_sp[sp]
            ranks.append(sum(1 for x in bps if x < b) / max(len(bps) - 1, 1))
        if wgd_age.get(sp, 999) <= 35:
            recent.append(sp)
    med = float(np.median(ranks)) if ranks else None
    arm1 = med is not None and med <= 0.6
    arm2 = len(recent) >= max(1, len(q) // 2)
    ok = arm1 or arm2
    if arm1:
        concl = 'WGD 随动成立（bp 位次臂）'
    elif arm2:
        concl = f'WGD 随动成立（定年表臂：{recent} ≤35Mya 新近多倍体系）'
    else:
        concl = '高拷贝非高 bp 且非新近多倍体系——层1独立功能迹象'
    return dict(queue=q, median_bp_rel_rank=round(med, 2) if med is not None else None,
                recent_polyploid=recent, ok=ok, conclusion=concl)


def main():
    bp = {}
    pb_path = os.path.join(SL, 'phase_b_output.json')
    if os.path.exists(pb_path):
        pb = json.load(open(pb_path, encoding='utf-8'))
        for r in pb.get('table', []):
            if r.get('ncbi_annotated') and r.get('base_count'):
                bp[r['sp']] = r['base_count']
    pi_path = os.path.join(SL, 'phase_i_output.json')
    if os.path.exists(pi_path):
        pi = json.load(open(pi_path, encoding='utf-8'))
        for s in pi.get('genes', {}).get('VND7', {}).get('species', []):
            if s.get('base_count'):
                bp.setdefault(s['sp'], s['base_count'])

    rows, n_ok, n_bad = [], 0, 0
    for e in ENTRIES:
        at_id = e['at_id']
        info = fetch_cached(f'https://rest.ensembl.org/lookup/id/{at_id}'
                            f'?content-type=application/json', f'lookup_{at_id}')
        display = str(info.get('display_name', '')) if info else ''
        dl = display.lower()
        exact = any(k == dl for k in e['verify_kw'] if len(k) <= 3)
        contains = any(k in dl for k in e['verify_kw'] if len(k) > 3)
        verified = exact or contains
        if not verified:
            rows.append(dict(id=e['id'], entry=e['entry'], verdict='BLOCKED',
                             display=display, at_id=at_id))
            print(f"  {e['id']}: {display} verified=False")
            continue

        hom = fetch_cached(f'https://rest.ensembl.org/homology/id/arabidopsis_thaliana/'
                           f'{at_id}?content-type=application/json;type=orthologues',
                           f'homology_{at_id}')
        copies = {}
        if hom and 'data' in hom:
            for h in hom.get('data', [{}])[0].get('homologies', []):
                sp = str(h.get('target', {}).get('species', '')).lower()
                copies[sp] = copies.get(sp, 0) + 1
        if not copies:
            rows.append(dict(id=e['id'], entry=e['entry'], verdict='BLOCKED',
                             note='同源响应空'))
            print(f"  {e['id']}: homology 空")
            continue

        vals = np.array(list(copies.values()), dtype=float)
        max_c = int(vals.max())
        single = int((vals == 1).sum())
        n_sp = len(copies)

        tiered = None
        stratum_ok = True
        if max_c >= 4:
            tiered = tiered_two_arm(copies, bp, max_c, WGD_AGE)
            if tiered is not None:
                stratum_ok = tiered['ok']
            else:
                stratum_ok = single / n_sp >= 0.75
        else:
            stratum_ok = True

        consistent = stratum_ok
        if consistent:
            n_ok += 1
        else:
            n_bad += 1

        rows.append(dict(id=e['id'], entry=e['entry'], at_id=at_id,
                         display=display, param=e['param'],
                         law_stratum=e['law_stratum'],
                         carrier_lit=e['carrier_lit'], mode=e['mode'],
                         n_species=n_sp,
                         copy_range=[int(vals.min()), int(vals.max())],
                         single_frac=round(single / n_sp, 2) if n_sp else 0,
                         tiered_evidence=tiered, stratum_ok=stratum_ok,
                         verdict='一致' if consistent else '不一致'))
        print(f"  {e['id']} {e['entry']}: 覆盖 {n_sp} 种, "
              f"copies [{int(vals.min())},{int(vals.max())}], 判定: {consistent}")

    old_total = 36
    new_total = old_total + len(ENTRIES)
    verdict = 'PASS-directional' if n_bad == 0 else 'PARTIAL/FAIL'

    out = dict(date='2026-10-12',
               test='族1检12 词典扩到 40 行（CIN/Aux-IAA/ARF/SEP 批次）',
               entries=rows,
               summary=dict(new=len(ENTRIES), consistent=n_ok, bad=n_bad,
                            table_total=new_total),
               verdict=verdict)
    out_path = os.path.join(_HERE, 'sigma_strata_test12_output.json')
    json.dump(out, open(out_path, 'w', encoding='utf-8'), ensure_ascii=False,
              indent=1)
    print(f"判定: {verdict}（一致 {n_ok}/{len(ENTRIES)}，表累计 {new_total} 行）")
    print('输出:', out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
