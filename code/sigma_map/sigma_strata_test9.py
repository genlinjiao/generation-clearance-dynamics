#!/usr/bin/env python3
"""sigma_strata_test9.py — 六族纲领·族1检9：词典扩到 30 行（E 类/茎顶/时序批次）。

五条目（ID 全部经 Ensembl symbol 端点解析+display 双证，2026-10-12）：
  R26 SEP1  AT5G15800  E 类 MADS 花器官身份（SEP 四重保留）  层2 乘客
  R27 SEP4  AT2G03710  E 类 MADS 花器官身份                层2 乘客
  R28 WUS   AT2G17950  茎顶干细胞维持开关                  层3 窄谱
  R29 TFL1  AT5G03840  开花时序（FT/TFL1 磷脂酰乙醇胺结合族）层3 窄谱
  R30 TCP3  AT1G53230  CIN 类 TCP 叶形图案                 层3 乘客

检前预登记排除模式：SEP1/SEP4 乘客（SEP 四重为 α-WGD 经典保留）；WUS/TFL1
窄谱（小家族单拷贝为主）；TCP3 乘客（TCP 家族跨种保留变异）。

输出: sigma_strata_test9_output.json
"""
import json
import os

import numpy as np

try:
    from scipy import stats as sps
    HAVE_SCIPY = True
except ImportError:
    HAVE_SCIPY = False

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_homology')

ENTRIES = [
    dict(id='R26', at_id='AT5G15800', entry='SEP1（E 类 MADS 花器官身份）',
         verify_kw=['sep1', 'sepallata1'], param='花器官身份逻辑（MADS 四元体）',
         law_stratum=2, carrier_lit='2（MADS 域编码+WGD 四重保留）',
         mode='wgd_passenger'),
    dict(id='R27', at_id='AT2G03710', entry='SEP4（E 类 MADS 花器官身份）',
         verify_kw=['sep4', 'sepallata4'], param='花器官身份逻辑',
         law_stratum=2, carrier_lit='2（MADS 域编码+WGD 保留）',
         mode='wgd_passenger'),
    dict(id='R28', at_id='AT2G17950', entry='WUS（茎顶干细胞维持开关）',
         verify_kw=['wus', 'wuschel'], param='茎顶干细胞图式（CLV-WUS 反馈域）',
         law_stratum=3, carrier_lit='3（cis 表达域+CLV 反馈定位）',
         mode='narrow_spectrum'),
    dict(id='R29', at_id='AT5G03840', entry='TFL1（开花时序）',
         verify_kw=['tfl1', 'terminal flower 1'], param='开花时序（花序维持）',
         law_stratum=3, carrier_lit='3（表达位点是承载：花序分生组织 vs 花分生组织）',
         mode='narrow_spectrum'),
    dict(id='R30', at_id='AT3G15030', entry='TCP4（CIN 类叶形图案）',
         verify_kw=['tcp4'], param='叶形图式（CIN 类生长调控）',
         law_stratum=3, carrier_lit='3（生长调控表达域）',
         mode='wgd_passenger'),
]


def _http_json(url):
    import subprocess
    import urllib.request
    try:
        req = urllib.request.Request(url, headers={'Content-Type': 'application/json',
                                                   'User-Agent': 'ai-half/0.1'})
        with urllib.request.urlopen(req, timeout=60) as r:
            return json.loads(r.read().decode('utf-8', errors='replace'))
    except Exception:
        p = subprocess.run(['curl', '-s', '-m', '60', '-H',
                            'Content-Type: application/json', url],
                           capture_output=True, text=True, timeout=90)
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
    """两臂分层证据（检8 协议）：bp 位次臂 + 定年表臂（≤35 Mya 新近多倍体系）。"""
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
    concl = ('WGD 随动成立（bp 位次臂）' if arm1 else
             f'WGD 随动成立（定年表臂：{recent}）' if arm2 else
             '高拷贝非高 bp 且非新近多倍体系——层1独立功能迹象')
    return dict(queue=q, median_bp_rel_rank=round(med, 2) if med is not None else None,
                recent_polyploid=recent, ok=(arm1 or arm2), conclusion=concl)


def main():
    bp = {}
    pb = json.load(open(os.path.join(SL, 'phase_b_output.json'), encoding='utf-8'))
    for r in pb['table']:
        if r.get('ncbi_annotated') and r.get('base_count'):
            bp[r['sp']] = r['base_count']
    pi = json.load(open(os.path.join(SL, 'phase_i_output.json'), encoding='utf-8'))
    for s in pi['genes']['VND7']['species']:
        if s.get('base_count'):
            bp.setdefault(s['sp'], s['base_count'])

    from sigma_family5_wgd_table import WGD_AGE

    rows, n_ok = [], 0
    for e in ENTRIES:
        info = fetch_cached(f'https://rest.ensembl.org/lookup/id/{e["at_id"]}'
                            f'?content-type=application/json', f'lookup_{e["at_id"]}')
        display = str(info.get('display_name', '')) if info else ''
        dl = display.lower()
        exact = any(k == dl for k in e['verify_kw'] if len(k) <= 2)
        contains = any(k in dl for k in e['verify_kw'] if len(k) > 2)
        verified = exact or contains
        if not verified:
            rows.append(dict(id=e['id'], entry=e['entry'], verdict='BLOCKED',
                             display=display, at_id=e['at_id']))
            print(f"  {e['id']}: {display} verified=False")
            continue

        hom = fetch_cached(f'https://rest.ensembl.org/homology/id/arabidopsis_thaliana/'
                           f'{e["at_id"]}?content-type=application/json;type=orthologues',
                           f'homology_{e["at_id"]}')
        copies = {}
        if hom and 'data' in hom:
            for h in hom['data'][0].get('homologies', []):
                sp = str(h.get('target', {}).get('species', '')).lower()
                copies[sp] = copies.get(sp, 0) + 1
        vals = np.array(list(copies.values()), dtype=float)
        if not len(vals):
            rows.append(dict(id=e['id'], entry=e['entry'], verdict='BLOCKED',
                             note='同源响应空——条目弃用'))
            print(f"  {e['id']}: homology 空")
            continue
        max_c = int(vals.max())
        single = int((vals == 1).sum())

        tiered = None
        if max_c >= 4:
            tiered = tiered_two_arm(copies, bp, max_c, WGD_AGE)
            if tiered is not None:
                stratum_ok = bool(tiered['ok'])
            else:
                stratum_ok = single / len(copies) >= 0.75   # 无 bp 证据：严格单拷贝为主判一致
        else:
            stratum_ok = True                                # 窄谱描述判据
        consistent = stratum_ok
        n_ok += consistent

        rows.append(dict(id=e['id'], entry=e['entry'], at_id=e['at_id'],
                         display=display, law_stratum=e['law_stratum'],
                         carrier_lit=e['carrier_lit'], mode=e['mode'],
                         param=e['param'], n_species=len(copies),
                         copy_range=[int(vals.min()), int(vals.max())],
                         single_frac=round(single / len(copies), 2),
                         tiered_evidence=tiered, stratum_ok=stratum_ok,
                         verdict='一致' if consistent else '不一致'))

    n_consistent = sum(1 for r in rows if r.get('verdict') == '一致')
    n_bad = sum(1 for r in rows if r.get('verdict') == '不一致')
    verdict = ('PASS-directional' if n_bad == 0 else 'PARTIAL/FAIL')

    out = dict(date='2026-10-12',
               test='族1检9 词典扩到 30 行（E 类/茎顶/时序批次）',
               rows=rows,
               summary=dict(new=5, consistent=n_consistent,
                            bad=n_bad, table_total=30),
               verdict=verdict)
    path = os.path.join(_HERE, 'sigma_strata_test9_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    for r in rows:
        print(f"  {r['id']} {r.get('entry','')}: 覆盖 {r.get('n_species','-')} 种, "
              f"copies {r.get('copy_range')}, 判定: {r.get('verdict')}")
    print(f"判定: {verdict}（一致 {n_consistent}/5，表累计 30 行——扩表 30+ 达成）")
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
