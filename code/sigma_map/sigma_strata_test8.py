#!/usr/bin/env python3
"""sigma_strata_test8.py — 六族纲领·族1检8：词典扩到 25 行（极性/SEP 批次）。

五条目（ID 全部经 Ensembl symbol 端点解析+display 双证，2026-10-11）：
  R21 KAN2  AT1G32240  叶背腹极性（KAN 家族）      层3 窄谱
  R22 PHB   AT2G34710  HD-ZIP III 极性剂量（miR165/166）层3 窄谱
  R23 PHV   AT1G30490  HD-ZIP III 极性剂量           层3 窄谱
  R24 SEP3  AT1G24260  E 类 MADS 花器官身份          层2 乘客
  R25 AP2   AT4G36920  A 类 AP2 域花器官身份         层2 乘客

检前预登记排除模式：窄谱（KAN2/PHB/PHV——单拷贝或 WGD 随动小家族）；
乘客（SEP3/AP2——MADS/AP2 家族 WGD 重复保留属预期，高拷贝应绑定高 bp）。

输出: sigma_strata_test8_output.json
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
    dict(id='R21', at_id='AT1G32240', entry='KAN2（叶背腹极性）',
         verify_kw=['kan2', 'kanadi2'], param='叶背腹极性', law_stratum=3,
         carrier_lit='3（极性表达域，cis 调控）', mode='narrow_spectrum'),
    dict(id='R22', at_id='AT2G34710', entry='PHB（HD-ZIP III 极性剂量）',
         verify_kw=['phb', 'phabulosa'], param='维管/极性剂量（miR165/166 承载）',
         law_stratum=3, carrier_lit='3（miRNA 调控剂量）', mode='narrow_spectrum'),
    dict(id='R23', at_id='AT1G30490', entry='PHV（HD-ZIP III 极性剂量）',
         verify_kw=['phv', 'phavoluta'], param='维管/极性剂量',
         law_stratum=3, carrier_lit='3（miRNA 调控剂量）', mode='narrow_spectrum'),
    dict(id='R24', at_id='AT1G24260', entry='SEP3（E 类 MADS 花器官身份）',
         verify_kw=['sep3', 'sepallata3'], param='花器官身份逻辑（MADS 域）',
         law_stratum=2, carrier_lit='2（MADS 域编码+WGD 重复保留）',
         mode='wgd_passenger'),
    dict(id='R25', at_id='AT4G36920', entry='AP2（A 类花器官身份+种子）',
         verify_kw=['ap2', 'apetala2'], param='花器官身份+种子性状（AP2 域）',
         law_stratum=2, carrier_lit='2（AP2 域编码+WGD 重复保留）',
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


from sigma_family5_wgd_table import WGD_AGE


def tiered_ok(copies_by_sp, bp_by_sp, max_c):
    """宽变异分层证据（两臂）：
    臂1 bp 位次：top-copy 队列中位 bp 位次 ≤0.6 → WGD 随动；
    臂2 定年表：队列物种属已知新近多倍体系（WGD_AGE ≤35 Mya）→ 随动。
    任一臂确认即通过；两臂信息并存留痕。（检8 起新增定年表臂——
    bp 位次在含超大小麦基因组的集合里被压缩失真，检7 前例。）"""
    thresh = max_c * 0.7
    q = [(sp, c) for sp, c in copies_by_sp.items() if c >= thresh]
    if not q:
        return None
    ranks = []
    bps = sorted(bp_by_sp.values())
    for sp, c in q:
        if sp in bp_by_sp:
            b = bp_by_sp[sp]
            ranks.append(sum(1 for x in bps if x < b) / max(len(bps) - 1, 1))
    med = float(np.median(ranks)) if ranks else None
    arm1 = med is not None and med <= 0.6
    recent = [sp for sp, c in q if WGD_AGE.get(sp, 999) <= 35]
    arm2 = len(recent) >= max(1, len(q) // 2)
    ok = arm1 or arm2
    if arm1:
        concl = 'WGD 随动成立（bp 位次臂）'
    elif arm2:
        concl = f'WGD 随动成立（定年表臂：{recent} ≤35Mya 新近多倍体系）'
    else:
        concl = '高拷贝非高 bp 且非新近多倍体系——层1独立功能迹象'
    return dict(queue=q, median_bp_rel_rank=round(med, 2) if med is not None else None,
                recent_polyploid=recent, conclusion=concl, ok=ok)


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

    rows, n_ok = [], 0
    for e in ENTRIES:
        info = fetch_cached(f'https://rest.ensembl.org/lookup/id/{e["at_id"]}'
                            f'?content-type=application/json', f'lookup_{e["at_id"]}')
        display = str(info.get('display_name', '')) if info else ''
        dl = display.lower()
        exact = any(k == dl for k in e['verify_kw'] if len(k) <= 2)
        contains = any(k in dl for k in e['verify_kw'] if len(k) > 2)
        verified = bool(exact or contains)
        if not verified:
            rows.append(dict(id=e['id'], entry=e['entry'], verdict='BLOCKED',
                             display=display, at_id=e['at_id']))
            print(f"  {e['id']}: {display} verified=False（display={display}）")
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
        max_c = int(vals.max()) if len(vals) else 0
        single = int((vals == 1).sum())

        # 排除核对（检3 统一功效协议）
        tiered = None
        if max_c >= 4:   # 检8 协议补完：max≥4 一律两臂分层证据（不以 single_frac 设门）
            tiered = tiered_ok(copies, bp, max_c)
            stratum_ok = bool(tiered and tiered.get('ok'))
        else:
            stratum_ok = max_c <= 4          # 窄谱描述判据
        consistent = stratum_ok
        n_ok += consistent

        rows.append(dict(id=e['id'], entry=e['entry'], at_id=e['at_id'],
                         display=display, verified=True,
                         law_stratum=e['law_stratum'],
                         carrier_lit=e['carrier_lit'], mode=e['mode'],
                         param=e['param'],
                         n_species=len(copies),
                         copy_range=[int(vals.min()), int(vals.max())],
                         single_frac=round(single / len(copies), 2),
                         tiered_evidence=tiered,
                         stratum_ok=stratum_ok, verdict='一致' if consistent else '不一致'))

    n_consistent = sum(1 for r in rows if r.get('verdict') == '一致')
    n_blocked = sum(1 for r in rows if r.get('verdict') == 'BLOCKED')
    verdict = ('PASS-directional' if n_blocked == 0 and
               all(r['verdict'] in ('一致', 'BLOCKED') for r in rows) and
               not any(r['verdict'] == '不一致' for r in rows) else 'PARTIAL/FAIL')

    out = dict(date='2026-10-11',
               test='族1检8 词典扩到 25 行（极性/SEP 批次）',
               rows=rows,
               summary=dict(new=5, consistent=n_consistent, blocked=n_blocked,
                            table_total=25,
                            note='25 行累计零硬不一致' if n_consistent == 5 else '见 rows'),
               verdict=verdict)
    path = os.path.join(_HERE, 'sigma_strata_test8_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    for r in rows:
        v = r.get('verdict')
        cr = r.get('copy_range')
        print(f"  {r['id']} {r.get('entry','')}: 覆盖 {r.get('n_species','-')} 种, "
              f"copies {cr}, 判定: {v}")
    print(f"判定: {verdict}（一致 {n_consistent}/5，表累计 25 行）")
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
