#!/usr/bin/env python3
"""Compara r116 逐基因 homology 查询（B3: Aux/IAA-ARF 6 基因）——响应与 r60 缓存同结构"""
import json, os, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology_r116')
os.makedirs(OUT, exist_ok=True)
GENES = ['AT1G59750', 'AT2G46530', 'AT1G34310', 'AT2G22670', 'AT4G28640', 'AT3G15540']
BASE = 'https://rest.ensembl.org'
HDRS = {'Content-Type': 'application/json', 'User-Agent': 'cogene-r116-auxarf'}

def fetch(gene):
    url = f'{BASE}/homology/id/arabidopsis_thaliana/{gene}?content-type=2;align_seq=1;species=plants'
    req = urllib.request.Request(url, headers=HDRS)
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.load(r)

for g in GENES:
    fp = os.path.join(OUT, f'homology_{g}.json')
    if os.path.exists(fp) and os.path.getsize(fp) > 10000:
        print(f'{g}: cached', flush=True); continue
    for attempt in range(3):
        try:
            d = fetch(g)
            nhom = sum(len(grp.get('homologies', [])) for grp in d.get('data', []))
            json.dump(d, open(fp, 'w'))
            print(f'{g}: {nhom} homologies saved', flush=True)
            break
        except Exception as e:
            print(f'{g} attempt {attempt+1} fail: {e}', flush=True)
            time.sleep(10)
    time.sleep(3)
print('FETCH DONE')
