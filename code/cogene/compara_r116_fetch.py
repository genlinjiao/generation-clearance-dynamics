#!/usr/bin/env python3
"""Compara r116 逐基因 homology 查询（12 MADS，同口径版本升级）——响应与 r60 缓存同结构"""
import json, os, sys, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'stomata_loop', 'data', 'cache_homology_r116')
os.makedirs(OUT, exist_ok=True)
MADS = ['AT1G24260','AT1G69120','AT2G03710','AT2G22540','AT2G45660','AT3G54340',
        'AT4G18960','AT5G10140','AT5G15800','AT5G20240','AT5G53210','AT1G71692']
# r60 缓存里有的 12 MADS（test5 对集用）；AGL16 不在内
BASE = 'https://rest.ensembl.org'
HDRS = {'Content-Type': 'application/json', 'User-Agent': 'cogene-r116'}

def fetch(gene):
    url = f'{BASE}/homology/id/arabidopsis_thaliana/{gene}?content-type=2;align_seq=1;species=plants'
    req = urllib.request.Request(url, headers=HDRS)
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.load(r)

for g in MADS:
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
    time.sleep(2)
print('FETCH DONE')
