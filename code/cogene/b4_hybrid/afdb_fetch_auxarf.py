#!/usr/bin/env python3
"""afdb_fetch_auxarf.py — B4 几何通道: 19 ARF + 29 IAA 的 AlphaFold 模型批量下载。

两跳: AGI → UniProt REST（gene+organism 定位 accession）→ AFDB prediction API（pdbUrl v6）→ 下载。
清单: Piya Table1 权威 AGI（output/cogene_auxarf/full_gene_list.json + piya_agi_mapping.json）。
"""
import json, os, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'output', 'cogene_auxarf', 'af_models')
os.makedirs(OUT, exist_ok=True)
UA = 'Mozilla/5.0 (cogene-b4)'

mapping = json.load(open(os.path.join(HERE, 'output', 'cogene_auxarf',
                                      'piya_agi_mapping.json'), encoding='utf-8'))
full = json.load(open(os.path.join(HERE, 'output', 'cogene_auxarf',
                                   'full_gene_list.json'), encoding='utf-8'))
targets = [(n, mapping[n]) for n in full['ARF'] + full['IAA'] if n in mapping]
print(f'目标基因: {len(targets)}')

def uni_for_agi(agi, gene):
    url = ('https://rest.uniprot.org/uniprotkb/search?query='
           f'(organism_id:3702)+AND+(gene:{agi})'
           '&fields=accession&size=10&format=json')
    req = urllib.request.Request(url, headers={'User-Agent': UA})
    with urllib.request.urlopen(req, timeout=60) as r:
        d = json.load(r)
    res = d.get('results', [])
    if not res:
        return None
    # 优先 Swiss-Prot（reviewed）条目——P/Q 开头稳定 accession
    swiss = [x for x in res if x['primaryAccession'][0] in 'PQ']
    return (swiss or res)[0]['primaryAccession']

def af_pdb_url(acc):
    url = f'https://alphafold.ebi.ac.uk/api/prediction/{acc}'
    req = urllib.request.Request(url, headers={'User-Agent': UA})
    with urllib.request.urlopen(req, timeout=60) as r:
        d = json.load(r)
    return d[0]['pdbUrl'], d[0].get('latestVersion'), d[0].get('globalMetricValue')

done, fail = 0, []
for i, (gene, agi) in enumerate(targets):
    acc_path = os.path.join(OUT, f'{gene}_acc.txt')
    pdb_path = os.path.join(OUT, f'AF-{gene}.pdb')
    if os.path.exists(pdb_path) and os.path.getsize(pdb_path) > 50000:
        done += 1
        continue
    try:
        acc = None
        if os.path.exists(acc_path):
            acc = open(acc_path).read().strip()
        if not acc:
            acc = uni_for_agi(agi, gene)
            if not acc:
                print(f'[{i+1}/{len(targets)}] {gene} {agi}: UniProt 无命中', flush=True)
                fail.append(gene); continue
            open(acc_path, 'w').write(acc)
        time.sleep(1)
        pdb_url, ver, plddt = af_pdb_url(acc)
        time.sleep(1)
        req = urllib.request.Request(pdb_url, headers={'User-Agent': UA})
        with urllib.request.urlopen(req, timeout=120) as r:
            data = r.read()
        open(pdb_path, 'wb').write(data)
        done += 1
        print(f'[{i+1}/{len(targets)}] {gene} {agi} {acc} v{ver} pLDDT均值={plddt:.1f} {len(data)}B', flush=True)
        time.sleep(1)
    except Exception as e:
        print(f'[{i+1}/{len(targets)}] {gene} FAIL: {e}', flush=True)
        fail.append((gene, str(e)[:80]))
        time.sleep(5)
print(f'FETCH DONE: {done}/{len(targets)} 成功 | 失败: {fail or "无"}', flush=True)
