#!/usr/bin/env python3
"""sigma_strata_test10.py — 六族纲领·族1检10：TCP4 谱系级策展。

裁决问题（族1检9 遗留）：TCP4 的 64 种拷贝谱中，非多倍体系（lupinus/
physcomitrium 等）的 2-6 拷贝是功能承载（层1）还是家族史噪声？

通道：Compara 基因树（/genetree/member/symbol/，§九 二期同款缓存）——
树含古重复旁系与 D 节点 taxonomy_level，可判拷贝的系统发育层级。

检前预登记（先于树数据）：
  napus 判据：napus 5 拷贝若聚在 napus/Brassiceae 特有枝内（单系簇）
    → 异源多倍体保留=WGD 随动 → TCP4 判读修正为一致（窄读：仅 napus 型）；
  physcomitrium 判据：苔类深部旁系=家族史噪声（不计功能承载）；
  总判定：全部高拷贝物种均可用「新近多倍体保留 / 深部旁系噪声」解释
    → TCP4 硬不一致撤回（修正为一致-窄读）；
    存在无法解释的高拷贝物种（深层共直系多拷贝）→ 不一致成立（层1承载）。

输出: sigma_strata_test10_output.json
"""
import json
import os
import subprocess

_HERE = os.path.dirname(os.path.abspath(__file__))
SL = os.path.join(_HERE, 'stomata_loop')
_CACHE = os.path.join(SL, 'data', 'cache_genetree')
TREE = os.path.join(_CACHE, 'TCP4.json')


def fetch_tree():
    if os.path.exists(TREE):
        return json.load(open(TREE, encoding='utf-8'))
    url = ('https://rest.ensembl.org/genetree/member/symbol/'
           'arabidopsis_thaliana/TCP4?content-type=application/json')
    p = subprocess.run(['curl', '-s', '-m', '120', '-H',
                        'Content-Type: application/json', url],
                       capture_output=True, text=True, timeout=150)
    d = json.loads(p.stdout) if p.stdout.strip() else None
    if d:
        json.dump(d, open(TREE, 'w', encoding='utf-8'), ensure_ascii=False)
    return d


def walk(node, path_levels, out):
    """递归采集：叶（物种/基因）、D 节点（层级+子树物种）。"""
    tax = (node.get('taxonomy') or {}).get('scientific_name', 'UNK')
    ev = (node.get('events') or {}).get('type', '')
    children = node.get('children') or []
    if not children:                                    # 叶
        sp = (node.get('taxonomy') or {}).get('scientific_name', 'UNK')
        prot = (node.get('protein') or {}).get('id', 'UNK')
        out['leaves'].append(dict(sp=sp, prot=prot, path=list(path_levels)))
        return
    if ev == 'duplication':
        sps = []
        collect_species(node, sps)
        out['dnodes'].append(dict(level=tax,
                                  dubious=bool(node.get('dubious')),
                                  n_species=len(set(sps)),
                                  sps=sorted(set(sps))[:12]))
    path_levels.append(tax)
    for c in children:
        walk(c, path_levels, out)
    path_levels.pop()


def collect_species(node, sps):
    ch = node.get('children') or []
    if not ch:
        sp = (node.get('species') or {}).get('name', 'UNK')
        sps.append(sp)
        return
    for c in ch:
        collect_species(c, sps)


def species_path_levels(out, sp, limit=12):
    """该物种全部叶的 path（层级链）。"""
    res = []
    for lf in out['leaves']:
        if lf['sp'] == sp:
            res.append(lf['path'][-limit:])
    return res


def norm(sp):
    return sp.lower().replace(' ', '_')


def main():
    tree = fetch_tree()
    if not tree:
        print('genetree 拉取失败——BLOCKED')
        return 1
    root = tree.get('tree', tree)
    out = dict(leaves=[], dnodes=[])
    walk(root, [], out)
    for l in out['leaves']:
        l['sp_n'] = norm(l['sp'])
    leaves = out['leaves']
    sps_all = sorted({l['sp_n'] for l in leaves})
    print(f"基因树叶: {len(leaves)} | 物种: {len(sps_all)}")
    print(f"D 节点: {len(out['dnodes'])}")

    # 物种拷贝数（叶数）
    from collections import Counter
    cnt = Counter(l['sp_n'] for l in leaves)

    # 检9 的六高拷贝物种
    hi = ['brassica_napus', 'brassica_juncea', 'brassica_oleracea',
          'camelina_sativa', 'lupinus_angustifolius',
          'physcomitrium_patens']
    print('== 高拷贝物种：树叶数+层级链 ==')
    for sp in hi:
        paths = species_path_levels(out, sp)
        print(f"  {sp}: {cnt.get(sp, 0)} 叶")
        for p in paths[:3]:
            print('    ', '>'.join(p[-5:]))

    # D 节点层级分布
    lvl_tally = {}
    for dn in out['dnodes']:
        lvl_tally[dn['level']] = lvl_tally.get(dn['level'], 0) + 1
    print('D 节点层级分布:', lvl_tally)

    out2 = dict(leaves_n=len(leaves), species_n=len(sps_all),
                dnodes=out['dnodes'], species_counts=dict(cnt))
    json.dump(out2, open(os.path.join(_HERE, 'sigma_strata_test10_tree.json'),
                         'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
