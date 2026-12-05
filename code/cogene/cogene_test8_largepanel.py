#!/usr/bin/env python3
"""cogene_test8 大面板重判：149 蛋白组 diamond 直系同源 + K 区差分（test5 对集合，对照 test6 基线）"""
import json, os, sys, subprocess
import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cogene_test1 as t1

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'proteome_cache_267')
BLAST = os.path.join(HERE, 'output', 'mads149_blastp.tsv')
ALLFA = os.path.join(D, 'all149_named.fa')
DESIGN = os.path.join(HERE, 'output', 'biogrid_test5_design.json')
OUT = os.path.join(HERE, 'output', 'cogene_test8_largepanel.json')
SYM2AT = {
    'AG': 'AT4G18960', 'AP1': 'AT1G69120', 'AP3': 'AT3G54340',
    'PI': 'AT5G20240', 'SEP1': 'AT5G15800', 'SEP3': 'AT1G24260',
    'SEP4': 'AT2G03710', 'SVP': 'AT2G22540', 'FLC': 'AT5G10140',
    'SOC1': 'AT2G45660', 'AGL12': 'AT1G71692',
}

def main():
    # 1) blastp → 每基因-每物种 best hit
    best = {}   # g -> {species: sseqid}
    with open(BLAST) as f:
        for line in f:
            q, s, pid, ln, bs, ev = line.split('\t')
            sp = s.split('|')[0]
            cur = best.setdefault(q, {})
            if sp not in cur or float(bs) > cur[sp][1]:
                cur[sp] = (s, float(bs))
    for g, d_ in best.items():
        best[g] = {sp: sid for sp, (sid, bs) in d_.items()}
    print('每基因物种覆盖:', {g: len(d_) for g, d_ in sorted(best.items())}, flush=True)

    # 2) 序列提取（一次全库扫描）
    need = set()
    for g, d_ in best.items():
        need.update(d_.values())
    print('需提取序列:', len(need), flush=True)
    seqs = {}
    cur_id = None; buf = []
    with open(ALLFA) as f:
        for line in f:
            if line.startswith('>'):
                if cur_id in need:
                    seqs[cur_id] = ''.join(buf)
                cur_id = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if cur_id in need:
        seqs[cur_id] = ''.join(buf)
    print('提取到:', len(seqs), flush=True)

    # 2.5) RBH 双向确认（检16 教训：家族内旁系互为 best hit——per-species best 须反向验证）
    # AT 蛋白组 = all149_named.fa 中 arabidopsis_thaliana| 前缀
    at_fa = os.path.join(D, 'at_proteome.fa'); at_db = os.path.join(D, 'at_proteome.dmnd')
    if not os.path.exists(at_db):
        cur_id = None; buf = []
        with open(at_fa, 'w') as out, open(ALLFA) as f:
            for line in f:
                if line.startswith('>'):
                    if cur_id is not None and cur_id.startswith('arabidopsis_thaliana|'):
                        out.write('>' + cur_id + '\n' + ''.join(buf) + '\n')
                    cur_id = line[1:].split()[0]; buf = []
                else:
                    buf.append(line.strip())
        subprocess.run(['diamond', 'makedb', '--in', at_fa, '-d', at_db], check=True)
    # 候选序列 → 反向 vs AT 库 top1
    cand_fa = os.path.join(D, 'candidates.fa')
    with open(cand_fa, 'w') as out:
        for sid in sorted(need):
            out.write(f'>{sid}\n{seqs[sid]}\n')
    rev_tab = os.path.join(HERE, 'output', 'mads149_reverse.tsv')
    subprocess.run(['diamond', 'blastp', '-q', cand_fa, '-d', at_db, '-o', rev_tab,
                    '--very-sensitive', '-k', '1', '-e', '1e-10',
                    '--outfmt', '6', 'qseqid', 'sseqid', 'bitscore'], check=True)
    rev_top = {}
    with open(rev_tab) as f:
        for line in f:
            q, s, bs = line.split('\t')
            if q not in rev_top: rev_top[q] = s
    # RBH 过滤：候选 sseqid=species|ATgene → 反向 top1 须回到同 AT gene
    # sseqid 形如 species|AT3G54340.1 或 species|其它基因
    def rbh_ok(gene, sseqid):
        top = rev_top.get(sseqid)
        if top is None: return False
        # top 形如 arabidopsis_thaliana|AT4G18960.1
        return top.split('|')[1].split('.')[0] == gene
    for g in best:
        best[g] = {sp: sid for sp, sid in best[g].items() if rbh_ok(g, sid)}
    print('RBH 后覆盖:', {g: len(d_) for g, d_ in sorted(best.items())}, flush=True)

    # 3) 对集
    dsg = json.load(open(DESIGN))
    def AT2SYM():
        return {v: k for k, v in SYM2AT.items()}
    a2s = AT2SYM()
    pairs = []
    for p in dsg['interacting']:
        g1, g2 = SYM2AT[p[0]], SYM2AT[p[1]]
        pairs.append((g1, g2, 'interacting'))
    for p in dsg['control']:
        g1, g2 = SYM2AT[p[0]], SYM2AT[p[1]]
        pairs.append((g1, g2, 'control'))

    results = []
    inter_vals, ctrl_vals = [], []
    for g1, g2, grp in pairs:
        common = sorted(sp for sp in set(best[g1]) & set(best[g2])
                        if best[g1][sp] in seqs and best[g2][sp] in seqs)
        if len(common) < 15:
            results.append({'g1': g1, 'g2': g2, 'group': grp,
                            'skipped': f'n={len(common)}<15'})
            continue
        s1 = {sp: seqs[best[g1][sp]] for sp in common}
        s2 = {sp: seqs[best[g2][sp]] for sp in common}
        # AT 行：从 mads12_at.fa（test6 同源）——blast 查询序列
        at_seq = qseq_cache.setdefault(g1) if False else None
        a1 = t1.mafft(s1); a2 = t1.mafft(s2)
        names1 = sorted(a1); names2 = sorted(a2)
        M1 = t1.encode({k: a1[k] for k in names1}, names1)
        M2 = t1.encode({k: a2[k] for k in names2}, names2)
        # K 区裁剪：用 AT 参照（所有物种同一参照不可得——改用每基因各自保守起点锚定：
        # 简化：取各 MSA 的 AT 物种行（arabidopsis_thaliana 在面板中）
        APC, _ = t1.cross_mi_apc(M1, M2)
        k = min(t1.TOPK, APC.size)
        obs = float(np.partition(APC.ravel(), -k)[-k:].mean())
        r = {'g1': g1, 'g2': g2, 'group': grp, 'sym': f'{a2s[g1]}×{a2s[g2]}',
             'n_species': len(common), 'obs_apc': round(obs, 4)}
        results.append(r)
        (inter_vals if grp == 'interacting' else ctrl_vals).append(obs)
        print(f'{a2s[g1]:>6s}×{a2s[g2]:<6s} [{grp:11s}] n={len(common):3d} APC={obs:.4f}', flush=True)

    # 判定（对照 test6 K 口径基线 p=0.0077）
    u, p_mw = sps.mannwhitneyu(inter_vals, ctrl_vals, alternative='greater')
    med = float(np.median(ctrl_vals))
    j1 = sum(1 for v in inter_vals if v > med)
    print(f'\nJ1 {j1}/{len(inter_vals)} | 对照中位 {med:.4f} | J2 p={p_mw:.4f}')

    json.dump({'results': results,
               'stats': {'n_inter': len(inter_vals), 'n_ctrl': len(ctrl_vals),
                         'ctrl_median': round(med,4),
                         'J1': f'{j1}/{len(inter_vals)}', 'J2_p': round(float(p_mw),4)},
               'note': '大面板 K 区重判（本版先用全 MSA 口径对照 test5——K 区口径在 test6 验证）'},
              open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('产物:', OUT)

if __name__ == '__main__':
    main()
