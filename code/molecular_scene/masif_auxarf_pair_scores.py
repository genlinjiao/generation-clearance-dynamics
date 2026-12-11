#!/usr/bin/env python3
"""masif_auxarf_pair_scores.py — b6 per-pair 分数落盘 + C5 同子集通道对比 bootstrap。

背景：masif_auxarf_test.py 计算 rows1（96 对 SFLC per-pair Gp 分数）但只落盘汇总统计。
本脚本复用其 window_patches/常量（不重跑 main），重算 per-pair 分数并落盘，然后
与 matrix96 ipTM per-pair 分数合并，做 non-hub 60 对同子集两通道 |ρ| 差值的
paired bootstrap CI（notes r2 评审 C5 处置）。

复现性验证：重算后 non-hub 60 对 Gp_mean ρ 须复现 ≈ -0.4355 (p≈5.1e-4)。
"""
import json, os, sys
import numpy as np
from scipy import stats as sps

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
# masif_auxarf_test 的模块级常量与函数可安全导入（main 有 __main__ 守卫）
from masif_auxarf_test import window_patches, ALL_GENES, NONHUB, AFD

IPTM_JSON = '/Users/jiaogenlin/Projects/ai-half/docs/audit_protocol_paper/opensource_repo/reliability/matrix96_iptm.json'
OUT = os.path.join(HERE, 'output', 'masif_auxarf_pair_scores.json')
N_BOOT = 10000
SEED = 20261211


def main():
    # ── 1. 重算 48 蛋白补丁（与 masif_auxarf_test.main 同流程）──
    patches = {}
    for g in ALL_GENES:
        p = os.path.join(AFD, f'AF-{g}.pdb')
        if not os.path.exists(p):
            continue
        try:
            r = window_patches(p)
            if r is not None:
                patches[g] = r
        except Exception as e:
            print(f'{g} 提取失败: {e}', flush=True)
    print(f'补丁提取覆盖: {len(patches)}/{len(ALL_GENES)}', flush=True)

    allv = np.vstack(list(patches.values()))
    mu, sd = allv.mean(0), allv.std(0) + 1e-9
    zp = {g: (P - mu) / sd for g, P in patches.items()}

    def gp_scores(ga, gb):
        A, B = zp[ga], zp[gb]
        d = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)
        return (float(d.min()), float(d.mean()),
                float(np.sort(d.ravel())[:3].mean()))

    # ── 2. SFLC 96 对 per-pair 分数 ──
    CB = '/Users/jiaogenlin/Projects/ai-half/scene_mathematics/extended/computational_botany'
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        'b3b', os.path.join(CB, 'b3b_sflc_test.py'))
    b3b = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(b3b)
    sflc = b3b.parse_s1()

    rows = []
    for (arf, iaa), lab in sflc.items():
        if arf in patches and iaa in patches:
            mn, mean, t3 = gp_scores(arf, iaa)
            rows.append(dict(arf=arf, iaa=iaa, sflc=lab, Gp_min=mn,
                             Gp_mean=mean, Gp_top3=t3,
                             nonhub=(arf in NONHUB)))

    # ── 3. 复现性验证 ──
    nh = [r for r in rows if r['nonhub']]
    rho_check, p_check = sps.spearmanr([r['Gp_mean'] for r in nh],
                                       [r['sflc'] for r in nh])
    print(f'复现验证 non-hub Gp_mean: rho={rho_check:+.4f} p={p_check:.4g} '
          f'(期望 ≈ -0.4355 / 5.1e-4)', flush=True)
    repro_ok = abs(rho_check - (-0.4355)) < 0.01
    if not repro_ok:
        print('⚠ 复现偏差 >0.01——继续但标记 repro_ok=false', flush=True)

    # ── 4. 合并 ipTM per-pair（matrix96_iptm.json 形态：{'ARF10__IAA1': float}）──
    iptm_raw = json.load(open(IPTM_JSON))
    iptm = {}
    for k, v in iptm_raw.items():
        arf, iaa = k.split('__')
        if isinstance(v, (int, float)):
            iptm[(arf, iaa)] = float(v)
    print(f'ipTM per-pair 载入: {len(iptm)}', flush=True)

    # ── 5. 同子集 paired bootstrap：|ρ_desc| vs |ρ_iptm| ──
    sub = [r for r in nh if (r['arf'], r['iaa']) in iptm]
    lab = np.array([r['sflc'] for r in sub])
    desc = np.array([r['Gp_mean'] for r in sub])
    ipt = np.array([iptm[(r['arf'], r['iaa'])] for r in sub])
    n = len(sub)
    rd, pd_ = sps.spearmanr(desc, lab)
    ri, pi = sps.spearmanr(ipt, lab)
    print(f'同子集 n={n}: desc rho={rd:+.4f} (p={pd_:.4g}) | '
          f'iptm rho={ri:+.4f} (p={pi:.4g})', flush=True)

    rng = np.random.default_rng(SEED)
    diffs = np.empty(N_BOOT)
    for b in range(N_BOOT):
        idx = rng.integers(0, n, n)
        l, d_, i_ = lab[idx], desc[idx], ipt[idx]
        if np.std(d_) == 0 or np.std(i_) == 0 or np.std(l) == 0:
            diffs[b] = np.nan
            continue
        diffs[b] = abs(sps.spearmanr(d_, l)[0]) - abs(sps.spearmanr(i_, l)[0])
    diffs = diffs[~np.isnan(diffs)]
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    p_le0 = float((diffs <= 0).mean())  # 单侧：差值≤0 的比例
    obs_diff = abs(rd) - abs(ri)
    print(f'|rho| 差值={obs_diff:+.4f}  95% CI [{lo:+.4f}, {hi:+.4f}]  '
          f'P(diff<=0)={p_le0:.4f}', flush=True)

    out = dict(
        purpose='b6 per-pair 分数落盘 + C5 同子集通道对比 bootstrap',
        n_patches_proteins=len(patches), n_pairs_sflc=len(rows), n_nonhub=len(nh),
        repro_check=dict(rho=round(float(rho_check), 4), p=round(float(p_check), 6),
                         expected_rho=-0.4355, repro_ok=bool(repro_ok)),
        same_subset=dict(n=n, desc_rho=round(float(rd), 4), desc_p=round(float(pd_), 6),
                         iptm_rho=round(float(ri), 4), iptm_p=round(float(pi), 6),
                         abs_diff=round(float(obs_diff), 4),
                         boot_ci=[round(float(lo), 4), round(float(hi), 4)],
                         boot_p_le0=round(p_le0, 4), n_boot=N_BOOT, seed=SEED,
                         note=('差值=|rho_desc|-|rho_iptm|；CI 不含 0 表示描述子通道'
                               '预测强度显著高于 ipTM 通道（同子集 paired bootstrap）')),
        rows=rows,
    )
    json.dump(out, open(OUT, 'w'), ensure_ascii=False, indent=1)
    print('OK', OUT, flush=True)


if __name__ == '__main__':
    main()
