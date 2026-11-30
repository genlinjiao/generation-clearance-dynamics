#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sigma_family6_test11.py — 族6检11：多维 D 统一面板 v3（CAM 并入 + 章级锚点判别力检验 + 缺章申报）。

检9 多维 D 原型 + 检10 CAM 本体入面板的共同遗留：完整 v3 待锚点扩展。
检11 纯本地重分析零新查询：CAM 四基因并入检9 面板，密象限参考线
沿用检9 burden=1 组中位（dom_ratio 1.421 / cv_in 0.172），对可映射
密档章锚点基因组做判别力检验（J3），TCP 大家族作反向对照（J5），
并申报 burden=1 十六章锚点家族覆盖缺口（检12 补拉清单）。
"""
import json
import os

import numpy as np
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, 'sigma_family6_test11_output.json')
FREEZE = os.path.join(_HERE, 'sigma_family6_test11_freeze.json')

# 密象限参考线（检9 burden=1 组中位，跨检可比不重算）
REF_DOM = 1.421
REF_CV = 0.172

# 密档章锚点映射（冻结 J3；基因名 → 检9 面板名 / 检10 CAM 名）
CHAPTER_ANCHORS = {
    '气孔发育密度（级联名册）': {
        'lit': '密', 'genes': ['SPCH']},
    'CAM 储存经济学（代谢开关）': {
        'lit': '密', 'genes': ['PPDK', 'CA1', 'NADP-ME2']},
    '图案形成-叶序': {
        'lit': '密', 'genes': ['LFY', 'BP']},
    '叶片平展+叶缘失稳（HD-ZIP III×KAN 边界）': {
        'lit': '密', 'genes': ['PHB', 'PHV', 'REV', 'KAN1']},
}

# burden=1 十六章缺章申报（检12 补拉清单）
BURDEN1_CHAPTERS = [
    ('图案形成-叶序', 'KNOX(STM/BP/KNAT)+LFY', ['LFY', 'BP'], 'KNOX 其余成员需补拉'),
    ('薄板力学-叶片平展', 'HD-ZIP III+KANADI+YABBY+WOX', ['PHB', 'PHV', 'REV', 'KAN1'], 'YABBY/WOX 需补拉'),
    ('叶缘失稳（最快模式选择）', 'HD-ZIP III+KANADI', ['PHB', 'PHV', 'REV', 'KAN1'], '已覆盖（与叶片平展同组）'),
    ('图案形成-花对称（两侧化）', 'CYC/DIV/RAD/DRIF', ['TCP1'], 'DIV/RAD/DRIF 需补拉；TCP1=CYC 类弱锚'),
    ('种子休眠（bet-hedging）', 'ABA 合成/信号（NCED/PYL/SnRK2）', [], 'ABA 通路家族需补拉'),
    ('后熟动力学（ABA 衰减单调）', 'ABA 代谢（CYP707A 等）', [], 'ABA 代谢家族需补拉'),
    ('花粉外壁图案（Turing 模式选择）', 'EXS/Acyl-CoA 合成等孢子体壁基因', [], '花粉壁家族需补拉'),
    ('球面拓扑缺陷（Hairy ball）', '物理拓扑自执行，无专属家族', None, None),
    ('气孔发育密度（级联名册）', 'SPCH/MUTE/FAMA 级联+EPF/TMM', ['SPCH'], 'MUTE/FAMA/EPF/TMM 需补拉'),
    ('果实风味博弈（糖酸比最适）', '糖酸转运/代谢（SUT/TST/ALMT）', [], '糖酸代谢家族需补拉'),
    ('花粉各向异性窗口（viability 窗口）', '减数分裂/花粉管（DAZ 类植物同源不明）', [], '锚点家族文献级不确定'),
    ('CAM 储存经济学（代谢开关）', 'PPC1/PPDK/CA1/NADP-ME2', ['PPC1', 'PPDK', 'CA1', 'NADP-ME2'], '已覆盖（检10 入面板）'),
    ('菌根市场（合作均衡）', '菌根信号（STR/DLDS/MYC）', [], '菌根共生产物域外（检8 判定），锚点可不补'),
    ('根系向重力性（锚固-探索）', 'LAZY/ARF/auxin', ['ARF5', 'ARF6', 'ARF8'], 'LAZY 需补拉；ARF 弱锚'),
    ('根系生态位（种间水分分层）', '无明确专属家族', None, None),
    ('根系觅食（塑料性收益）', '无明确专属家族', None, None),
    ('菌丝网络信号（波传播）', '无明确专属家族', None, None),
]


def main():
    frozen = json.load(open(FREEZE, encoding='utf-8'))
    d9 = json.load(open(os.path.join(_HERE, 'sigma_family6_test9_output.json'),
                        encoding='utf-8'))
    d10 = json.load(open(os.path.join(_HERE, 'sigma_family6_test10_output.json'),
                         encoding='utf-8'))

    # ---- J1 统一面板 ----
    panel = {}
    for at, v in d9['merged'].items():
        panel[at] = dict(name=v['name'], fam=v['fam'],
                         tandem_frac=v.get('tandem_frac'),
                         dom_ratio=v.get('dom_ratio'), cv_in=v.get('cv_in'),
                         src='test9')
    cam_map = {r['at']: name for name, r in d10['rows'].items()}
    overlap = set(cam_map) & set(panel)  # AT 级重叠检查
    cam_added = 0
    for at, name in cam_map.items():
        r = d10['rows'][name]
        if r.get('status') != 'ok' or at in panel:
            continue
        cam_added += 1
        panel[at] = dict(name=name, fam='CAM',
                         tandem_frac=r.get('tandem_frac'),
                         dom_ratio=r.get('dom_ratio'), cv_in=r.get('cv_in'),
                         src='test10')
    with_dim = [v for v in panel.values()
                if v['tandem_frac'] is not None
                and (v['dom_ratio'] is not None or v['cv_in'] is not None)]
    j1 = len(overlap) == 0 and len(with_dim) >= 30
    print(f'J1: 合并 n={len(panel)} (检9 {len(d9["merged"])} + 检10 {cam_added}), '
          f'AT 重叠={len(overlap)}, 齐备={len(with_dim)} -> hit={j1}')

    # ---- J2 正交性 ----
    keys_dr = [(v['tandem_frac'], v['dom_ratio']) for v in panel.values()
               if v['dom_ratio'] is not None and v['tandem_frac'] is not None]
    keys_cv = [(v['tandem_frac'], v['cv_in']) for v in panel.values()
               if v['cv_in'] is not None and v['tandem_frac'] is not None]
    rho1 = sps.spearmanr([a for a, b in keys_dr], [b for a, b in keys_dr]).statistic
    rho2 = sps.spearmanr([a for a, b in keys_cv], [b for a, b in keys_cv]).statistic
    j2 = abs(rho1) < 0.5 and abs(rho2) < 0.5
    print(f'J2: ρ(tandem,dom)={rho1:.3f} ρ(tandem,cv)={rho2:.3f} -> hit={j2}')

    # ---- J3 密档章锚点判别 ----
    chapter_results = {}
    for chap, spec in CHAPTER_ANCHORS.items():
        vals = []
        for g in spec['genes']:
            row = next((v for v in panel.values() if v['name'] == g), None)
            if row and row['dom_ratio'] is not None:
                vals.append(row['dom_ratio'])
        med = float(np.median(vals)) if vals else None
        chapter_results[chap] = dict(genes=spec['genes'], n=len(vals),
                                     dom_median=med,
                                     dense_direction=(med is not None and med < REF_DOM),
                                     missing=[g for g in spec['genes']
                                              if not any(v['name'] == g and
                                                         v['dom_ratio'] is not None
                                                         for v in panel.values())])
    j3 = sum(1 for r in chapter_results.values() if r['dense_direction']) >= 3
    print('J3 密档章锚点判别（参考线 dom_ratio=%.3f）:' % REF_DOM)
    for ch, r in chapter_results.items():
        print(f'   {ch[:28]:<30} genes={r["genes"]} med={r["dom_median"]} '
              f'密方向={r["dense_direction"]}')
    j3_report = f'{sum(1 for r in chapter_results.values() if r["dense_direction"])}/4 章锚点 dom_ratio 中位低于参考线'
    print(f'   -> {j3_report} hit={j3}')

    # ---- J4 CAM 密象限复核 ----
    cam_quad = {}
    for name in ('PPDK', 'CA1', 'NADP-ME2'):
        row = next((v for v in panel.values() if v['name'] == name), None)
        if row and row['dom_ratio'] is not None and row['cv_in'] is not None:
            cam_quad[name] = (row['dom_ratio'] < REF_DOM
                              and row['cv_in'] < REF_CV)
    j4 = sum(cam_quad.values()) >= 2
    print(f'J4: CAM 密象限 {sum(cam_quad.values())}/{len(cam_quad)} {cam_quad} -> hit={j4}')

    # ---- J5 TCP 反向对照 ----
    tcp_rows = [v for v in panel.values()
                if v['name'].startswith('TCP') and v['dom_ratio'] is not None
                and v['cv_in'] is not None]
    tcp_dense = [(v['name'], v['dom_ratio'], v['cv_in'])
                 for v in tcp_rows
                 if v['dom_ratio'] < REF_DOM and v['cv_in'] < REF_CV]
    tcp_med_dr = float(np.median([v['dom_ratio'] for v in tcp_rows]))
    j5 = len(tcp_dense) <= 1
    print(f'J5: TCP n={len(tcp_rows)} dom 中位={tcp_med_dr:.3f} '
          f'密象限={tcp_dense} -> hit={j5}')

    # ---- 缺章申报 ----
    panel_names = {v['name'] for v in panel.values()}
    gap_rows = []
    for chap, fams, have, note in BURDEN1_CHAPTERS:
        status = ('已在面板' if have and all(g in panel_names for g in have)
                  else '部分覆盖' if have else ('无专属家族' if have is None else '需补拉'))
        gap_rows.append(dict(chapter=chap, anchor_families=fams,
                             in_panel=have, status=status, note=note))

    # ---- verdict ----
    hits = dict(J1=bool(j1), J2=bool(j2), J3=bool(j3), J4=bool(j4), J5=bool(j5))
    n_hit = sum(hits.values())
    if n_hit >= 4:
        verdict = f'PASS-unified-v3 ({n_hit}/5)'
    elif n_hit == 3:
        verdict = f'PARTIAL ({n_hit}/5)'
    else:
        verdict = f'FAIL ({n_hit}/5)'

    out = dict(date='2026-11-30',
               test='族6检11 多维 D 统一面板 v3：CAM 并入 + 章级锚点判别力检验 + 缺章申报',
               reference_line=dict(dom_ratio=REF_DOM, cv_in=REF_CV,
                                   src='sigma_family6_test9 burden=1 组中位'),
               panel=dict(n=len(panel), n_with_dim=len(with_dim),
                          overlap_at=len(overlap), cam_added=cam_added,
                          genes={v['name']: dict(fam=v['fam'],
                                                 tandem=v['tandem_frac'],
                                                 dom=v['dom_ratio'],
                                                 cv=v['cv_in'],
                                                 src=v['src'])
                                 for v in panel.values()}),
               chapter_discrimination=chapter_results,
               cam_quadrant=cam_quad,
               tcp_control=dict(n=len(tcp_rows), dom_median=tcp_med_dr,
                                dense_quadrant=tcp_dense),
               burden1_gap_declaration=gap_rows,
               judged=dict(
                   J1_unified_panel=dict(
                       pred=frozen['pre_registered']['J1_unified_panel']['prediction'],
                       observed=f'{len(panel)} 基因合并, AT 重叠 {len(overlap)}, '
                                f'{len(with_dim)} 齐备', hit=bool(j1)),
                   J2_orthogonality=dict(
                       pred=frozen['pre_registered']['J2_orthogonality']['prediction'],
                       observed=dict(rho_tandem_dom=round(float(rho1), 3),
                                     rho_tandem_cv=round(float(rho2), 3)),
                       hit=bool(j2)),
                   J3_dense_anchor=dict(
                       pred=frozen['pre_registered']['J3_dense_anchor_discrimination']['prediction'],
                       observed=j3_report, hit=bool(j3)),
                   J4_cam_closure=dict(
                       pred=frozen['pre_registered']['J4_cam_closure']['prediction'],
                       observed=f'{sum(cam_quad.values())}/{len(cam_quad)} 落密象限',
                       hit=bool(j4)),
                   J5_tcp_control=dict(
                       pred=frozen['pre_registered']['J5_negative_control']['prediction'],
                       observed=f'TCP {len(tcp_rows)} 基因密象限 {len(tcp_dense)} 个 '
                                f'(dom 中位 {tcp_med_dr:.3f})', hit=bool(j5))),
               verdict=verdict, n_hit=n_hit)
    json.dump(out, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(f'\n判定: {verdict}')
    print(f'输出: {OUT}')


if __name__ == '__main__':
    main()
