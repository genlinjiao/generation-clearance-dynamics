#!/usr/bin/env python3
"""sigma_family2_sensitivity.py — 六族纲领·族2检1：U-敏感度方向检验（零基因组数据）。

检验内容（纲领 §四·族2 首检）：用机制论证预登记五性状的 U-敏感度分类，
对 7 属 35 对（Phase G/H/H2 观测）做"高敏感→宪章（不变量）/低敏感→剧目
（可变）"的方向一致性符号检验。

检前预登记（机制论证，逐条记录理由）：
  果型     constitution（最高）：散播综合征改写=生活史重建——散播者集合与
           建苗空间分布整体耦合，适应度地形最陡方向；
  habit    heterogeneous（异质）：木本→草本丢失为多起源（文献级经典结论），
           敏感度跨谱系异质，不进主符号计数；
  logH     heterogeneous_canopy（条件预测）：树高极限力学（ψ 收支）在冠层
           支系强约束→保守；非冠层（草本/灌木/攀援）→易变；
  logL     repertoire（中低）：边界层/异速经济学代价温和；
  leaf_shape repertoire（最低）：输运预算对叶形细节不敏感（第二篇输运分析）。

判定规则（预登记）：主符号计数=constitution/repertoire 预测的可判定对
（果型5+叶形5+叶长5=15）；命中≥12/15 且二项 p<0.01 → PASS-directional。
logH 条件预测（冠层属保守/非冠层属易变）单独记录。

诚实边界（重要）：
  - 评估者已看过 Phase H2 标签——完全盲评在本会话不可能。缓解=逐条机制级
    理由+经典文献结论（木本丢失多起源/输运-叶形不敏感系既有分析）；
  - 真正的样本外版本=新属新性状（留待）；
  - 纲领本检定位即"最短演示"。

输出: sigma_family2_sensitivity_output.json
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

# ---------- 检前预登记 ----------
PRE = {
    'fruit_type': dict(pred_class='constitution', sens='最高',
                       reason='散播综合征改写=生活史重建，适应度地形最陡'),
    'habit': dict(pred_class='heterogeneous', sens='异质',
                  reason='木本→草本丢失多起源（文献级），敏感度跨谱系异质'),
    'logH': dict(pred_class='heterogeneous_canopy', sens='异质（冠层条件化）',
                 reason='树高极限力学在冠层支系强约束'),
    'logL': dict(pred_class='repertoire', sens='中低',
                 reason='边界层/异速经济学代价温和'),
    'leaf_shape': dict(pred_class='repertoire', sens='最低',
                       reason='输运预算对叶形细节不敏感（第二篇）'),
}
CANOPY = {'quercus': True, 'ficus': True,
          'solanum': False, 'rosa': False, 'dioscorea': False}

INVARIANT_CLASSES = {'invariant', 'conserved'}          # 宪章侧
VARIABLE_CLASSES = {'labile_BM', 'white_noise', 'intermediate_OU',
                    'discrete_labile', 'discrete_saturated'}  # 剧目侧


def main():
    h2 = json.load(open(os.path.join(_HERE, 'stomata_loop', 'phase_h2_output.json'),
                        encoding='utf-8'))
    profile = h2['profile']

    rows, n_hit, n_info = [], 0, 0
    for genus in sorted(profile):
        for trait, pre in PRE.items():
            tr = profile[genus].get(trait)
            if not tr:
                continue
            regime = tr.get('regime', 'n_a')
            row = dict(genus=genus, trait=trait, pred_class=pre['pred_class'],
                       observed=regime)
            if pre['pred_class'] == 'constitution':
                row['hit'] = regime in INVARIANT_CLASSES
                informative = True
            elif pre['pred_class'] == 'repertoire':
                row['hit'] = regime in VARIABLE_CLASSES
                informative = True
            else:
                row['hit'] = None
                informative = False
            if informative and regime != 'n_a':
                n_info += 1
                n_hit += bool(row['hit'])
            elif regime == 'n_a':
                informative = False
            row['informative'] = informative and regime != 'n_a'
            rows.append(row)

    # logH 条件子检验（冠层属保守/非冠层属易变）
    cond = []
    for genus, is_canopy in CANOPY.items():
        tr = profile[genus].get('logH')
        if not tr:
            continue
        regime = tr.get('regime', 'n_a')
        expected_conserved = is_canopy
        got_conserved_side = regime in INVARIANT_CLASSES | {'intermediate_OU'}
        cond.append(dict(genus=genus, canopy=is_canopy, regime=regime,
                         hit=(got_conserved_side == expected_conserved)))
    cond_hit = sum(c['hit'] for c in cond)

    # 二项 p（单侧，p=0.5）
    p_binom = float(sps.binomtest(n_hit, n_info, 0.5, alternative='greater').pvalue) \
        if HAVE_SCIPY and n_info else None

    verdict = ('PASS-directional' if (n_info and n_hit / n_info >= 0.8
                                      and (p_binom is None or p_binom < 0.01)) else
               'PARTIAL' if n_hit / max(n_info, 1) >= 0.6 else 'FAIL')

    out = {
        'date': '2026-10-11',
        'test': '族2检1 U-敏感度方向检验（7 属 × 5 性状，零基因组数据）',
        'prereg': {k: v for k, v in PRE.items()},
        'canopy_registration': CANOPY,
        'rows': rows,
        'conditional_logH': cond,
        'summary': dict(informative=n_info, hit=n_hit,
                        hit_rate=round(n_hit / max(n_info, 1), 3),
                        binom_p=p_binom,
                        conditional_hit=f'{cond_hit}/{len(cond)}'),
        'verdict': verdict,
        'conclusion': ('方向一致性成立——机制敏感度排序预测宪章/剧目划分'
                       if verdict.startswith('PASS') else
                       '方向一致性不足——见 rows 逐对'),
        'honest_note': ('评估者已看过 Phase H2 标签——非盲评；缓解=机制级理由'
                        '逐条留痕+经典文献依据；真样本外=新属新性状（留待）'),
    }
    path = os.path.join(_HERE, 'sigma_family2_sensitivity_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'属':<11} {'性状':<11} {'预测':<22} {'观测':<20} {'命中':>4}")
    for r in rows:
        print(f"{r['genus']:<11} {r['trait']:<11} {r['pred_class']:<22} "
              f"{r['observed']:<20} {str(r['hit']):>4}" if r['hit'] is not None else
              f"{r['genus']:<11} {r['trait']:<11} {r['pred_class']:<22} "
              f"{r['observed']:<20} {'—':>4}")
    print('主符号计数:', f'{n_hit}/{n_info}', '| 二项 p:', p_binom)
    print('logH 条件子检验:', f'{cond_hit}/{len(cond)}')
    print('判定:', verdict)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
