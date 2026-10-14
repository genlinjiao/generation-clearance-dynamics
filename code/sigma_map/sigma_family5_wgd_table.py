#!/usr/bin/env python3
"""sigma_family5_wgd_table.py — 六族纲领·族5检2：WGD 定年表 + 拷贝衰减时间曲线。

检验内容：给 28 个有基因组物种建立"最近谱系 WGD 年龄"文献级定年表（文献级，
投稿前核验），与 phase_i 的 VND7/SPCH 拷贝数谱合并——迁移-固结律的时间曲线
第一版：**拷贝数随最近 WGD 年龄衰减**（古老加倍经分数化回归单拷贝；
新近加倍保留高拷贝）。

检前预登记：
  - 定年（文献级，Mya）：Triticeae 多倍化 0.4 / Glycine WGD 13 / Brassiceae WGT 13 /
    Helianthus WGD ~30 / Maleae WGD ~35 / Brassicaceae α 47 / 其余核心真双子叶
    仅 γ ~126 / 单子叶（Dioscorea）根部事件按 160（无新近 WGD）；
  - 判定：Spearman(copies, age) < 0 且 p<0.05 → 时间曲线确认（PASS）；
    仅方向负 → 方向性一致；否则未通过。
  - VND7 与 SPCH 双基因分别检验（SPCH 曾证拷贝~bp 正相关 ρ=+0.308——
    那是横截面；本检按定年轴重排为时间轴）。

诚实边界：定年为文献级量级（各事件年龄文献有区间）；横截面非逐支系映射。

输出: sigma_family5_wgd_table_output.json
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

# ---------- 文献级定年表（最近谱系 WGD 年龄，Mya；投稿前核验） ----------
WGD_AGE = {
    # Triticeae 多倍化（面包小麦 ~0.4 Mya 异源六倍化；四倍体系 ~0.4-1）
    'triticum_aestivum': 0.4, 'triticum_spelta': 0.4, 'triticum_turgidum': 0.4,
    'triticum_timopheevii': 0.4,
    # Glycine 属内 WGD（文献常引 ~13 Mya）
    'glycine_max': 13.0,
    # Brassiceae 全基因组三倍化（U 三角，文献常引 ~13 Mya）
    'brassica_rapa': 13.0, 'brassica_oleracea': 13.0, 'brassica_napus': 13.0,
    # Camelina 六倍化（文献区间 5-14，取 tribe 同口径）
    'camelina_sativa': 13.0,
    # Helianthus 古四倍体（文献区间 29-41）
    'helianthus_annuus': 30.0,
    # Maleae 苹果部落 WGD（文献区间 30-40）
    'malus_domestica': 35.0, 'malus_sylvestris': 35.0,
    'pyrus_communis': 35.0, 'pyrus_bretschneideri': 35.0,
    # Brassicaceae α 事件（文献常引 ~47 Mya）
    'arabidopsis_thaliana': 47.0, 'arabidopsis_lyrata': 47.0,
    'arabidopsis_halleri': 47.0, 'eutrema_salsugineum': 47.0,
    # 仅共享 γ（~126 Mya）——无新近谱系 WGD
    'prunus_persica': 126.0, 'prunus_avium': 126.0, 'prunus_dulcis': 126.0,
    'prunus_mume': 126.0, 'rosa_chinensis': 126.0, 'rosa_rugosa': 126.0,
    'fragaria_vesca': 126.0, 'solanum_lycopersicum': 126.0,
    'solanum_tuberosum': 126.0, 'coffea_canephora': 126.0,
    'quercus_lobata': 126.0,
    # 单子叶根部（无新近 WGD—— Dioscorea 谱系根部事件按 160 计）
    'dioscorea_rotundata': 160.0,

    # --- 扩展批（检13 谱系级策展后追加，2026-10-12）——
    # 口径：文献级/nominal（检5 判定属级年代是方法依赖宽窗，此处同为
    # 文献级宽窗中值；核心用途是多倍体桶归属判定 ≤35 Mya 阈值）
    # 新近多倍体（≤35）：
    'avena_sativa_sang': 0.8, 'avena_sativa_ot3098': 0.8,  # 燕麦六倍体 ~0.5-1
    'triticum_dicoccoides': 0.4,  # 四倍体小麦
    'echinochloa_crusgalli': 2.0,  # 稗多倍体复合群 nominal
    'arachis_hypogaea': 3.0,  # 花生 AABB ~2-4
    'digitaria_exilis': 5.0,  # Digitaria 四倍体 nominal
    'eragrostis_tef': 10.0,  # tef 四倍体 nominal
    'glycine_soja': 13.0,  # Glycine 属共享 ~13
    'gossypium_raimondii_gca025698545v1rs': 13.0,  # 棉属 WGD ~13-16
    'brassica_juncea': 13.0,  # U 三角 AABB
    'papaver_somniferum': 15.0,  # 罂粟属 WGD nominal ~10-20
    'manihot_esculenta': 27.0,  # cassava lineage WGD nominal ~25-30
    'olea_europaea': 28.0,  # 木犀科 WGD nominal ~25-30（检13 串联带）
    'fraxinus_excelsior': 28.0,  # 同木犀科共享
    'actinidia_chinensis': 34.0,  # 猕猴桃 WGD nominal ~30-40
    'malus_domestica_golden': 35.0,  # 同 malus_domestica（组装变体）
    # 古 WGD（35<Mya≤70）——检13 第三桶（古 WGD 随动）：
    'juglans_regia': 45.0,  # Juglans WGD nominal ~45
    'daucus_carota': 43.0,  # carrot lineage WGD nominal ~43
    'vicia_faba': 50.0, 'lathyrus_sativus': 50.0,  # IRLC/Fabeae ~50
    'pisum_sativum': 50.0,
    'pisum_sativum_gca024323335v2gb': 50.0,
    'pisum_sativum_gca964186695v1gb': 50.0,
    'trifolium_pratense': 50.0, 'medicago_truncatula': 50.0,
    'phaseolus_vulgaris': 50.0,  # Phaseoloid ~50
    'vigna_angularis': 50.0, 'vigna_radiata': 50.0,
    'vigna_unguiculata_gca004118075v2rs': 50.0,
    'cajanus_cajan_gca000340665v2gb': 50.0,
    'sphenostylis_stenocarpa': 50.0,
    'lablab_purpureus_gca030347555v1cm': 50.0,
    'populus_trichocarpa': 60.0,  # salicoid ~60-65
    # 无新近 WGD（仅 γ/更深）补全：
    'lupinus_angustifolius': 126.0,  # Genistoid 无 WGD
    'sesamum_indicum': 126.0, 'ipomoea_triloba': 126.0,
    'solanum_lycopersicum_gca000188115v5cm': 126.0,
    'nicotiana_attenuata': 126.0, 'capsicum_annuum': 126.0,
    'oryza_nivara': 126.0,

    # --- 扩展批二（检13 剩余串联桶 48 物种，2026-10-12）——
    # Panicoideae 全基因组加倍（~12-16 Mya，文献常引 ~15）：
    'zea_mays': 15.0, 'sorghum_bicolor': 15.0,
    'setaria_viridis': 15.0, 'setaria_italica': 15.0,
    'panicum_hallii': 15.0,
    'saccharum_spontaneum': 5.0,  # 甘蔗复合群近代种内多倍化+Panicoideae nominal
    'eragrostis_curvula': 10.0,  # Eragrostis 四倍体 nominal
    # 其它新近多倍体：
    'chenopodium_quinoa': 5.0,  # 藜麦四倍体 ~3-9 nominal
    'brassica_rapa_ro18': 13.0,  # U 三角组装变体
    # 古 WGD（35-70）：
    'musa_acuminata': 65.0,  # banana lineage WGD nominal ~61-65
    'physcomitrium_patens': 45.0,  # P. patens WGD nominal ~45
    'cynara_cardunculus_gca001531365v2gb': 40.0,  # Asteraceae WGD nominal ~40
    # 基线补全（pan-grass ~96 / 无新近 126 / deep 500）：
    'lolium_perenne': 96.0, 'brachypodium_distachyon': 96.0,
    'leersia_perrieri': 96.0,
    'oryza_sativa': 96.0, 'oryza_indica': 96.0, 'oryza_glaberrima': 96.0,
    'oryza_rufipogon': 96.0, 'oryza_punctata': 96.0,
    'oryza_longistaminata': 96.0, 'oryza_glumipatula': 96.0,
    'oryza_brachyantha': 96.0, 'oryza_barthii': 96.0,
    'oryza_meridionalis': 96.0,
    'aegilops_umbellulata': 96.0, 'aegilops_tauschii': 96.0,
    'triticum_urartu': 96.0, 'secale_cereale': 96.0,
    'hordeum_vulgare': 96.0,
    'ananas_comosus': 96.0,  # 菠萝 WGD 存疑保守基线
    'asparagus_officinalis': 126.0, 'kalanchoe_fedtschenkoi': 126.0,
    'ficus_carica': 126.0, 'corylus_avellana': 126.0,
    'citrullus_lanatus': 126.0, 'cucumis_melo': 126.0,
    'cucumis_sativus': 126.0,
    'selaginella_moellendorffii': 500.0,
}


def main():
    pi = json.load(open(os.path.join(SL, 'phase_i_output.json'), encoding='utf-8'))
    sp_vnd7 = {s['sp']: s for s in pi['genes']['VND7']['species']}

    dated = [(sp, WGD_AGE[sp], sp_vnd7[sp]['copies'], sp_vnd7[sp]['perc_id_mean'])
             for sp in WGD_AGE if sp in sp_vnd7]
    print(f'可定年∩有 VND7 数据: {len(dated)} 种')

    ages = np.array([d[1] for d in dated])
    copies = np.array([d[2] for d in dated], dtype=float)
    perc = np.array([d[3] for d in dated], dtype=float)

    rho_c, p_c = (sps.spearmanr(copies, ages) if HAVE_SCIPY else (None, None))
    rho_p, p_p = (sps.spearmanr(perc, ages) if HAVE_SCIPY else (None, None))

    # 分组展示（<15 / 15-50 / >50 Mya）
    groups = {'新近(<15)': ages < 15, '中期(15-50)': (ages >= 15) & (ages <= 50),
              '古老(>50)': ages > 50}
    grp_table = {}
    for name, mask in groups.items():
        if mask.sum():
            grp_table[name] = dict(n=int(mask.sum()),
                                   copies_median=round(float(np.median(copies[mask])), 2),
                                   perc_median=round(float(np.median(perc[mask])), 2))

    trend = (p_c is not None and rho_c < 0 and p_c < 0.05)
    verdict = ('PASS-directional' if trend else
               '方向性一致（弱证据）' if (p_c is not None and rho_c < 0) else '未通过')

    out = dict(date='2026-10-11',
               test='族5检2 WGD 定年表 + 拷贝衰减时间曲线',
               wgd_table=WGD_AGE,
               dating_note='文献级量级定年（各事件年龄文献有区间；投稿前核验）',
               n_dated=len(dated),
               spearman_copies_vs_age=dict(rho=round(float(rho_c), 3),
                                           p=round(float(p_c), 4)),
               spearman_percid_vs_age=dict(rho=round(float(rho_p), 3),
                                           p=round(float(p_p), 4)),
               age_groups=grp_table,
               verdict=verdict,
               conclusion=('拷贝数随最近 WGD 年龄衰减——时间曲线确认（迁移-固结的'
                           '时间维度落地）' if verdict.startswith('PASS') else
                           '见 age_groups 与相关系数'),
               honest_note='文献级定年（区间未全展开）；横截面；VND7 单基因')
    path = os.path.join(_HERE, 'sigma_family5_wgd_table_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    for name, c in grp_table.items():
        print(f"  {name:<12} n={c['n']:<3} copies中位={c['copies_median']} "
              f"perc中位={c['perc_median']}")
    print('copies~age:', out['spearman_copies_vs_age'],
          '| percid~age:', out['spearman_percid_vs_age'])
    print('判定:', verdict)
    print('输出:', path)
    return 0


if __name__ == '__main__':
    import sys
    sys.exit(main())
