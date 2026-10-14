#!/usr/bin/env python3
"""Phase H 离散性状演化：语义分类性状（habit/leaf_shape/fruit_type）的 Mk1/Mk2 转移率

语义自由文本 → 确定性关键词分桶（口径记录于 BUCKETS）→ Felsenstein 剪枝算法
拟合连续时间 Markov 模型：
  Mk1：k 态等速率（单参数 q），Mk2：二态非对称（q01 vs q10 方向性）。
  P(t) = expm(Q·t)（scipy.linalg.expm）；根先验 = 均匀。
解读约定（确定性约定值）：期望转移数/种 ≥0.5 = labile（转移频繁）；
  <0.1 = conserved（状态保守，转移慢于种化）；中间 = intermediate。
补全 Phase G 连续谱系（λ 0→1）旁的离散谱系。

诚实边界：分桶为关键词匹配（多值描述取首个命中桶，"other" 桶如实计数）；
Mk1 假设单速率对称，未建模速率异质性；n≥8 才拟合。

离线复跑：python3 phase_h_discrete.py
产出：phase_h_output.json
"""
import json
import os
import sys
import time
import urllib.request
import warnings

import numpy as np

warnings.filterwarnings('ignore', module='rdata')

from scipy import optimize as spt
from scipy.linalg import expm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase_a_phenotype import Phylo, _DATA  # noqa: E402

import rdata  # noqa: E402

_HERE = os.path.dirname(os.path.abspath(__file__))
GENERA = ['solanum', 'ficus', 'dioscorea', 'quercus', 'rosa', 'prunus', 'coffea']
MIN_N = 8
USE_GLM = '--no-glm' not in sys.argv

# ---- 分桶口径（确定性关键词；首命中胜出；顺序即优先级）----
HABIT_BUCKETS = [
    ('tree', ['tree', 'arbor']),
    ('shrub', ['shrub', 'fruticose']),
    ('vine', ['vine', 'climb', 'twining', 'scandent']),
    ('herb', ['herb']),
]
LEAF_BUCKETS = [
    ('linear_lanceolate', ['linear', 'lanceolate', 'needle']),
    ('lobed_dissected', ['lobed', 'dissected', 'palmatifid', 'pinnatifid', 'parted']),
    ('orbicular_round', ['orbicular', 'rotund', 'circular']),
    ('cordate_triangular', ['cordate', 'triangular']),
    ('ovate_elliptic', ['ovate', 'elliptic', 'oblong', 'ovoblong']),
]
FRUIT_BUCKETS = [
    ('fig_syconium', ['fig', 'syconium', 'hypanthodium']),
    ('nut_cupule', ['nut', 'cupule', 'acorn']),
    ('samara_wing', ['samara', 'winged fruit', 'winged nut']),
    ('pod_legume', ['legume', 'pod']),
    ('hip_rose', ['hip']),
    ('drupe', ['drupe', 'stone']),
    ('berry', ['berry', 'baccate']),
    ('capsule_follicle', ['capsule', 'follicle']),
]
TRAIT_BUCKETS = {'habit': HABIT_BUCKETS, 'leaf_shape': LEAF_BUCKETS,
                 'fruit_type': FRUIT_BUCKETS}
CONTROLLED_VOCAB = {t: [name for name, _ in b] for t, b in TRAIT_BUCKETS.items()}


def bucket(text, buckets):
    if not text:
        return None
    t = text.lower()
    for name, kws in buckets:
        for kw in kws:
            if kw in t:
                return name
    return 'other'


_GLM_ENV = None
_VOCAB_CACHE_PATH = os.path.join(_DATA, 'cache_vocab_map.json')
_VOCAB_CACHE = None


def _load_glm_env():
    global _GLM_ENV
    if _GLM_ENV is None:
        env = {}
        p = os.path.normpath(os.path.join(_HERE, '..', '..', '..', '..', '.env'))
        for ln in open(p, encoding='utf-8', errors='ignore'):
            if '=' in ln and not ln.startswith('#'):
                k, v = ln.strip().split('=', 1)
                env[k] = v
        _GLM_ENV = env
    return _GLM_ENV


def glm_vocab_map(text, trait, vocab):
    """GLM 把自由文本映射到受控词表单类（含缓存）。返回 vocab 项或 'other'。"""
    global _VOCAB_CACHE
    if _VOCAB_CACHE is None:
        _VOCAB_CACHE = (json.load(open(_VOCAB_CACHE_PATH, encoding='utf-8'))
                        if os.path.exists(_VOCAB_CACHE_PATH) else {})
    key = f'{trait}|{text.strip().lower()}'
    if key in _VOCAB_CACHE:
        return _VOCAB_CACHE[key]
    env = _load_glm_env()
    if not env.get('GLM_API_KEY'):
        return 'other'
    prompt = (f'Map this botanical character description to exactly ONE category '
              f'from this list: {vocab}. Reply STRICT JSON only: {{"class": "..."}}. '
              f'Use "other" only if none apply.\n\nDescription: {text}')
    body = {"model": env.get('GLM_MODEL', 'glm-5.3-flash'),
            "messages": [{"role": "user", "content": prompt}],
            "temperature": 0, "max_tokens": 300,
            "thinking": {"type": "disabled"}}
    try:
        req = urllib.request.Request(
            env['GLM_BASE_URL'].rstrip('/') + '/chat/completions',
            data=json.dumps(body).encode(),
            headers={'Content-Type': 'application/json',
                     'Authorization': f"Bearer {env['GLM_API_KEY']}"})
        with urllib.request.urlopen(req, timeout=60) as r:
            msg = json.loads(r.read().decode())['choices'][0]['message']
        content = (msg.get('content') or '').strip()
        if content.startswith('```'):
            content = content.strip('`').lstrip('json').strip()
        cls = json.loads(content).get('class', 'other')
        if cls not in vocab:
            cls = 'other'
    except Exception:
        cls = 'other'
    _VOCAB_CACHE[key] = cls
    json.dump(_VOCAB_CACHE, open(_VOCAB_CACHE_PATH, 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    time.sleep(0.3)
    return cls


def bucket_text(text, trait, use_glm=True):
    """确定性关键词 → 残余交 GLM 受控词表映射 → 'other'。"""
    buckets = TRAIT_BUCKETS[trait]
    if not text:
        return None
    st = bucket(text, buckets)
    if st != 'other':
        return st
    if use_glm and trait in CONTROLLED_VOCAB:
        st = glm_vocab_map(text, trait, CONTROLLED_VOCAB[trait])
    return st


def build_Q(k, rates):
    """rates: 标量（Mk1 等速率）或 k×k 上三角风格的完整速率矩阵。"""
    if np.isscalar(rates):
        q = np.full((k, k), float(rates))
        np.fill_diagonal(q, -float(rates) * (k - 1))
        return q
    q = np.array(rates, dtype=float)
    np.fill_diagonal(q, -q.sum(axis=1))
    return q


def mk_loglik(phylo, tip_idx, k, Q):
    """Felsenstein 剪枝；tip_idx: tip_id -> 状态下标（None=缺失按均匀边缘化）。"""
    L = {}
    for nid in phylo.tip_ids:
        v = np.ones(k) / k
        idx = tip_idx.get(nid)
        if idx is not None:
            v = np.zeros(k)
            v[idx] = 1.0
        L[nid] = v
    for node in phylo._order_post:
        if node in phylo.tip_ids:
            continue
        vec = np.ones(k)
        for c in phylo.children_of.get(node, []):
            P = expm(Q * phylo.length_of[c])
            vec = vec * (P @ L[c])
        L[node] = vec
    root = phylo.root
    s = float(L[root].sum())
    return np.log(s / k) if s > 0 else -np.inf


def total_length(phylo):
    return float(sum(phylo.length_of.values()))


def fit_mk1(phylo, tip_idx, k):
    def negll(logq):
        q = float(np.exp(logq))
        if q <= 0:
            return 1e9
        return -mk_loglik(phylo, tip_idx, k, build_Q(k, q))
    grid = np.linspace(-9, 3, 49)
    best = min(grid, key=negll)
    r = spt.minimize_scalar(negll, bracket=(best - 0.5, best, best + 0.5),
                            method='brent', options={'maxiter': 50})
    q = float(np.exp(r.x))
    ll = -float(r.fun)
    return q, ll


def fit_mk2(phylo, tip_idx):
    def negll(params):
        q01, q10 = np.exp(params)
        Q = np.array([[-q01, q01], [q10, -q10]])
        return -mk_loglik(phylo, tip_idx, 2, Q)
    best = None
    for x0 in [(-3, -3), (0, -3), (-3, 0), (0, 0)]:
        r = spt.minimize(negll, x0, method='Nelder-Mead',
                         options={'maxiter': 200})
        if best is None or r.fun < best.fun:
            best = r
    q01, q10 = np.exp(best.x)
    return float(q01), float(q10), -float(best.fun)


def main():
    phylo_dict = rdata.read_rda(os.path.join(_DATA, 'gbotb_extended_tpl.rda'))
    full_phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tree_names = set(full_phylo.labels.values())

    out = dict(date='2026-10-10',
               method='关键词分桶（确定性）→ 残余 GLM 受控词表映射（缓存）→ Felsenstein '
                      '剪枝 Mk1/Mk2（expm；均匀根先验）',
               buckets=TRAIT_BUCKETS, controlled_vocab=CONTROLLED_VOCAB,
               glm_enabled=USE_GLM, checks={}, genera={}, glm_mapped_n=0)

    for genus in GENERA:
        path = os.path.normpath(os.path.join(
            _HERE, '..', 'output', 'foc_species_traits', f'{genus}_full.json'))
        rows = [s for s in json.load(open(path, encoding='utf-8'))['species']
                if s.get('on_tree') and s['species'].replace(' ', '_') in tree_names]
        gres = dict(on_tree_n=len(rows), traits={})
        for trait, buckets in TRAIT_BUCKETS.items():
            # 分桶
            data = []
            for s in rows:
                sem = s.get('semantic')
                raw = sem.get(trait) if isinstance(sem, dict) else None
                st = bucket_text(raw, trait, use_glm=USE_GLM)
                if st:
                    data.append((s['species'].replace(' ', '_'), st))
            if len(data) < MIN_N:
                gres['traits'][trait] = dict(n=len(data), skipped='n<8')
                continue
            states = sorted(set(st for _, st in data))
            k = len(states)
            if k < 2:
                gres['traits'][trait] = dict(
                    n=len(data), states={states[0]: len(data)},
                    skipped='单态无可估转移')
                continue
            sub, _ = full_phylo.prune(set(sp for sp, _ in data))
            idx = {n: i for i, n in enumerate(states)}
            tip_idx = {t: idx[st] for t, st in
                       ((sub.labels[t], dict(data).get(sub.labels[t]))
                        for t in sub.tip_ids) if st is not None}
            # Mk1
            q, ll = fit_mk1(sub, tip_idx, k)
            tlen = total_length(sub)
            exp_trans_species = q * tlen / len(data)
            # 饱和诊断：Mk 似然在 tips 混合态时对 q 单调递增（q→∞ 平台），
            # q̂ 触网格上限 = 似然单调（真实 q ≥ 该下界）
            saturated = bool(q >= np.exp(2.5))
            # 归一：q 相对物种化速率（λ_spec ≈ (n-1)/总枝长）
            spec_rate = (len(data) - 1) / tlen
            q_ratio = q / spec_rate
            verdict = ('saturated_labile（饱和下界，真实 q 更大）' if saturated else
                       'labile' if exp_trans_species >= 0.5 else
                       'conserved' if exp_trans_species < 0.1 else 'intermediate')
            entry = dict(n=len(data), k=k,
                         states={st: sum(1 for _, x in data if x == st)
                                 for st in states},
                         mk1_q=q, mk1_logL=float(ll),
                         tree_total_length=tlen,
                         speciation_rate=float(spec_rate),
                         q_over_speciation=float(q_ratio),
                         expected_transitions_per_species=float(exp_trans_species),
                         verdict=verdict,
                         note=('似然对 q 单调（tips 混合态），q̂ 为饱和下界' if saturated else ''))
            # Mk2（二态时）
            if k == 2:
                q01, q10, ll2 = fit_mk2(sub, tip_idx)
                entry['mk2'] = dict(q01=q01, q10=q10, logL=float(ll2),
                                    note='饱和平台上优化器不动点，非真实对称估计' if saturated else '')
            gres['traits'][trait] = entry
        out['genera'][genus] = gres
        for t, v in gres['traits'].items():
            if 'mk1_q' in v:
                mk2 = v.get('mk2')
                extra = (f" | Mk2 q01={mk2['q01']:.3g} q10={mk2['q10']:.3g}"
                         f" {mk2.get('note', '')}" if mk2 else '')
                print(f"{genus} {t}: n={v['n']} k={v['k']} q={v['mk1_q']:.3g} "
                      f"转移/种={v['expected_transitions_per_species']:.2f} "
                      f"→ {v['verdict']}{extra}")
            else:
                print(f"{genus} {t}: {v.get('skipped')} (n={v['n']})")

    with open(os.path.join(_HERE, 'phase_h_output.json'), 'w', encoding='utf-8') as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    return 0


if __name__ == '__main__':
    sys.exit(main())
