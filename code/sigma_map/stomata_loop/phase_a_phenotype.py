#!/usr/bin/env python3
"""Phase A 表型闭环：174 种上树做 1C↔Ds/lg 的 PGLS+OU（可证伪预测 #0）

分析内容：
  1. 三性状（log10 1C / log10 Ds / log10 lg）BM vs OU 模型比较
     —— OU 优则支持"稳定选择趋向物理最适"（适应度景观=参数空间的表型证据）
  2. PGLS（λ 优化）回归 logDs~log1C、logLg~log1C + OLS 对照
     —— 预测 #0a：b_lg > 0（保卫细胞长度随基因组增大）
                    b_Ds < 0（气孔密度随基因组减小）
     （Beaulieu 2008 未校正方向的系统发育校正版）
  3. 每性状 Pagel λ（系统发育信号：约束 vs 可调的表型定量）

方法：
  BM 协方差 V_ij = s_ij（MRCA 深度），对角 = t_i（根到 tip 高度）；
  OU 相关 V_ij = exp(-alpha*d_ij)（近超度量近似，d_ij = t_i + t_j - 2 s_ij）；
  Pagel λ：非对角元 × lambda。
  GLS 闭式解 + profile sigma² 的 ML；t 检验 p 值（scipy 可用则精确 t，否则正态近似如实标注）。

离线复跑：python3 phase_a_phenotype.py（读 data/ 本地副本）
产出：phase_a_output.json
"""
import json
import os
import re
import sys
import warnings

import numpy as np
import openpyxl
import rdata

warnings.filterwarnings('ignore', module='rdata')

try:
    from scipy import stats as sps
    HAVE_SCIPY = True
except ImportError:
    HAVE_SCIPY = False

_HERE = os.path.dirname(os.path.abspath(__file__))
_DATA = os.path.join(_HERE, 'data')


# ---------------------------------------------------------------- 树工具（迭代式，防 149k 递归）

class Phylo:
    def __init__(self, labels, parent_of, children_of, length_of, root):
        self.labels = labels            # tip_id -> species(lower)
        self.parent_of = parent_of      # node -> parent (root: None)
        self.children_of = children_of  # node -> [children]
        self.length_of = length_of      # child node -> edge length to parent
        self.root = root
        self.tip_ids = set(labels.keys())
        self._topo()
        self._depth()

    @classmethod
    def from_rda(cls, phylo_dict):
        labels_raw = [str(x) for x in phylo_dict['tip.label']]
        edge = np.asarray(phylo_dict['edge'], dtype=np.int64) - 1  # R 1-based -> 0-based
        lengths = np.asarray(phylo_dict['edge.length'], dtype=float)
        n = len(labels_raw)
        parent_of, children_of, length_of = {}, {}, {}
        # 实证语义（GBOTB.extended rda）：edge[:,0]=父（仅内部节点），edge[:,1]=子
        for (p, c), l in zip(edge, lengths):
            parent_of[int(c)] = int(p)
            children_of.setdefault(int(p), []).append(int(c))
            length_of[int(c)] = float(l)
        all_nodes = set(parent_of) | set(children_of)
        roots = [x for x in all_nodes if x not in parent_of]
        if len(roots) != 1:
            raise ValueError(f'root ambiguous: {roots[:5]}')
        labels = {i: labels_raw[i].lower().replace(' ', '_') for i in range(n)}  # 0-based，与 edge 一致
        return cls(labels, parent_of, children_of, length_of, roots[0])

    def _topo(self):
        """BFS 父先子后（_order_bfs，供 _depth），反向（_order_post，供 prune）。"""
        bfs, queue = [], [self.root]
        seen = {self.root}
        while queue:
            x = queue.pop(0)
            bfs.append(x)
            for c in self.children_of.get(x, []):
                if c not in seen:
                    seen.add(c)
                    queue.append(c)
        self._order_bfs = bfs
        self._order_post = list(reversed(bfs))

    def _depth(self):
        self.depth = {self.root: 0.0}
        for x in self._order_bfs:
            if x != self.root:
                self.depth[x] = self.depth[self.parent_of[x]] + self.length_of[x]

    def prune(self, keep_labels):
        """剪枝到物种子集，收缩单子链（路径长度不变）。"""
        keep_labels = set(keep_labels)
        seen_names, keep_tip = set(), set()
        for tid, name in self.labels.items():
            if name in keep_labels and name not in seen_names:
                keep_tip.add(tid)
                seen_names.add(name)
        missing = keep_labels - seen_names
        keep = {x: (x in keep_tip) for x in self._order_post if x in self.labels}
        for x in self._order_post:  # 子先父后
            if x in keep:
                continue
            keep[x] = any(keep.get(c, False) for c in self.children_of.get(x, []))

        new_labels, new_parent, new_children, new_len = {}, {}, {}, {}

        def build(x, parent, edge_above):
            """x 子树挂到 parent 下，x 到 parent 的边长 = edge_above。"""
            kept = [c for c in self.children_of.get(x, []) if keep.get(c, False)]
            if x in self.labels:
                new_labels[x] = self.labels[x]
                new_parent[x] = parent
                new_len[x] = edge_above
                new_children.setdefault(parent, []).append(x)
                return
            if len(kept) == 0:
                return
            if len(kept) == 1 and x != self.root:
                build(kept[0], parent, edge_above + self.length_of[kept[0]])
                return
            new_parent[x] = parent
            if parent is not None:
                new_len[x] = edge_above
                new_children.setdefault(parent, []).append(x)
            for c in kept:
                build(c, x, self.length_of[c])

        # 根单链收缩（base 保留路径长度语义，根深度恒为 0）
        r = self.root
        while r not in self.labels:
            kept = [c for c in self.children_of.get(r, []) if keep.get(c, False)]
            if len(kept) == 1:
                r = kept[0]
            else:
                break
        build(r, None, 0.0)
        return Phylo(new_labels, new_parent, new_children, new_len, r), missing

    def tip_chain(self, tid):
        ch, x = {}, tid
        while x is not None:
            ch[x] = self.depth[x]
            x = self.parent_of.get(x)
        return ch

    def covariance_pairwise(self, tip_order):
        """按 tip_order 返回 t_i 向量与 s_ij, d_ij 矩阵。"""
        chains = {t: self.tip_chain(t) for t in tip_order}
        m = len(tip_order)
        t = np.array([self.depth[x] for x in tip_order])
        s = np.zeros((m, m))
        for i in range(m):
            ci = chains[tip_order[i]]
            for j in range(i + 1, m):
                cj = chains[tip_order[j]]
                common = ci.keys() & cj.keys()
                lca = max(common, key=lambda x: ci[x])
                s[i, j] = s[j, i] = ci[lca]
        d = t[:, None] + t[None, :] - 2 * s
        np.fill_diagonal(d, 0.0)
        return t, s, d


# ---------------------------------------------------------------- 统计工具

def _chol(C, B):
    L = np.linalg.cholesky(C)
    z = np.linalg.solve(L, B)
    logdet = 2.0 * np.sum(np.log(np.diag(L)))
    return z, logdet


def profile_loglik(y, X, C):
    """GLS 闭式解；sigma² = SSE/n（ML profile）；返回 logL = -0.5(n ln2π + ln|C| + n ln σ̂² + n)。"""
    zi, logdet = _chol(C, y)
    ZX, _ = _chol(C, X)
    XtViX = ZX.T @ ZX
    beta = np.linalg.solve(XtViX, ZX.T @ zi)
    resid = zi - ZX @ beta
    n = len(y)
    sse = float(resid @ resid)
    sigma2 = sse / n
    ll = -0.5 * (n * np.log(2 * np.pi) + logdet + n * np.log(sigma2) + n)
    return beta, sigma2, ll, XtViX


def aic(ll, k):
    return 2 * k - 2 * ll


def fit_bm(y, C_bm):
    _, _, ll, _ = profile_loglik(y, np.ones((len(y), 1)), C_bm)
    return dict(model='BM', loglik=float(ll), aic=float(aic(ll, 2)), k=2)


def fit_ou(y, d):
    best = None
    for alpha in np.logspace(-3, 3, 61):
        C = np.exp(-alpha * d)
        try:
            _, _, ll, _ = profile_loglik(y, np.ones((len(y), 1)), C)
        except np.linalg.LinAlgError:
            continue
        if best is None or ll > best['loglik']:
            best = dict(model='OU', loglik=float(ll), aic=float(aic(ll, 3)), k=3,
                        alpha=float(alpha))
    return best


def fit_lambda_bm(y, C_bm):
    """Pagel λ：非对角 × λ（对角=根到 tip 高度不变），网格 0..1。"""
    off = ~np.eye(len(y), dtype=bool)
    diag = np.diag(C_bm).copy()
    best = None
    for lam in np.linspace(0.0, 1.0, 101):
        C = C_bm.copy()
        C[off] *= lam
        np.fill_diagonal(C, diag)
        try:
            _, _, ll, _ = profile_loglik(y, np.ones((len(y), 1)), C)
        except np.linalg.LinAlgError:
            continue
        if best is None or ll > best['loglik']:
            best = dict(model='lambdaBM', loglik=float(ll), aic=float(aic(ll, 3)), k=3,
                        lam=float(lam))
    return best


def pgls_with_lambda(y, x, C_bm):
    """PGLS：y = a + b·x，λ 网格优化；附 OLS 对照与 Pearson r。"""
    n = len(y)
    X = np.column_stack([np.ones(n), x])
    off = ~np.eye(n, dtype=bool)
    diag = np.diag(C_bm).copy()
    best = None
    for lam in np.linspace(0.0, 1.0, 101):
        C = C_bm.copy()
        C[off] *= lam
        np.fill_diagonal(C, diag)
        try:
            beta, sigma2, ll, XtViX = profile_loglik(y, X, C)
        except np.linalg.LinAlgError:
            continue
        if best is None or ll > best['logL']:
            best = dict(lam=float(lam), beta=beta, sigma2=sigma2, logL=float(ll),
                        XtViX=XtViX)
    beta, sigma2, lam = best['beta'], best['sigma2'], best['lam']
    se = np.sqrt(np.diag(sigma2 * np.linalg.inv(best['XtViX'])))
    df = n - 2
    tstat = float(beta[1] / se[1])
    if HAVE_SCIPY:
        p = float(2 * sps.t.sf(abs(tstat), df))
        p_method = f't(df={df})'
    else:
        p = float(np.erfc(abs(tstat) / np.sqrt(2)))
        p_method = 'normal-approx(scipy 不可用)'
    # OLS 对照
    b_ols = np.linalg.lstsq(X, y, rcond=None)[0]
    resid_ols = y - X @ b_ols
    s2 = float((resid_ols @ resid_ols) / (n - 2))
    se_ols = float(np.sqrt(s2 * np.linalg.inv(X.T @ X)[1, 1]))
    t_ols = float(b_ols[1] / se_ols)
    p_ols = float(2 * sps.t.sf(abs(t_ols), df)) if HAVE_SCIPY else float('nan')
    return dict(n=n, lambda_hat=lam, intercept=float(beta[0]), slope=float(beta[1]),
                slope_se=float(se[1]), t=tstat, p=p, p_method=p_method,
                ols_slope=float(b_ols[1]), ols_se=se_ols, ols_p=p_ols,
                pearson_r=float(np.corrcoef(x, y)[0, 1]))


# ---------------------------------------------------------------- 主流程

def load_traits():
    path = os.path.join(_DATA, 'simonin_roddy_2018_s3.xlsx')
    with open(path, 'rb') as fh:
        ws = openpyxl.load_workbook(fh, data_only=True)['Extant Data']

    def norm(name):
        nn = re.sub(r'\s+', ' ', str(name)).strip()
        parts = nn.split(' ')
        return (parts[0] + '_' + parts[1]).lower() if len(parts) >= 2 else nn.lower().replace(' ', '_')

    def f(x):
        try:
            return float(x)
        except (TypeError, ValueError):
            return None

    out = []
    for r in ws.iter_rows(min_row=2, values_only=True):
        if not r[0]:
            continue
        out.append(dict(sp=norm(r[0]), family=r[1],
                        c1=f(r[2]), dv=f(r[3]), lg=f(r[4]), ds=f(r[5])))
    return out


def main():
    traits = load_traits()
    phylo_dict = rdata.read_rda(os.path.join(_DATA, 'gbotb_extended_tpl.rda'))
    phylo = Phylo.from_rda(list(phylo_dict.values())[0])
    tree_names = set(phylo.labels.values())

    def dataset(cond):
        rows = [d for d in traits if cond(d) and d['sp'] in tree_names]
        return sorted(rows, key=lambda d: d['sp'])

    sets = dict(
        log1C=dataset(lambda d: d['c1'] and d['c1'] > 0),
        logDs=dataset(lambda d: d['c1'] and d['ds']),
        logLg=dataset(lambda d: d['c1'] and d['lg']),
    )
    trait_of = dict(log1C=lambda d: np.log10(d['c1']),
                    logDs=lambda d: np.log10(d['ds']),
                    logLg=lambda d: np.log10(d['lg']))

    out = dict(date='2026-10-09',
               method='GBOTB.extended.TPL 剪枝 + BM/OU/λ GLS（numpy 自研实现）',
               have_scipy=HAVE_SCIPY, checks={}, models={}, regressions={})
    out['checks']['set_sizes'] = {k: len(v) for k, v in sets.items()}

    # ---- 每性状 BM vs OU vs λ ----
    for name, rows in sets.items():
        tips = sorted(set(r['sp'] for r in rows))
        sub, missing = phylo.prune(set(tips))
        if missing:
            out['checks'].setdefault('prune_missing', {})[name] = sorted(missing)
        order = sorted(sub.tip_ids, key=lambda x: sub.labels[x])
        t, s, dmat = sub.covariance_pairwise(order)
        scale = float(t.max())
        rowmap = {r['sp']: r for r in rows}
        y = np.array([trait_of[name](rowmap[sub.labels[x]]) for x in order])
        C_bm = s / scale
        np.fill_diagonal(C_bm, t / scale)
        bm = fit_bm(y, C_bm)
        ou = fit_ou(y, dmat / scale)
        lam = fit_lambda_bm(y, C_bm)
        out['models'][name] = dict(
            n=len(y), BM=bm, OU=ou, lambdaBM=lam,
            delta_aic_OU_vs_BM=float(bm['aic'] - ou['aic']),
            ou_supported=bool(bm['aic'] - ou['aic'] > 2),
            lambda_hat=lam['lam'])

    # ---- PGLS 回归（预测 #0a）----
    for yname, pred_dir in [('logDs', 'negative'), ('logLg', 'positive')]:
        rows = sets[yname]
        tips = sorted(set(r['sp'] for r in rows))
        sub, _ = phylo.prune(set(tips))
        order = sorted(sub.tip_ids, key=lambda x: sub.labels[x])
        t, s, dmat = sub.covariance_pairwise(order)
        scale = float(t.max())
        rowmap = {r['sp']: r for r in rows}
        y = np.array([trait_of[yname](rowmap[sub.labels[x]]) for x in order])
        x = np.array([trait_of['log1C'](rowmap[sub.labels[x]]) for x in order])
        C_bm = s / scale
        np.fill_diagonal(C_bm, t / scale)
        res = pgls_with_lambda(y, x, C_bm)
        res['predicted_direction'] = pred_dir
        res['direction_ok'] = bool(res['slope'] < 0 if pred_dir == 'negative' else res['slope'] > 0)
        res['supported'] = bool(res['direction_ok'] and res['p'] < 0.01)
        out['regressions'][f'{yname}~log1C'] = res

    with open(os.path.join(_HERE, 'phase_a_output.json'), 'w', encoding='utf-8') as fh:
        json.dump(out, fh, ensure_ascii=False, indent=2)

    # 控制台摘要
    print('== 数据集 ==')
    for k, v in out['checks']['set_sizes'].items():
        print(f'  {k}: {v}')
    print('== BM vs OU vs λ（每性状）==')
    for k, m in out['models'].items():
        print(f"  {k}: n={m['n']} BM_AIC={m['BM']['aic']:.1f} OU_AIC={m['OU']['aic']:.1f} "
              f"ΔAIC(OU优)={m['delta_aic_OU_vs_BM']:.1f} alpha_hat={m['OU'].get('alpha', 0):.3g} "
              f"lambda_hat={m['lambda_hat']:.2f} OU优={m['ou_supported']}")
    print('== PGLS（预测 #0a）==')
    for k, r in out['regressions'].items():
        print(f"  {k}: n={r['n']} lambda={r['lambda_hat']:.2f} slope={r['slope']:+.4f}"
              f"±{r['slope_se']:.4f} p={r['p']:.2e} ({r['p_method']}) "
              f"OLS_slope={r['ols_slope']:+.4f}(p={r['ols_p']:.1e}) r={r['pearson_r']:.3f} "
              f"方向={r['direction_ok']} 成立={r['supported']}")
    return 0


if __name__ == '__main__':
    sys.exit(main())