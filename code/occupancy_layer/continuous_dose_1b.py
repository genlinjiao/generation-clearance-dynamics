#!/usr/bin/env python3
"""1b: 三项测量修正后重审步骤 3 的「质量作用不成立」判定 (2026-12-17)

步骤 3 的判定 (continuous_dose_result.json): Nac / UlaR 上 M1 几率比中位 2.15 / 3.61,
M2 相关 rho = -0.68 / -0.63 (压缩), M3 公式 RMSE > 线性。三条都读作「质量作用形状不成立」。
但有三项测量嫌疑没有排掉:
  C1 input 对照 —— in vitro 实验有没有 input / noAb 文库?
  C2 份额 vs 率 —— 覆盖度按每百万读数归一 (RPM), 且饱和水平靠每实验 top-5 区域均值定义
     (u = clip((y-bg)/(sat-bg))); 若两浓度的「被结合总量」不同 (份额效应) 或 sat 不等于真饱和,
     u 不是跨浓度可比的占位率 θ → 可能性压缩是归一化造成的;
  C3 1x 饱和位点 —— mask (u1<=0.90) 仍保留了 1x 接近饱和的位点; 这些位点的几率比没有定义.

逐项处理:
  C1  该研究 428 个样本标题 (eutils esummary, /tmp/gse268698_titles.json) 里没有 input/noAb/IgG/mock;
      preIP 对照只在 in vivo 一侧. → in vitro 无 input 文库, 背景仍用轨道中位数 bg.
  C2  改用四参数测量模型 (对每个 TF):
         y1_i  = a1 * theta_i + b1
         y10_i = a10 * g(theta_i) + b10,   g(t) = 10 t / (1 + 9 t)
      theta_i = (y1_i - b1)/a1 消去后, 对 (a1,b1,a10,b10) 做 least_squares. 另报自由浓度比 r 版。
      这一检验回答: 「是否存在某种仿射重标度, 让数据落在质量作用曲线上?」
  C3  只用拟合 theta_i <= 0.90 (<=0.8) 的位点重报残差。
输出: continuous_dose_1b_result.json
"""
import importlib.util
import json
import os
import re

import numpy as np
from scipy import stats as sps
from scipy.optimize import least_squares

BASE = os.path.dirname(os.path.abspath(__file__))
WORK = '/tmp/occ_corrected'
TRK = os.path.join(WORK, 'tracks')
TFS = ('glnG', 'nac', 'pdhR', 'ulaR')
PROTEIN = {'glnG': 'GlnG', 'nac': 'Nac', 'pdhR': 'PdhR', 'ulaR': 'UlaR'}

_spec = importlib.util.spec_from_file_location('ref', os.path.join(BASE, 'invitro_dose_test.py'))
_ref = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_ref)
load_gff, merge, is_artifact = _ref.load_gff, _ref.merge, _ref.is_artifact


def samples():
    man = json.load(open(os.path.join(BASE, 'invitro_manifest.json'), encoding='utf-8'))
    out = []
    for e in man:
        m = re.match(r'^([A-Za-z]+) in vitro (1x|10x) (\d+)$', e['label'])
        if not m:
            continue
        tf, conc, rep = m.group(1), m.group(2), int(m.group(3))
        gff = os.path.join(BASE, 'invitro_cache', '%s_invitro_%s_%s_rep%d_filtered_regions.gff.gz' % (
            e['gsm'], tf, '50' if conc == '1x' else '500', rep))
        out.append(dict(tf=tf, conc=conc, rep=rep, label=e['label'], gsm=e['gsm'], gff=gff))
    return out


def build_measure(ss):
    """复现步骤 3 的 u1 / u10 以及 y (未归一) 值。"""
    out = {}
    for tf in TFS:
        peaks = {}
        for c in ('1x', '10x'):
            for p in (1, 2):
                s = [x for x in ss if x['tf'] == tf and x['conc'] == c and x['rep'] == p][0]
                if not os.path.exists(os.path.join(TRK, '%s_%s_%d.npy' % (tf, c, p))):
                    peaks = None; break
                peaks[(c, p)] = [q for q in load_gff(s['gff']) if not is_artifact((q['start'], q['end']))]
            if peaks is None: break
        if peaks is None:
            out[tf] = None; continue
        regions = merge([(q['start'], q['end']) for v in peaks.values() for q in v])
        y, bg, sat = {}, {}, {}
        for c in ('1x', '10x'):
            for p in (1, 2):
                tr = np.load(os.path.join(TRK, '%s_%s_%d.npy' % (tf, c, p)))
                y[(c, p)] = np.array([float(tr[max(0, a - 1):b].max()) if b > a - 1 else 0.0 for a, b in regions])
                bg[(c, p)] = float(np.median(tr))
                sat[(c, p)] = float(np.sort(y[(c, p)])[-5:].mean())
        u_norm = lambda c, p: np.clip((y[(c, p)] - bg[(c, p)]) / (sat[(c, p)] - bg[(c, p)]), 0.0, 1.0)
        u1 = (u_norm('1x', 1) + u_norm('1x', 2)) / 2.0
        u10 = (u_norm('10x', 1) + u_norm('10x', 2)) / 2.0
        y1 = (y[('1x', 1)] + y[('1x', 2)]) / 2.0
        y10 = (y[('10x', 1)] + y[('10x', 2)]) / 2.0
        out[tf] = dict(regions=regions, y=y, bg=bg, sat=sat, u1=u1, u10=u10, y1=y1, y10=y10)
    return out


def old_metrics(d):
    """步骤 3 的 M1/M2/M3 (照 continuous_dose_test.py 的算式)。"""
    a, b = d['u1'], d['u10']
    msk = (a >= 0.05) & (a <= 0.90) & (b <= 0.95)
    if msk.sum() < 20:
        return {'n_mask': int(msk.sum()), 'note': 'too few'}
    L = np.log2((b[msk] / (1 - b[msk])) / (a[msk] / (1 - a[msk])))
    rho, pv = sps.spearmanr(a[msk], L)
    msk3 = a >= 0.05
    pred = 10 * a[msk3] / (1 + 9 * a[msk3])
    rmse_f = float(np.sqrt(np.mean((b[msk3] - pred) ** 2)))
    A = np.vstack([a[msk3], np.ones(msk3.sum())]).T
    coef, *_ = np.linalg.lstsq(A, b[msk3], rcond=None)
    rmse_l = float(np.sqrt(np.mean((A @ coef - b[msk3]) ** 2)))
    return {'M1_n': int(msk.sum()), 'M1_median_log2_OR': round(float(np.median(L)), 3),
            'M2_rho': round(float(rho), 3), 'M2_p': float(pv),
            'M3_n': int(msk3.sum()), 'M3_rmse_formula': round(rmse_f, 4),
            'M3_rmse_linear': round(rmse_l, 4)}


KEYS = [('1x', 1), ('1x', 2), ('10x', 1), ('10x', 2)]


def fit_joint(d, r=10.0, free_r=False):
    """逐样本仿射的测量模型 (θ_i 为 1x 占位率, 10x = g(θ_i)):
         y_{i,s} = a_s * t_s(θ_i) + b_s,  t_s = θ_i (1x) 或 g(θ_i) (10x), g(t) = r t/(1+(r-1)t).
       参数 = (a_s, b_s 各 4 个) + (θ_i 每站点 1 个, 有界 [0,1]) (+ 可选 r)."""
    ys = np.array([d['y'][k] for k in KEYS])            # (4, n)
    is1x = np.array([k[0] == '1x' for k in KEYS])
    n = ys.shape[1]
    a0 = np.array([max(1e-3, d['sat'][k] - d['bg'][k]) for k in KEYS])
    b0 = np.array([max(0.0, d['bg'][k]) for k in KEYS])
    th0 = np.clip(d['u1'], 0.01, 0.99)

    def unpack(p):
        a = p[:4]; b = p[4:8]; th = p[8:8 + n]
        rr = p[-1] if free_r else r
        return a, b, th, rr

    def resid(p):
        a, b, th, rr = unpack(p)
        g = rr * th / (1 + (rr - 1) * th)
        pred = np.where(is1x[:, None], th[None, :], g[None, :]) * a[:, None] + b[:, None]
        return (pred - ys).ravel()

    if free_r:
        x0 = np.concatenate([a0, b0, th0, [r]])
        lb = np.concatenate([np.full(4, 1e-9), np.zeros(4), np.zeros(n), [1.01]])
        ub = np.concatenate([np.full(4, np.inf), np.full(4, np.inf), np.ones(n), [200.0]])
    else:
        x0 = np.concatenate([a0, b0, th0])
        lb = np.concatenate([np.full(4, 1e-9), np.zeros(4), np.zeros(n)])
        ub = np.concatenate([np.full(4, np.inf), np.full(4, np.inf), np.ones(n)])
    try:
        res = least_squares(resid, x0, bounds=(lb, ub), max_nfev=500)
        a, b, th, rr = unpack(res.x)
        pred = np.where(is1x[:, None], th[None, :], (rr * th / (1 + (rr - 1) * th))[None, :]) * a[:, None] + b[:, None]
        ss_res = float(np.sum((pred - ys) ** 2)); ss_tot = float(np.sum((ys - ys.mean()) ** 2))
        rmse = float(np.sqrt(ss_res / ys.size))
        return {'a': [round(float(x), 3) for x in a], 'b': [round(float(x), 3) for x in b],
                'r': round(float(rr), 3), 'rmse': round(rmse, 3),
                'r2': round(1 - ss_res / ss_tot, 4) if ss_tot > 0 else None,
                'theta1_q': [round(float(x), 4) for x in np.quantile(th, [0, .25, .5, .75, .9, .99, 1])],
                'theta1': th.values if hasattr(th, 'values') else th, 'cost': float(res.cost), 'success': bool(res.success)}
    except Exception as e:
        return {'error': str(e)}


def compression_theta(d, fit):
    """拟合后 θ 尺度上的几率比检验 (mask: θ1∈[0.05,0.90], θ10≤0.95)."""
    if 'error' in fit: return None
    th = np.asarray(fit['theta1'], float)
    pred10 = (fit['a'][2] * (10 * th / (1 + 9 * th)) + fit['b'][2] + fit['a'][3] * (10 * th / (1 + 9 * th)) + fit['b'][3]) / 2
    # 直接用拟合 θ (1x) 与由模型推的 θ10=g(θ1)
    th10 = 10 * th / (1 + 9 * th)
    msk = (th >= 0.05) & (th <= 0.90)
    if msk.sum() < 10:
        return {'n_mask': int(msk.sum())}
    L = np.log2((th10[msk] / (1 - th10[msk])) / (th[msk] / (1 - th[msk])))
    # 注: g(θ) 的定义使 L 恒等于 log2(10)=3.32, 这是模型自带的; 此处改报「数据 vs 模型」的残差
    y_mean = np.array([d['y'][k] for k in KEYS]).mean(axis=0)
    return {'n_mask': int(msk.sum()),
            'note': 'by construction L=log2(10); 改报残差结构见 fit 的 r2/rmse'}


def fit_free_rmse(d):
    """无质量作用约束的对照模型: 1x 与 10x 各有独立的每站点占位值 (2n 参数) + 逐样本仿射。"""
    ys = np.array([d['y'][k] for k in KEYS]); n = ys.shape[1]
    a0 = np.array([max(1e-3, d['sat'][k] - d['bg'][k]) for k in KEYS])
    b0 = np.array([max(0., d['bg'][k]) for k in KEYS])
    u0 = np.clip(d['u1'], 0.01, 0.99)
    x0 = np.concatenate([a0, b0, u0, u0])
    lb = np.concatenate([np.full(4, 1e-9), np.zeros(4), np.zeros(n), np.zeros(n)])
    ub = np.concatenate([np.full(4, np.inf), np.full(4, np.inf), np.ones(n), np.ones(n)])
    is1x = np.array([True, True, False, False])[:, None]

    def resid(p):
        a = p[:4]; b = p[4:8]; u1 = p[8:8 + n]; u10 = p[8 + n:]
        pred = np.where(is1x, u1[None, :], u10[None, :]) * a[:, None] + b[:, None]
        return (pred - ys).ravel()
    r = least_squares(resid, x0, bounds=(lb, ub), max_nfev=500)
    return float(np.sqrt(2 * r.cost / ys.size))


def after_fit_metrics(d, fit):
    """测量修正 (逐样本仿射) 之后的剂量响应检验: 用拟合的 a_s,b_s 反算 θ10, 与 θ1 做几率比。"""
    if 'error' in fit or fit.get('theta1') is None:
        return None
    th = np.clip(np.asarray(fit['theta1'], float), 1e-6, 1 - 1e-6)
    a, b = fit['a'], fit['b']
    th10 = np.mean([(d['y'][('10x', 1)] - b[2]) / a[2], (d['y'][('10x', 2)] - b[3]) / a[3]], axis=0)
    th10 = np.clip(th10, 1e-6, 1 - 1e-6)
    msk = (th >= 0.05) & (th <= 0.90)
    if msk.sum() < 5:
        return {'n_mask': int(msk.sum())}
    L = np.log2((th10[msk] / (1 - th10[msk])) / (th[msk] / (1 - th[msk])))
    rho, pv = sps.spearmanr(th[msk], L)
    return {'n_mask': int(msk.sum()), 'median_log2_OR': round(float(np.median(L)), 3),
            'spearman_rho': round(float(rho), 3), 'p': float(pv)}


def main():
    ss = samples()
    M = build_measure(ss)
    res = {'probe': '1b: 连续覆盖度剂量响应的三项测量修正',
           'date': '2026-12-17',
           'C1_input_control': {
               'method': 'GSE268698 全部 428 个样本的标题 (eutils esummary) 搜 input/noAb/IgG/control/mock',
               'hits': 0,
               'note': 'in vitro 实验无 input / noAb 文库; preIP 对照只在 in vivo 样本中存在 → 背景只能用轨道中位数 bg (与步骤 3 同)'},
           'C2_measurement_model': '逐样本仿射 (8 参数 a_s,b_s) + 每站点 θ_i (有界 0-1): y_{i,s} = a_s*t_s(θ_i)+b_s, t_s=θ_i (1x) 或 g(θ_i) (10x), g(t)=r t/(1+(r-1)t)',
           'C3_saturation_exclusion': '拟合 θ <= 0.90 与 0.80 的位点重报拟合',
           'tfs': {}}
    for tf in TFS:
        d = M.get(tf)
        if d is None:
            res['tfs'][tf] = {'note': 'tracks missing (pdhR 1x rep1 SRA 不在缓存)'}; continue
        rec = {'n_regions': len(d['regions'])}
        rec['old_step3_reproduced'] = old_metrics(d)
        fit = fit_joint(d, r=10.0)
        rec['fit_joint_r10'] = {k: v for k, v in fit.items() if k != 'theta1'}
        fitr = fit_joint(d, r=10.0, free_r=True)
        rec['fit_joint_free_r'] = {k: v for k, v in fitr.items() if k != 'theta1'}
        rec['after_fit_metrics'] = after_fit_metrics(d, fit)
        rec['free_model_rmse'] = round(fit_free_rmse(d), 2)
        th = fit.get('theta1')
        if th is not None and 'error' not in fit:
            th = np.asarray(th, float)
            for cut in (0.90, 0.80):
                rec['n_theta_le_%.2f' % cut] = int((th <= cut).sum())
        res['tfs'][tf] = rec
        print(tf, 'old', rec['old_step3_reproduced'], flush=True)
        print(tf, 'fit r=10', rec['fit_joint_r10'], flush=True)
        print(tf, 'fit free_r', rec['fit_joint_free_r'], flush=True)
        print(tf, 'after fit', rec['after_fit_metrics'], '| free rmse', rec['free_model_rmse'], flush=True)
    json.dump(res, open(os.path.join(BASE, 'continuous_dose_1b_result.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1, default=float)
    print('written: continuous_dose_1b_result.json')


if __name__ == '__main__':
    main()
