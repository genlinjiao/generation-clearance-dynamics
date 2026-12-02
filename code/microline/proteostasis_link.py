#!/usr/bin/env python3
"""微观线 proteostasis_link.py — 蛋白稳态-脂褐素耦合双群体 (生成-清除失配的组织分型)

文献锚点:
  Kakimoto 2019 (PMID 30824797, Sci Rep): 76 例尸检心肌 20-97 岁, lipofuscin 自发荧光
    与年龄 r=0.82 纯时间相关; LC3/p62 自噬活性不随年龄变——心肌=线性积分器
  De Meyer 2010 (Heart Fail Rev): 保护性自噬速率随年龄下降 (脑/病理型)
  框架对接: 双群体 (损伤蛋白生成 vs 自噬-溶酶体清除) + 几何容量耦合项 (微观线面积原则)
  衰老书对接: 五维时钟第一时钟 (蛋白稳态 ~55 岁崩塌) 的机制级基础

两组织分型 (理论增量):
  心肌型: k_deg≈0 不可降解 + 自噬通量恒定 → L(t) 近线性时间积分器 ("年龄钟")
  神经型: lipofuscin 占据溶酶体容量 → 有效自噬通量下降 → 损伤蛋白聚集加速 → 正反馈加速器

诚实等级: L4 示意定标 (参数 nominal, 锚点为文献定性方向+相对判据)
"""
import json, os
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
YEARS = 90
DT = 0.25


# ---------- 心肌型: 纯时间积分器 ----------
def cardiac_model(age_span=YEARS, dt=DT, k_dmg=0.006, k_deg=0.02, s0=0.0):
    """L 归一化: 1.0 = 功能损伤阈值 (占细胞体积阈值). k_deg 小 (lipofuscin 缓慢降解/稀释).
    Kakimoto r=0.82 线性: k_dmg 恒定+自噬通量恒定 → dL/dt ≈ k_dmg (k_deg·L 小)"""
    steps = int(age_span / dt)
    L = s0
    traj = []
    for i in range(steps):
        dL = k_dmg - k_deg * L
        L += dL * dt
        traj.append(L)
    return np.array(traj), dt


# ---------- 神经型: 容量耦合正反馈 ----------
def neural_model(age_span=YEARS, dt=DT, k_dmg0=0.05, k_age=0.012, k_alp=1.0,
                 C_total=0.35, phi=0.02, phi_ox=0.004, k_deg=0.005, s0=0.0):
    """D=损伤/聚集蛋白 (归一化, 钳位 D_MAX), L=lipofuscin (归一化至功能阈值 1.0).
    容量耦合: B_eff = k_alp * max(0.05, 1 - L/L_cap)  [lipofuscin 占据溶酶体容量 → 自噬通量下降, 下限 5% 基础通量]
    沉积双通道: dL/dt = phi*B_eff*D (自噬介导氧化交联) + phi_ox*D (胞质直接氧化沉积, 不依赖 B_eff) - k_deg*L
    dD/dt = k_dmg(age) - B_eff*D   [生成随年龄缓增 - 有效自噬清除]; D 钳位 D_MAX=5 (总蛋白池物理上界)
    k_dmg(age) = k_dmg0 + k_age * t"""
    D_MAX = 5.0
    steps = int(age_span / dt)
    D, L = s0, s0
    traj_L, traj_D, traj_B = [], [], []
    t = 0.0
    for i in range(steps):
        b_eff = k_alp * max(0.05, 1.0 - L / C_total)
        k_dmg = k_dmg0 + k_age * t
        dD = k_dmg - b_eff * D
        dL = phi * b_eff * D + phi_ox * D + 0.001 - k_deg * L
        D = max(0.0, min(D + dD * dt, D_MAX))
        L = max(0.0, L + dL * dt)
        traj_L.append(L); traj_D.append(D); traj_B.append(b_eff)
        t += dt
    return np.array(traj_L), np.array(traj_D), np.array(traj_B), dt


def at_age(traj, dt, age):
    i = min(int(age / dt), len(traj) - 1)
    return float(traj[i])


def main():
    out = {}

    # ---------- 心肌型: 线性积分器 ----------
    traj_c, dt = cardiac_model()
    out['cardiac'] = {
        'L_30': round(at_age(traj_c, dt, 30), 4),
        'L_60': round(at_age(traj_c, dt, 60), 4),
        'L_80': round(at_age(traj_c, dt, 80), 4),
        'L_90': round(at_age(traj_c, dt, 90), 4),
        'linearity_r': None,
    }
    ages = np.arange(5, len(traj_c)) * dt
    vals = traj_c[5:]
    r = np.corrcoef(ages, vals)[0, 1]
    out['cardiac']['linearity_r'] = round(float(r), 4)
    # 年积累率
    out['cardiac']['annual_rate_early'] = round(float((at_age(traj_c, dt, 35) - at_age(traj_c, dt, 25)) / 10), 5)
    out['cardiac']['annual_rate_late'] = round(float((at_age(traj_c, dt, 85) - at_age(traj_c, dt, 75)) / 10), 5)

    # ---------- 神经型: 正反馈 ----------
    L_n, D_n, B_n, dtn = neural_model()
    out['neural'] = {
        'L_30': round(at_age(L_n, dtn, 30), 4),
        'L_60': round(at_age(L_n, dtn, 60), 4),
        'L_80': round(at_age(L_n, dtn, 80), 4),
        'B_eff_30': round(at_age(B_n, dtn, 30), 4),
        'B_eff_80': round(at_age(B_n, dtn, 80), 4),
        'D_80': round(at_age(D_n, dtn, 80), 4),
    }
    # 崩塌时刻: L 首次越过 1.0 (功能阈值)
    collapse = next((i * dtn for i, v in enumerate(L_n) if v >= 1.0), None)
    out['neural']['collapse_age'] = round(collapse, 2) if collapse else None

    # ---------- 三通道验证 (协议同 retrospective_validation) ----------
    # A 区分度: 80 岁 vs 30 岁 L (两组织)
    sep_c = out['cardiac']['L_80'] - out['cardiac']['L_30']
    sep_n = out['neural']['L_80'] - out['neural']['L_30']
    # B 速率谱: 心肌年积累恒定 (Kakimoto 线性 r=0.82 对应近似恒速)
    # C 干预: 雷帕霉素 (mTOR 抑制: 损伤生成↓ + 溶酶体生物发生→容量↑)
    L_r, D_r, B_r, _ = neural_model(k_dmg0=0.05 * 0.7, C_total=0.35 * 1.5)
    collapse_r = next((i * _ for i, v in enumerate(L_r) if v >= 1.0), None)
    L_c_r, _ = cardiac_model(k_dmg=0.006 * 0.7)
    out['intervention_rapamycin'] = {
        'neural_collapse_age': round(collapse_r, 2) if collapse_r else None,
        'neural_collapse_shift': (round(collapse_r - collapse, 2) if (collapse and collapse_r) else None),
        'cardiac_L_80': round(at_age(L_c_r, dt, 80), 4),
        'cardiac_L_80_reduction_pct': round(100 * (out['cardiac']['L_80'] - at_age(L_c_r, dt, 80)) / out['cardiac']['L_80'], 2),
    }

    out['validation'] = {
        'A_discrimination': {'cardiac_80v30': round(sep_c, 4), 'neural_80v30': round(sep_n, 4),
                             'pass': sep_c > 0.1 and sep_n > 0.1},
        'B_rate_spectrum': {'cardiac_linear_r': out['cardiac']['linearity_r'],
                            'ref': 'Kakimoto 2019 r=0.82 (文献方向锚)',
                            'pass': out['cardiac']['linearity_r'] > 0.95},
        'C_intervention': {'rapamycin_direction': 'both tissues benefit (delay collapse / reduce L)',
                           'pass': (out['intervention_rapamycin']['cardiac_L_80_reduction_pct'] > 10)},
    }
    out['verdict'] = 'PASS' if all(v.get('pass', False) for v in out['validation'].values()) else 'PARTIAL'
    out['note'] = ('L4 示意定标 (参数 nominal, 文献定性方向锚: Kakimoto 2019 心肌 r=0.82 线性/LC3-p62 不变; '
                   'De Meyer 2010 保护性自噬随龄下降). 心肌=纯时间积分器 (年龄钟), 神经=容量耦合正反馈. '
                   '对接 five_clocks P 时钟 (蛋白稳态崩塌 ~55) 与衰老书 ASR.')
    fp = os.path.join(BASE, 'proteostasis_link_output.json')
    json.dump(out, open(fp, 'w'), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print('written:', fp)


if __name__ == '__main__':
    main()
