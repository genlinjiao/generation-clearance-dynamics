#!/usr/bin/env python3
"""sigma_family6_degeneracy_test2.py — 六族纲领·族6检2：rule v2 样本外检验。

检验内容（族6检1 毕业记录的 validation_path）：三个新章（花对称/木质部栓塞/
果实爆裂——均不在检 1 样本内）计算 D，用检后登记的 rule v2 做**样本外**判定：

  rule v2（burden 主导）：密 if (burden==1 and D<0.15) ; 中 if (burden==1 and D>=0.15)
                          ; 疏 if (burden==0)

检前预登记（先于任何数字）：
  - 花对称：burden=1（CYCLOIDEA/TCP 类两侧化机器），文献分箱=中
    （CYC/DIV/RAD/DRIF 等网络明确但对称状态频繁转移，家族数 3-5 居中）
  - 木质部栓塞：burden=0（坑膜=通用细胞壁沉积，无专属"抗栓塞基因家族"），
    文献分箱=疏
  - 果实爆裂：burden=0（bilayer 张力=生长标度+干燥物理自执行；弹射散播多源
    独立演化、无共同基因家族），文献分箱=疏

模型（L4，尽量复用机制库函数）：
  A 花对称（自建最小传粉-专一化权衡）：U(β)=λ0+s·β/(1+β)−c·β²，β∈[0,3] 线性格
  B 木质部栓塞（复用库 plc/k_actual）：U(psi50)=kmax(psi50)·(1−PLC_midday/100)，
    kmax=exp(0.25·psi50)（安全-效率权衡），psi50∈[-6,-0.5]
  C 果实爆裂（复用库 strain_energy/v0/range）：U(Δε)=45° 射程，Δε∈[0.005,0.2] 对数格
    （单调边界最优——物理最大化型，D 检验其近优带宽度）

输出: sigma_family6_degeneracy_test2_output.json
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def bucket_v2(D, burden):
    if burden == 0:
        return '疏'
    return '密' if D < 0.15 else '中'


# ---------- A 花对称 ----------
def flower_grid():
    b = np.linspace(0.0, 3.0, 301)
    U = 1.0 + 2.0 * b / (1.0 + b) - 0.8 * b * b
    return b, U


# ---------- B 木质部栓塞（复用库） ----------
def embolism_grid():
    import xylem_embolism as xe
    psi50 = np.linspace(-6.0, -0.5, 220)
    U = np.array([xe.kmax_eff(p) * (1 - xe.plc(-3.0, psi50=p) / 100.0)
                  if hasattr(xe, 'kmax_eff') else
                  float(np.exp(0.25 * p)) * (1 - xe.plc(-3.0, psi50=p) / 100.0)
                  for p in psi50])
    return psi50, U


# ---------- C 果实爆裂（复用库） ----------
def ejection_grid():
    import seed_ejection as se
    deps = np.geomspace(0.005, 0.2, 160)
    Us = []
    for d in deps:
        v0 = se.v0_from_energy(u=se.strain_energy(delta_eps=d))
        Us.append(se.range_vacuum(v0, 45.0))
    return deps, np.array(Us)


def degeneracy(U, eps=0.05):
    U = np.asarray(U)
    return float((U >= (1 - eps) * U.max()).mean()), float(U.max())


def main():
    regs = [
        dict(chapter='图案形成-花对称（两侧化）', burden=1, literature_bin='中',
             lit_note='CYC/DIV/RAD/DRIF 等家族明确但对称状态频繁转移（预登记）'),
        dict(chapter='输运失稳-木质部栓塞', burden=0, literature_bin='疏',
             lit_note='坑膜=通用细胞壁沉积，无专属家族（预登记）'),
        dict(chapter='散播-果实爆裂', burden=0, literature_bin='疏',
             lit_note='bilayer 物理自执行；弹射散播多源独立演化（预登记）'),
    ]

    b, U = flower_grid()
    D, Ustar = degeneracy(U)
    regs[0]['D'] = round(D, 4)
    regs[0]['optimum'] = {'beta*': round(float(b[U.argmax()]), 2)}

    p, U = embolism_grid()
    D, Ustar = degeneracy(U)
    regs[1]['D'] = round(D, 4)
    regs[1]['optimum'] = {'psi50*': round(float(p[U.argmax()]), 2)}

    dgrid, U = ejection_grid()
    D, Ustar = degeneracy(U)
    regs[2]['D'] = round(D, 4)
    regs[2]['optimum'] = {'deps*': round(float(dgrid[U.argmax()]), 4),
                          'note': '单调边界最优（物理最大化型）'}

    for r in regs:
        r['v2_predicted'] = bucket_v2(r['D'], r['burden'])
        r['match'] = r['v2_predicted'] == r['literature_bin']

    n_match = sum(r['match'] for r in regs)
    verdict = ('PASS-out-of-sample' if n_match == len(regs) else
               'PARTIAL' if n_match else 'FAIL')
    out = {
        'date': '2026-10-11',
        'test': '族6检2 rule v2 样本外检验（3 新章，均不在检 1 样本内）',
        'rule_v2': '密 if (burden==1 and D<0.15) ; 中 if (burden==1 and D>=0.15) ; 疏 if (burden==0)',
        'chapters': regs,
        'summary': {'match': n_match, 'total': len(regs)},
        'verdict': verdict,
        'conclusion': ('v2 全命中——样本外通过，可升格为律的操作化定版（记台账）'
                       if verdict == 'PASS-out-of-sample' else
                       '样本外未全命中——v2 继续保持 post-hoc 身份，失配项驱动下一轮精化'),
    }
    path = os.path.join(HERE, 'sigma_family6_degeneracy_test2_output.json')
    json.dump(out, open(path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    print(f"{'章':<16} {'D':>8} {'burden':>6} {'v2预测':>4} {'文献':>4} {'命中':>4}")
    for r in regs:
        print(f"{r['chapter']:<16} {r['D']:>8.4f} {r['burden']:>6} "
              f"{r['v2_predicted']:>4} {r['literature_bin']:>4} {str(r['match']):>4}")
    print('判定:', verdict)
    print('输出:', path)


if __name__ == '__main__':
    main()
