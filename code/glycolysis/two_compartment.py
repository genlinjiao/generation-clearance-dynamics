"""分区双房室模型 — 宿主肝 vs 肿瘤，KD+CPT1A 联合策略窗口定量。

对接: 书稿 12.8 节局限声明(单细胞模型无法定量肝生酮与 CPT1A 抑制的冲突)
     与第 5 章 F-channel / 5.5 药理学矛盾。

房室:
  血池(共享): GLC_B(血糖), FFA_B(脂肪酸), KB_B(酮体)
  肝(宿主):   FFA→β氧化→酮体生成→KB_B 出口(受药物剂量与选择性影响);
              糖异生防御血糖(glc_target)
  肿瘤:       双燃料——GLC_B→糖酵解(PDH 小份额, Warburg) +
              FFA_B→β氧化(CPT1A, 受药全量 D)→AcCoA 总输入即能量 J_T

干预参数:
  KD        fasting 内分泌轴(脂解动员)+血糖供应目标下调
  D ∈ [0,1] CPT1A 抑制剂量
  s ∈ [0,1] 药物选择性: 1=无选择性(肝肿瘤同伤), 0=完全肿瘤靶向

判据(相对 fasting 基线):
  肿瘤塌缩: J_T < 0.5 × J_T0
  宿主供酮: KB_B ≥ 0.5 × KB0
  治疗窗  : 两判据同时成立的 (KD, D, s) 组合

稳态求解: 小型 Euler(血池三变量, 弛豫秒级), t=600s 足够。
"""
import math

# ── 动力学常数(由单细胞模型 Warburg×Fasting 态校准) ──
KG = 0.10    # 肿瘤糖摄取半饱和 (mM)
KF = 0.20    # β氧化半饱和 (mM)
C_GLC = 0.005    # 肿瘤葡萄糖能量系数: 0.005·5/5.1 ≈ PDH 份额
C_FAO_T = 0.11   # 肿瘤 β氧化能量系数: 0.11·0.3/0.5 ≈ 8×BOX 份额
C_FAO_L = 0.10   # 肝 β氧化→酮体系数
K_HOST_KB = 0.5  # 宿主器官酮体消费(一阶)
FFA_RATE = 0.06  # 脂解速率(fasting 轴)
FFA_TARGET = 0.60
GLC_RATE = 0.01
T_END = 600.0
DT = 0.01


def simulate(glc_target=5.0, ffa_target=FFA_TARGET, D=0.0, s=1.0):
    """稳态求解两房室。D=CPT1A 抑制剂量, s=药物选择性。

    返回 (concs, fluxes): 血池三池稳态与关键通量。
    """
    glc, ffa, kb = 1.0, 0.3, 0.05  # 初值
    n = int(T_END / DT)
    for _ in range(n):
        # 肿瘤通量
        v_glc_t = C_GLC * glc / (KG + glc)
        v_fao_t = C_FAO_T * (1.0 - D) * ffa / (KF + ffa)
        # 肝通量
        v_fao_l = C_FAO_L * (1.0 - s * D) * ffa / (KF + ffa)
        # 血池导数
        d_glc = GLC_RATE * (glc_target - glc) - v_glc_t - 0.05 * glc
        d_ffa = FFA_RATE * (ffa_target - ffa) - v_fao_t - v_fao_l
        d_kb = v_fao_l - K_HOST_KB * kb
        glc = max(glc + d_glc * DT, 0.0)
        ffa = max(ffa + d_ffa * DT, 0.0)
        kb = max(kb + d_kb * DT, 0.0)
    j_t = v_glc_t + v_fao_t  # 肿瘤能量通量(AcCoA 输入)
    return ({"GLC_B": glc, "FFA_B": ffa, "KB_B": kb},
            {"J_glc_T": v_glc_t, "J_fao_T": v_fao_t, "J_KB_liver": v_fao_l,
             "J_T": j_t})


def window_scan():
    """扫描 (KD 强度 × 药物剂量 × 选择性), 输出治疗窗判定。

    基线: fasting(D=0)的 J_T0 与 KB0。
    判据: 肿瘤塌缩 J_T<0.5·J_T0; 宿主供酮 KB_B≥0.5·KB0。
    """
    _, f0 = simulate(glc_target=5.0, D=0.0)
    _, f_fast = simulate(glc_target=5.0, D=0.0, ffa_target=FFA_TARGET)
    j_t0 = f_fast["J_T"]
    c_ref, _ = simulate(glc_target=5.0, D=0.0)
    kb0 = c_ref["KB_B"]

    rows = []
    for kd, gt in [("KD off", 5.0), ("KD on", 1.0)]:
        for s in (1.0, 0.3):
            for D in (0.0, 0.25, 0.5, 0.75, 1.0):
                c, f = simulate(glc_target=gt, D=D, s=s)
                tumor_dead = f["J_T"] < 0.5 * j_t0
                host_ok = c["KB_B"] >= 0.5 * kb0
                verdict = ("治疗窗" if (tumor_dead and host_ok) else
                           "肿瘤存活" if not tumor_dead else "宿主受损")
                rows.append({
                    "kd": kd, "s": s, "D": D,
                    "glc": c["GLC_B"], "ffa": c["FFA_B"], "kb": c["KB_B"],
                    "J_T": f["J_T"],
                    "tumor_dead": tumor_dead, "host_ok": host_ok,
                    "verdict": verdict,
                })
    return rows


if __name__ == "__main__":
    rows = window_scan()
    hdr = (f"{'KD':<7}{'选择性s':>8}{'剂量D':>7}{'血糖':>8}{'FFA':>8}"
           f"{'酮体KB':>8}{'J_T':>9}{'肿瘤':>6}{'宿主':>6}{'  判定'}")
    print(hdr)
    print("-" * len(hdr))
    for r in rows:
        print(f"{r['kd']:<7}{r['s']:>8.1f}{r['D']:>7.2f}{r['glc']:>8.3f}"
              f"{r['ffa']:>8.3f}{r['kb']:>8.4f}{r['J_T']:>9.4f}"
              f"{'塌缩' if r['tumor_dead'] else '存活':>6}"
              f"{'达标' if r['host_ok'] else '受损':>6}  {r['verdict']}")
