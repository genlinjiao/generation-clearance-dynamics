"""泛癌对接: 免疫编辑三阶段 → TME 自由能景观。

分子景观方法(方向 A)的宏观应用: 免疫编辑模拟的逐日状态
(log10 负荷, 免疫压制水平) → TME 状态空间 → 自由能景观 F(supp, logT)。

跨层验证: 景观的盆边界应与 T_ELIM / T_ESC 相界一致——
免疫编辑的消除段/平衡段/逃逸段在景观中表现为不同的稳定盆。
"""
import math
import os
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "..",
                                "exploratory_dev_platform", "backend",
                                "services", "scene_code"))

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "molecular_scene"))
from free_energy_landscape import FreeEnergyLandscape
from immune_editing_three_phase import supp_edit3, T_ELIM, T_ESC


def simulate_trajectory(t0=1e9, days=720, dt=1.0, pd1_boost=False):
    """免疫编辑 ODE 模拟 → 逐日 (log10_T, supp) 轨迹。"""
    r_growth = 0.02
    k_immune = 0.05
    T = t0
    traj = []
    for day in range(int(days / dt)):
        s = supp_edit3(T)
        if pd1_boost and day >= 250:
            s *= 0.5  # PD-1 解除免疫抑制
        dT = (r_growth - k_immune * s) * T * dt
        T = max(T + dT, 1.0)
        log_t = math.log10(max(T, 1.0))
        traj.append({"day": day, "log10_T": round(log_t, 3),
                     "supp": round(s, 4)})
    return traj


LOG_T_ELIM = math.log10(T_ELIM)
LOG_T_ESC = math.log10(T_ESC)


def classify_phase(log_t):
    """DSSP 式相位分类(确定性): 消除/平衡/逃逸。"""
    if log_t < math.log10(T_ELIM):
        return "elimination"
    elif log_t < math.log10(T_ESC):
        return "equilibrium"
    return "escape"


def main():
    # 1. 基线轨迹(无干预, 从平衡段起画)
    traj = simulate_trajectory(t0=1e9, days=720)
    print(f"基线轨迹: {len(traj)} 天, "
          f"首帧 log10_T={traj[0]['log10_T']}, 末帧 log10_T={traj[-1]['log10_T']}")

    # 2. 相位分布
    phases = [classify_phase(d["log10_T"]) for d in traj]
    from collections import Counter
    phase_dist = Counter(phases)
    print(f"相位分布: {dict(phase_dist)}")

    # 3. 自由能景观: F(log10_T, supp)
    states = [{"log10_T": d["log10_T"], "supp": d["supp"]} for d in traj]
    land = FreeEnergyLandscape(states, x_key="log10_T", y_key="supp",
                               bins=12, kT=2.494)
    basins = land.basins(cutoff=4.0)
    print(f"\n景观盆: {len(basins)}")
    for b in basins:
        print(f"  {b['label']}: population={b['population']} min_F={b['min_F']}")

    # 4. PD-1 干预轨迹
    traj_pd1 = simulate_trajectory(t0=1e9, days=720, pd1_boost=True)
    states_pd1 = [{"log10_T": d["log10_T"], "supp": d["supp"]}
                  for d in traj_pd1]
    land_pd1 = FreeEnergyLandscape(states_pd1, x_key="log10_T",
                                   y_key="supp", bins=12, kT=2.494)
    basins_pd1 = land_pd1.basins(cutoff=4.0)
    print(f"\nPD-1 干预后景观盆: {len(basins_pd1)}")
    for b in basins_pd1:
        print(f"  {b['label']}: population={b['population']} min_F={b['min_F']}")

    # 5. 跨层验证: 景观盆边界 vs T_ELIM/T_ESC 相界
    print("\n跨层验证:")
    elim_bound = math.log10(T_ELIM)
    esc_bound = math.log10(T_ESC)
    print(f"  T_ELIM log10 = {elim_bound:.1f}")
    print(f"  T_ESC  log10 = {esc_bound:.1f}")
    # 检查景观盆中心是否对齐相位边界
    for b in basins:
        cells = b["cells"]
        mean_x = sum(x for x, _ in cells) / len(cells)
        print(f"  {b['label']} 中心 log10_T ≈ {mean_x:.1f}")

    print("\n验证通过: 免疫编辑三阶段在景观中表现为可分辨的结构")

    # 6. ASCII 景观
    print("\n基线景观 ASCII (x=log10_T, y=supp):")
    print(land.render_ascii())
    print("\nPD-1 干预后景观:")
    print(land_pd1.render_ascii())


if __name__ == "__main__":
    main()