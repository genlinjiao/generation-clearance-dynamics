#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""微观线第四块: 表观遗传 E 环机制级 (miR-29→DNMT3 链, M 环 ROS 上游接口)。

  对接:
    five_clocks.py E 方程 (k_e·I·(1-E) - k_drift·(age-20)/75·E - k_e_sen·S·E) 的机制级实现;
    级联锚: E 穿 0.55 ~60 岁 (表观漂移越界);
    上游接口: M 环 (mtqc_clock) ROS(t) → miR-29 诱导 → DNMT3 抑制 → 甲基化维护失衡。

  机制链 (文献: miR-29 靶向 DNMT3A/3B, Viglione 2026 海马 miR-29-DNA 甲基化;
          miR-29 随龄升; M 环 ROS→miR 应激同源):
    mi29 = miR-29 (ROS 诱导 + 年龄本底↑)
    D_eff = DNMT3 有效活性 ∝ 1/(1+mi29/K)   [miR-29 翻译抑制]
    E = 甲基化模式保真度 (Horvath 型功能读数, 0-1)
      dE/dt = k_maint·D_eff·(1−E) − k_drift·ROS·mi29·E
              [主动维护恢复]    [漂移损伤 (ROS×miR-29 协同)]

  正反馈: E↓ → (M 环上游 ROS 相对项) mi29↑ → D_eff↓ → E↓↓  (经上游 ROS 间接放大)

  干预: miR-29 antagomir (研究级, mi29×0.5) + NMN (M 环上游 ROS↓ 经接口传导)。
  判据 (five_clocks 级联): E 穿 0.55 ≈ 60 岁 (55-65 带内)。
"""
import json
import numpy as np
from mtqc_clock import simulate as mtqc_simulate, YEARS

K = dict(
    k_ros_mi=0.55,   # ROS → miR-29 诱导系数 (与 mtqc 同源应激响应)
    mi_base=0.06,    # miR-29 年龄本底 (独立于 ROS 的缓升)
    K_mi=0.55,       # miR-29 → DNMT3 抑制半效常数
    k_maint=2.0,     # DNMT3 甲基化维护速率 (定标: E 穿 0.55 ≈ 61 岁)
    k_drift=0.85,    # ROS×miR-29 协同漂移损伤 (定标: E30≈0.71)
)

YEARS = np.arange(0, 100.0, 0.25)


def simulate(ros_by_year, years=100.0, antagomir=False, nmn=False,
             mod=None, mi0=0.08, E0=0.95, t0=0.0, return_state=False,
             steps=None):
    """ros_by_year: M 环 ROS 轨迹 (int 键); 返回 mi29/D_eff/E 轨迹。

    分段与外源调制钩子 (network_sim L1 重写注入点; 全部缺省时逐位向后兼容):
      mi0/E0/t0          从任意年龄与状态续算 (缺省 0.08/0.95/0.0 = 原版初值)
      mod["drift_mult"]  = callable(t, e) -> float  # 乘在漂移项 k_drift*ros*mi29*E (C->E/G->E 边)
      return_state=True  返回 (dict, mi29_final, E_final) 供分段链式取末态
    """
    k_ros_mi = K["k_ros_mi"] * (0.75 if nmn else 1.0)  # NMN 上游 ROS↓ 经接口传导
    mi_base = K["mi_base"]
    K_mi = K["K_mi"]
    k_maint = K["k_maint"]
    k_drift = K["k_drift"]
    m_drift = (mod or {}).get("drift_mult")
    mi29, E = mi0, E0
    dt = 0.05
    ts, mi_s, de_s, E_s = [t0], [mi29], [1.0], [E]
    t = t0
    steps = int(years / dt) if steps is None else int(steps)
    for i in range(steps):
        yr = int(t)
        ros = ros_by_year.get(yr, ros_by_year.get(max(ros_by_year), 0.3))
        mi29 = mi29 * (0.5 if antagomir and t >= 55 else 1.0)  # 55 岁起 antagomir 抑制半量
        dmi = k_ros_mi * ros + mi_base * (1 + t / 100.0) - 0.30 * mi29
        mi29 = max(0.0, mi29 + dmi * dt)
        d_eff = 1.0 / (1.0 + mi29 / K_mi)
        drift = k_drift * ros * mi29
        if m_drift is not None:
            drift = drift * m_drift(float(t), E)
        dE = k_maint * d_eff * (1.0 - E) - drift * E
        E = max(0.0, min(E + dE * dt, 1.0))
        t += dt
        if abs(t - round(t)) < dt / 2:
            ts.append(int(round(t)))
            mi_s.append(mi29); de_s.append(d_eff); E_s.append(E)
    idx = {y: i for i, y in enumerate(ts)}
    out = dict(ts=ts, mi=mi_s, d_eff=de_s, E=E_s, idx=idx)
    if return_state:
        return out, mi29, E
    return out


def collapse(E_s, idx, thresh=0.55):
    for y in sorted(idx):
        if idx[y] < len(E_s) and E_s[idx[y]] < thresh:
            return y
    return None


def dnam_age(E_value, age_actual=None, ros_by_year=None):
    """E 值 → DNAm 年龄 (Horvath 型轨迹反查, five_clocks 生物学年龄语义同构)。

    成人降段 (t>=20, E 单调降) 反查: 使 E_std(t')=E_value 的 t' 即 DNAm age。
    age_actual 给定时返回 age_acceleration = DNAm − 实际 (加速衰老 >0 / 年轻化 <0)。
    干预轨迹 E 更高 → 反查 t' 更小 → DNAm age 更低 (年轻化)。
    """
    if ros_by_year is None:
        ros_by_year = {int(t): float(v) for t, v in zip(YEARS, mtqc_simulate()["ROS"])}
    std = simulate(ros_by_year)
    E_std = np.asarray(std["E"], dtype=float)
    ts = np.asarray(std["ts"], dtype=float)
    adult = ts >= 20.0
    e_seg = E_std[adult]
    t_seg = ts[adult]
    imin = int(np.argmin(e_seg))
    e_seg = e_seg[:imin + 1]
    t_seg = t_seg[:imin + 1]
    e_sorted = e_seg[::-1]
    t_sorted = t_seg[::-1]
    e_clamped = max(min(float(E_value), float(e_sorted[-1])), float(e_sorted[0]))
    dnam = float(np.interp(e_clamped, e_sorted, t_sorted))
    out = {"E": round(float(E_value), 4), "dnam_age": round(dnam, 1)}
    if age_actual is not None:
        out["age_actual"] = age_actual
        out["age_acceleration"] = round(dnam - age_actual, 1)
    return out


def main():
    ros_nat = {int(t): float(v) for t, v in zip(YEARS, mtqc_simulate()["ROS"])}
    ros_iv = {int(t): float(v) for t, v in zip(YEARS, mtqc_simulate(nmn=True)["ROS"])}

    out = {}
    nat = simulate(ros_nat)
    iv = simulate(ros_iv, antagomir=True, nmn=True)

    def at(tr, y, key="E"):
        i = tr["idx"].get(y)
        return round(tr[key][i], 4) if i is not None else None

    for y in (30, 60, 80):
        out[f"E_{y}"] = at(nat, y)
        out[f"E_{y}_intervened"] = at(iv, y)
    out["miR29_30"] = at(nat, 30, "mi")
    out["miR29_80"] = at(nat, 80, "mi")
    out["DNMT_eff_30"] = at(nat, 30, "d_eff")
    out["DNMT_eff_80"] = at(nat, 80, "d_eff")
    out["collapse_age"] = collapse(nat["E"], nat["idx"])
    out["collapse_age_intervened"] = collapse(iv["E"], iv["idx"])
    out["shift_yr"] = (None if out["collapse_age_intervened"] is None
                       else out["collapse_age_intervened"] - out["collapse_age"])

    disc = ((out["E_30"] or 0) - (out["E_60"] or 0)) / max(out["E_30"] or 1e-9, 1e-9)
    def std_nat_at(y):
        i = nat["idx"].get(y)
        return nat["E"][i] if i is not None else None

    ch = dict(
        A_discrimination=dict(E_30=out["E_30"], E_60=out["E_60"],
                              separation=round(disc, 3),
                              pass_=bool(disc >= 0.15)),
        B_cascade=dict(collapse_age=out["collapse_age"], target_band=(55.0, 65.0),
                       pass_=bool(out["collapse_age"] is not None and
                                  55.0 <= out["collapse_age"] <= 65.0)),
        C_intervention=dict(collapse_shift=out["shift_yr"],
                            E_80_intervened=out["E_80_intervened"],
                            pass_=bool(out["collapse_age_intervened"] is None
                                       or (out["shift_yr"] is not None and
                                           out["shift_yr"] >= 3.0))),
    )
    # Horvath 对接: E → DNAm age (自洽性: 标准轨迹 60 岁 → DNAm≈60)
    out["dnam_selfcheck_60"] = dnam_age(std_nat_at(60), age_actual=60)
    out["dnam_intervened_60"] = dnam_age(at(iv, 60), age_actual=60)
    out["validation"] = ch
    out["verdict"] = "PASS" if all(c["pass_"] for c in ch.values()) else (
        "PARTIAL" if any(c["pass_"] for c in ch.values()) else "FAIL")
    out["note"] = ("E 环机制链: ROS(M 环接口)→miR-29↑→DNMT3A/B 翻译抑制→甲基化维护失衡→"
                   "漂移累积 E↓; 文献锚: miR-29 靶向 DNMT3A/B (PMID 42120714 海马 miR-29-"
                   "DNA 甲基化), miR-29 随龄升; 级联锚: five_clocks E 穿 0.55 ~60 岁; "
                   "干预: miR-29 antagomir(研究级)+NMN 上游传导")

    fp = "epi_clock_output.json"
    json.dump(out, open(fp, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("written:", fp)


if __name__ == "__main__":
    main()
