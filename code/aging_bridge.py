#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""ag 双源并联桥(思想站点《超越指数》§5.1 阶段 1-4)。

  阶段 1(并行): ag_dual()——查表值 vs ODE 值双输出, 调用点不切换
  阶段 2(对照): phase2_consistency()——无干预一致性校验(个体版)
  阶段 3(切换): ag_for_person()——有生活方式档案者切 ODE 源, 查表回退
  阶段 4(回归): 44 条件机制层零触碰(静态 import ag_from_age 不变),
              retrospective --conditions 40/40 保绿验证

个体档案(aging_profiles.json): person → 生活方式干预(运动/药物乘数)+
aging_source("ode"/"table")。生活方式积分语义: 干预历史以常值乘数近似
(分段常值), ODE 积分给出个体生物学年龄对实际年龄的偏移。
"""
import io
import json
import os
import math

import bone_mechanistic
from aging_ode import AgingODE, calibrate

_PROFILE_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "aging_profiles.json")
_CAL = None


def _cal():
    """定标参数缓存(Gompertz 一致性已 PASSED, rmse_log 0.304)。"""
    global _CAL
    if _CAL is None:
        _CAL = calibrate()["params"]
    return _CAL


def ag_from_ode(age_now, intervention=None, age_start=50.0):
    """ODE 源 ag = ratio(age_start)/ratio(age_now)。

    intervention: 生活方式乘数 dict(如 {"regen_mult": 2.5} 运动),
    以常值近似积分历史——生活方式积分语义的最简实现。
    与 ag_from_age 同锚: ag(50) = 1.0。
    """
    m = AgingODE(params=_cal(), intervention=intervention or {})
    r_ref = m.ratio_at(age_start)
    r_now = m.ratio_at(age_now)
    return r_ref / r_now


def ag_dual(age, frailty=1.0, intervention=None, age_start=50.0):
    """阶段 1: 双源对照输出(查表 vs ODE), 调用点记录双值不切换。"""
    table = bone_mechanistic.ag_from_age(age, frailty)
    ode = ag_from_ode(age, intervention, age_start)
    return {"age": age, "frailty": frailty,
            "table": round(table, 3), "ode": round(ode, 3),
            "delta": round(ode - table, 3),
            "ode_vs_table": round(ode / table, 3) if table else None,
            "intervention": dict(intervention or {})}


def phase2_consistency(ages=(50, 60, 70, 80, 90), frailty=1.0):
    """阶段 2: 无干预一致性校验——ag_from_ode vs ag_from_age 对照表。

    无 I(t) 个体语义 = 无生活方式记录者, 应近似查表(欠一致处即
    ODE 轻加速的诚实差异, 见思想站点可证伪预测 1)。
    """
    rows = []
    for a in ages:
        d = ag_dual(a, frailty)
        d["consistent"] = bool(abs(d["delta"]) / max(d["table"], 1e-6) < 0.5)
        rows.append(d)
    n_ok = sum(1 for r in rows if r["consistent"])
    return {"rows": rows, "consistent_n": n_ok, "total": len(rows),
            "passed": bool(n_ok >= len(rows) - 1),   # 允许 1 点轻加速差异
            "note": "ODE 后期轻加速为可证伪预测 1 的模型化差异(诚实保留)"}


# ---------- 阶段 3: 个体档案与切换 ----------

def _load_profiles():
    if os.path.exists(_PROFILE_PATH):
        try:
            with io.open(_PROFILE_PATH, encoding="utf-8") as f:
                return json.load(f)
        except (ValueError, OSError):
            return {}
    return {}


def _save_profiles(prof):
    with io.open(_PROFILE_PATH, "w", encoding="utf-8") as f:
        json.dump(prof, f, ensure_ascii=False, indent=1)


def set_person_lifestyle(person, intervention, since_age=50.0,
                         aging_source="ode", note=""):
    """阶段 3 数据源: 记录个体生活方式干预(运动/药物/热量限制乘数)。

    intervention 例: {"regen_mult": 2.5} (规律运动)
                     {"sen_mult": 0.7} (雷帕霉素)
                     联合: {"regen_mult": 2.5, "sen_mult": 0.7, ...}
    """
    prof = _load_profiles()
    prof[person] = {"intervention": dict(intervention),
                    "since_age": since_age, "aging_source": aging_source,
                    "note": note, "updated": "now"}
    _save_profiles(prof)
    return {"ok": True, "person": person, "aging_source": aging_source}


def clear_person(person):
    prof = _load_profiles()
    if person in prof:
        prof.pop(person)
        _save_profiles(prof)
    return {"ok": True, "removed": person}


def ag_for_person(person, age, frailty=1.0, age_start=50.0):
    """阶段 3 统一入口: 有 ODE 档案者用生活方式积分, 否则查表回退。

    返回 (ag_value, source)。"""
    prof = _load_profiles().get(person)
    if prof and prof.get("aging_source") == "ode":
        ag = ag_from_ode(age, prof.get("intervention"), age_start)
        return ag * frailty, "ode"
    return bone_mechanistic.ag_from_age(age, frailty), "table"


def phase4_regression_report():
    """阶段 4: 双源对照报告(44 条件机制层零触碰验证的展示层)。"""
    rows = []
    for age in (50, 60, 70, 80):
        rows.append(ag_dual(age))
    # 有干预个体示例(生活方式积分使 ag 偏离查表=年轻化)
    set_person_lifestyle("示例_运动者", {"regen_mult": 2.5})
    ag_ex, src = ag_for_person("示例_运动者", 70)
    clear_person("示例_运动者")
    return {"dual_table": rows,
            "person_demo": {"age": 70, "ag": round(ag_ex, 3), "source": src},
            "mechanism_layer_touched": False,
            "note": "44 条件机制层静态 import ag_from_age 零改动——回归保绿由"
                    " retrospective --conditions 独立验证"}


def _demo():
    print("=== 阶段 1: ag_dual 双源对照 ===")
    for age in (50, 65, 80):
        d = ag_dual(age, intervention={"regen_mult": 2.5})
        print(f"  age {age}: table={d['table']:.2f} ode={d['ode']:.2f} "
              f"(运动者 ode/table={d['ode_vs_table']})")
    print("\n=== 阶段 2: 无干预一致性校验 ===")
    r2 = phase2_consistency()
    print(f"  passed={r2['passed']} consistent={r2['consistent_n']}/{r2['total']}")
    for r in r2["rows"]:
        print(f"  age {r['age']}: table={r['table']:.2f} ode={r['ode']:.2f} "
              f"consistent={r['consistent']}")
    print("\n=== 阶段 3: 个体切换 ===")
    set_person_lifestyle("王运动", {"regen_mult": 2.5})
    ag_v, src = ag_for_person("王运动", 70)
    ag_t, src_t = ag_for_person("陌生人", 70)
    print(f"  王运动(有档案) 70 岁: ag={ag_v:.2f} source={src}")
    print(f"  陌生人(无档案) 70 岁: ag={ag_t:.2f} source={src_t}")
    clear_person("王运动")
    print("\n=== 阶段 4: 回归报告 ===")
    r4 = phase4_regression_report()
    print(f"  机制层触碰: {r4['mechanism_layer_touched']} "
          f"(静态 import 零改动, 回归由 --conditions 独立验证)")


if __name__ == "__main__":
    _demo()