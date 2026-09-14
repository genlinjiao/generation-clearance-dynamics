import gerd_mechanistic
import asthma_mechanistic
import rheuma_mechanistic
import depression_mechanistic
import cirrhosis_mechanistic
import stroke_mechanistic
import dfu_mechanistic
import falls_mechanistic
import pressure_ulcer_mechanistic
import dysphagia_mechanistic
import osa_mechanistic
import constipation_mechanistic
import incontinence_mechanistic
import ruti_mechanistic
import frailty_mechanistic
import af_mechanistic
import ipf_mechanistic
import epilepsy_mechanistic
import myopia_mechanistic
import caries_mechanistic
import dr_mechanistic
import insomnia_mechanistic
import presbycusis_mechanistic
import amd_mechanistic
import cognitive_mechanistic
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""二十一器官统一 Timeline — 同一 ASR 时钟驱动的多器官相位日历。

整合十九机制层条件(bone/diabetes/plaque/ckd/nash/urate/oa/sarcopenia/fracture/nash_fibrosis/chf/copd/bp/thyroid/anemia/glaucoma/obesity/peptic_ulcer/parkinson/chronic_pain)的 aging_trajectory,
同一 ag ← ASR(age, frailty) 衰老时钟逐岁驱动, 产出:
  1. 多器官轨迹(各器官状态量随年龄)
  2. 相变日历(各器官"跌入"事件按年龄排序——生命相位日历)
  3. 年龄快照(某岁全器官状态)

核心语义: 二十五条件共享同一衰老时钟——同一 ASR 衰减在不同器官表现为
不同相变(可逆转/病程依赖/不可逆可延缓/第二打击/metastable zone),
相变序列即"衰老在体内的展开顺序"。frailty(二次打击乘子)整体前移
所有相变年龄。
"""
import bone_mechanistic
import diabetes_mechanistic
import plaque_mechanistic
import ckd_mechanistic
import nash_mechanistic
import urate_mechanistic
import oa_mechanistic
import sarcopenia_mechanistic
import fracture_mechanistic
import chf_mechanistic
import copd_mechanistic
import bp_mechanistic
import thyroid_mechanistic
import anemia_mechanistic
import glaucoma_mechanistic
import obesity_mechanistic
import ulcer_mechanistic
import parkinson_mechanistic
import chronic_pain_mechanistic

# 器官注册表: aging 所在模块 / 显示名 / 单位 / 状态量索引(trajectory 元组) /
# 相变事件语义 / fall 布尔字段位置
ORGANS = {
    "bone":     {"module": bone_mechanistic,     "label": "骨密度",
                 "unit": "g/cm²", "val_idx": 1, "flag_idx": 2,
                 "fall_event": "不可逆丢失相位(OC 主导)",
                 "healthy_flag": False},
    "diabetes": {"module": diabetes_mechanistic, "label": "β 细胞功能",
                 "unit": "%HbA1c", "val_idx": 1, "flag_idx": 2,
                 "fall_event": "β 细胞衰竭(去分化)",
                 "healthy_flag": False},
    "plaque":   {"module": plaque_mechanistic,   "label": "颈动脉斑块",
                 "unit": "mm", "val_idx": 1, "flag_idx": 3,
                 "fall_event": "易损化(炎症主导)",
                 "healthy_flag": False},
    "ckd":      {"module": ckd_mechanistic,      "label": "肾功能",
                 "unit": "eGFR", "val_idx": 1, "flag_idx": 3,
                 "fall_event": "加速下滑通道(G4)",
                 "healthy_flag": False},
    "nash":     {"module": nash_mechanistic,     "label": "肝脏",
                 "unit": "%脂肪", "val_idx": 1, "flag_idx": 3,
                 "fall_event": "NASH 相(第二打击)",
                 "healthy_flag": False},
    "urate":    {"module": urate_mechanistic,    "label": "尿酸",
                 "unit": "mg/dL", "val_idx": 1, "flag_idx": 3,
                 "fall_event": "结晶化(metastable zone)",
                 "healthy_flag": False},
    "oa":       {"module": oa_mechanistic,       "label": "关节间隙",
                 "unit": "mm", "val_idx": 1, "flag_idx": 3,
                 "fall_event": "结构崩塌(软骨降解正环)",
                 "healthy_flag": False},
    "sarcopenia": {"module": sarcopenia_mechanistic, "label": "肌肉量",
                   "unit": "cm²", "val_idx": 1, "flag_idx": 3,
                   "fall_event": "合成抵抗(mTOR 钝化)",
                   "healthy_flag": False},
    "fracture": {"module": fracture_mechanistic, "label": "骨折风险",
                 "unit": "%10yr", "val_idx": 1, "flag_idx": None,
                 "fall_event": "脆性骨折事件相变(达治疗阈)",
                 "healthy_flag": False},
    "nash_fibrosis": {"module": nash_mechanistic,
                      "label": "肝纤维化",
                      "unit": "fib", "val_idx": 1, "flag_idx": 2,
                      "fall_event": "F2 间隔纤维化(合成抵抗)",
                      "healthy_flag": False},
    "ckd_mech": {"module": ckd_mechanistic,
                 "label": "肾功能(机制层)",
                 "unit": "eGFR", "val_idx": 1, "flag_idx": 3,
                 "fall_event": "加速下滑通道(G4, 机制层)",
                 "healthy_flag": False},
    "chf":      {"module": chf_mechanistic,      "label": "心脏",
                 "unit": "EF%", "val_idx": 1, "flag_idx": 3,
                 "fall_event": "失代偿(EF<40 重构加速)",
                 "healthy_flag": False},
    "copd":     {"module": copd_mechanistic,     "label": "肺功能",
                 "unit": "FEV1%", "val_idx": 1, "flag_idx": 3,
                 "fall_event": "GOLD3+频繁加重表型",
                 "healthy_flag": False},
    "bp":       {"module": bp_mechanistic,       "label": "血管顺应性",
                 "unit": "SBP", "val_idx": 1, "flag_idx": 2,
                 "fall_event": "僵化重构正环(SBP>150)",
                 "healthy_flag": False},
    "thyroid":  {"module": thyroid_mechanistic,  "label": "甲状腺轴",
                 "unit": "FT4", "val_idx": 1, "flag_idx": None,
                 "fall_event": "临床甲减(TSH>10 且 FT4<0.8)",
                 "healthy_flag": False},
    "anemia":   {"module": anemia_mechanistic,   "label": "血红蛋白",
                 "unit": "g/dL", "val_idx": 1, "flag_idx": None,
                 "fall_event": "缺铁性贫血(Hb<12, EPO 环失效)",
                 "healthy_flag": False},
    "glaucoma": {"module": glaucoma_mechanistic, "label": "视神经",
                 "unit": "IOP", "val_idx": 1, "flag_idx": None,
                 "fall_event": "视野缺损事件(沉默进展, 不可逆)",
                 "healthy_flag": False},
    "obesity":  {"module": obesity_mechanistic,  "label": "体重",
                 "unit": "kg", "val_idx": 1, "flag_idx": None,
                 "fall_event": "肥胖相(BMI≥28, setpoint 上移)",
                 "healthy_flag": False},
    "ulcer_mech": {"module": ulcer_mechanistic, "label": "胃黏膜屏障",
                   "unit": "mm²", "val_idx": 1, "flag_idx": None,
                   "fall_event": "活动溃疡(糜烂滞回, 可逆痊愈)",
                   "healthy_flag": False},
    "parkinson": {"module": parkinson_mechanistic, "label": "黑质神经",
                  "unit": "UPDRS", "val_idx": 1, "flag_idx": None,
                  "fall_event": "起病事件(沉默期结束 A<0.35)",
                  "healthy_flag": False},
    "chronic_pain": {"module": chronic_pain_mechanistic, "label": "痛觉调控",
                     "unit": "VAS", "val_idx": 1, "flag_idx": None,
                     "fall_event": "慢性化(中枢敏化建立)",
                     "healthy_flag": False},
    "cognitive": {"module": cognitive_mechanistic, "label": "认知功能",
                  "unit": "MMSE", "val_idx": 1, "flag_idx": None,
                  "fall_event": "MCI(沉默储备耗尽)",
                  "healthy_flag": False},
    "amd":       {"module": amd_mechanistic, "label": "黄斑",
                  "unit": "视力", "val_idx": 1, "flag_idx": None,
                  "fall_event": "AMD 进展(视力<0.5)",
                  "healthy_flag": False},
    "presbycusis": {"module": presbycusis_mechanistic, "label": "听力",
                    "unit": "dB", "val_idx": 1, "flag_idx": None,
                    "fall_event": "听力中度以上(言语受累)",
                    "healthy_flag": False},
    "insomnia":  {"module": insomnia_mechanistic, "label": "睡眠",
                  "unit": "ISI", "val_idx": 1, "flag_idx": None,
                  "fall_event": "慢性失眠(ISI≥15)",
                  "healthy_flag": False},
    "dr":        {"module": dr_mechanistic, "label": "视网膜",
                  "unit": "期", "val_idx": 1, "flag_idx": None,
                  "fall_event": "DR 增殖期(PDR 事件)",
                  "healthy_flag": False},
    "gerd":      {"module": gerd_mechanistic, "label": "食管反流",
                  "unit": "次/周", "val_idx": 1, "flag_idx": None,
                  "fall_event": "慢性反流(≥2 次/周)",
                  "healthy_flag": False},
    "asthma":    {"module": asthma_mechanistic, "label": "哮喘",
                  "unit": "分", "val_idx": 1, "flag_idx": None,
                  "fall_event": "哮喘失控制(ACT<20)",
                  "healthy_flag": False},
    "rheuma":    {"module": rheuma_mechanistic, "label": "类风湿",
                  "unit": "分", "val_idx": 1, "flag_idx": None,
                  "fall_event": "RA 活动化(DAS28≥3.2)",
                  "healthy_flag": False},
    "depression": {"module": depression_mechanistic, "label": "抑郁",
                   "unit": "分", "val_idx": 1, "flag_idx": None,
                   "fall_event": "抑郁发作(PHQ-9≥10)",
                   "healthy_flag": False},
    "cirrhosis": {"module": cirrhosis_mechanistic, "label": "肝硬化",
                  "unit": "分", "val_idx": 1, "flag_idx": None,
                  "fall_event": "肝硬化失代偿(CTP≥10)",
                  "healthy_flag": False},
    "stroke_rehab": {"module": stroke_mechanistic, "label": "卒中康复",
                     "unit": "级", "val_idx": 1, "flag_idx": None,
                     "fall_event": "恢复不良(mRS>3)",
                     "healthy_flag": False},
    "dfu":        {"module": dfu_mechanistic, "label": "糖尿病足",
                   "unit": "级", "val_idx": 1, "flag_idx": None,
                   "fall_event": "截肢级联(Wagner≥4)",
                   "healthy_flag": False},
    "falls":      {"module": falls_mechanistic, "label": "跌倒风险",
                   "unit": "秒", "val_idx": 1, "flag_idx": None,
                   "fall_event": "高跌倒风险(TUG≥14)",
                   "healthy_flag": False},
    "pressure_ulcer": {"module": pressure_ulcer_mechanistic, "label": "压疮",
                       "unit": "期", "val_idx": 1, "flag_idx": None,
                       "fall_event": "深部损伤(3期+)",
                       "healthy_flag": False},
    "dysphagia":  {"module": dysphagia_mechanistic, "label": "吞咽困难",
                   "unit": "级", "val_idx": 1, "flag_idx": None,
                   "fall_event": "误吸风险(洼田≥3)",
                   "healthy_flag": False},
    "osa":        {"module": osa_mechanistic, "label": "睡眠呼吸暂停",
                   "unit": "次/小时", "val_idx": 1, "flag_idx": None,
                   "fall_event": "重度OSA(AHI>30)",
                   "healthy_flag": False},
    "constipation": {"module": constipation_mechanistic, "label": "便秘",
                     "unit": "次/周", "val_idx": 1, "flag_idx": None,
                     "fall_event": "重度便秘(<1 次/周)",
                     "healthy_flag": False},
    "incontinence": {"module": incontinence_mechanistic, "label": "尿失禁",
                     "unit": "分", "val_idx": 1, "flag_idx": None,
                     "fall_event": "中重度尿失禁(ICIQ≥7)",
                     "healthy_flag": False},
    "ruti":       {"module": ruti_mechanistic, "label": "尿路感染",
                   "unit": "次/年", "val_idx": 1, "flag_idx": None,
                   "fall_event": "高复发(≥3 次/年)",
                   "healthy_flag": False},
    "frailty":    {"module": frailty_mechanistic, "label": "老年衰弱",
                   "unit": "级", "val_idx": 1, "flag_idx": None,
                   "fall_event": "衰弱(CFS≥5)",
                   "healthy_flag": False},
    "af":         {"module": af_mechanistic, "label": "心房颤动",
                   "unit": "%天数", "val_idx": 1, "flag_idx": None,
                   "fall_event": "持续性房颤(负荷>25%)",
                   "healthy_flag": False},
    "ipf":        {"module": ipf_mechanistic, "label": "肺纤维化",
                   "unit": "%预测", "val_idx": 1, "flag_idx": None,
                   "fall_event": "重度受限(FVC<50)",
                   "healthy_flag": False},
    "epilepsy":   {"module": epilepsy_mechanistic, "label": "癫痫",
                   "unit": "次/年", "val_idx": 1, "flag_idx": None,
                   "fall_event": "活动性癫痫(≥1 次/年)",
                   "healthy_flag": False},
    "myopia":     {"module": myopia_mechanistic, "label": "儿童近视",
                   "unit": "D", "val_idx": 1, "flag_idx": None,
                   "fall_event": "真性近视(SE<-0.5)",
                   "healthy_flag": False},
    "caries":     {"module": caries_mechanistic, "label": "龋齿",
                   "unit": "颗", "val_idx": 1, "flag_idx": None,
                   "fall_event": "成洞(dmft≥1.5)",
                   "healthy_flag": False},
}


# ============ frailty 干预优化器 ============
# 干预目录: 每项干预削减"可变二次打击"的一部分(乘法, 不可完全消除)。
# frailty_eff = 1 + (frailty − 1) × Π(1 − eff)。
INTERVENTIONS = {
    "weight_loss":  {"label": "减重10%", "eff": 0.28},
    "exercise":     {"label": "规律运动", "eff": 0.22},
    "smoke_cess":   {"label": "戒烟", "eff": 0.15},
    "bp_control":   {"label": "血压管理<130", "eff": 0.15},
    "statin":       {"label": "高强度他汀", "eff": 0.12},
    "sglt2i":       {"label": "SGLT2i", "eff": 0.10},
    "urate_target": {"label": "降酸达标<6", "eff": 0.08},
    "senolytic":    {"label": "Senolytic(实验性)", "eff": 0.20},
}


def frailty_after(frailty, selected):
    """选定干预集后的有效 frailty(乘法削减可变打击, 下限 1.0)。"""
    eff = 1.0
    for k in selected:
        eff *= (1.0 - INTERVENTIONS[k]["eff"])
    return max(1.0, 1.0 + (frailty - 1.0) * eff)


def _calendar_delay(base, with_iv):
    """两份日历的推迟总量(年) + 各器官明细。"""
    base_f = {o: i["fall_age"] for o, i in base["organs"].items()}
    iv_f = {o: i["fall_age"] for o, i in with_iv["organs"].items()}
    detail, total = {}, 0.0
    ceiling = 95.0
    for o in ORGANS:
        b = base_f.get(o)
        a = iv_f.get(o)
        if b is None and a is None:
            continue
        b_eff = ceiling if b is None else b
        a_eff = ceiling if a is None else a
        d = round(a_eff - b_eff, 1)
        if abs(d) > 0.01:
            detail[o] = {"delay_years": d, "fall_before": b,
                         "fall_after": a, "label": ORGANS[o]["label"]}
        total += max(d, 0.0)
    return {"total_delay_years": round(total, 1), "detail": detail}


def optimize_interventions(frailty=1.35, max_combo=3, start_age=40,
                           end_age=90):
    """干预优化器: 贪心前向选择, 目标=相变日历整体推迟总量最大。"""
    base = multi_organ_trajectory(start_age, end_age, frailty)
    base_cal = base["phase_calendar"]
    single = []
    for k, iv in INTERVENTIONS.items():
        f_eff = frailty_after(frailty, [k])
        r = multi_organ_trajectory(start_age, end_age, f_eff)
        d = _calendar_delay(base, r)
        single.append({"key": k, "label": iv["label"], "eff": iv["eff"],
                       "frailty_eff": round(f_eff, 3),
                       "total_delay": d["total_delay_years"],
                       "detail": d["detail"]})
    single.sort(key=lambda x: -x["total_delay"])
    cur_sel, cur_delay, steps = [], 0.0, []
    pool = [x["key"] for x in single]
    for step in range(max_combo):
        best_k, best_d = None, cur_delay
        for k in pool:
            if k in cur_sel:
                continue
            trial = cur_sel + [k]
            f_eff = frailty_after(frailty, trial)
            r = multi_organ_trajectory(start_age, end_age, f_eff)
            d = _calendar_delay(base, r)
            if d["total_delay_years"] > best_d + 0.05:
                best_k, best_d = k, d["total_delay_years"]
        if best_k is None:
            break
        cur_sel.append(best_k)
        cur_delay = best_d
        steps.append({"step": step + 1, "add": best_k,
                      "label": INTERVENTIONS[best_k]["label"],
                      "cum_delay": cur_delay})
    f_eff = frailty_after(frailty, cur_sel)
    after = multi_organ_trajectory(start_age, end_age, f_eff)
    d_after = _calendar_delay(base, after)
    return {"frailty_input": frailty,
            "frailty_after": round(f_eff, 3),
            "baseline_calendar": base_cal,
            "single_effects": single,
            "greedy_steps": steps,
            "best_combo": cur_sel,
            "best_combo_labels": [INTERVENTIONS[k]["label"] for k in cur_sel],
            "best_delay": cur_delay,
            "detail": d_after["detail"],
            "calendar_after": after["phase_calendar"],
            "note": ("干预效应为人群级发表量级(个体需校准); frailty 削减为"
                     "乘法模型(不可完全消除); 仅供参考, 请遵医嘱")}


def _flag_differs(organ, flag):
    """相变标志是否与"健康"不同(部分轨迹 flag 位置存数值如 crystal%)。"""
    reg = ORGANS[organ]
    if organ == "urate":
        return bool(flag and float(flag) > 5)   # 结晶检出% >5 视为相变
    if organ == "nash_fibrosis":
        return bool(flag)                         # fib≥0.45(F2+) 已是布尔
    return bool(flag) != bool(reg["healthy_flag"])


def multi_organ_trajectory(start_age=40, end_age=90, frailty=1.0):
    """统一 Timeline: 六器官逐岁演化(同一 ASR 时钟)。

    返回 {organs: {organ: {label, unit, fall_age, fall_event, trajectory}},
          phase_calendar: [(age, organ, label, event)],
          frailty}
    """
    organs = {}
    for organ, reg in ORGANS.items():
        traj, fall = reg["module"].aging_trajectory(
            start_age=start_age, end_age=end_age, frailty=frailty)
        organs[organ] = {
            "label": reg["label"], "unit": reg["unit"],
            "trajectory": traj, "fall_age": fall,
            "fall_event": reg["fall_event"],
        }
    calendar = sorted(
        [(info["fall_age"], organ, info["label"], info["fall_event"])
         for organ, info in organs.items() if info["fall_age"] is not None],
        key=lambda x: x[0])
    return {"organs": organs, "phase_calendar": calendar, "frailty": frailty}


def snapshot(result, age):
    """某年龄的全器官状态快照(从轨迹取最近点)。"""
    snap = {}
    for organ, info in result["organs"].items():
        reg = ORGANS[organ]
        best = min(info["trajectory"], key=lambda p: abs(p[0] - age))
        snap[organ] = {"label": reg["label"], "age": best[0],
                       "value": best[1], "unit": reg["unit"],
                       "in_phase": (
                           _flag_differs(organ, best[reg["flag_idx"]])
                           if reg.get("flag_idx") is not None
                           else None)}
    return snap


def summary(result):
    """相变日历摘要: 最早/最晚/序列/frailty 前移量。"""
    cal = result["phase_calendar"]
    if not cal:
        return {"note": "无器官在时间窗内发生相变(健康老化)"}
    first, last = cal[0], cal[-1]
    return {"n_events": len(cal), "first": first, "last": last,
            "sequence": [f"{e[0]}岁·{e[2]}" for e in cal],
            "frailty": result["frailty"]}


def compare_frailty(start_age=40, end_age=90, frailties=(1.0, 1.35)):
    """frailty 二次打击对比: 各器官相变年龄前移量。"""
    out = {}
    base = multi_organ_trajectory(start_age, end_age, frailties[0])
    for f in frailties[1:]:
        stress = multi_organ_trajectory(start_age, end_age, f)
        shifts = {}
        for organ in ORGANS:
            b = base["organs"][organ]["fall_age"]
            s = stress["organs"][organ]["fall_age"]
            shifts[organ] = (None if b is None and s is None
                             else "新跌入" if b is None else
                             (round(b - s, 1) if s is not None else None))
        out[f"frailty×{f}"] = {"shift_years": shifts,
                               "calendar": stress["phase_calendar"]}
    return out


def _demo():
    print("== 二十七器官 Timeline (frailty=1.0, 40→90 岁) ==")
    r = multi_organ_trajectory()
    for organ, info in r["organs"].items():
        fall = f"{info['fall_age']}岁" if info["fall_age"] else "未跌入"
        last = info["trajectory"][-1]
        print(f"  [{info['label']}] 终态 {last[1]}{info['unit']}"
              f"  相变: {fall} ({info['fall_event']})")

    print("\n== 相变日历(生命相位序列) ==")
    for age, organ, label, event in r["phase_calendar"]:
        print(f"  {age}岁: [{label}] {event}")

    print("\n== 摘要 ==")
    s = summary(r)
    print(f"  相变数 {s['n_events']} | 首个 {s['first'][0]}岁({s['first'][2]})"
          f" | 末个 {s['last'][0]}岁({s['last'][2]})")
    print("  序列: " + " → ".join(s["sequence"]))

    print("\n== 65 岁全器官快照 ==")
    for organ, snap in snapshot(r, 65).items():
        phase = "●相变中" if snap["in_phase"] else "○健康"
        print(f"  [{snap['label']}] {snap['value']}{snap['unit']} {phase}")

    print("\n== frailty 二次打击对比(×1.35) ==")
    cmp_ = compare_frailty(frailties=(1.0, 1.35))
    for fkey, data in cmp_.items():
        print(f"  [{fkey}] 相变日历:")
        for age, organ, label, event in data["calendar"]:
            print(f"    {age}岁: [{label}] {event}")


if __name__ == "__main__":
    _demo()
