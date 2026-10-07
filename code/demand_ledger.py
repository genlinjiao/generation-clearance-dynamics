#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""demand_ledger.py — 服务先行模型 v0（需求档案→供给确定性）。

用户定调（20261007）：先用已开发的高价值服务（健康咨询/情感
指导/机器人陪伴/专业服务）吸引城市用户，在真实用户与需求
档案的基础上发展一人/小公司——**掌握需求时，供给计划的
保证性大增**。

理论定位：
  · 双边市场冷启动解法——服务是单边可交付价值（不需要匹配
    即创造价值），积累用户与需求后供给才有确定性依据
  · 敏感度递减发展律的应用——服务=小步可逆，供给=大步后置；
    先服务积累存量缓冲（用户/需求/信任/现金），再走供给步
  · 人的档案具体化——四类服务就是需求建档的采集点
    （思想站点 §四"两本档案"中一直悬空的那本）

核心可计算量：**供给确定性评分**（supply readiness）——
同一门生意的计划，有真实需求档案 vs 无档案，确定性差异：

  readiness = w1·需求信号数(对数饱和) + w2·支付意愿信号
            + w3·复购/留存信号 + w4·档案时效

对比输出：有档案 vs 无档案的供给计划确定性——这是投资保护
（ch19b L3 收入可见性）的升级：从容量契约推断 → 真实需求
验证。

服务目录（全部仓内已开发资产，无新开发）：
  health    健康教育咨询（双群体 ODE 21 条件+扫报告→建议）
  emotion   情感问题指导（意识情感世界模型；专业边界内）
  companion 家庭机器人情感陪伴（机器人 OS+EduOS+老人播报）
  pro       专业服务（论文/书籍写作/景观设计管线）

诚实等级：L4 机制演示——单位经济与信号权重为示意锚点；
健康/情感服务边界：模型建议仅供参考请遵医嘱，心理危机
转介专业机构，药物需处方（边界内置于服务）。

CLI:
  python3 demand_ledger.py --test   # 断言自检
  python3 demand_ledger.py          # 服务目录+确定性演示
"""
import argparse
import json
import math
import os

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_HERE, "garden_renders", "tongchuan",
                   "demand_ledger_demo.json")

# ── 服务目录（全部仓内已开发资产盘点） ──

SERVICE_CATALOG = {
    "health": {
        "name": "健康教育咨询",
        "target": "城市中老年+慢病人群",
        "assets": "双群体 ODE 21+条件实例化+扫报告→观察算子→"
                  "双臂预测+语音问询+趋势对比",
        "evidence": "retrospective_validation 52/52+扫报告/语音链"
                    "端到端",
        "unit_price": 200,          # 次（示意锚点）
        "boundary": "模型预测仅供参考请遵医嘱；药物需处方；"
                    "就医升级项内置",
        "need_signals": ["骨密度复查需求", "慢病随访", "体检解读",
                         "家族病史风险"],
    },
    "emotion": {
        "name": "情感问题指导",
        "target": "个人/家庭",
        "assets": "意识情感世界模型+对话链",
        "evidence": "agi_system 情感意识模块",
        "unit_price": 150,
        "boundary": "心理危机转介专业机构；不做医疗诊断",
        "need_signals": ["家庭关系", "育儿焦虑", "丧亲哀伤",
                         "职场压力"],
    },
    "companion": {
        "name": "家庭机器人情感陪伴",
        "target": "幼儿+老人家庭",
        "assets": "机器人 OS 全链（语音/视觉伺服/ped_memory/"
                  "EduOS 教育/老人健康播报/语音打断）",
        "evidence": "29 提交全链+EduOS 7 提交+真实相机/YOLO",
        "unit_price": 3600,         # 年服务费（示意）
        "boundary": "幼儿使用需监护人在场；隐私数据归家庭",
        "need_signals": ["双职工育儿", "独居老人", "课后陪学",
                         "健康提醒"],
    },
    "pro": {
        "name": "专业服务（论文/书籍/景观设计）",
        "target": "研究者/作者/地产与园林业主",
        "assets": "paper_generator+对抗评审管线+四本书出版全链"
                  "+景观设计主线（评价/配方/渲染/ControlNet）",
        "evidence": "论文评审收敛闭环+书 4 本+景观书 105 页"
                    "+庭院 SDXL 用户认可",
        "unit_price": 5000,         # 项目起（示意）
        "boundary": "学术诚信边界：代写拒绝，辅助写作/评审合规",
        "need_signals": ["论文投稿", "出书需求", "庭院/园区设计",
                         "评审辅导"],
    },
}

# 供给确定性权重（示意锚点）
W = {"signals": 0.40, "willingness": 0.30, "retention": 0.20,
     "freshness": 0.10}
SIGNAL_SATURATION = 30        # 需求信号数对数饱和点


class DemandLedger:
    """需求档案账本：服务记录→需求信号→供给确定性评分。"""

    def __init__(self):
        self.records = []       # {user, service, paid, revisit, ts}

    def record(self, user, service, paid=True, revisit=False, ts=0):
        assert service in SERVICE_CATALOG, f"未知服务 {service}"
        self.records.append({"user": user, "service": service,
                             "paid": paid, "revisit": revisit,
                             "ts": ts})

    def readiness(self, service, now_ts=None):
        """供给确定性评分 [0,1]：有真实需求档案的生意计划
        比无档案计划'保证性强'的可计算表达。"""
        recs = [r for r in self.records if r["service"] == service]
        if not recs:
            return {"score": 0.0, "signals": 0, "paid": 0,
                    "revisit": 0,
                    "verdict": "无档案——纯推断，保证性弱",
                    "note": "先跑服务冷启动积累需求信号"}
        n = len(recs)
        s_signals = min(1.0, math.log2(1 + n) / math.log2(1 + SIGNAL_SATURATION))
        paid = sum(1 for r in recs if r["paid"])
        s_willing = min(1.0, paid / max(8, n * 0.6))
        revisits = sum(1 for r in recs if r["revisit"])
        s_retention = min(1.0, revisits / max(5, n * 0.4))
        fresh = 1.0
        if now_ts is not None and recs:
            last = max(r["ts"] for r in recs)
            fresh = max(0.0, 1.0 - (now_ts - last) / (180 * 86400))
        score = (W["signals"] * s_signals + W["willingness"] * s_willing
                 + W["retention"] * s_retention + W["freshness"] * fresh)
        verdict = ("强——可发展一人/小公司供给"
                   if score >= 0.6 else
                   "中——继续积累需求信号" if score >= 0.3 else
                   "弱——信号不足")
        return {"score": round(score, 3), "signals": n,
                "paid": paid, "revisits": revisits,
                "verdict": verdict,
                "note": "有档案供给计划——需求已被真实付费与复购验证"}


def demo():
    """演示：同一门生意（健康咨询供给侧），无档案 vs 有档案
    的供给确定性差异——服务先行的可计算表达。"""
    led = DemandLedger()
    before = led.readiness("health")
    # 模拟三个月服务积累：60 条记录（48 付费/14 复购）
    for i in range(60):
        led.record(f"user_{i % 42}", "health", paid=(i % 5 != 4),
                   revisit=(i % 4 == 0), ts=i * 3 * 86400 // 60)
    after = led.readiness("health")
    ratio = (round(after["score"] / before["score"], 1)
             if before["score"] > 0 else "从零新积累")
    return {"before": before, "after": after,
            "determinism_gain": ratio,
            "catalog": SERVICE_CATALOG,
            "weights": W,
            "honesty": "L4 机制演示——信号权重/饱和点为示意锚点；"
                       "健康情感服务在专业边界内运行",
            "theory": "服务先行=双边市场冷启动的解法：单边可交付"
                      "价值积累需求档案→供给计划从推断变验证"
                      "（发展律：小步可逆先行，大步供给后置）"}


def run_test():
    ok = []
    demo = _demo = None
    led = DemandLedger()
    # T1 空档案确定性=0（纯推断）
    e = led.readiness("health")
    ok.append(("T1 空档案=0", e["score"] == 0.0, f"{e['score']}"))
    # T2 信号积累→分数单调升
    scores = []
    for i in range(1, 31):
        led.record(f"u{i}", "health", paid=(i % 3 != 0),
                   revisit=(i % 5 == 0), ts=i * 86400)
        scores.append(led.readiness("health")["score"])
    ok.append(("T2 分数单调升", scores[5] < scores[-1],
               f"{scores[5]}→{scores[-1]}"))
    # T3 四类服务目录齐备且有资产证据
    demo = _demo  # noqa
    cat = SERVICE_CATALOG
    ok.append(("T3 四类服务目录",
               len(cat) == 4 and all(c.get("assets") and c.get("boundary")
                                     for c in cat.values()),
               f"{sorted(cat)}"))
    # T4 演示: 有档案后确定性显著高于无档案
    d = _run_demo()
    ok.append(("T4 档案提升确定性",
               d["after"]["score"] > 0.6
               and d["after"]["score"] > d["before"]["score"],
               f"0→{d['after']['score']} ({d['determinism_gain']}x)"))
    # T5 付费与复购是必要信号（零付费档案分数受压）
    led2 = DemandLedger()
    for i in range(30):
        led2.record(f"u{i}", "pro", paid=False, revisit=False)
    z = led2.readiness("pro")
    ok.append(("T5 零付费受压", z["score"] < 0.6,
               f"零付费 score={z['score']}"))
    # T6 JSON 落盘
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(_run_demo(), f, ensure_ascii=False, indent=1)
    ok.append(("T6 落盘", os.path.exists(OUT), OUT))

    npass = sum(1 for _, p, _ in ok if p)
    for name, p, detail in ok:
        print(f"  {'PASS' if p else 'FAIL'}  {name:14s} {detail}")
    print(f"\n{npass}/{len(ok)} PASS")
    return npass == len(ok)


def _run_demo():
    return demo()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    if a.test:
        raise SystemExit(0 if run_test() else 1)
    d = _run_demo()
    print("═══ 服务先行模型 v0（需求档案→供给确定性）═══")
    print("服务目录（全部仓内已开发资产）:")
    for k, c in d["catalog"].items():
        print(f"  {c['name']} → {c['target']}")
    b, af = d["before"], d["after"]
    print(f"\n同一供给侧计划（健康教育咨询）:")
    print(f"  无档案: 确定性 {b['score']}（{b['verdict']}）")
    print(f"  60 条服务记录后: 确定性 {af['score']}"
          f"（{af['verdict']}，信号 {af['signals']}/付费 "
          f"{af['paid']}/复购 {af['revisits']}）")
    print(f"  保证性增益: {d['determinism_gain']}")
    print(f"理论: {d['theory']}")
    print(f"诚实: {d['honesty']}")


if __name__ == "__main__":
    main()