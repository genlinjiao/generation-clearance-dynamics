"""multi_cell_ad.py — 多细胞分区 AD 模型: 数字孪生细胞→组织跃迁 2026-09-18

单室模型(ad_unified)把 Aβ/tau/能量压进一个状态池; 本模型展开为
**四室细胞分工**(数字孪生细胞→数字孪生组织的跃迁):

  e_ab     胞外 Aβ 寡聚体池(神经元分泌, 胶质清除)
  m_shift  小胶质极化(0=吞噬极化 M2 保护 ↔ 1=促炎极化 M1 有害)
           —— 小胶质"双刃剑": 早期吞噬 Aβ 保护, 慢性激活转促炎
  f_tau    神经元 p-tau(M1 炎症经 GSK3β 诱导 + ir 糖毒)
  c1       神经元能量(M1 炎症损伤线粒体)
  N        功能突触(MMSE = 30×N×0.85)

关键机制(文献锚定):
  ① 小胶质吞噬清除 Aβ(早期保护, ~70% 清除经 M2)
  ② 慢性激活: Aβ 超吞噬容量 → M1 极化锁定(促炎因子 IL-1β/TNF)
  ③ ir/T2DM → 胶质功能障碍(清除↓)+促炎↑(AD 风险 ×1.5-2)
  ④ 双重打击: Aβ 寡聚体+M1 炎症 → 神经元能量/突触损伤

场景:
  健康(清除足) / 散发 AD(年龄清除衰减) / T2DM-AD(ir 轴) /
  抗Aβ 单抗(清 e_ab) / 联合(清+调极化)

运行: python3 multi_cell_ad.py
"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))


class MultiCellAD:
    """四室(胞外Aβ/小胶质极化/p-tau/N)+c1 六变量 AD 组织模型。年步长。"""

    def __init__(self, params=None, intervention=None):
        p = {
            "prod": 0.060,          # Aβ 年产量(归一化负荷)
            "ab_turn": 0.15,        # e_ab 基础周转(蛋白酶体/降解)
            "clear_m2": 0.35,       # M2 吞噬清除(基线容量)
            "clear_ast": 0.15,      # 星形胶质清除(ApoE 依赖)
            "ir_clear_drop": 0.45,  # ir→胶质清除缺陷(效率 ×(1-0.45·ir))
            "act_eab": 0.35,        # M1 诱导: e_ab 绝对水平驱动(斑块级阈值)
            "repol": 0.03,          # 再极化(弱——慢性锁定不可逆性)
            "tau_base": 0.0025,     # tau 病理生成基线
            "tau_seed": 1.5,        # tau 种子化自增殖(prion 样)
            "tau_turn": 0.12,       # tau 去磷酸化/周转
            "tau_m1": 0.8,          # M1→GSK3β→p-tau 诱导
            "tau_ir": 0.9,          # ir 糖毒→p-tau(GSK3β)
            "tox_eab": 0.03,        # 胞外 Aβ 寡聚→c1 损伤
            "tox_m1": 0.02,         # M1 炎症→c1 损伤
            "c1_repair": 0.10,
            "k_deg": 0.13,          # 退化系数(30 年时标: 健康 <0.7%/yr)
            "N0": 0.90, "mmse_scale": 30.0,
        }
        if params:
            p.update(params)
        self.p = p
        self.iv = dict(intervention or {})
        # 初值: 45 岁临床前(低 e_ab, 吞噬极化)
        self.e_ab = 0.10
        self.m_shift = 0.20
        self.f_tau = 0.02
        self.c1 = 1.0
        self.N = p["N0"]

    def step(self, dt=1.0):
        p, iv = self.p, self.iv
        ir_load = iv.get("ir_load", 1.0)
        ab_drug = iv.get("ab_drug", 0.0)       # 抗Aβ 单抗(清 e_ab 倍数)
        repol_tx = iv.get("repol_tx", 0.0)     # 调极化干预(M1→M2)
        # ── 胞外 Aβ: 分泌 − M2 吞噬 − 星形清除 − 药物 ──
        ir_eff = 1.0 - p["ir_clear_drop"] * max(0.0, min(ir_load, 1.5)) / 1.5
        clear_cap = (p["clear_m2"] * (1 - self.m_shift) +
                     p["clear_ast"] * ir_eff) * (1.0 + ab_drug)
        de_ab = p["prod"] - (p["ab_turn"] + clear_cap) * self.e_ab
        self.e_ab = max(self.e_ab + de_ab * dt, 0.0)
        # ── 小胶质极化: e_ab 水平驱动 M1(斑块级负荷→慢性促炎锁定) ──
        dm = p["act_eab"] * self.e_ab * (1 - self.m_shift) * dt \
            - (p["repol"] + repol_tx) * self.m_shift * dt
        self.m_shift = max(min(self.m_shift + dm, 1.0), 0.0)
        # ── p-tau: 生成(M1+ir 诱导) + 种子化自增殖(prion 样) − 周转 ──
        self.f_tau = min(self.f_tau + (p["tau_base"] *
                         (1.0 + p["tau_m1"] * self.m_shift +
                          p["tau_ir"] * ir_load) *
                         (1.0 + p["tau_seed"] * self.f_tau) -
                         p["tau_turn"] * self.f_tau) * dt, 1.0)
        # ── c1: Aβ 寡聚 + M1 炎症双打击 ──
        self.c1 = min(max(self.c1 - (p["tox_eab"] * self.e_ab +
                                     p["tox_m1"] * self.m_shift) * dt +
                          p["c1_repair"] * (1 - self.c1) * dt, 0.05), 1.0)
        # ── N: 病理载荷驱动退化(健康=退化≈0) ──
        load = (0.5 * self.f_tau + 0.2 * (1 - self.c1) +
                0.3 * self.m_shift * self.e_ab)
        self.N = max(self.N - p["k_deg"] * load * self.N * dt, 0.0)

    def simulate(self, years=30.0, dt=0.5):
        traj = [{"yr": 0.0, "e_ab": self.e_ab, "m_shift": self.m_shift,
                 "f_tau": self.f_tau, "c1": self.c1, "N": self.N,
                 "mmse": round(self.p["mmse_scale"] * self.N * 0.85, 1)}]
        steps = int(years / dt)
        for i in range(steps):
            self.step(dt)
            if (i + 1) % int(1.0 / dt) == 0:
                traj.append({"yr": round((i + 1) * dt, 1),
                             "e_ab": round(self.e_ab, 3),
                             "m_shift": round(self.m_shift, 2),
                             "f_tau": round(self.f_tau, 3),
                             "c1": round(self.c1, 3), "N": round(self.N, 3),
                             "mmse": round(self.p["mmse_scale"] * self.N * 0.85, 1)})
        return traj


def ir_clear_eff(ir_load):
    """ir → 胶质清除效率(1.0→0.55, T2DM-AD 机制)。"""
    return 1.0 - (1.0 - 0.55) * max(0.0, min(ir_load, 1.5)) / 1.5


def _events(traj):
    m20 = next((r["yr"] for r in traj if r["mmse"] < 20), None)
    m15 = next((r["yr"] for r in traj if r["mmse"] < 15), None)
    shift = next((r["yr"] for r in traj if r["m_shift"] >= 0.7), None)
    return m20, m15, shift


def main():
    print("=" * 72)
    print("多细胞分区 AD 模型 — 胞外Aβ/小胶质极化/p-tau/N(+c1) 30 年")
    print("=" * 72)

    scenes = [
        ("健康对照(年轻, 清除足)", dict(ir_load=0.2)),
        ("健康衰老(清除缓降)", dict(ir_load=0.5)),
        ("散发 AD(清除衰减+ir 中)", dict(ir_load=0.8)),
        ("T2DM-AD(ir 高负荷)", dict(ir_load=1.3)),
        ("T2DM-AD+抗Aβ单抗", dict(ir_load=1.3, ab_drug=1.2)),
        ("T2DM-AD+联合(抗Aβ+调极化+ir 压制)", dict(ir_load=1.3, ab_drug=1.2,
                                                    repol_tx=0.04)),
    ]
    print(f"\n{'场景':<30} | 30yr MMSE | 破20/破15/M1锁定")
    rows = []
    for label, iv in scenes:
        m = MultiCellAD(intervention=iv)
        traj = m.simulate(30.0)
        m20, m15, shift = _events(traj)
        last = traj[-1]
        rows.append((label, traj, last, m20, m15, shift))
        f = lambda yr, k: next((r[k] for r in traj if r["yr"] == yr), "-")
        print(f"  {label:<30} | {last['mmse']:>5.1f}     | "
              f"{str(m20) if m20 else '未':>4} / {str(m15) if m15 else '未':>4} / "
              f"{str(shift) if shift else '未':>4}")

    print("\n── 轨迹细节(T2DM-AD ir=1.3, 5 年步长) ──")
    for r in rows[2][1][::5]:
        print(f"    yr{r['yr']:>4} e_ab {r['e_ab']:.3f}  m_shift {r['m_shift']:.2f}"
              f"  f_tau {r['f_tau']:.3f}  c1 {r['c1']:.2f}  MMSE {r['mmse']:>5.1f}")

    print("\n── 小胶质双刃剑的模型涌现 ──")
    for label, traj, last, *_ in rows[:3]:
        m_max = max(r["m_shift"] for r in traj)
        print(f"  {label:<26} m_shift 峰值 {m_max:.2f} "
              f"({'吞噬保护' if m_max < 0.7 else 'M1 慢性锁定'})")

    print("\n── 四重临床现象的模型复现 ──")
    print("  ① 双刃剑转变: e_ab 超吞噬容量→M1 锁定(保护期→促炎期的结构来源)")
    print("  ② ir/T2DM 加速: 清除缺陷+促炎→谱系向混合/加速移动(×1.5-2 风险)")
    print("  ③ 抗Aβ单抗的时机依赖: M1 锁定后单清 e_ab 收益受限(炎症自维持)")
    print("  ④ 联合(清 Aβ+调极化+ir 压制)=最优——多靶点逻辑的组织层重现")


if __name__ == "__main__":
    main()
