# microline v2 论文大纲（M1 起草版，2026-12-07）

> 工作题名：The aging loop network: inflammatory-metabolic edges amplify cascade
> progression and intervention synergy in a seven-loop mechanistic twin
> 备选：From a ROS backbone to a loop network: five tissue-typed aging clocks
> extended with immune and metabolic loops and five coupling edges
> 目标期刊：与 v1 同档（Nature Aging 冲 → PNAS → GeroScience → JTB 保底）；
> Vita-2026-0502 在审期间不投稿，成稿作 revision 备用或 v1 发表后续篇
> 语言/长度：英文 5.5-7k 词；图 5 幅（fig5 网络总图已有终稿）；表 2 张

## 0. 与 v1 的关系（定位声明，写进 cover letter 与 Discussion）

- v1（Vita-2026-0502 在审）：五环 ODE 族（P/E/M/ASR/T），单一 ROS 主干串联，
  主张 = 组织分型 + 级联一致性 + DNam 轨迹反查（consistency 定位，非预测器）
- v2 增量：+I 免疫环 +G 代谢环（七环）；+五条环间耦合边（I→G SOCS3-IRS1、
  G→P 脂毒性、I→E 炎症-漂移、G→E 代谢-漂移、I⇄P SASP-自噬反馈）；
  主张升级 = 网络化产生三类 v1 星形结构没有的可测现象：
  ①级联放大（五边全开 > 任何单边）②级联时序链 ③干预协同（组合 > 最佳单点）
- 投稿策略：v1 在审 → v2 不投；两种走向由 v1 结果决定——
  (a) v1 收 revision：网络部分并入 revision 作扩展响应；
  (b) v1 接收：v2 作为独立后续篇投稿（引用 v1）

## Abstract 要点排布（~220 词，最后写）

机制时钟五环（v1）→ 加免疫/代谢两环与五条机制边 → 网络联合积分 →
三类网络涌现（放大/时序/协同）→ 每边独立验证 + 诚实边界（nominal 定标/
判据为预注册约定值）。

## R1 Introduction（~900 词）

- 段 1：v1 回顾——五环星形结构、ROS 主干、组织分型（压缩为 ~150 词，
  引用在审稿/v1）
- 段 2：星形的结构性局限——真实衰老生物学中炎症（inflammaging）与代谢
  （胰岛素抵抗/脂毒性）不是 ROS 的下游投影而是独立驱动环；
  单主干无法表达 SOCS3-IRS1 这类跨环抑制
- 段 3：网络化的问题陈述——加环加边后，网络是否产生超越单环加和的行为？
  三类候选：放大、时序重组、干预协同（每类给出可判定预测）
- 段 4：贡献列表 + 论文结构

## R2 七环与五边：模型族（~1400 词）

### R2.1 免疫环 I（immune_clock.py）
- 双变量：C 炎症（CRP 型）+ I 免疫（胸腺退化型），三通道 PASS
- 文献锚：inflammaging/胸腺 involution

### R2.2 代谢环 G（metabolic_clock.py）
- β 细胞容量 × 胰岛素抵抗，幂次分母映射，三通道 PASS
- 文献锚：β-cell capacity vs insulin resistance（T2D 进展双因子）

### R2.3 五条耦合边（每边一小段：机制链 + κ 名义值 + 六通道判定）
- I→G SOCS3-IRS1（κ=1.8）：炎症→胰岛素抵抗（immune_ig_coupled.py）
- G→P 脂毒性（κ=1.2）：ER stress + AGEs → 蛋白稳态损伤（inter_loop_couplings.py）
- I→E 炎症-漂移（κ=0.5 weak）：inflammaging → DNAm 漂移加速
- G→E 代谢-漂移（κ=0.8）：代谢状态 → DNAm 漂移
- I⇄P SASP-自噬反馈（κ=0.6/0.5 双向）：SASP ↔ 自噬丧失闭环
  （inter_loop_edges2.py）
- 表 1：五边汇总（边/机制/κ/通道判定/文献锚）

## R3 网络联合积分：三类网络涌现（~1200 词，核心节）

数据源：network_sim_output.json（全部数值从 output 提取，零手写）

### R3.1 级联放大（amplification）
- 五边全开 vs 最强单边：L 放大比 1.29（full_delta 0.228 vs best_single 0.177）、
  R 1.35、C 1.01、I 1.00（弱边不放大——放大集中在脂毒性-蛋白稳态轴）
- 判定：网络 > 单边加和的环集中在耦合下游（L/R），上游环（C/I）近中性

### R3.2 级联时序链（cascade_crossings/cascade_order）
- L>0.5 @41.5y → C>1.3 @58.5y → R>0.25 @88.0y（G 环 100y 内不越限——
  代谢环的慢变量语义）
- 与 v1 五环崩塌级联的关系：网络化不改变顺序骨架，但时点可因边而移动

### R3.3 干预协同（intervention_synergy）
- 组合臂（NMN+运动+雷帕霉素+二甲双胍+胸腺再生）vs 最佳单点：
  R 1.31 / G 1.17 / L 1.10 / C 1.08 / E 1.04——全五变量正向
- 判读边界：ratio 为名义乘子下的模型输出，非临床疗效预测（诚实声明沿 v1 纪律）

### R3.4 敏感性与公平对照
- κ 扫描（0.9-2.7 已有 I→G 数据）；公平对照原则（κ=0 同款函数端点对齐）
- decoupled 端点保真（C 1.417/1.416、L 1.625/1.62——耦合归零退回 v1 名义轨迹）

## R4 组织分型与 DNam 反查的网络扩展（~600 词，继承 v1 框架）

- 七环落带表（P56/E61/M79/ASR74.2/T92 + I/G 不崩塌的慢环语义）
- DNam 反查在七环下是否保持自洽（重跑验证——待 M3 执行项）

## R5 Discussion（~1000 词）

- 定位：机制架构 + 阈值动力学 + 可审计计算（延续 v1 定位纪律）
- 主张分级：级联放大/协同 = 架构级模型现象（文献方向锚）而非定量预测；
  组织分型 = 独立锚最强声明
- Limitations：nominal 定标/单变量聚合/κ 约定值/无实验验证/协同比率的
  临床语义未定
- 升级路径：文献定量锚校准五边 κ（同 v1 §Upgrade path 模式）

## 图表清单

- Fig 1：网络架构总图（**fig1_network.png 已有**，沿 v1 管线旧名 fig5 已重命名；caption 文件 fig1_network_caption.txt 就绪；出图脚本 build_fig1_network.py）
- Fig 2：五边六通道验证汇总（分面条形或矩阵表——待绘）
- Fig 3：全网联合积分三通道轨迹（级联放大双臂 + 时序交叉点标注——待绘）
- Fig 4：干预协同条形（五变量 combo/best_single 比值——待绘）
- Fig 5：七环落带+DNam 反查（v1 fig2/fig4 改版七环版——待绘）
- Table 1：五边汇总；Table 2：七环参数锚点表
- SI：参数表/六通道验证明细/κ 敏感性/decoupled 保真对照

## 诚实边界（写作纪律，全程贯穿）

1. nominal 定标（level-4）——结构级主张非定量预测
2. κ 与干预乘数为预注册约定值/名义乘子
3. 三类涌现是模型架构现象，文献只提供方向锚
4. 级联时序的"文献综合 composite"来源声明（v1 教训：外部文献绑死 refs）
5. 相变表述用 threshold crossings（不用 bifurcation——v1 外审教训）

## 里程碑

- M1 ✅ 本大纲
- M2 边验证汇总图（Fig2）+ 全网轨迹图（Fig3）+ 协同条形（Fig4）——数值从
  各 output JSON 实时读取
- M3 R1-R2 初稿（~2300 词）；R4 DNam 七环重跑验证
- M4 R3 核心 + R5 Discussion + Abstract；References（Crossref 核实）
- M5 内部对抗评审三轮（paper_reviewer 管线 + thinking disabled）+ ChatGPT
  外部评审（v1 流程复用）
- M6 投稿包（等待 v1 结果决定走向；不并行投稿）
