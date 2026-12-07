# microline v2 投稿清单（JTB 首选）

## 期刊决策矩阵（2026-12-07 核实）

| 刊 | APC | 契合度 | 风险 | 状态 |
|---|---|---|---|---|
| **JTB**（首选） | 免（Elsevier 订阅制） | 高——ODE 机制网络=理论生物学主流；审计型方法受欣赏 | 同作者六族论文 JTB-D-26-02094 桌拒记录（主题无关：系统学框架 vs 老化 ODE） | 本包按 JTB 定制 |
| GeroScience（备选） | 免——Hybrid 订阅路线已核实（link.springer.com/journal/11357/how-to-publish-with-us） | 主题最契合（老化专门刊，Cell Biology/Geriatrics 分类） | 偏临床/生物标志物，计算建模体裁非主流 | 换刊时改 cover letter 称谓+刊名 |
| BioSystems（保底） | 免（Elsevier 订阅制） | 理论/系统生物学 | IF 较低 | 换刊时改 cover letter |
| Vita | 免 | — | **排除**：v1（Vita-2026-0502）同刊在审+内容重叠 | — |
| Proteins | 免 | — | **排除**：MaSIF 同刊在审 | — |

## 包内文件

| 文件 | 说明 |
|---|---|
| manuscript_main_jtb.docx | 主稿（448KB，四图嵌入，double spacing，Abstract 247 词） |
| title_page_jtb.docx | 标题页（作者/署名规范/关键词 6/Highlights 5 条/利益声明/基金/AI 声明） |
| cover_letter_jtb.docx | JTB 定制信（Chaplain 称谓，三条方法论承诺，Vita 在审披露） |
| figures/（fig1-4 PNG） | 提交系统单独上传用 |

## 换刊替换点（若改投 GeroScience/BioSystems）

1. cover_letter.md：称谓+刊名两处，重出 docx（重出后必须重新注入 double spacing——pandoc 覆盖 styles.xml）
2. checklist 本文件表头
3. JTB 特定项（Highlights/GenAI 声明节）按目标刊作者指南增删

## 已完成的投稿前 QC（22/22 PASS）

- 核心数字 10 项对账 deposited artifact ✓
- 引用双向 [1]-[12] ✓（QC 脚本曾报 [0] 为假阳性——E ∈ [0,1] 区间符号）
- 禁残留：Table 1 悬空引用/at every age/0.09×+E 同句/Van Craeynest 占位/89.0 编造数字 全清 ✓
- 嵌入 4 图 = 引用图族 {1,2,3,4} 配平 ✓
- Abstract 247 词（JTB ≤250）✓
- 尾节四件套（Author contributions/Competing interests/Data availability/Figure legends）✓

## 提交人工项（用户终审）

1. 全文人工通读（重点：R3 两口径段/分裂误差披露段/零反馈段——三轮评审新增）
2. ScholarOne 表单：推荐审稿人（系统内填写，cover letter 未列人名防编造）
3. ORCID 关联
4. Research elements（可选）
5. JTB 初投稿格式宽松（Free Format）——行号可在提交系统勾选添加，或保留现 docx 双倍行距
6. 换刊决策最终拍板

## 历史参照

- v1（Vita-2026-0502）在审：本文为其七环网络扩展独立稿，cover letter 已含披露句
- 六族 JTB 桌拒信建议方向（genetics/molecular biology）不适用于本稿（机制建模在 JTB 正常范围）
