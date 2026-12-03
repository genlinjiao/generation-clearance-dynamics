# MaSIF 方法论文大纲（M1 细化版，2026-12-03）

## 工作题名（候选，投稿前定稿）

1. **Auditable protein-surface learning: negative-design ladders, structure-identity collapse, and a lightweight replication pipeline**
2. A lightweight replication pipeline for protein-surface interface learning: negative-design methodology and failure-mode forensics

定位声明：**可复现审计型方法论文**（非 SOTA 型）——贡献是审计方法论与失败模式取证，不是新 SOTA。与 MaSIF 原文（Gainza et al., Nat Methods 2020）互补非竞争。

## 目标期刊

- 首选：**Bioinformatics**（E8 同刊，编辑熟悉约束连锁审计协议风格；Original Paper 或 Application Note 两轨——本稿走 Original Paper）
- 备选：JTB / Bioinformatics Advances

## 表述纪律（写作前固定）

1. 候选语言——AUROC 数值后不写 "outperforms SOTA"；与 MaSIF 对比只说 "complementary"
2. 审计叙事——负结果与拦截记录是贡献本体（"corrected failures are part of the result"）
3. 全部数值从 result JSON 提取，不凭记忆
4. 三关检查术语统一：C1 单维探针 / C2 有效信息量 / C3 线性探针 / 第三关 neg_same 对照
5. Level-4 nominal 参数声明贯穿（与 microline 同纪律）

## 素材清单（全部已验证 result JSON，位于 scene_mathematics/extended/molecular_scene/）

| 素材 | 来源文件 | 关键数值 |
|---|---|---|
| 校准 12 格 | calibrate_biomolecular_interaction 输出 | 功能级 4/4 pass (AUROC 0.831–0.865)；伙伴/motif 级 fail |
| 易负 MVP | ppi_mvp_v2 | 0.9878（链级 0.54 / 残基级基线 0.68 对照） |
| 远距负 | masif_pytorch_retrain（1992 结构） | 0.9360 |
| 中距负 | masif_full_midneg | 0.8614 |
| 错误伙伴负（1992） | masif_wrongpartner | 0.7776 |
| 错误伙伴负（271 残基级 MLP） | interface_residue_mlp / hard_negative_test | 0.6779 |
| 同架构小面板（271 PointNet） | masif_pytorch_retrain | 0.3810（数据不足基线） |
| 受控对比（BM5.5） | masif_bm55_controlled | 0.8079 增强 / 0.7821 无增强 |
| 受控对比（全量修复） | masif_bm55_full | 0.8183 |
| 表示层（质心 v4） | masif_v4 | 0.5107 |
| 表示层（表面 v5） | masif_v5 | 0.9494 |
| v5 广域泛化 | masif_v5_wide | 0.8373 |
| Phase1 分类头（表面/质心） | masif_v5_phase1 | 0.7752 / 0.8183 |
| 塌缩证据 | masif_encoder_v3 + v3_gate3 | E2 0.9783 / E3 0.9794 作废；neg_same dot 0.9330 > 正对 0.9234；gate AUROC 0.4255 |
| 三关拦截② | motif 校准 | motif V2 = 1.0 作废（不对称评估） |
| 消融四项 | masif_ablation | A0 0.7844 / A1 去化学 −0.015 / A2 去位置 −0.159 / A3 mean-pool −0.019 / A4 增强 +0.014 |
| 嵌入通道关闭 | masif_phase2 / masif_infonce | 0.5868 / 0.6430 / 0.6159 / 0.6489 全 partial |

## 节级大纲（目标 5–6k 词）

### Abstract（~200 词）
管线一句话 → 负设计阶梯发现（AUROC 不可跨设计比较）→ 塌缩机制 + 三关两次拦截 → 表示层受控对比 +0.44 → 两阶段分工（界面定位 / 错误伙伴排序）→ 轻量管线（纯 numpy 0.2s/文件）→ 可复现审计定位声明。

### R1 Introduction + 负设计阶梯（~1200 词）
- R1.1 背景：蛋白表面学习（MaSIF 一系）的几何深度学习路线；表面组视角（表面互补性进参数）
- R1.2 三个方法论缺口：①负样本设计文献常不披露 ②大数字 AUROC 缺假发现拦截 ③表示层贡献无受控测量
- R1.3 本文贡献四件套声明（阶梯方法论 / 塌缩机制+三关 / 受控对比 / 轻量管线）
- R1.4 **负设计阶梯**（Fig1 + Table1）：四级负样本定义 + 同设计对照原则（"AUROC 不可跨设计比较"）——0.936 / 0.861 / 0.778 / 0.511 同架构阶梯 + 0.678 残基级 + 0.988 易负对照

### R2 结构身份塌缩与三关审计（~1300 词）
- R2.1 大数字假发现实录：v3 富特征 0.9783 / 组合 0.9794 / BM5.5 0.9869
- R2.2 三关检查全程：C1 单维 ≈0.5 / C2 有效点数 0.4835 / C3 线性探针 0.542（特征干净）→ 第三关 neg_same 对照 AUROC 0.4255 → **STRUCTURE_IDENTITY_COLLAPSE 确证**（Fig2：neg_same dot 0.9330 > 正对 0.9234）
- R2.3 机制解读：错误伙伴负 × 批内负采样下，记结构比学互补更优（冻结预登记的假负风险实际发生且为主导解）
- R2.4 关闭原因分类：v1/v2/v3 负设计缺陷 vs v4 表示层上限——两独立原因共同关闭
- R2.5 三关第二次拦截（motif V2 = 1.0，不对称评估比较）——拦截器是可复用假发现检测器

### R3 表示层受控对比（~1000 词）
- R3.1 受控设计：同架构（PointNet 24 维补丁）同负设计（错误伙伴）同切分（文件级 80/20）唯一变量=表示层
- R3.2 结果：质心 0.5107 → 表面描述子 0.9494（+0.44）（Fig3）
- R3.3 消融四项（Table2）：几何主导（A2 去位置 −0.159 最大）化学次要（A1 −0.015）max-pool 微差（A3 −0.019）旋转增强唯一正向（A4 +0.014）
- R3.4 数据质量 vs 数量：策展 111 复合物 0.8079 ≈ 广域 1992 复合物 0.7984——策展质量弥补数据量

### R4 两阶段管线（~1000 词）
- R4.1 阶段一界面定位：表面描述子嵌入 0.9494（BM5.5）/ 0.8373（PDB 广域泛化）
- R4.2 阶段二错误伙伴排序：质心残基分类头 0.8183（BM5.5 全量）vs 表面版 0.7752（−0.043 如实入账：错误伙伴判别需残基组成+全局信息）
- R4.3 分工定版：定位=局部几何主导 / 排序=组成+全局主导——与 MaSIF 原文"定位+排序"分工一致（Fig4）
- R4.4 轻量管线：纯 numpy Shrake-Rupley（92 探针）+ 11 维描述子，无 MSMS/无网格/无 GPU，0.2 s/文件；与原文（MSMS+几何图像+TF 16k 补丁）保真度差距如实标注

### R5 诚实边界与可复现审计（~800 词）
- R5.1 诚实边界五条：BM5.5 数据上限 / 点云丢原子细节 / 结合态坐标限制 / ChIP 分辨率 / 数据量不足
- R5.2 校准先于应用（A2/E6 仪器纪律：功能级注释器定位，伙伴/motif 级判据 fail 如实）
- R5.3 嵌入通道四轮关闭记录（v1/v2/v3/v4）——训练设计与表示层两条独立瓶颈
- R5.4 可复现性：全部 result JSON + 冻结 6 份 + 三关审计链公开；管线依赖 numpy/scipy 标准栈
- R5.5 结语：审计型方法论（阶梯/塌缩/三关/受控对比）作为几何深度学习复现研究的可迁移工作流

### Discussion（并入 R5 或独立，写作时定）

## 图（4 幅，全部由 result JSON 数据绘制，禁凭记忆）

- **Fig1** 负设计阶梯：五级 AUROC 柱状/阶梯图（易负 0.988 / 远距 0.936 / 中距 0.861 / 错误伙伴 0.778 / 同结构难负 0.511）+ 残基级 0.678 对照虚线——视觉化"AUROC 不可跨设计比较"
- **Fig2** STRUCTURE_IDENTITY_COLLAPSE：正对 vs neg_same 的 dot 分布直方图 + gate AUROC 0.4255 标注
- **Fig3** 表示层受控对比：质心 0.5107 vs 表面 0.9494 成对条形（同架构同设计同切分标注）+ 消融四项 Δ
- **Fig4** 两阶段管线流程图：界面定位（0.9494/0.8373）→ 错误伙伴排序（0.8183/0.7752）分工框图

## 表（3 个）

- **Table1** 负样本设计定义（采样方式/语义/AUROC/来源 JSON）
- **Table2** 消融四项（配置/Δ AUROC/读数）
- **Table3** 与 MaSIF 原文对照（表面提取/描述子/数据规模/任务/AUROC 口径——保真度差距如实）

## SI（4 项）

- S1 校准 12 格判定（功能/伙伴/motif × 四档仪器变体）
- S2 嵌入通道全链关闭记录（v1/v2/v3 InfoNCE/v3 三关/v4）
- S3 Phase2 contrastive（0.5868/0.6430）
- S4 PDB 广域数据集统计（49368 检索→2000 采样→1993 下载→1277 处理 OK→129k 接触对）

## 复现声明草稿

全部管线（校准/训练/评估/三关）纯 numpy/scipy 标准栈，结果 JSON 记录输入与阈值；冻结文件 6 份先于运行落盘；双数据集（BM5.5 策展 271 复合物 + PDB 广域 1992 结构）。

## 里程碑

- M1 ✅ 本大纲
- M2 Fig1-2（阶梯图 + 塌缩分布）
- M3 R1-R2 初稿
- M4 R3-R5 + Abstract
- M5 Fig3-4 + 内部对抗评审循环（收敛标准：旧 critical 主题清零）
- M6 投稿包（Bioinformatics 格式 + cover letter）
