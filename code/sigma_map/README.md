# sigma_map — σ 图检验体系（基因组序列→形态功能）

> 六族系统假说的检验台账伴生目录（computational botany line）
> 纲领文档：`book/thought_sites/KOS_基因组序列到形态功能_六族系统假说纲领_思想站点_20261011.md`
> 台账：纲领 §八（同步时点 67 检，族2×15 为最新）

## 定位

σ 图四空间链 `S(序列)→σ→P(参数)→μ→F(形态)→ν→U(适应度)` 的
六族候选定律检验体系。方法论与本书主线的三通道回溯协议同源：
检前冻结预测 → 确定性判据 → 证伪同样毕业 → 定律精化循环。

## 六族

| 族 | 假说 | 检验代表 |
|---|---|---|
| 1 载体地层学 | 拷贝数变异的承载层分层 | test12-34（46 行对应表大规模证伪→四重叠加精化→谱系带编目） |
| 2 宪章-剧目 | 属级单态宪章 vs 多态剧目 | 真盲评 15 属（检前冻结纪律）+阈值重定标+λ 全景 |
| 3 潜行释放 | 深层库存先行于性状释放 | 蔷薇科三潜行层级+treePL 定年 |
| 4 机制签名 | 类级机制→OG 签名 | 双通道先验-实测对照 |
| 5 迁移固结 | 拷贝迁移-固结时间曲线 | WGD_AGE 109 基线三基因重算 |
| 6 锚点密度 | 锚点家族密度判据 | 28 章密度地图+多维 D+CAM 本体入面板 |

## 目录结构

```
sigma_*.py            检验脚本全量（族1-6；文件名=检号）
outputs/              检验输出 JSON + 检前冻结预测（证据链；2026-12-20 彩排时补齐——此前未随库分发）
stomata_loop/phase_a_phenotype.py  系统发育比较模块（直接依赖）
stomata_loop/phase_h_discrete.py   Mk 离散性状拟合（直接依赖）
stomata_loop/data/gbotb_extended_tpl.rda  GBOTB 扩展树（74,529 tips）
stomata_loop/data/cache_homology/  Compara 同源谱缓存（证据链数据资产）
```

## 复跑示例

```bash
# 纯本地重分析（零网络）
python3 sigma_family2_lambda_panorama.py
# 依赖树+rdata 的属级盲评（需 FOC pdf 于外部 data/FOC_pdfs/，缓存已带）
python3 sigma_family2_betula.py
```

依赖：Python 3.9+；numpy；scipy 可选；纯本地重分析示例仅需 numpy。属级盲评示例完整依赖闭包（2026-12-20 彩排实测）：`pip install openpyxl rdata PyMuPDF`——openpyxl=phase_a_phenotype 性状表；rdata=GBOTB 树；PyMuPDF=FOC pdf 文本提取。

## 数据边界（如实记录）

- FOC pdf 不入库（版权）；`cache_homology` 为 Ensembl Compara
  检验时点快照
- Gentiana 检验 BLOCKED：GBOTB 对中国特有草本大属欠采样
  （上树 3/248）——树上覆盖检查已入选属预检清单
