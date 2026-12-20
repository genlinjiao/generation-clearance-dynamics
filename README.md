# 生成-清除动力学：可计算的数字孪生生命模型

> 《Generation-Clearance Dynamics: A Computable Digital-Twin Model of Life》
> 代码与数据伴生库（book companion repository）

本书提出并验证一个可计算的生命模型框架：所有慢性过程归约为同一
生成-清除动力学形式 `dS/dt = k_form·A − k_res·B`（A=恶化源，B=修复力），
方程形式由生理学共识先验锁定，参数由发表文献锚点定标，
每个条件经三通道回溯协议（区分度/速率谱/干预效应）独立证伪。

**当前覆盖：54 个条件 · 52/54 三通道验证通过（2 个已知存量 fail 如实保留）· 15 类目**

## 目录结构

```
book/      全书七章十八章 + 附录 A-E（Markdown）+ 合稿 v1.0 + 7 图
code/      机制工厂与验证协议（52 条件）
figures/   数据驱动图（源码生成）
results/   三通道验证输出全档 + 参数中心（单一真相源）
```

## 复跑验证

```bash
cd code
python3 -c "from retrospective_validation import run_conditions_validation; run_conditions_validation()"
# 预期输出: 总计: 52/54 条件通过
# （54 条件 = 52 通过 + 2 个已知存量 fail（fracture_risk / low_hdl，区分度通道历史遗留），
#   如实保留不剔除；2026-12-20 干净 clone 复跑实测与此一致）
```

依赖：Python 3.9+；核心协议仅用标准库；`immune_editing_three_phase.py`
需 numpy；影像算子的图像函数需 Pillow（懒加载，可选）。

## 方法学要点

- **三通道回溯协议**：区分度（分类）/速率谱（预测）/干预效应（评估）
  三条独立证伪标准，快变量用稳态判据、慢变量用年速率判据
- **诚实定标四原则**：名义参数声明、减缓非逆转、不可知处显式声明、
  判读协议先验声明
- **书码互喂**：书中每个命题对应可运行脚本与验证输出（各章末"证据与代码"）

## 许可证

- `code/`：[MIT License](LICENSE-CODE)
- `book/` 与 `figures/`：[CC BY-NC-ND 4.0](LICENSE-TEXT)（署名-非商业性使用-禁止演绎）

## 引用

如引用本框架或验证协议，请标注：焦根林，《生成-清除动力学：可计算的
数字孪生生命模型》（书稿 + 本伴生库），2026。
