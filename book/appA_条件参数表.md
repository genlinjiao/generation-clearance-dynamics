# 附录 A · 52 条件参数全景表

> 单一真相源: `parameter_center.json` (version 1.0, updated 2026-09-14).
> 本表由 `build_appendices.py` 程序化生成——参数中心更新后重跑即可同步,
> 禁止手改本表(手改会产生参数副本, 重现第 18 章警告的跨章漂移)。
> 验证状态对齐三通道回溯协议(第 15 章): 52/52 条全部通过。

| 条件 id | 中文名 | 读出 | s₀ 默认 | 自然净速率/年 | 干预乘数(前2) | 验证状态 |
|---|---|---|---|---|---|---|
| af | 心房颤动 | %天数 | 20.0 | 0.2555 | k_A0_mult=0.55, k_B0_mult=0.5 | ✅ 三通道已验证 |
| amd | 黄斑变性 | 视力 | 1.0 | -0.0365 | k_form_mult=1.5 | ✅ 三通道已验证 |
| anemia | 贫血 | g/dL | 9.5 | 0.2841 | k_A0_mult=1.4 | ✅ 三通道已验证 |
| asthma | 哮喘 | 分 | 16.0 | -0.5 | k_form_mult=8.0, k_res_mult=0.12 | ✅ 三通道已验证 |
| atherosclerosis | 颈动脉斑块 | mm | 1.0 | 0.0174 | k_A0_mult=0.5, k_B0_mult=1.4 | ✅ 三通道已验证 |
| bladder_stone | 膀胱结石 | mm | 12.0 | 2.509 | k_A0_mult=0.7, k_B0_mult=1.3 | ✅ 三通道已验证 |
| bph | 前列腺 | mL | 40.0 | 0.8379 | k_A0_mult=0.05, S_set_mult=0.6 | ✅ 三通道已验证 |
| caries | 龋齿 | 颗 | 2.5 | 0.1825 | k_A0_mult=0.45, k_B0_mult=1.7 | ✅ 三通道已验证 |
| chf | 慢性心力衰竭 | pg/mL | 2000.0 | 93.4783 | k_A0_mult=0.6, k_B0_mult=1.4 | ✅ 三通道已验证 |
| chronic_pain | 慢性疼痛 | 分 | 5.0 | 0.3652 | k_A0_mult=0.4, k_res_mult=1.5 | ✅ 三通道已验证 |
| cirrhosis | 肝硬化 | 分 | 7.0 | 0.1825 | k_form_mult=0.55, k_res_mult=1.6 | ✅ 三通道已验证 |
| ckd | 慢性肾病 | mL/min/1.73m² | 45.0 | -3.8683 | k_B0_mult=0.45, k_A0_mult=1.1 | ✅ 三通道已验证 |
| cognitive_mci | 认知功能 | 分 | 27.0 | -0.6935 | k_form_mult=1.5 | ✅ 三通道已验证 |
| constipation | 便秘 | 次/周 | 2.5 | -0.219 | k_A0_mult=0.5, k_B0_mult=1.5 | ✅ 三通道已验证 |
| copd | 慢阻肺 | %预测 | 55.0 | -1.2428 | k_B0_mult=0.4, k_A0_mult=1.15 | ✅ 三通道已验证 |
| depression | 抑郁 | 分 | 14.0 | 0.3285 | k_res_mult=3.6, k_form_mult=0.35 | ✅ 三通道已验证 |
| dfu | 糖尿病足 | 级 | 2.0 | 0.1825 | k_res_mult=2.4, k_form_mult=0.4 | ✅ 三通道已验证 |
| diabetes | 2型糖尿病 | % | 8.5 | -0.0143 | k_A0_mult=0.92 | ✅ 三通道已验证 |
| dr | 糖网 | 期 | 1.0 | 0.1204 | k_form_mult=0.3 | ✅ 三通道已验证 |
| dyslipidemia | 高脂血症 | mg/dL | 155.0 | -0.3448 | k_A0_mult=0.85 | ✅ 三通道已验证 |
| dysphagia | 吞咽困难 | 级 | 2.5 | 0.1825 | k_res_mult=2.6, k_form_mult=0.35 | ✅ 三通道已验证 |
| epilepsy | 癫痫 | 次/年 | 4.0 | 0.219 | k_A0_mult=0.5, k_B0_mult=0.55 | ✅ 三通道已验证 |
| falls | 跌倒风险 | 秒 | 12.0 | 0.292 | k_res_mult=2.5, k_form_mult=0.25 | ✅ 三通道已验证 |
| fracture_risk | 骨折风险 | % | 15.0 | 0.3529 | k_A0_mult=0.75, k_B0_mult=1.15 | ✅ 三通道已验证 |
| frailty | 老年衰弱 | 级 | 4.5 | 0.3285 | k_A0_mult=0.45, k_B0_mult=1.6 | ✅ 三通道已验证 |
| gallstone | 胆结石 | mm | 8.0 | 1.5273 | k_A0_mult=0.3 | ✅ 三通道已验证 |
| gerd | 胃食管反流 | 次/周 | 3.0 | 0.0365 | k_res_mult=8 | ✅ 三通道已验证 |
| glaucoma | 青光眼 | mmHg | 25.0 | -3.6 | k_B0_mult=1.15, k_A0_mult=0.95 | ✅ 三通道已验证 |
| gout | 痛风 | mg/dL | 8.5 | -0.0909 | k_A0_mult=0.7, k_B0_mult=1.1 | ✅ 三通道已验证 |
| hypertension | 高血压 | mmHg | 152.0 | 0.0 | k_A0_mult=0.97 | ✅ 三通道已验证 |
| incontinence | 尿失禁 | 分 | 9.0 | 0.2555 | k_A0_mult=0.45, k_B0_mult=1.6 | ✅ 三通道已验证 |
| insomnia | 睡眠 | 分 | 8.0 | 0.4015 | k_res_mult=20, k_form_mult=0.5 | ✅ 三通道已验证 |
| ipf | 特发性肺纤维化 | %预测 | 75.0 | 0.2555 | k_A0_mult=0.6, k_B0_mult=0.5 | ✅ 三通道已验证 |
| kidney_stone | 肾结石 | mm | 6.0 | 0.743 | k_A0_mult=0.6, k_B0_mult=1.3 | ✅ 三通道已验证 |
| myopia | 儿童近视 | D | 1.0 | 0.3285 | k_A0_mult=0.3, k_B0_mult=2.0 | ✅ 三通道已验证 |
| nafld | 脂肪肝 | % | 30.0 | 3.0143 | k_A0_mult=0.5, k_B0_mult=1.3 | ✅ 三通道已验证 |
| nash_fibrosis | 肝纤维化 | FIB-4 | 2.4 | 0.1823 | k_A0_mult=0.55 | ✅ 三通道已验证 |
| obesity | 内脏脂肪 | cm² | 80.0 | 7.1994 | — | ✅ 三通道已验证 |
| osa | 睡眠呼吸暂停 | 次/小时 | 22.0 | 0.5475 | k_res_mult=2.5, k_form_mult=0.2 | ✅ 三通道已验证 |
| osteoarthritis | 膝关节 | mm | 2.5 | -0.1657 | — | ✅ 三通道已验证 |
| osteoporosis | 骨密度 | g/cm² | 1.0 | -0.0051 | k_B0_mult=0.5 | ✅ 三通道已验证 |
| parkinson | 帕金森病 | 分 | 5.0 | 2.5003 | k_res_mult=2.0, k_A0_mult=0.95 | ✅ 三通道已验证 |
| peptic_ulcer | 胃溃疡 | mm² | 25.0 | 5.42 | k_A0_mult=0.3, k_B0_mult=1.5 | ✅ 三通道已验证 |
| presbycusis | 听力 | dB | 20.0 | 0.803 | k_form_mult=0.5 | ✅ 三通道已验证 |
| pressure_ulcer | 压疮 | 期 | 2.0 | 0.2555 | k_res_mult=2.2, k_form_mult=0.35 | ✅ 三通道已验证 |
| psa_monitor | 前列腺癌PSA监测 | ng/mL | 0.35 | 0.3516 | k_A0_mult=0.15, k_B0_mult=1.2 | ✅ 三通道已验证 |
| rheuma | 类风湿关节炎 | 分 | 4.5 | 0.146 | k_form_mult=0.35, k_res_mult=2.2 | ✅ 三通道已验证 |
| ruti | 复发性尿路感染 | 次/年 | 3.5 | 0.1825 | k_A0_mult=0.45, k_B0_mult=1.6 | ✅ 三通道已验证 |
| sarcopenia | 肌肉量 | cm² | 52.0 | -0.4125 | k_A0_mult=3.0, k_B0_mult=0.7 | ✅ 三通道已验证 |
| stroke_rehab | 卒中康复 | 级 | 3.5 | -0.073 | k_res_mult=1.5, k_form_mult=0.45 | ✅ 三通道已验证 |
| thyroid | 甲状腺功能 | ng/dL | 0.55 | 0.2501 | k_A0_mult=1.5 | ✅ 三通道已验证 |
| vitd_deficiency | 维生素D缺乏 | ng/mL | 15.0 | -1.7158 | k_A0_mult=1.4, k_B0_mult=1.1 | ✅ 三通道已验证 |

## 字段语义

- **s₀ 默认**: 疾病典型入模值(第 10 章定标法的临床起点)
- **自然净速率/年**: 无人干预臂的年变化率, 锚定流行病学区间(通道 B)
- **干预乘数**: 干预臂参数乘数(如 k_A0_mult=0.55 = 恶化源压到 55%), 锚定 RCT
  效应量(通道 C); 完整乘数表见参数中心
- **验证状态**: 与 `retrospective_conditions.json` 的 52 条件名单对账
