---
name: aquaculture-wastewater-analysis
description: 对水产养殖废水（RAS 尾水）吸附处理实验数据进行清洗、动力学/等温线拟合、去除率统计与图表生成，用于复现已发表论文的核心结论。适用于包含吸附量-时间、吸附量-平衡浓度、去除率-投加量等结构化 CSV 数据的分析任务。
---

# 水产养殖废水吸附处理数据分析工作流

## 任务目标

基于水产养殖废水（重点：循环水养殖 RAS 硝化后低浓度氨氮尾水）的吸附实验数据，完成以下分析，并以图表与结构化结果文件形式输出：

1. 数据质量检查与预处理（单位、缺失值、物理合理性）。
2. 吸附动力学拟合：准一级（PFO）、准二级（PSO）模型。
3. 吸附等温线拟合：Langmuir、Freundlich 模型。
4. 去除率随投加量变化，以及 NH₄⁺/NO₂⁻/NO₃⁻ 选择性比较。
5. 汇总拟合参数与统计结论，生成可直接发布的图表与结果文件。

本工作流用于复现论文：Najafpoor A.A. et al., *Scientific Reports* 16, 26228 (2026),
DOI: [10.1038/s41598-026-44237-6](https://doi.org/10.1038/s41598-026-44237-6)（开放获取，CC BY）。

## 输入数据规范

输入为仓库 `data/` 目录下的 UTF-8 CSV 文件，具体字段见
[references/data_schema.md](references/data_schema.md)。必须满足：

- 浓度单位为 `mg/L`，吸附量单位为 `mg/g`，时间单位为 `min`，温度单位为 `°C`。
- 缺失值以空字段或 `NA` 表示；不允许出现负的吸附量或负浓度。
- 质量守恒要求 `Ce ≤ C0`；动力学数据 `qt` 随时间非严格递减且趋于平稳。

如字段、单位或格式不符合规范，先进行清洗并记录变更，不要直接拟合。

## 分析步骤

1. **读取与清洗**：加载 `data/*.csv`，统一列名，将 `NA`/空值转为缺失值，数值列转为 float。
2. **质量检查**：按 [references/data_schema.md](references/data_schema.md) 的 QC 标准逐项检查，生成 QC 报告并写入 `outputs/qc_report.json`。
3. **动力学拟合**：
   - 准一级：对 `ln(qe-qt) ~ t` 做线性回归；`qe` 取平衡吸附量。
   - 准二级：对 `t/qt ~ t` 做线性回归，再由斜率/截距反推 `qe`、`k2`。
   - 记录每个模型的 `k`、`qe`、`R²`，以 `R²` 更高者为更优模型。
4. **等温线拟合**：
   - Langmuir：对 `Ce/qe ~ Ce` 线性回归，反推 `qmax`、`KL`。
   - Freundlich：对 `ln(qe) ~ ln(Ce)` 线性回归，反推 `KF`、`1/n`。
   - 分温度（15/25/35 °C）分别拟合，记录 `qmax`、`KL`、`KF`、`n`、`R²`。
5. **去除率与选择性**：计算 `R(%) = (C0-Ce)/C0×100`；比较不同投加量与不同氮形态。
6. **绘图**：按 [references/data_schema.md](references/data_schema.md) 的绘图要求生成 PNG 图表。
7. **写结果**：生成 `outputs/results.json`、`outputs/tables/*.md`，并复核所有图表与参数。

## 质量检查标准

- 拟合模型 `R²` 阈值：Langmuir 与 PSO 的 `R² ≥ 0.98` 视为可接受（与原文结论一致）。
- 模型比较：PSO 的 `R²` 应不低于 PFO；Langmuir 的 `R²` 应不低于 Freundlich。
- 参数物理范围：`qmax` 与 `qe` 应在 0–10 mg/g 量级；`k2 > 0`；`n > 1`。
- 任一检查未通过时，停止并报告问题，不生成最终图表。

## 输出格式

所有输出写入仓库 `outputs/`：

- `outputs/results.json`：拟合参数、R²、去除率、QC 状态的结构化结果。
- `outputs/qc_report.json`：质量检查明细。
- `outputs/tables/kinetics.md`、`outputs/tables/isotherms.md`：参数表。
- `outputs/figures/*.png`：动力学、等温线、去除率、选择性图表。
- 网页报告 `index.html`（仓库根目录）展示交互式图表与结论。

## 执行方式

运行 `scripts/analysis.py` 完成全部步骤：

```bash
python skills/aquaculture-wastewater-analysis/scripts/analysis.py
```

脚本会自动定位仓库根目录，读取 `data/`，写入 `outputs/`。GitHub Actions 在
`.github/workflows/deploy.yml` 中调用同一脚本，并将站点部署到 GitHub Pages。
