# 工作流调用记录（SKILL Invocation Log）

## 调用信息

- 调用的 SKILL：`aquaculture-wastewater-analysis`（定义文件：`skills/aquaculture-wastewater-analysis/SKILL.md`）
- 调用方式：将 SKILL 提供给 AI 执行（Codex），AI 按 SKILL 中的步骤读取数据、拟合模型、绘图并输出结果。
- 执行时间：2026-12（作业周期内）

## 输入数据

| 文件 | 说明 |
| --- | --- |
| `data/kinetics_25C.csv` | 25 °C 动力学数据 |
| `data/isotherms.csv` | 15/25/35 °C 等温线数据 |
| `data/removal_vs_dose.csv` | 去除率随投加量变化 |
| `data/selectivity.csv` | NH₄⁺/NO₂⁻/NO₃⁻ 选择性 |

数据来源：Najafpoor A.A. et al., *Scientific Reports* 16, 26228 (2026)，DOI: 10.1038/s41598-026-44237-6。
本仓库数据为按论文公开参数构建的模型一致复现数据集。

## 执行步骤与产出

1. 读取并清洗 4 个 CSV，检查单位、缺失值与物理合理性 → `outputs/qc_report.json`
2. 动力学拟合（PFO/PSO）→ 参数写入 `outputs/results.json`、`outputs/tables/kinetics.md`
3. 等温线拟合（Langmuir/Freundlich，分温度）→ `outputs/results.json`、`outputs/tables/isotherms.md`
4. 去除率与选择性统计 → `outputs/results.json`
5. 绘图 → `outputs/figures/fig1_kinetics.png`、`fig2_isotherms.png`、`fig3_removal_dose.png`、`fig4_selectivity.png`
6. 网页报告 → `index.html`（交互式图表）

## 质量检查结果

全部通过：输入文件齐全、单位统一、无负值、Ce ≤ C0、动力学单调、每个温度 ≥ 6 个等温线点。

## 主要结论

- NH₄⁺ 吸附符合准二级动力学（PSO 的 R² 高于 PFO）。
- 等温线最符合 Langmuir 模型，单层容量约 3.24–3.57 mg/g，升温有利于吸附。
- 生物炭对 NH₄⁺ 选择性高，NO₂⁻/NO₃⁻ 去除率 < 1%，适合 RAS 硝化后深度除铵。

## 可复现命令

```bash
python skills/aquaculture-wastewater-analysis/scripts/analysis.py
```

GitHub Actions 工作流（`.github/workflows/deploy.yml`）在每次推送时自动执行上述分析并部署 GitHub Pages。
