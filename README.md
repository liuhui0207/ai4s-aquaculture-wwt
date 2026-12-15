# AI4S：循环水养殖尾水氨氮吸附去除分析

面向真实科研需求的数据分析与可视化作业：以粗粒径 Prunus spinosa 生物炭对循环水养殖（RAS）
硝化后低浓度氨氮的吸附去除为对象，复现已发表论文的核心图表与统计结论。

## 复现来源

- 论文：Najafpoor A.A. et al., *Scientific Reports* 16, 26228 (2026)
- DOI：<https://doi.org/10.1038/s41598-026-44237-6>（开放获取，CC BY）
- 关键结论：NH₄⁺ 吸附符合准二级动力学；Langmuir 等温线拟合 R² > 0.98，单层容量 3.24–3.57 mg/g。

> 数据说明：`data/` 内为按论文公开参数构建的**模型一致复现数据集**，用于复现其核心图表；
> 原始实验数据见论文正文与补充材料。

## 仓库结构

```
skills/aquaculture-wastewater-analysis/   # 自建 SKILL（工作流定义）
  SKILL.md
  references/data_schema.md
  scripts/analysis.py
data/                                    # 输入数据（CSV）
docs/invocation-log.md                   # 工作流调用记录
index.html                               # 网页报告（交互式图表）
.github/workflows/deploy.yml             # 自动分析 + 部署 GitHub Pages
outputs/                                 # 分析输出（图表、结果 JSON、参数表）
```

## 本地运行（可选）

```bash
pip install numpy pandas matplotlib scipy
python skills/aquaculture-wastewater-analysis/scripts/analysis.py
```

运行后在 `outputs/` 下生成图表、`results.json`、`qc_report.json` 与参数表。

## 部署到 GitHub Pages

1. 在 GitHub 新建仓库（建议名：`ai4s-aquaculture-wwt`），将本目录推送到 `main` 分支。
2. 打开仓库 Settings → Pages，Source 选择 **GitHub Actions**。
3. 推送后，`.github/workflows/deploy.yml` 会自动运行分析并部署。
4. 访问 `https://<用户名>.github.io/<仓库名>/` 查看在线报告。

## 作业要求对应

| 作业要求 | 对应内容 |
| --- | --- |
| 确定真实科研需求 | 复现 RAS 尾水氨氮吸附去除论文的核心图表与结论 |
| 自建 SKILL | `skills/aquaculture-wastewater-analysis/SKILL.md` |
| 调用 SKILL 完成分析 | `docs/invocation-log.md` + `scripts/analysis.py` + 输出文件 |
| 发布 GitHub Pages | `index.html` + GitHub Actions 自动部署 |
