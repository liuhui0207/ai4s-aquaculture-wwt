# 输入数据规范与模型公式

## 数据文件

| 文件 | 内容 | 关键字段 |
| --- | --- | --- |
| `data/kinetics_25C.csv` | 25 °C、投加量 10 g/L、C0=50 mg/L 下 NH₄⁺ 吸附量随时间变化 | `time_min`, `qt_mg_g`, `ce_mg_L` |
| `data/isotherms.csv` | 15/25/35 °C 下不同平衡浓度对应的平衡吸附量 | `temperature_C`, `c0_mg_L`, `ce_mg_L`, `qe_mg_g` |
| `data/removal_vs_dose.csv` | 不同投加量下的去除率与选择性 | `dose_g_L`, `nh4_removal_pct`, `no2_removal_pct`, `no3_removal_pct` |
| `data/selectivity.csv` | 单一氮形态在 C0=50 mg/L、投加量 10 g/L 下的去除情况 | `species`, `c0_mg_L`, `ce_mg_L`, `removal_pct`, `qe_mg_g` |

## 单位与约束

- 浓度 `mg/L`；吸附量 `mg/g`；时间 `min`；温度 `°C`。
- 吸附量由质量衡算给出：`qe = (C0 - Ce) × V / m`，`V = 0.1 L`。
- `kinetics_25C.csv` 中 `ce_mg_L = 50 - 10 × qt_mg_g`。
- 缺失值：空字符串或 `NA`。

## 模型公式

准一级（PFO）：

```
ln(qe - qt) = ln(qe) - k1 × t
```

准二级（PSO）：

```
t / qt = 1 / (k2 × qe²) + t / qe
```

Langmuir：

```
Ce / qe = 1 / (qmax × KL) + Ce / qmax
```

Freundlich：

```
ln(qe) = ln(KF) + (1/n) × ln(Ce)
```

去除率：

```
R(%) = (C0 - Ce) / C0 × 100
```

## QC 检查清单

1. 数值列无非法字符；`NA` 被正确识别。
2. 无负 `qt`、`qe`、`ce`、`c0`。
3. 任意行 `ce <= c0`。
4. 动力学 `qt` 随 `time_min` 单调不减（允许浮点噪声 ≤ 1e-6）。
5. 等温线数据覆盖低、中、高三个浓度段。
6. 分温度拟合时每温度至少 6 个点。

## 绘图要求

- 每张图必须有轴标题（含单位）、图例、数据点或误差棒。
- 动力学图：`qt`（mg/g）对 `time`（min），叠加 PFO/PSO 拟合曲线并标注 R²。
- 等温线图：`qe`（mg/g）对 `Ce`（mg/L），三条温度曲线，叠加 Langmuir 拟合线。
- 去除率图：投加量（g/L）对去除率（%），NH₄⁺ 与 NO₂⁻/NO₃⁻ 分开展示。
- 选择性图：不同氮形态的去除率柱状图。
