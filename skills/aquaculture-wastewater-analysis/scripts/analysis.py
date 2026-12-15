#!/usr/bin/env python3
"""水产养殖废水吸附处理数据分析。

读取 data/*.csv，执行 QC、动力学/等温线拟合、去除率统计与绘图，
将结构化结果写入 outputs/。本脚本由 SKILL: aquaculture-wastewater-analysis 驱动。
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / "data"
OUT_DIR = ROOT / "outputs"
FIG_DIR = OUT_DIR / "figures"
TABLE_DIR = OUT_DIR / "tables"

plt.rcParams["axes.unicode_minus"] = False


def linreg(x: np.ndarray, y: np.ndarray) -> dict:
    """一阶多项式回归，返回 slope/intercept/r2。"""
    slope, intercept = np.polyfit(x, y, 1)
    y_pred = slope * x + intercept
    ss_res = float(np.sum((y - y_pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return {"slope": float(slope), "intercept": float(intercept), "r2": r2}


def r2_score(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    ss_res = float(np.sum((y_true - y_pred) ** 2))
    ss_tot = float(np.sum((y_true - np.mean(y_true)) ** 2))
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")


def pso_eq(t: np.ndarray, qe: float, k2: float) -> np.ndarray:
    return (qe**2 * k2 * t) / (1.0 + qe * k2 * t)


def pfo_eq(t: np.ndarray, qe: float, k1: float) -> np.ndarray:
    return qe * (1.0 - np.exp(-k1 * t))


def langmuir_eq(ce: np.ndarray, qmax: float, kl: float) -> np.ndarray:
    return qmax * kl * ce / (1.0 + kl * ce)


def freundlich_eq(ce: np.ndarray, kf: float, n: float) -> np.ndarray:
    return kf * np.power(ce, 1.0 / n)


def load_csv(name: str, required: list[str]) -> pd.DataFrame:
    path = DATA_DIR / name
    if not path.exists():
        raise FileNotFoundError(f"缺少输入文件: {path}")
    df = pd.read_csv(path)
    for col in required:
        if col not in df.columns:
            raise ValueError(f"{name} 缺少必需列: {col}")
    return df


def qc_checks() -> dict:
    checks: dict[str, list[str]] = {"passed": [], "failed": []}
    kin = load_csv("kinetics_25C.csv", ["time_min", "qt_mg_g", "ce_mg_L"])
    iso = load_csv("isotherms.csv", ["temperature_C", "c0_mg_L", "ce_mg_L", "qe_mg_g"])
    dose = load_csv(
        "removal_vs_dose.csv",
        ["dose_g_L", "nh4_removal_pct", "no2_removal_pct", "no3_removal_pct"],
    )
    sel = load_csv("selectivity.csv", ["species", "c0_mg_L", "ce_mg_L", "removal_pct", "qe_mg_g"])

    def ok(name: str, condition: bool) -> None:
        (checks["passed"] if condition else checks["failed"]).append(name)

    ok("动力学无负吸附量/浓度", bool((kin["qt_mg_g"] >= 0).all() and (kin["ce_mg_L"] >= 0).all()))
    ok("动力学吸附量随时间单调不减", bool(np.all(np.diff(kin["qt_mg_g"].to_numpy()) >= -1e-6)))
    ok(
        "等温线 Ce <= C0",
        bool((iso["ce_mg_L"] <= iso["c0_mg_L"]).all()),
    )
    ok("等温线无负值", bool((iso[["c0_mg_L", "ce_mg_L", "qe_mg_g"]] >= 0).all().all()))
    ok("等温线包含三个温度", set(iso["temperature_C"].unique()) == {15, 25, 35})
    ok(
        "去除率在 0-100 之间",
        bool(
            dose[["nh4_removal_pct", "no2_removal_pct", "no3_removal_pct"]]
            .apply(lambda s: s.between(0, 100))
            .all()
            .all()
        ),
    )
    ok("选择性数据无负值", bool((sel[["c0_mg_L", "ce_mg_L", "qe_mg_g"]] >= 0).all().all()))
    ok("每个温度至少有 6 个等温线点", bool(iso.groupby("temperature_C").size().ge(6).all()))

    return checks


def fit_kinetics(kin: pd.DataFrame) -> dict:
    t = kin["time_min"].to_numpy(dtype=float)
    qt = kin["qt_mg_g"].to_numpy(dtype=float)
    qe_exp = float(qt.max())

    # 准一级线性化：需要 qe - qt > 0
    mask = (qe_exp - qt) > 1e-6
    t_pfo, qt_pfo = t[mask], qt[mask]
    pfo_lin = linreg(t_pfo, np.log(qe_exp - qt_pfo))
    k1 = float(-pfo_lin["slope"])

    # 准二级线性化：t/qt 对 t
    m2 = t > 0
    pso_lin = linreg(t[m2], t[m2] / qt[m2])
    qe_pso_lin = float(1.0 / pso_lin["slope"])
    k2_lin = float(pso_lin["slope"] ** 2 / pso_lin["intercept"])

    # 非线性拟合（失败时回退到线性化参数，保证流程可复现）
    try:
        popt_pso, _ = curve_fit(
            pso_eq, t[m2], qt[m2], p0=[qe_pso_lin, k2_lin], maxfev=20000
        )
    except Exception:
        popt_pso = [qe_pso_lin, k2_lin]
    try:
        popt_pfo, _ = curve_fit(
            pfo_eq, t, qt, p0=[qe_exp, max(k1, 1e-4)], maxfev=20000
        )
    except Exception:
        popt_pfo = [qe_exp, max(k1, 1e-4)]

    pso_r2 = r2_score(qt[m2], pso_eq(t[m2], *popt_pso))
    pfo_r2 = r2_score(qt, pfo_eq(t, *popt_pfo))

    return {
        "qe_exp_mg_g": round(qe_exp, 4),
        "pfo": {
            "k1_1_per_min": round(k1, 6),
            "qe_mg_g": round(float(math.exp(pfo_lin["intercept"])), 4),
            "r2": round(pfo_lin["r2"], 6),
            "r2_nonlinear": round(pfo_r2, 6),
        },
        "pso": {
            "k2_g_per_mg_min": round(k2_lin, 6),
            "qe_mg_g": round(qe_pso_lin, 4),
            "r2": round(pso_lin["r2"], 6),
            "r2_nonlinear": round(pso_r2, 6),
            "qe_fit_mg_g": round(float(popt_pso[0]), 4),
            "k2_fit_g_per_mg_min": round(float(popt_pso[1]), 6),
        },
        "best_model": "pseudo-second-order" if pso_lin["r2"] >= pfo_lin["r2"] else "pseudo-first-order",
    }


def fit_isotherms(iso: pd.DataFrame) -> dict:
    results = {}
    for temp, grp in iso.groupby("temperature_C"):
        ce = grp["ce_mg_L"].to_numpy(dtype=float)
        qe = grp["qe_mg_g"].to_numpy(dtype=float)

        lang_lin = linreg(ce, ce / qe)
        qmax_lin = float(1.0 / lang_lin["slope"])
        kl_lin = float(lang_lin["slope"] / lang_lin["intercept"])

        freund_lin = linreg(np.log(ce), np.log(qe))
        n_lin = float(1.0 / freund_lin["slope"])
        kf_lin = float(math.exp(freund_lin["intercept"]))

        try:
            popt_lang, _ = curve_fit(
                langmuir_eq, ce, qe, p0=[qmax_lin, kl_lin], maxfev=20000
            )
        except Exception:
            popt_lang = [qmax_lin, kl_lin]
        try:
            popt_freund, _ = curve_fit(
                freundlich_eq, ce, qe, p0=[kf_lin, max(n_lin, 1.0)], maxfev=20000
            )
        except Exception:
            popt_freund = [kf_lin, max(n_lin, 1.0)]

        results[str(int(temp))] = {
            "langmuir": {
                "qmax_mg_g": round(float(popt_lang[0]), 4),
                "KL_L_per_mg": round(float(popt_lang[1]), 6),
                "r2": round(r2_score(qe, langmuir_eq(ce, *popt_lang)), 6),
            },
            "freundlich": {
                "KF": round(float(popt_freund[0]), 4),
                "n": round(float(popt_freund[1]), 4),
                "r2": round(r2_score(qe, freundlich_eq(ce, *popt_freund)), 6),
            },
            "best_model": (
                "Langmuir"
                if r2_score(qe, langmuir_eq(ce, *popt_lang))
                >= r2_score(qe, freundlich_eq(ce, *popt_freund))
                else "Freundlich"
            ),
        }
    return results


def plot_figures(kin: pd.DataFrame, iso: pd.DataFrame, dose: pd.DataFrame, sel: pd.DataFrame) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    # 图 1：动力学
    t = kin["time_min"].to_numpy(dtype=float)
    qt = kin["qt_mg_g"].to_numpy(dtype=float)
    t_fine = np.linspace(0, max(t), 300)
    qe = float(qt.max())
    pso_lin = linreg(t[t > 0], t[t > 0] / qt[t > 0])
    k2 = float(pso_lin["slope"] ** 2 / pso_lin["intercept"])
    pfo_lin = linreg(t[qe - qt > 1e-6], np.log(qe - qt[qe - qt > 1e-6]))
    k1 = float(-pfo_lin["slope"])

    plt.figure(figsize=(7, 5))
    plt.scatter(t, qt, color="k", zorder=3, label="Experimental")
    plt.plot(t_fine, pso_eq(t_fine, qe, k2), "r-", label=f"Pseudo-second-order R²={pso_lin['r2']:.4f}")
    plt.plot(t_fine, pfo_eq(t_fine, qe, k1), "b--", label=f"Pseudo-first-order R²={pfo_lin['r2']:.4f}")
    plt.xlabel("Time (min)")
    plt.ylabel("qt (mg/g)")
    plt.title("NH4+ adsorption kinetics (25 °C, C0 = 50 mg/L)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(FIG_DIR / "fig1_kinetics.png", dpi=160)
    plt.close()

    # 图 2：等温线
    colors = {15: "b", 25: "g", 35: "r"}
    plt.figure(figsize=(7, 5))
    for temp, grp in iso.groupby("temperature_C"):
        ce = grp["ce_mg_L"].to_numpy(dtype=float)
        qe = grp["qe_mg_g"].to_numpy(dtype=float)
        plt.scatter(ce, qe, color=colors[int(temp)], label=f"{int(temp)} °C")
        ce_fine = np.linspace(min(ce), max(ce), 200)
        popt, _ = curve_fit(langmuir_eq, ce, qe, p0=[max(qe) * 1.1, 0.05], maxfev=20000)
        plt.plot(ce_fine, langmuir_eq(ce_fine, *popt), color=colors[int(temp)], alpha=0.6)
    plt.xlabel("Ce (mg/L)")
    plt.ylabel("qe (mg/g)")
    plt.title("NH4+ adsorption isotherms (Langmuir fit)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(FIG_DIR / "fig2_isotherms.png", dpi=160)
    plt.close()

    # 图 3：去除率随投加量变化
    d = dose["dose_g_L"].to_numpy(dtype=float)
    plt.figure(figsize=(7, 5))
    plt.plot(d, dose["nh4_removal_pct"], "o-", label="NH4+")
    plt.plot(d, dose["no2_removal_pct"], "s--", label="NO2-")
    plt.plot(d, dose["no3_removal_pct"], "^--", label="NO3-")
    plt.xlabel("Dosage (g/L)")
    plt.ylabel("Removal efficiency (%)")
    plt.title("Removal efficiency vs dosage")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(FIG_DIR / "fig3_removal_dose.png", dpi=160)
    plt.close()

    # 图 4：选择性
    plt.figure(figsize=(7, 5))
    bars = plt.bar(sel["species"], sel["removal_pct"], color=["#4C72B0", "#DD8452", "#55A868"])
    plt.ylabel("Removal efficiency (%)")
    plt.title("Selectivity of NH4+/NO2-/NO3- (C0 = 50 mg/L, 10 g/L)")
    for bar, val in zip(bars, sel["removal_pct"]):
        plt.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1, f"{val:.1f}%", ha="center")
    plt.ylim(0, 60)
    plt.tight_layout()
    plt.savefig(FIG_DIR / "fig4_selectivity.png", dpi=160)
    plt.close()


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    checks = qc_checks()
    kin = load_csv("kinetics_25C.csv", ["time_min", "qt_mg_g", "ce_mg_L"])
    iso = load_csv("isotherms.csv", ["temperature_C", "c0_mg_L", "ce_mg_L", "qe_mg_g"])
    dose = load_csv(
        "removal_vs_dose.csv",
        ["dose_g_L", "nh4_removal_pct", "no2_removal_pct", "no3_removal_pct"],
    )
    sel = load_csv("selectivity.csv", ["species", "c0_mg_L", "ce_mg_L", "removal_pct", "qe_mg_g"])

    kinetics = fit_kinetics(kin)
    isotherms = fit_isotherms(iso)
    selectivity = sel.to_dict(orient="records")
    removal_vs_dose = dose.to_dict(orient="records")

    if checks["failed"]:
        raise SystemExit(f"QC 未通过: {checks['failed']}")

    results = {
        "source": "Najafpoor et al., Sci Rep 16, 26228 (2026), DOI:10.1038/s41598-026-44237-6",
        "note": "模型一致的复现数据集：按论文公开参数构建，用于复现核心图表与结论。",
        "qc": checks,
        "kinetics": kinetics,
        "isotherms": isotherms,
        "selectivity": selectivity,
        "removal_vs_dose": removal_vs_dose,
    }

    (OUT_DIR / "results.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    (OUT_DIR / "qc_report.json").write_text(
        json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    # 参数表（Markdown）
    kin_rows = [
        "| 模型 | k | qe (mg/g) | R² |",
        "| --- | --- | --- | --- |",
        f"| 准一级 PFO | k1={kinetics['pfo']['k1_1_per_min']} min⁻¹ | {kinetics['pfo']['qe_mg_g']} | {kinetics['pfo']['r2']:.4f} |",
        f"| 准二级 PSO | k2={kinetics['pso']['k2_g_per_mg_min']} g/(mg·min) | {kinetics['pso']['qe_mg_g']} | {kinetics['pso']['r2']:.4f} |",
    ]
    (TABLE_DIR / "kinetics.md").write_text("\n".join(kin_rows) + "\n", encoding="utf-8")

    iso_rows = [
        "| 温度 (°C) | Langmuir qmax (mg/g) | Langmuir KL (L/mg) | Langmuir R² | Freundlich KF | Freundlich n | Freundlich R² |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for temp in ["15", "25", "35"]:
        r = isotherms[temp]
        iso_rows.append(
            f"| {temp} | {r['langmuir']['qmax_mg_g']} | {r['langmuir']['KL_L_per_mg']} | "
            f"{r['langmuir']['r2']:.4f} | {r['freundlich']['KF']} | {r['freundlich']['n']} | "
            f"{r['freundlich']['r2']:.4f} |"
        )
    (TABLE_DIR / "isotherms.md").write_text("\n".join(iso_rows) + "\n", encoding="utf-8")

    plot_figures(kin, iso, dose, sel)
    print("分析完成，输出已写入 outputs/")
    print(json.dumps({"kinetics": kinetics, "isotherms": isotherms}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
