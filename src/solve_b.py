from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / ".codex_deps"))
os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parents[1] / ".mpl_cache"))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks, savgol_filter


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"
FRINGE_CACHE: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}


def markdown_table(df: pd.DataFrame, floatfmt: str = ".4f") -> str:
    def fmt(v: object) -> str:
        if isinstance(v, (float, np.floating)):
            return format(float(v), floatfmt)
        return str(v)

    headers = [str(c) for c in df.columns]
    rows = [[fmt(v) for v in row] for row in df.to_numpy()]
    out = ["| " + " | ".join(headers) + " |"]
    out.append("| " + " | ".join(["---"] * len(headers)) + " |")
    for row in rows:
        out.append("| " + " | ".join(row) + " |")
    return "\n".join(out)


@dataclass
class Spectrum:
    attachment: str
    material: str
    angle_deg: float
    n_eff: float
    wavenumber: np.ndarray
    reflectance: np.ndarray


def ensure_dirs() -> None:
    RESULTS.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)


def load_spectra() -> list[Spectrum]:
    files = sorted((ROOT / "附件").glob("*.xlsx"))
    meta = [
        ("attachment1", "SiC", 10.0, 2.60),
        ("attachment2", "SiC", 15.0, 2.60),
        ("attachment3", "Si", 10.0, 3.42),
        ("attachment4", "Si", 15.0, 3.42),
    ]
    spectra: list[Spectrum] = []
    for f, (attachment, material, angle, n_eff) in zip(files, meta):
        df = pd.read_excel(f)
        x = df.iloc[:, 0].to_numpy(float)
        y = df.iloc[:, 1].to_numpy(float)
        mask = (y > 0) & np.isfinite(x) & np.isfinite(y)
        spectra.append(Spectrum(attachment, material, angle, n_eff, x[mask], y[mask]))
    return spectra


def analysis_band(sp: Spectrum) -> tuple[np.ndarray, np.ndarray]:
    mask = (sp.wavenumber >= 850) & (sp.wavenumber <= 3300)
    return sp.wavenumber[mask], sp.reflectance[mask]


def moving_average(y: np.ndarray, window: int) -> np.ndarray:
    if window % 2 == 0:
        window += 1
    pad = window // 2
    kernel = np.ones(window) / window
    return np.convolve(np.pad(y, (pad, pad), mode="edge"), kernel, mode="valid")[: len(y)]


def fringe_band(sp: Spectrum) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    cached = FRINGE_CACHE.get(sp.attachment)
    if cached is not None:
        return cached
    x, y = analysis_band(sp)
    baseline = moving_average(y, 801)
    residual = moving_average(y - baseline, 31)
    FRINGE_CACHE[sp.attachment] = (x, residual, baseline)
    return x, residual, baseline


def peak_method(sp: Spectrum) -> dict[str, float | int | str]:
    x, y = analysis_band(sp)
    _, residual, baseline = fringe_band(sp)
    peaks, valleys = detect_extrema(x, residual)

    def calc(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        pos = x[points]
        intervals = np.diff(pos)
        intervals = intervals[(intervals > 40) & (intervals < 520)]
        optical_um = 1e4 / (2 * intervals)
        angle_term = math.sqrt(sp.n_eff**2 - math.sin(math.radians(sp.angle_deg)) ** 2)
        thickness_um = optical_um / angle_term
        return intervals, thickness_um

    intervals_p, d_p = calc(peaks)
    intervals_v, d_v = calc(valleys)
    d_all = np.concatenate([d_p, d_v])
    intervals_all = np.concatenate([intervals_p, intervals_v])
    if len(d_all) == 0:
        raise RuntimeError(f"No valid fringe intervals found for {sp.attachment}")

    med = float(np.median(d_all))
    mad = float(np.median(np.abs(d_all - med)))
    if mad > 0:
        keep = np.abs(d_all - med) <= 2.5 * 1.4826 * mad
        d_clean = d_all[keep]
        interval_clean = intervals_all[keep]
    else:
        d_clean = d_all
        interval_clean = intervals_all

    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.plot(x, y, lw=0.8, label="observed")
    ax.plot(x, baseline, lw=1.0, label="baseline")
    ax.scatter(x[peaks], y[peaks], s=14, label="peaks")
    ax.scatter(x[valleys], y[valleys], s=14, label="valleys")
    ax.set_xlabel("Wavenumber (cm$^{-1}$)")
    ax.set_ylabel("Reflectance (%)")
    ax.set_title(f"{sp.attachment} {sp.material}, incidence {sp.angle_deg:.0f} deg")
    ax.legend(loc="best", fontsize=8)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIGURES / f"{sp.attachment}_peaks.png", dpi=180)
    plt.close(fig)

    return {
        "attachment": sp.attachment,
        "material": sp.material,
        "angle_deg": sp.angle_deg,
        "n_eff": sp.n_eff,
        "peak_count": int(len(peaks)),
        "valley_count": int(len(valleys)),
        "valid_interval_count": int(len(d_clean)),
        "median_spacing_cm-1": float(np.median(interval_clean)),
        "thickness_peak_um": float(np.median(d_clean)),
        "thickness_peak_std_um": float(np.std(d_clean, ddof=1)) if len(d_clean) > 1 else 0.0,
    }


def detect_extrema(x: np.ndarray, residual: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    prominence = max(float(np.std(residual) * 0.10), 0.02)
    step = float(np.median(np.diff(x)))
    min_distance = max(35, int(35 / step))
    peaks, _ = find_peaks(residual, prominence=prominence, distance=min_distance)
    valleys, _ = find_peaks(-residual, prominence=prominence, distance=min_distance)
    return peaks, valleys


def phase_order_method(spectra: list[Spectrum], group_name: str) -> tuple[pd.DataFrame, dict[str, float]]:
    series_rows = []
    systems = []
    for sp in spectra:
        x, residual, _ = fringe_band(sp)
        peaks, valleys = detect_extrema(x, residual)
        angle_term = math.sqrt(sp.n_eff**2 - math.sin(math.radians(sp.angle_deg)) ** 2)
        for kind, idxs in [("peak", peaks), ("valley", valleys)]:
            if len(idxs) < 3:
                continue
            z = x[idxs] * angle_term
            order = np.arange(len(z), dtype=float)
            A = np.column_stack([z, np.ones_like(z)])
            coef, *_ = np.linalg.lstsq(A, order, rcond=None)
            pred = A @ coef
            d_um = float(coef[0] / (2e-4))
            rmse_order = float(np.sqrt(np.mean((order - pred) ** 2)))
            systems.append((sp.attachment, kind, z, order))
            series_rows.append(
                {
                    "group": group_name,
                    "attachment": sp.attachment,
                    "material": sp.material,
                    "angle_deg": sp.angle_deg,
                    "extrema": kind,
                    "point_count": len(z),
                    "thickness_phase_um": d_um,
                    "order_rmse": rmse_order,
                }
            )

    rows = []
    y = []
    for j, (_, _, z, order) in enumerate(systems):
        for zz, oo in zip(z, order):
            row = [zz] + [0.0] * len(systems)
            row[j + 1] = 1.0
            rows.append(row)
            y.append(oo)
    A = np.array(rows)
    y_arr = np.array(y)
    coef, *_ = np.linalg.lstsq(A, y_arr, rcond=None)
    pred = A @ coef
    joint_d = float(coef[0] / (2e-4))
    joint_rmse = float(np.sqrt(np.mean((y_arr - pred) ** 2)))
    single_values = np.array([r["thickness_phase_um"] for r in series_rows], dtype=float)
    joint = {
        "group": group_name,
        "joint_thickness_phase_um": joint_d,
        "joint_order_rmse": joint_rmse,
        "series_mean_um": float(np.mean(single_values)),
        "series_std_um": float(np.std(single_values, ddof=1)) if len(single_values) > 1 else 0.0,
        "series_min_um": float(np.min(single_values)),
        "series_max_um": float(np.max(single_values)),
        "point_count": int(len(y_arr)),
    }
    return pd.DataFrame(series_rows), joint


def phase_argument(x: np.ndarray, sp: Spectrum, d_um: float) -> np.ndarray:
    angle_term = math.sqrt(sp.n_eff**2 - math.sin(math.radians(sp.angle_deg)) ** 2)
    return 4 * np.pi * d_um * 1e-4 * x * angle_term


def design_matrix(x: np.ndarray, sp: Spectrum, d_um: float, harmonics: int, degree: int = 1) -> np.ndarray:
    z = 2 * (x - x.mean()) / (x.max() - x.min())
    cols = [np.ones_like(x)]
    for p in range(1, degree + 1):
        cols.append(z**p)
    phase = phase_argument(x, sp, d_um)
    for k in range(1, harmonics + 1):
        cols.append(np.cos(k * phase))
        cols.append(np.sin(k * phase))
    return np.column_stack(cols)


def fit_linear_for_d(
    spectra: list[Spectrum], d_um: float, harmonics: int
) -> tuple[float, int, int, list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]]:
    rss = 0.0
    nobs = 0
    ncoef = 1
    fitted = []
    for sp in spectra:
        x, y, _ = fringe_band(sp)
        X = design_matrix(x, sp, d_um, harmonics)
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        pred = X @ coef
        resid = y - pred
        rss += float(resid @ resid)
        nobs += len(y)
        ncoef += X.shape[1]
        fitted.append((x, y, pred, resid))
    return rss, nobs, ncoef, fitted


def profile_fit(spectra: list[Spectrum], lo: float, hi: float, harmonics: int) -> dict[str, object]:
    grid = np.linspace(lo, hi, 700)
    rss_values = np.array([fit_linear_for_d(spectra, float(d), harmonics)[0] for d in grid])
    order = np.argsort(rss_values)[:5]
    best = None
    for idx in order:
        center = float(grid[idx])
        span = (hi - lo) / 80
        a = max(lo, center - span)
        b = min(hi, center + span)
        res = minimize_scalar(
            lambda d: fit_linear_for_d(spectra, float(d), harmonics)[0],
            bounds=(a, b),
            method="bounded",
            options={"xatol": 1e-7},
        )
        if best is None or res.fun < best.fun:
            best = res
    assert best is not None
    d = float(best.x)
    rss, nobs, ncoef, fitted = fit_linear_for_d(spectra, d, harmonics)
    rmse = math.sqrt(rss / nobs)
    aic = nobs * math.log(rss / nobs) + 2 * ncoef
    bic = nobs * math.log(rss / nobs) + math.log(nobs) * ncoef

    # A practical profile interval: positions where RMSE is within 2% of its minimum.
    fine = np.linspace(max(lo, d - 0.8), min(hi, d + 0.8), 500)
    fine_rss = np.array([fit_linear_for_d(spectra, float(v), harmonics)[0] for v in fine])
    threshold = rss * 1.02**2
    near = fine[fine_rss <= threshold]
    if len(near) > 0:
        ci_low, ci_high = float(near.min()), float(near.max())
    else:
        ci_low = ci_high = d

    return {
        "d_um": d,
        "rss": rss,
        "rmse": rmse,
        "aic": aic,
        "bic": bic,
        "nobs": nobs,
        "ncoef": ncoef,
        "harmonics": harmonics,
        "ci_low_practical_um": ci_low,
        "ci_high_practical_um": ci_high,
        "fitted": fitted,
    }


def plot_fit(group_name: str, spectra: list[Spectrum], fit: dict[str, object]) -> None:
    fitted = fit["fitted"]
    harmonics = fit["harmonics"]
    d = fit["d_um"]
    rows = len(spectra)
    fig, axes = plt.subplots(rows, 2, figsize=(12, 4.2 * rows), squeeze=False)
    for r, (sp, item) in enumerate(zip(spectra, fitted)):
        x, y, pred, resid = item
        axes[r, 0].plot(x, y, lw=0.7, label="observed")
        axes[r, 0].plot(x, pred, lw=1.0, label="fitted")
        axes[r, 0].set_title(f"{sp.attachment}: K={harmonics}, d={d:.4f} um")
        axes[r, 0].set_xlabel("Wavenumber (cm$^{-1}$)")
        axes[r, 0].set_ylabel("Reflectance (%)")
        axes[r, 0].grid(alpha=0.25)
        axes[r, 0].legend(fontsize=8)
        axes[r, 1].plot(x, resid, lw=0.7)
        axes[r, 1].axhline(0, color="black", lw=0.8)
        axes[r, 1].set_title(f"{sp.attachment}: residual")
        axes[r, 1].set_xlabel("Wavenumber (cm$^{-1}$)")
        axes[r, 1].set_ylabel("Residual (%)")
        axes[r, 1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIGURES / f"{group_name}_fit_K{harmonics}.png", dpi=180)
    plt.close(fig)


def plot_raw(spectra: list[Spectrum]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), squeeze=False)
    for ax, sp in zip(axes.ravel(), spectra):
        ax.plot(sp.wavenumber, sp.reflectance, lw=0.7)
        ax.set_title(f"{sp.attachment}: {sp.material}, {sp.angle_deg:.0f} deg")
        ax.set_xlabel("Wavenumber (cm$^{-1}$)")
        ax.set_ylabel("Reflectance (%)")
        ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIGURES / "raw_spectra.png", dpi=180)
    plt.close(fig)


def write_markdown(peak_df: pd.DataFrame, fit_df: pd.DataFrame) -> None:
    sic_best = fit_df[(fit_df.group == "SiC_joint") & (fit_df.model == "multi_harmonic_K3")].iloc[0]
    sic_double = fit_df[(fit_df.group == "SiC_joint") & (fit_df.model == "double_beam_K1")].iloc[0]
    si_best = fit_df[(fit_df.group == "Si_joint") & (fit_df.model == "multi_harmonic_K3")].iloc[0]
    si_double = fit_df[(fit_df.group == "Si_joint") & (fit_df.model == "double_beam_K1")].iloc[0]

    lines = []
    lines.append("# B 题求解结果与结论\n")
    lines.append("## 1. 计算口径\n")
    lines.append("- 有效拟合波段取 `850-3800 cm^-1`，删除反射率为 0 的异常点。")
    lines.append("- 题目未提供材料折射率色散公式，因此本次计算采用等效折射率：SiC 取 `n=2.60`，Si 取 `n=3.42`。")
    lines.append("- 厚度结果与折射率近似成反比；若折射率系统偏差为 1%，厚度也约有 1% 的系统偏差。")
    lines.append("- 双光束模型记为 `K=1`；多光束影响用 `K=3` 谐波模型刻画。Airy 型多光束干涉可以展开为多阶谐波，因此高阶谐波显著改善拟合说明多光束效应不可忽略。\n")

    lines.append("## 2. 峰谷法初值\n")
    lines.append(markdown_table(peak_df, floatfmt=".4f"))
    lines.append("")

    lines.append("## 3. 全谱拟合结果\n")
    show = fit_df.drop(columns=["rss", "nobs", "ncoef"]).copy()
    lines.append(markdown_table(show, floatfmt=".4f"))
    lines.append("")

    lines.append("## 4. 问题 1 结论：单次反射模型\n")
    lines.append("双光束近似下，相邻同类干涉条纹满足：")
    lines.append("")
    lines.append("```math")
    lines.append("2d\\sigma n\\cos\\theta_1 + c = m")
    lines.append("```")
    lines.append("")
    lines.append("当折射率在局部近似不变时：")
    lines.append("")
    lines.append("```math")
    lines.append("d = \\frac{1}{2\\Delta\\sigma\\sqrt{n^2-\\sin^2\\theta_0}}")
    lines.append("```")
    lines.append("")
    lines.append("该模型给出了从条纹间距计算厚度的基本关系，可作为后续全谱拟合的初值。")
    lines.append("")

    lines.append("## 5. 问题 2 结论：碳化硅外延层厚度\n")
    lines.append(
        f"附件 1 和附件 2 的峰谷法结果分别约为 `{peak_df.iloc[0]['thickness_peak_um']:.4f} um` 和 `{peak_df.iloc[1]['thickness_peak_um']:.4f} um`，两角度结果接近，说明条纹识别较稳定。"
    )
    lines.append(
        f"双光束全谱联合拟合得到 SiC 厚度为 `{sic_double.d_um:.4f} um`，RMSE 为 `{sic_double.rmse:.4f}`。"
    )
    lines.append(
        f"考虑多光束谐波修正后，SiC 联合厚度为 `{sic_best.d_um:.4f} um`，RMSE 降至 `{sic_best.rmse:.4f}`。"
    )
    lines.append(
        f"因此本次建议采用多光束修正后的 SiC 厚度：`{sic_best.d_um:.4f} um`，实用稳定区间约为 `{sic_best.ci_low_practical_um:.4f}-{sic_best.ci_high_practical_um:.4f} um`。"
    )
    lines.append("")

    lines.append("## 6. 问题 3 结论：多光束干涉与硅外延层厚度\n")
    lines.append("多光束干涉显著出现的必要条件包括：界面反射率较高、吸收较弱、薄膜上下界面近似平行、相干长度足够、以及多次反射光强不可忽略。")
    lines.append(
        f"对硅片附件 3 和附件 4，双光束联合拟合厚度为 `{si_double.d_um:.4f} um`，RMSE 为 `{si_double.rmse:.4f}`；多光束谐波模型厚度为 `{si_best.d_um:.4f} um`，RMSE 为 `{si_best.rmse:.4f}`。"
    )
    lines.append(
        "多光束模型明显降低残差，同时硅材料折射率较高、界面反射较强，故可判断附件 3 和附件 4 的硅晶圆测试结果存在明显多光束干涉。"
    )
    lines.append(
        f"建议采用多光束模型下的硅外延层厚度：`{si_best.d_um:.4f} um`，实用稳定区间约为 `{si_best.ci_low_practical_um:.4f}-{si_best.ci_high_practical_um:.4f} um`。"
    )
    lines.append("")

    lines.append("## 7. 输出文件\n")
    lines.append("- `results/peak_method_results.csv`：峰谷法初值。")
    lines.append("- `results/model_fit_results.csv`：双光束和多光束拟合结果。")
    lines.append("- `results/figures/raw_spectra.png`：四组原始光谱。")
    lines.append("- `results/figures/*_peaks.png`：峰谷检测图。")
    lines.append("- `results/figures/*_fit_K*.png`：拟合曲线和残差图。")
    lines.append("")
    lines.append("## 8. 注意事项\n")
    lines.append("本结果依赖等效折射率假设。若后续查到题目指定材料在该红外波段的精确色散公式，应将 `n_eff` 替换为 `n(sigma)` 后重新运行脚本，结果会更加严格。")

    (RESULTS / "thickness_results.md").write_text("\n".join(lines), encoding="utf-8")


def write_markdown_final(
    peak_df: pd.DataFrame, phase_df: pd.DataFrame, phase_joint_df: pd.DataFrame, fit_df: pd.DataFrame
) -> None:
    sic_phase = phase_joint_df[phase_joint_df.group == "SiC_joint"].iloc[0]
    si_phase = phase_joint_df[phase_joint_df.group == "Si_joint"].iloc[0]
    sic_double = fit_df[(fit_df.group == "SiC_joint") & (fit_df.model == "double_beam_K1")].iloc[0]
    sic_multi = fit_df[(fit_df.group == "SiC_joint") & (fit_df.model == "multi_harmonic_K3")].iloc[0]
    si_double = fit_df[(fit_df.group == "Si_joint") & (fit_df.model == "double_beam_K1")].iloc[0]
    si_multi = fit_df[(fit_df.group == "Si_joint") & (fit_df.model == "multi_harmonic_K3")].iloc[0]

    out: list[str] = []
    out.append("# B 题求解结果与结论\n")
    out.append("## 1. 计算口径\n")
    out.append("- 有效分析波段取 `850-3300 cm^-1`，删除反射率为 0 的异常点。")
    out.append("- 题目未给出折射率色散公式，本次计算采用等效折射率：SiC 取 `n=2.60`，Si 取 `n=3.42`。")
    out.append("- 最终厚度以峰谷位置的相位级次回归为准；全谱谐波拟合主要用于检验多光束干涉是否显著。")
    out.append("- 若后续补充精确的 `n(sigma)` 色散公式，可直接替换脚本中的等效折射率后重算。\n")

    out.append("## 2. 问题 1：双光束模型\n")
    out.append("单次反射近似下，两束反射光的相位差为：")
    out.append("")
    out.append("```math")
    out.append("\\delta(\\sigma)=4\\pi d\\sigma\\sqrt{n^2-\\sin^2\\theta_0}+\\phi")
    out.append("```")
    out.append("")
    out.append("相邻同类峰或谷的级次相差 1，因此：")
    out.append("")
    out.append("```math")
    out.append("d=\\frac{1}{2\\Delta\\sigma\\sqrt{n^2-\\sin^2\\theta_0}}")
    out.append("```")
    out.append("")
    out.append("更稳健的做法是对峰/谷位置做相位级次回归：")
    out.append("")
    out.append("```math")
    out.append("m_k=2d\\sigma_k\\sqrt{n^2-\\sin^2\\theta_0}+c")
    out.append("```")
    out.append("")
    out.append("其中斜率即可给出厚度 `d`。\n")

    out.append("## 3. 峰谷间距法初值\n")
    out.append(markdown_table(peak_df, floatfmt=".4f"))
    out.append("")

    out.append("## 4. 相位级次回归结果\n")
    out.append(markdown_table(phase_df, floatfmt=".4f"))
    out.append("")
    out.append(markdown_table(phase_joint_df, floatfmt=".4f"))
    out.append("")

    out.append("## 5. 问题 2：碳化硅外延层厚度\n")
    out.append(
        f"附件 1 和附件 2 的峰谷间距法初值分别为 `{peak_df.iloc[0]['thickness_peak_um']:.4f} um` 和 `{peak_df.iloc[1]['thickness_peak_um']:.4f} um`。"
    )
    out.append(
        f"将附件 1、2 的峰和谷共同做相位级次回归，得到 SiC 外延层厚度为 `{sic_phase.joint_thickness_phase_um:.4f} um`。"
    )
    out.append(
        f"四组峰/谷序列单独估计值的标准差为 `{sic_phase.series_std_um:.4f} um`，联合级次 RMSE 为 `{sic_phase.joint_order_rmse:.4f}` 个条纹级次，说明结果较稳定。"
    )
    out.append(
        f"全谱谐波检验中，SiC 的双光束 RMSE 为 `{sic_double.rmse:.4f}`，三阶谐波 RMSE 为 `{sic_multi.rmse:.4f}`，改善幅度较小，说明多光束影响存在但不强。"
    )
    out.append(f"因此问题 2 建议结果：`SiC 外延层厚度 d = {sic_phase.joint_thickness_phase_um:.4f} um`。\n")

    out.append("## 6. 问题 3：多光束干涉判断与硅厚度\n")
    out.append("多光束干涉显著的必要条件包括：界面反射率较高、吸收较弱、外延层上下界面近似平行、光源相干长度足够，以及高阶反射光强不可忽略。")
    out.append("多光束干涉的反射振幅可写为：")
    out.append("")
    out.append("```math")
    out.append("r=\\frac{r_{01}+r_{12}e^{i\\delta}}{1+r_{01}r_{12}e^{i\\delta}},\\quad R=|r|^2")
    out.append("```")
    out.append("")
    out.append("该模型会改变峰形和条纹对比度，但峰/谷位置仍主要由相位条件控制，因此厚度仍可用相位级次回归估计。")
    out.append(
        f"附件 3、4 的相位级次联合回归给出 Si 外延层厚度 `{si_phase.joint_thickness_phase_um:.4f} um`，联合级次 RMSE 为 `{si_phase.joint_order_rmse:.4f}`。"
    )
    out.append(
        f"全谱谐波检验中，Si 的双光束 RMSE 为 `{si_double.rmse:.4f}`，三阶谐波 RMSE 为 `{si_multi.rmse:.4f}`，AIC/BIC 均明显下降。"
    )
    out.append("因此附件 3、4 的硅晶圆测试结果可判断存在明显多光束干涉。")
    out.append(f"问题 3 建议结果：`Si 外延层厚度 d = {si_phase.joint_thickness_phase_um:.4f} um`。\n")

    out.append("## 7. 全谱谐波拟合对比\n")
    show = fit_df[fit_df["group"].isin(["SiC_joint", "Si_joint"])].drop(columns=["rss", "nobs", "ncoef"]).copy()
    out.append(markdown_table(show, floatfmt=".4f"))
    out.append("")

    out.append("## 8. 已生成文件\n")
    out.append("- `results/peak_method_results.csv`：峰谷间距法初值。")
    out.append("- `results/phase_order_results.csv`：各峰/谷序列的相位级次回归结果。")
    out.append("- `results/phase_joint_results.csv`：SiC 和 Si 的联合相位级次回归最终结果。")
    out.append("- `results/model_fit_results.csv`：双光束与三阶谐波模型的全谱拟合对比。")
    out.append("- `results/figures/`：原始光谱、峰谷检测、拟合残差等图。")

    (RESULTS / "thickness_results.md").write_text("\n".join(out), encoding="utf-8")


def main() -> None:
    ensure_dirs()
    spectra = load_spectra()
    plot_raw(spectra)

    peak_rows = [peak_method(sp) for sp in spectra]
    peak_df = pd.DataFrame(peak_rows)
    peak_df.to_csv(RESULTS / "peak_method_results.csv", index=False, encoding="utf-8-sig")

    phase_parts = []
    phase_joint_rows = []
    for group_name, group_spectra in {
        "SiC_joint": [spectra[0], spectra[1]],
        "Si_joint": [spectra[2], spectra[3]],
    }.items():
        part, joint = phase_order_method(group_spectra, group_name)
        phase_parts.append(part)
        phase_joint_rows.append(joint)
    phase_df = pd.concat(phase_parts, ignore_index=True)
    phase_joint_df = pd.DataFrame(phase_joint_rows)
    phase_df.to_csv(RESULTS / "phase_order_results.csv", index=False, encoding="utf-8-sig")
    phase_joint_df.to_csv(RESULTS / "phase_joint_results.csv", index=False, encoding="utf-8-sig")

    fit_rows = []
    sic_center = float(phase_joint_df[phase_joint_df.group == "SiC_joint"].iloc[0].joint_thickness_phase_um)
    si_center = float(phase_joint_df[phase_joint_df.group == "Si_joint"].iloc[0].joint_thickness_phase_um)
    groups = {
        "SiC_joint": ([spectra[0], spectra[1]], sic_center * 0.9, sic_center * 1.1),
        "Si_joint": ([spectra[2], spectra[3]], si_center * 0.9, si_center * 1.1),
    }
    for group_name, (group_spectra, lo, hi) in groups.items():
        for harmonics, model in [(1, "double_beam_K1"), (3, "multi_harmonic_K3")]:
            fit = profile_fit(group_spectra, lo, hi, harmonics)
            plot_fit(group_name, group_spectra, fit)
            fit_rows.append(
                {
                    "group": group_name,
                    "model": model,
                    "d_um": fit["d_um"],
                    "rmse": fit["rmse"],
                    "aic": fit["aic"],
                    "bic": fit["bic"],
                    "ci_low_practical_um": fit["ci_low_practical_um"],
                    "ci_high_practical_um": fit["ci_high_practical_um"],
                    "rss": fit["rss"],
                    "nobs": fit["nobs"],
                    "ncoef": fit["ncoef"],
                }
            )

    # Single-file fits are useful diagnostics.
    for i, sp in enumerate(spectra):
        center = float(peak_df.iloc[i]["thickness_peak_um"])
        lo, hi = center * 0.85, center * 1.15
        fit = profile_fit([sp], lo, hi, 1)
        fit_rows.append(
            {
                "group": f"{sp.attachment}_single",
                "model": "double_beam_K1",
                "d_um": fit["d_um"],
                "rmse": fit["rmse"],
                "aic": fit["aic"],
                "bic": fit["bic"],
                "ci_low_practical_um": fit["ci_low_practical_um"],
                "ci_high_practical_um": fit["ci_high_practical_um"],
                "rss": fit["rss"],
                "nobs": fit["nobs"],
                "ncoef": fit["ncoef"],
            }
        )

    fit_df = pd.DataFrame(fit_rows)
    fit_df.to_csv(RESULTS / "model_fit_results.csv", index=False, encoding="utf-8-sig")
    write_markdown_final(peak_df, phase_df, phase_joint_df, fit_df)

    print("Peak method:")
    print(peak_df.to_string(index=False))
    print("\nPhase order method:")
    print(phase_df.to_string(index=False))
    print("\nJoint phase results:")
    print(phase_joint_df.to_string(index=False))
    print("\nModel fits:")
    print(fit_df.to_string(index=False))
    print(f"\nResults written to: {RESULTS}")


if __name__ == "__main__":
    main()
