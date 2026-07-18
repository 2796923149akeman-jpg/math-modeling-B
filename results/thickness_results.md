# B 题求解结果与结论

## 1. 计算口径

- 有效分析波段取 `850-3300 cm^-1`，删除反射率为 0 的异常点。
- 题目未给出折射率色散公式，本次计算采用等效折射率：SiC 取 `n=2.60`，Si 取 `n=3.42`。
- 最终厚度以峰谷位置的相位级次回归为准；全谱谐波拟合主要用于检验多光束干涉是否显著。
- 若后续补充精确的 `n(sigma)` 色散公式，可直接替换脚本中的等效折射率后重算。

## 2. 问题 1：双光束模型

单次反射近似下，两束反射光的相位差为：

```math
\delta(\sigma)=4\pi d\sigma\sqrt{n^2-\sin^2\theta_0}+\phi
```

相邻同类峰或谷的级次相差 1，因此：

```math
d=\frac{1}{2\Delta\sigma\sqrt{n^2-\sin^2\theta_0}}
```

更稳健的做法是对峰/谷位置做相位级次回归：

```math
m_k=2d\sigma_k\sqrt{n^2-\sin^2\theta_0}+c
```

其中斜率即可给出厚度 `d`。

## 3. 峰谷间距法初值

| attachment | material | angle_deg | n_eff | peak_count | valley_count | valid_interval_count | median_spacing_cm-1 | thickness_peak_um | thickness_peak_std_um |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| attachment1 | SiC | 10.0000 | 2.6000 | 8 | 8 | 11 | 247.3260 | 7.7929 | 0.4424 |
| attachment2 | SiC | 15.0000 | 2.6000 | 8 | 8 | 12 | 246.6025 | 7.8374 | 0.7904 |
| attachment3 | Si | 10.0000 | 3.4200 | 5 | 6 | 7 | 423.7810 | 3.4543 | 0.0799 |
| attachment4 | Si | 15.0000 | 3.4200 | 5 | 6 | 8 | 424.7450 | 3.4520 | 0.1423 |

## 4. 相位级次回归结果

| group | attachment | material | angle_deg | extrema | point_count | thickness_phase_um | order_rmse |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SiC_joint | attachment1 | SiC | 10.0000 | peak | 8 | 8.3586 | 0.1033 |
| SiC_joint | attachment1 | SiC | 10.0000 | valley | 8 | 7.9957 | 0.0740 |
| SiC_joint | attachment2 | SiC | 15.0000 | peak | 8 | 8.1461 | 0.1180 |
| SiC_joint | attachment2 | SiC | 15.0000 | valley | 8 | 7.9289 | 0.0848 |
| Si_joint | attachment3 | Si | 10.0000 | peak | 5 | 3.4932 | 0.0266 |
| Si_joint | attachment3 | Si | 10.0000 | valley | 6 | 3.5498 | 0.0455 |
| Si_joint | attachment4 | Si | 15.0000 | peak | 5 | 3.4508 | 0.0295 |
| Si_joint | attachment4 | Si | 15.0000 | valley | 6 | 3.5276 | 0.0421 |

| group | joint_thickness_phase_um | joint_order_rmse | series_mean_um | series_std_um | series_min_um | series_max_um | point_count |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SiC_joint | 8.1007 | 0.1069 | 8.1073 | 0.1905 | 7.9289 | 8.3586 | 32 |
| Si_joint | 3.5137 | 0.0408 | 3.5054 | 0.0432 | 3.4508 | 3.5498 | 22 |

## 5. 问题 2：碳化硅外延层厚度

附件 1 和附件 2 的峰谷间距法初值分别为 `7.7929 um` 和 `7.8374 um`。
将附件 1、2 的峰和谷共同做相位级次回归，得到 SiC 外延层厚度为 `8.1007 um`。
四组峰/谷序列单独估计值的标准差为 `0.1905 um`，联合级次 RMSE 为 `0.1069` 个条纹级次，说明结果较稳定。
全谱谐波检验中，SiC 的双光束 RMSE 为 `9.2589`，三阶谐波 RMSE 为 `9.2143`，改善幅度较小，说明多光束影响存在但不强。
因此问题 2 建议结果：`SiC 外延层厚度 d = 8.1007 um`。

## 6. 问题 3：多光束干涉判断与硅厚度

多光束干涉显著的必要条件包括：界面反射率较高、吸收较弱、外延层上下界面近似平行、光源相干长度足够，以及高阶反射光强不可忽略。
多光束干涉的反射振幅可写为：

```math
r=\frac{r_{01}+r_{12}e^{i\delta}}{1+r_{01}r_{12}e^{i\delta}},\quad R=|r|^2
```

该模型会改变峰形和条纹对比度，但峰/谷位置仍主要由相位条件控制，因此厚度仍可用相位级次回归估计。
附件 3、4 的相位级次联合回归给出 Si 外延层厚度 `3.5137 um`，联合级次 RMSE 为 `0.0408`。
全谱谐波检验中，Si 的双光束 RMSE 为 `7.2609`，三阶谐波 RMSE 为 `7.0805`，AIC/BIC 均明显下降。
因此附件 3、4 的硅晶圆测试结果可判断存在明显多光束干涉。
问题 3 建议结果：`Si 外延层厚度 d = 3.5137 um`。

## 7. 全谱谐波拟合对比

| group | model | d_um | rmse | aic | bic | ci_low_practical_um | ci_high_practical_um |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SiC_joint | double_beam_K1 | 7.9768 | 9.2589 | 45250.8316 | 45315.8693 | 7.2906 | 8.7530 |
| SiC_joint | multi_harmonic_K3 | 7.9798 | 9.2143 | 45168.6560 | 45291.5050 | 7.2906 | 8.6724 |
| Si_joint | double_beam_K1 | 3.6020 | 7.2609 | 40310.3812 | 40375.4189 | 3.4835 | 3.7201 |
| Si_joint | multi_harmonic_K3 | 3.6214 | 7.0805 | 39815.0678 | 39937.9167 | 3.5032 | 3.7158 |

## 8. 已生成文件

- `results/peak_method_results.csv`：峰谷间距法初值。
- `results/phase_order_results.csv`：各峰/谷序列的相位级次回归结果。
- `results/phase_joint_results.csv`：SiC 和 Si 的联合相位级次回归最终结果。
- `results/model_fit_results.csv`：双光束与三阶谐波模型的全谱拟合对比。
- `results/figures/`：原始光谱、峰谷检测、拟合残差等图。