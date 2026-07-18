# B 题：碳化硅外延层厚度的确定

本仓库包含题面、附件数据、建模说明、求解代码和计算结果，供建模手、编程手和写作手协作使用。

## 最终建议结果

- SiC 外延层厚度：`8.1007 um`
- Si 外延层厚度：`3.5137 um`
- 附件 3、4 的硅片数据存在明显多光束干涉。
- 附件 1、2 的 SiC 数据多光束影响较弱，最终厚度以峰谷位置的相位级次联合回归结果为准。

## 写作手优先阅读

1. `docs/建模思路.md`：完整建模路线、公式和论文结构建议。
2. `results/thickness_results.md`：三问求解结果、表格和结论。
3. `results/figures/`：原始光谱、峰谷检测、拟合与残差图。

## 代码运行

```bash
pip install -r requirements.txt
python src/solve_b.py
```

运行后会重新生成：

- `results/peak_method_results.csv`
- `results/phase_order_results.csv`
- `results/phase_joint_results.csv`
- `results/model_fit_results.csv`
- `results/thickness_results.md`
- `results/figures/*.png`

## 计算说明

题目未给出材料折射率色散公式，本次计算采用等效折射率：

- SiC: `n = 2.60`
- Si: `n = 3.42`

若后续获得更精确的 `n(sigma)` 色散公式，可替换 `src/solve_b.py` 中的等效折射率后重新计算。

