# fit_4pl:per-row 4PL 擬合 + QC

## 2026-05-03 加 fit_baseline / fit_plateau / fit_slope / fit_Tm / fit_R2 / fit_status 六欄

**輸入**
- `src/data/raw_proteinGroups_meta.parquet`(312,078 列 × 39 欄;Reporter intensity 0–9 已 per-curve normalize,TMT126–131L 為對應溫度,°C)

**過程**

```bash
.venv/Scripts/python.exe src/scripts/fit_4pl.py
```

模型:
```
f(T) = baseline + (plateau - baseline) / (1 + exp(-slope * (T - Tm)))
```

每 row 抽 (T, RI) 10 點,scipy `curve_fit` per-row(joblib `n_jobs=-1`,~2.4 min for 312k rows)。bounds:
- baseline ∈ [0, 5];QC 嚴格 [0.5, 2.0]
- plateau ∈ [-1, 200];QC 嚴格 < 199
- slope ∈ [0.001, 5.0];QC 嚴格 < 4.9
- Tm ∈ [TMT126 - 30, TMT131L + 30];QC 嚴格 [TMT126 - 5, TMT131L + 5]

寬鬆 bound 給 curve_fit 確保收斂、QC 收緊以 flag 撞 bound 的可疑 fit。

QC status 優先序:`converge_fail` → `r2_below_threshold` → `baseline_out_of_range` → `slope_at_bound` → `plateau_at_bound` → `tm_out_of_range` → `ok`。

**輸出**
- `src/data/raw_proteinGroups_meta.parquet`(現 45 欄):新增 `fit_baseline / fit_plateau / fit_slope / fit_Tm / fit_R2`(float)、`fit_status`(str)

**結果**

| status | count | % |
|---|---:|---:|
| **ok** | **162,268** | **52.00%** |
| r2_below_threshold | 63,805 | 20.45 |
| baseline_out_of_range | 63,503 | 20.35 |
| converge_fail | 8,273 | 2.65 |
| slope_at_bound | 7,402 | 2.37 |
| tm_out_of_range | 3,982 | 1.28 |
| plateau_at_bound | 2,845 | 0.91 |

ok 列 fit_Tm median ≈ 49 °C、fit_R² median > 0.95(per `describe()`)。

ok 列在 5 個 cv_fold 中分佈均勻(每 fold 29,753–33,437 列)。

**注意事項**
- per-curve normalize 後 baseline 預期 ≈ 1;baseline_out_of_range(20%)主要落在「第一通道為 0、normalize 用第 2/3 通道做分母」的 row,曲線形狀仍可信但 baseline 偏離 1 → 視下游需求決定是否納入
- slope_at_bound 與 plateau_at_bound 各 < 3%,撞上界 → pcov 奇異 → σ(Tm) 不可信,故過濾掉
- Tm_QC_MARGIN = 5 °C 是經驗值;可放寬到 10 接受外推 fit、或收緊到 0(只認落於量測範圍內)
