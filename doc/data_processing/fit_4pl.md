# fit_4pl:per-row 4PL 擬合 + QC

## 2026-05-05 hotfix:Channel direction unification + K562_EMBL_OS_TUM 移除 後重跑

從 277,940 列重新 fit。bounds / QC 規則不變。Channel direction unification 後 ok 比例由 52% 升至 68.55%:反轉前 anti-canonical 檔被當成上升曲線擬合,4PL 對「應該下降」的物理 melting curve 擬合上升 sigmoid 導致大量列 R² < 0.8 而被 QC 排除;canonical 後曲線方向與 4PL 假設一致,擬合 R² 整體上升。

「前」=hotfix 前 (0.2.0)、「後」=hotfix 後 (0.2.1):

| status | 前 count | 前 % | 後 count | 後 % |
|---|---:|---:|---:|---:|
| **ok** | **162,268** | **52.00** | **190,526** | **68.55** |
| baseline_out_of_range | 63,503 | 20.35 | 24,517 | 8.82 |
| r2_below_threshold | 63,805 | 20.45 | 38,894 | 13.99 |
| converge_fail | 8,273 | 2.65 | 11,302 | 4.07 |
| slope_at_bound | 7,402 | 2.37 | 8,176 | 2.94 |
| tm_out_of_range | 3,982 | 1.28 | 1,567 | 0.56 |
| plateau_at_bound | 2,845 | 0.91 | 2,958 | 1.06 |

ok 列 fit 參數分布(canonical 後與 Meltome Atlas paper Methods + Bioconductor TPP package 預期對齊):

| param | 前 median | 後 median | 物理意義 |
|---|---:|---:|---|
| baseline | ~1.0 | 1.06 | 正常 melting 曲線在最低 T 的 fold-change ≈ 1 |
| **plateau** | **~9** | **0.09** | canonical 預期 ~0.1(高 T 殘留 ~10%);hotfix 前的 ~9 是 anti-canonical 上升曲線 artifact |
| slope | ~0.4 | 0.35 | 控制 transition 陡峭度 |
| **fit_Tm** | **49 °C** | **50.2 °C** | canonical 後物理 Tm,分布往中位 50 °C 集中(多物種混合) |

ok 列在 5 個 cv_fold 分佈:35,115 / 38,029 / 38,507 / 39,266 / 39,609(63.2%–71.3% per fold,舊 48–55%)。fit_R² median = 0.971。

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
