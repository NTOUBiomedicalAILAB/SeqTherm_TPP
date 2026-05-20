# Inter-replicate fit_Tm noise — findings

## 問題

同一蛋白多次量測時,4PL 擬合出的參數(尤其 `fit_Tm`)在不同 replicate / 實驗條件之間的 spread 量化值。並比較 ESM-C +condition 預測模型(`predict_4pl_residual_with_conditions`)的 OOF 殘差能解釋多少 cross-condition spread。

> 2026-05-05 更新:資料經 hotfix(移除 K562_EMBL_OS_TUM、其餘 anti-canonical 檔做 channel reversal)。本文數字為 hotfix 後 canonical 物理 Tm 標記下的結果,與舊版(0.2.0)不直接可比。

## 方法

讀 `src/data/raw_proteinGroups_meta.parquet` 中 `fit_status='ok'` 的 **190,526 列**(對應 **46,601** 個 unique Protein ID),用兩條 collapse 規則各算一次「per-Protein-ID 的 4 個 fit param 跨量測 std」:

| 規則 | collapse | 量測層級 |
|---|---|---|
| `raw_replicates` | 不 collapse(每筆 ok row 獨立) | 技術 rep + 跨條件 |
| `technical_collapsed` | 同 `(Protein ID, source_file)` 取中位再算 std | 跨實驗條件(扣掉技術 rep) |

只算量過 ≥ 2 次的蛋白(raw **38,448** 個 / technical **35,621** 個)。

殘差版本:讀 `src/result/predict_4pl_residual_with_conditions/row_level/oof_predictions.parquet`(190,526 列,與 ok rows 1:1 對齊),令 `residual = fit_param - pred`,再丟進同一條 pipeline。

## 全集 percentile

`Tm_std`(°C)、`fit_Tm` 與 `residual` 對照:

| pct | raw_replicates fit | raw_replicates residual | Δ | technical_collapsed fit | technical_collapsed residual | Δ |
|---:|---:|---:|---:|---:|---:|---:|
| p10 | 0.092 | 0.092 | 0.000 | 0.000 | 0.000 | 0.000 |
| p25 | 0.536 | 0.531 | −0.005 | 0.234 | 0.232 | −0.002 |
| **p50** | **1.550** | **1.446** | **−0.104** | **1.327** | **1.246** | **−0.081** |
| p75 | 3.290 | 2.918 | −0.372 | 3.261 | 2.825 | −0.435 |
| p90 | 5.498 | 4.967 | −0.531 | 5.570 | 5.011 | −0.558 |
| p95 | 7.248 | 6.746 | −0.502 | 7.338 | 6.784 | −0.554 |
| p99 | 11.119 | 10.645 | −0.474 | 11.111 | 10.594 | −0.517 |

技術 rep 規則下,殘差 median 較 fit 低 0.08 °C(6%),p75 低 0.44 °C(13%),p90 低 0.56 °C(10%);殘差 spread 相對於原始 spread 在中位以上略有壓縮,但壓縮幅度不大。

`Tm_range`(°C, max − min)median:raw fit 3.00 / raw residual 2.92(Δ −0.08);tech fit 2.08 / tech residual 2.02(Δ −0.06)。

其他 3 個 fit param `std` percentile(technical_collapsed,fit → residual):

| pct | baseline | plateau | slope |
|---:|---|---|---|
| p25 | 0.012 → 0.012 | 0.010 → 0.010 | 0.016 → 0.016 |
| p50 | 0.067 → 0.064 | 0.039 → 0.037 | 0.079 → 0.079 |
| p75 | 0.135 → 0.129 | 0.100 → 0.091 | 0.266 → 0.259 |
| p90 | 0.222 → 0.214 | 0.280 → 0.271 | 0.946 → 0.922 |

canonical 後 baseline 與 plateau 的 std 大幅縮小(p90 baseline 0.39 → 0.22、plateau 13.5 → 0.28)— anti-canonical 檔產生的異常 plateau 數值消失。slope 大致不變。

## Per-organism `Tm_std` median(°C,technical_collapsed)

`fit` = 原始 `fit_Tm` 跨 source_file std 的中位;`residual` = `(fit_Tm − Tm_pred)` 跨 source_file std 的中位;`unchanged %` = 該物種多少比例的蛋白「殘差 std 與 fit std 完全相同(|Δ|<1e-6)」。

| organism | n_protein | fit median | residual median | Δ median | fit p90 | residual p90 | unchanged % |
|---|---:|---:|---:|---:|---:|---:|---:|
| Geobacillus stearothermophilus | 555 | 0.030 | 0.030 | 0.000 | 0.873 | 0.873 | 100.0 |
| Caenorhabditis elegans | 3,438 | 0.039 | 0.039 | 0.000 | 1.162 | 1.162 | 100.0 |
| Bacillus subtilis | 1,284 | 0.094 | 0.094 | 0.000 | 1.495 | 1.495 | 100.0 |
| Picrophilus torridus | 881 | 0.105 | 0.105 | 0.000 | 1.066 | 1.066 | 97.5 |
| Oleispira antarctica | 1,304 | 0.246 | 0.246 | 0.000 | 1.613 | 1.613 | 100.0 |
| Drosophila melanogaster | 1,557 | 0.300 | 0.300 | 0.000 | 2.301 | 2.314 | 99.7 |
| Arabidopsis thaliana | 2,252 | 0.453 | 0.453 | 0.000 | 2.291 | 2.291 | 100.0 |
| Saccharomyces cerevisiae | 1,259 | 0.838 | 0.838 | 0.000 | 4.088 | 4.088 | 82.4 |
| Thermus thermophilus | 1,038 | 0.907 | 0.766 | −0.141 | 3.944 | 3.630 | 39.3 |
| Mus musculus | 5,713 | 1.103 | 1.079 | −0.024 | 4.570 | 4.228 | 72.3 |
| **Danio rerio** | **2,330** | **1.749** | **1.749** | **0.000** | **4.876** | **4.876** | **100.0** |
| **Escherichia coli** | **1,775** | **1.839** | **1.858** | **+0.019** | **6.128** | **5.871** | **29.1** |
| **Homo sapiens** | **12,235** | **3.258** | **2.594** | **−0.665** | **7.571** | **6.903** | **17.3** |

>1 °C 三物種(粗體)殘差 median:
- Danio rerio:1.749 → 1.749(完全不變;100% 蛋白 std 一致)
- Escherichia coli:1.839 → 1.858(median 上升 0.02;34.6% 蛋白 residual 變大、36.2% 變小、29.1% 不變)
- Homo sapiens:3.258 → 2.594(median 下降 0.67;59.9% 蛋白 residual 變小、22.8% 變大、17.3% 不變)

8 / 13 物種(Geobacillus、C. elegans、B. subtilis、O. antarctica、A. thaliana、D. rerio、Picrophilus 97.5%、Drosophila 99.7%)幾乎全部蛋白 residual std 與 fit std 完全相同,代表 with_conditions 模型對這些物種的多 row 蛋白給常數預測(該物種多半每蛋白只有單一 source_file → no condition variation)。

對應 `metrics.json` 中的 OOF Tm R²(per-organism):Danio rerio = −0.008、Escherichia coli = 0.158、Homo sapiens = 0.230(canonical 後物理 Tm 較難預測,故 R² 較舊版本低)。

## 與 0.2.0 對照(hotfix 前後)

| 量 | hotfix 前 (0.2.0,含 K562_EMBL_OS_TUM + anti-canonical) | hotfix 後 (0.2.1) |
|---|---:|---:|
| n_protein technical_collapsed | 28,395 | **35,621** |
| 全集 tech fit median Tm_std | 1.36 °C | 1.33 °C(↓ 0.03) |
| 全集 tech residual median Tm_std | 1.31 °C | 1.25 °C(↓ 0.06) |
| Homo sapiens tech fit median | 3.65 °C | 3.26 °C |
| Homo sapiens tech residual median | 3.17 °C | 2.59 °C |
| Homo sapiens Δ tech median | −0.49 | −0.67 |
| Escherichia coli tech fit median | 2.00 °C | 1.84 °C |
| Escherichia coli tech residual median | 2.14 °C | 1.86 °C |

hotfix 後 Homo sapiens 殘差降幅由 −0.49 擴大至 −0.67,顯示 canonical 後條件特徵能解釋的 within-protein Tm spread 較舊資料增加。E. coli median 略降。

## 摘要

- 全集 technical median Tm_std:fit = **1.33 °C**、residual = **1.25 °C**(Δ −0.08)
- 全集 technical p90:fit = 5.57、residual = 5.01(Δ −0.56)
- 13 物種中 3 個 tech median > 1 °C(D. rerio / E. coli / H. sapiens),殘差後仍 > 1 °C;Homo sapiens 殘差降幅最大(−0.67)
- 8 / 13 物種(主要是單 dataset 物種)幾乎全部蛋白 residual std 與 fit std 完全相同
- 對照 0.2.0(hotfix 前):全集 fit Tm_std median 1.36 → 1.33(降 0.03);Homo sapiens 殘差 Δ 由 −0.49 擴大到 −0.67,反映 canonical 後條件特徵解釋的 within-protein spread 更多

## 重現

```bash
.venv/Scripts/python.exe src/analysis/replicate_noise_4pl/compute.py
```

## 輸出檔

| 檔 | 內容 |
|---|---|
| `tm_std_per_protein_raw_replicates.csv` | 38,448 列,每蛋白(raw rule)的 n_measurements / Tm_std / Tm_range / baseline_std / plateau_std / slope_std |
| `tm_std_per_protein_technical_collapsed.csv` | 35,621 列,同上但 technical rule |
| `tm_std_per_organism_raw_replicates.csv` | 13 列,raw rule 的 per-organism Tm_std median / mean / p90 |
| `tm_std_per_organism_technical_collapsed.csv` | 13 列,technical rule |
| `tm_residual_std_per_protein_raw_replicates.csv` | 38,448 列,以 `residual = fit_param - pred` 走 raw rule |
| `tm_residual_std_per_protein_technical_collapsed.csv` | 35,621 列,殘差走 technical rule |
| `tm_residual_std_per_organism_raw_replicates.csv` | 13 列,殘差 raw rule per-organism |
| `tm_residual_std_per_organism_technical_collapsed.csv` | 13 列,殘差 technical rule per-organism |
| `summary.json` | 4 個區塊(`raw_replicates` / `technical_collapsed` / `residual_raw_replicates` / `residual_technical_collapsed`)的 overall percentile(p10/25/50/75/90/95/99 × 5 column) |
