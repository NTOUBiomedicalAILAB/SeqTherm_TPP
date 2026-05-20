# Inter-replicate tpp_Tm noise — findings

## 問題

同一蛋白多次量測時,TPP 三參數擬合出的參數(尤其 `tpp_Tm = a/b − 273.15`)在不同 replicate / 實驗條件之間的 spread 量化值。並比較 ESM-C +condition 預測模型(`predict_tpp_residual_with_conditions`)的 OOF 殘差能解釋多少 cross-condition spread。

對應 replicate_noise_4pl,只是換 target set 為 TPP 三參數(`tpp_plateau / tpp_a / tpp_b / tpp_Tm`)。

## 方法

讀 `src/data/raw_proteinGroups_meta.parquet` 中 `tpp_status='ok'` 的 **181,090 列**(對應 **44,983** 個 unique Protein ID),用兩條 collapse 規則各算一次「per-Protein-ID 的 4 個 TPP 參數跨量測 std」:

| 規則 | collapse | 量測層級 |
|---|---|---|
| `raw_replicates` | 不 collapse(每筆 ok row 獨立) | 技術 rep + 跨條件 |
| `technical_collapsed` | 同 `(Protein ID, source_file)` 取中位再算 std | 跨實驗條件(扣掉技術 rep) |

只算量過 ≥ 2 次的蛋白(raw **37,102** 個 / technical **35,214** 個)。

殘差版本:讀 `src/result/predict_tpp_residual_with_conditions/row_level/oof_predictions.parquet`(181,090 列,與 ok rows 1:1 對齊),令 `residual = tpp_param - pred`,再丟進同一條 pipeline。

## 全集 percentile

`Tm_std`(°C),`tpp_Tm` 與 `residual` 對照:

| pct | raw_replicates fit | raw_replicates residual | Δ | technical_collapsed fit | technical_collapsed residual | Δ |
|---:|---:|---:|---:|---:|---:|---:|
| p10 | 0.087 | 0.087 | 0.000 | 0.000 | 0.000 | 0.000 |
| p25 | 0.441 | 0.438 | −0.003 | 0.247 | 0.246 | −0.001 |
| **p50** | **1.181** | **1.127** | **−0.054** | **0.979** | **0.948** | **−0.031** |
| p75 | 2.624 | 2.180 | −0.444 | 2.578 | 2.094 | −0.484 |
| p90 | 4.078 | 3.585 | −0.493 | 4.072 | 3.534 | −0.538 |
| p95 | 5.076 | 4.597 | −0.479 | 5.077 | 4.566 | −0.511 |
| p99 | 7.296 | 6.835 | −0.461 | 7.290 | 6.831 | −0.459 |

技術 rep 規則下,殘差 median 較 fit 低 0.03 °C(3%),p75 低 0.48 °C(19%),p90 低 0.54 °C(13%);殘差 spread 相對於原始 spread 在 p75 以上有可見壓縮。

`Tm_range`(°C, max − min)median:raw fit 2.22 / raw residual 2.16(Δ −0.06);tech fit 1.47 / tech residual 1.45(Δ −0.02)。

## Per-organism `Tm_std` median(°C,technical_collapsed)

`fit` = 原始 `tpp_Tm` 跨 source_file std 的中位;`residual` = `(tpp_Tm − Tm_pred)` 跨 source_file std 的中位。

| organism | n_protein | fit median | residual median | Δ median | fit p90 | residual p90 |
|---|---:|---:|---:|---:|---:|---:|
| Caenorhabditis elegans | 3,103 | 0.011 | 0.011 | 0.000 | 0.988 | 0.988 |
| Bacillus subtilis | 1,394 | 0.050 | 0.050 | 0.000 | 1.105 | 1.105 |
| Geobacillus stearothermophilus | 182 | 0.066 | 0.066 | 0.000 | 1.003 | 1.003 |
| Picrophilus torridus | 707 | 0.068 | 0.068 | 0.000 | 0.808 | 0.808 |
| Drosophila melanogaster | 1,278 | 0.192 | 0.192 | 0.000 | 1.199 | 1.199 |
| Oleispira antarctica | 1,172 | 0.208 | 0.208 | 0.000 | 1.212 | 1.212 |
| Thermus thermophilus | 825 | 0.269 | 0.279 | +0.010 | 2.778 | 2.778 |
| Arabidopsis thaliana | 2,151 | 0.451 | 0.451 | 0.000 | 2.090 | 2.090 |
| Danio rerio | 3,380 | 0.529 | 0.529 | 0.000 | 1.341 | 1.341 |
| Saccharomyces cerevisiae | 1,927 | 0.613 | 0.613 | 0.000 | 2.623 | 2.623 |
| Mus musculus | 5,368 | 1.012 | 1.009 | −0.004 | 3.088 | 3.088 |
| **Escherichia coli** | **1,696** | **1.813** | **1.681** | **−0.133** | — | — |
| **Homo sapiens** | **12,031** | **2.775** | **2.082** | **−0.693** | **5.573** | **4.410** |

>1 °C 三物種(粗體 Homo sapiens 與 E. coli)殘差 median:
- Homo sapiens:2.775 → 2.082(median 下降 0.69)
- Escherichia coli:1.813 → 1.681(median 下降 0.13)
- Mus musculus:1.012 → 1.009(median 持平)

10 / 13 物種 fit/residual median 完全相同(Δ = 0)— 這些物種多半每蛋白只跨單一 source_file,沒有 cross-condition 變動可被條件特徵解釋。

## 與 4PL target set 對照(replicate_noise_4pl)

同 split / 同條件特徵,只換 target:

| 量 | 4PL (`fit_Tm`) | TPP (`tpp_Tm`) |
|---|---:|---:|
| n_protein technical_collapsed | 35,621 | 35,214 |
| 全集 tech fit median Tm_std | 1.327 °C | 0.979 °C |
| 全集 tech residual median Tm_std | 1.246 °C | 0.948 °C |
| Δ tech median | −0.081 | −0.031 |
| 全集 tech fit p90 Tm_std | 5.570 | 4.072 |
| 全集 tech residual p90 Tm_std | 5.011 | 3.534 |
| Homo sapiens tech fit median | 3.258 | 2.775 |
| Homo sapiens tech residual median | 2.594 | 2.082 |
| Homo sapiens Δ tech median | −0.665 | −0.693 |
| E. coli tech fit median | 1.839 | 1.813 |
| E. coli tech residual median | 1.858 | 1.681 |
| E. coli Δ tech median | +0.019 | −0.133 |

TPP target set 的 fit median Tm_std 較 4PL 低(1.33 → 0.98 °C,−26%),反映 3-param 擬合本身對 cross-condition replicate 的一致性較高。Homo sapiens 殘差降幅兩 target set 相近(−0.665 vs −0.693)。E. coli 在 4PL 殘差 median 微升(+0.019),在 TPP 反而下降(−0.133)。

## 摘要

- 全集 technical median Tm_std:fit = **0.979 °C**、residual = **0.948 °C**(Δ −0.031)
- 全集 technical p90:fit = 4.072、residual = 3.534(Δ −0.538)
- 13 物種中 2 個 tech median > 1 °C(E. coli / Homo sapiens),殘差後仍 > 1 °C;Homo sapiens 殘差降幅最大(−0.693)
- 10 / 13 物種(主要是單 dataset 物種)幾乎全部蛋白 residual std 與 fit std 完全相同
- 對照 4PL target set:TPP 的 fit median Tm_std 低約 26%(1.33 → 0.98 °C);Homo sapiens 殘差 Δ 兩 target set 相近(−0.665 vs −0.693)

## 重現

```bash
.venv/Scripts/python.exe src/analysis/replicate_noise_tpp/compute.py
```

## 輸出檔

| 檔 | 內容 |
|---|---|
| `tm_std_per_protein_raw_replicates.csv` | 37,102 列;每蛋白(raw rule)的 n_measurements / Tm_std / Tm_range / plateau_std / a_std / b_std |
| `tm_std_per_protein_technical_collapsed.csv` | 35,214 列;同上但 technical rule |
| `tm_std_per_organism_raw_replicates.csv` | 13 列;raw rule 的 per-organism Tm_std median / mean / p90 |
| `tm_std_per_organism_technical_collapsed.csv` | 13 列;technical rule |
| `tm_residual_std_per_protein_raw_replicates.csv` | 37,102 列;以 `residual = tpp_param - pred` 走 raw rule |
| `tm_residual_std_per_protein_technical_collapsed.csv` | 35,214 列;殘差走 technical rule |
| `tm_residual_std_per_organism_raw_replicates.csv` | 13 列;殘差 raw rule per-organism |
| `tm_residual_std_per_organism_technical_collapsed.csv` | 13 列;殘差 technical rule per-organism |
| `summary.json` | 4 個區塊(`raw_replicates` / `technical_collapsed` / `residual_raw_replicates` / `residual_technical_collapsed`)的 overall percentile(p10/25/50/75/90/95/99 × 6 column) |
