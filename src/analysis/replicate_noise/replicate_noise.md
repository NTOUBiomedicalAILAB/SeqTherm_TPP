# Inter-replicate fit_Tm noise — findings

## 問題

同一蛋白多次量測時,4PL 擬合出的參數(尤其 `fit_Tm`)在不同 replicate / 實驗條件之間的 spread 量化值。

## 方法

讀 `src/data/raw_proteinGroups_meta.parquet` 中 `fit_status='ok'` 的 162,268 列(對應 42,437 個 unique Protein ID),用兩條 collapse 規則各算一次「per-Protein-ID 的 4 個 fit param 跨量測 std」:

| 規則 | collapse | 量測層級 |
|---|---|---|
| `raw_replicates` | 不 collapse(每筆 ok row 獨立) | 技術 rep + 跨條件 |
| `technical_collapsed` | 同 `(Protein ID, source_file)` 取中位再算 std | 跨實驗條件(扣掉技術 rep) |

只算量過 ≥ 2 次的蛋白(raw 32,633 個 / technical 28,395 個)。

## 全集 percentile

`Tm_std`(°C):

| pct | raw_replicates | technical_collapsed |
|---:|---:|---:|
| p10 | 0.012 | 0.000 |
| p25 | 0.428 | 0.202 |
| **p50** | **1.453** | **1.360** |
| p75 | 3.613 | 3.601 |
| p90 | 5.784 | 5.513 |
| p95 | 7.220 | 6.818 |
| p99 | 10.033 | 9.993 |

兩規則 median 差 0.09 °C(p75 之後幾乎重合)。

`Tm_range`(°C,= max − min)median:raw 2.73 / technical 2.14。

其他 3 個 fit param `std` percentile(technical_collapsed):

| pct | baseline | plateau | slope |
|---:|---:|---:|---:|
| p25 | 0.031 | 0.454 | 0.016 |
| p50 | 0.142 | 2.435 | 0.082 |
| p75 | 0.289 | 7.517 | 0.253 |
| p90 | 0.392 | 13.463 | 1.197 |

baseline std p90 = 0.392(QC 已將 baseline 限制在 [0.5, 2.0]);plateau std p90 = 13.46;slope std 在 p75 為 0.25、p90 跳到 1.20。

## Per-organism `Tm_std` median(°C)

| organism | n_protein (raw) | raw median | n_protein (tech) | **tech median** | tech p90 |
|---|---:|---:|---:|---:|---:|
| Geobacillus stearothermophilus | 480 | 0.132 | 462 | **0.009** | 0.598 |
| Caenorhabditis elegans | 3,029 | 0.199 | 2,834 | **0.029** | 0.824 |
| Drosophila melanogaster | 178 | 0.121 | 144 | **0.043** | 0.368 |
| Bacillus subtilis | 1,097 | 0.421 | 1,034 | **0.053** | 1.117 |
| Picrophilus torridus | 849 | 0.223 | 838 | **0.074** | 0.737 |
| Oleispira antarctica | 1,248 | 0.566 | 1,075 | **0.206** | 1.201 |
| Arabidopsis thaliana | 2,152 | 0.937 | 1,791 | **0.414** | 2.016 |
| Thermus thermophilus | 1,011 | 0.881 | 976 | **0.540** | 3.491 |
| Saccharomyces cerevisiae | 1,010 | 0.667 | 520 | **0.587** | 2.556 |
| Mus musculus | 4,383 | 0.839 | 4,322 | **0.754** | 3.726 |
| Danio rerio | 3,470 | 1.359 | 2,215 | **1.779** | 5.123 |
| Escherichia coli | 1,291 | 1.929 | 1,240 | **1.996** | 6.420 |
| Homo sapiens | 12,435 | 3.718 | 10,944 | **3.654** | 6.778 |

13 個物種 technical median 範圍 0.009–3.654 °C,跨 ~400 倍。Homo sapiens 蛋白數最多(10,944)、median 也最高;Geobacillus stearothermophilus median 最低(0.009)。

## 摘要

- 全集 technical median Tm_std = **1.36 °C**,p75 = 3.60、p95 = 6.82、p99 = 9.99
- raw vs technical median 差 0.09 °C(技術 rep 在這個資料集上對 Tm spread 幾乎無貢獻)
- per-organism technical median 跨 0.009 – 3.65 °C,Homo sapiens / E. coli / D. rerio 最高(median > 1.3 °C)
- baseline std 最緊(QC 已限),slope 與 plateau 在 p90 開始長尾(分別跳到 1.20、13.46)

## 重現

```bash
.venv/Scripts/python.exe src/analysis/replicate_noise/compute.py
```

## 輸出檔

| 檔 | 內容 |
|---|---|
| `tm_std_per_protein_raw_replicates.csv` | 32,633 列,每蛋白(raw rule)的 n_measurements / Tm_std / Tm_range / baseline_std / plateau_std / slope_std |
| `tm_std_per_protein_technical_collapsed.csv` | 28,395 列,同上但 technical rule |
| `tm_std_per_organism_raw_replicates.csv` | 13 列,raw rule 的 per-organism Tm_std median / mean / p90 |
| `tm_std_per_organism_technical_collapsed.csv` | 13 列,technical rule |
| `summary.json` | 兩規則的 overall percentile(p10/25/50/75/90/95/99 × 5 column) |
