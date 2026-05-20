# Effect of adding experimental conditions — findings

## 問題

`predict_4pl_residual` 與 `predict_4pl_residual_with_conditions` 兩任務的 5-fold OOF row-level 預測,在加入實驗條件特徵前後,4 個 fit param(baseline / plateau / slope / Tm)的全集指標、per-protein 配對 RMSE / pred_std 變化、per-organism 變化。

> 2026-05-05 更新:資料經 hotfix(移除 K562_EMBL_OS_TUM、其餘 anti-canonical 檔做 channel reversal)。本文數字為 hotfix 後 canonical 物理 Tm 標記下的結果,與舊版(0.2.0)不直接可比。

## 方法

讀兩 oof 檔:

- `src/result/predict_4pl_residual/row_level/oof_predictions.parquet`(no_cond)
- `src/result/predict_4pl_residual_with_conditions/row_level/oof_predictions.parquet`(with_cond)

兩檔 row 數皆 **190,526**(hotfix 後 ok 列由 0.2.0 的 162,268 增至 190,526,因 channel reversal 後 4PL 對下降型 canonical 曲線擬合 R² 較高);`Protein ID`、`outer_fold`、4 個 `*_true` 欄位逐列驗證一致 → 可 row-by-row 配對。指標分三層:全集 / per-protein(≥ 2 row,**38,448 蛋白**)/ per-organism(13)。`pred_varies` 定義為 `pred_std > 1e-6`。

## 全集指標

`Spearman_row` 是 row-level(190,526 列)Spearman ρ。`Spearman_protein` 是 protein-level — 對 46,601 個 unique Protein ID 各取所有 row 的 `*_true` 與 `*_pred` median 後跨蛋白算 ρ。

| target | metric | no_cond | with_cond | Δ |
|---|---|---:|---:|---:|
| **Tm** | RMSE | 5.448 | 5.103 | **−0.345** |
|  | MAE | 4.020 | 3.670 | −0.350 |
|  | R² | 0.649 | 0.692 | +0.043 |
|  | Spearman_row | 0.623 | 0.713 | **+0.090** |
|  | **Spearman_protein** | **0.689** | **0.743** | **+0.054** |
| **plateau** | RMSE | 1.061 | 1.050 | **−0.010** |
|  | MAE | 0.171 | 0.158 | −0.013 |
|  | R² | 0.019 | 0.038 | +0.019 |
|  | Spearman_row | 0.426 | 0.557 | +0.132 |
|  | Spearman_protein | 0.492 | 0.574 | +0.082 |
| **baseline** | RMSE | 0.169 | 0.164 | **−0.004** |
|  | MAE | 0.119 | 0.113 | −0.006 |
|  | R² | 0.121 | 0.165 | +0.044 |
|  | Spearman_row | 0.368 | 0.440 | +0.072 |
|  | Spearman_protein | 0.462 | 0.501 | +0.039 |
| **slope** | RMSE | 0.842 | 0.817 | **−0.025** |
|  | MAE | 0.352 | 0.343 | −0.009 |
|  | R² | −0.005 | 0.052 | +0.058 |
|  | Spearman_row | 0.370 | 0.477 | +0.107 |
|  | Spearman_protein | 0.435 | 0.525 | +0.090 |

4 個 target 的 RMSE / MAE 皆下降、R² / Spearman 皆上升。Tm RMSE 改善 0.345 °C,絕對降幅最大(plateau 因 canonical 後本身 std 從 ~13 降到 ~1,絕對 RMSE 不再有以前那種大數字)。

Tm:Spearman_row 0.623 → 0.713(Δ +0.090)、Spearman_protein 0.689 → 0.743(Δ +0.054)。protein-level 絕對值高、加入條件後 Δ 較小。

## Per-protein Tm 配對(38,448 ≥ 2 row 蛋白)

`Δrmse = Tm_rmse_wc − Tm_rmse_no` 分佈:

| pct | ΔTm_rmse | ΔTm_pred_std | ΔTm_residual_std |
|---:|---:|---:|---:|
| p10 | −1.829 | +0.000 | −1.119 |
| p25 | −1.027 | +0.000 | −0.000 |
| **p50** | **−0.279** | **+0.000** | **+0.000** |
| p75 | +0.296 | +0.962 | +0.000 |
| p90 | +1.066 | +2.213 | +0.077 |
| p95 | +1.620 | +2.760 | +0.486 |
| p99 | +2.825 | +3.769 | +1.778 |

| 區間 | 蛋白數 | 占比 |
|---|---:|---:|
| `Δrmse < 0`(改善) | 23,950 | 62.3% |
| `Δrmse > 0`(變差) | 14,498 | 37.7% |

`pred_std ≈ 0` 蛋白:

| 版本 | 蛋白數 | 占比 |
|---|---:|---:|
| no_cond | 38,395 | 99.9% |
| with_cond | 23,902 | 62.2% |

加入條件後 `pred_varies` 蛋白從 53 增至 14,546,但仍有 62.2% 蛋白的多 row 預測恆定。`ΔTm_pred_std` p50 = 0 → 過半蛋白 row-level 變異不變。

## Per-organism Tm Spearman_protein(13 物種,sorted by no_cond ascending)

每物種對其所有 unique Protein ID 各取多 row median 後跨蛋白算 Spearman ρ。`n` = 該物種 unique Protein ID 數。

| organism | n | no_cond ρ | with_cond ρ | Δ |
|---|---:|---:|---:|---:|
| Danio rerio | 4,065 | 0.060 | 0.168 | +0.108 |
| Geobacillus stearothermophilus | 717 | 0.162 | 0.228 | +0.066 |
| Oleispira antarctica | 1,734 | 0.174 | 0.284 | +0.110 |
| Bacillus subtilis | 1,473 | 0.240 | 0.348 | +0.108 |
| Escherichia coli | 1,991 | 0.270 | 0.399 | +0.130 |
| Thermus thermophilus | 1,303 | 0.277 | 0.332 | +0.054 |
| **Mus musculus** | 7,615 | **0.284** | **0.490** | **+0.205** |
| Picrophilus torridus | 932 | 0.295 | 0.328 | +0.033 |
| Caenorhabditis elegans | 3,997 | 0.325 | 0.330 | +0.005 |
| **Homo sapiens** | 15,665 | **0.330** | **0.510** | **+0.180** |
| Arabidopsis thaliana | 3,215 | 0.357 | 0.416 | +0.060 |
| Drosophila melanogaster | 1,799 | 0.364 | 0.455 | +0.091 |
| Saccharomyces cerevisiae | 2,095 | 0.392 | 0.407 | +0.016 |

13 物種的 Spearman_protein 全部上升(Δ 全為正,範圍 +0.005 ~ +0.205)。Δ 最大三個是 Mus musculus(+0.205)、Homo sapiens(+0.180)、E. coli(+0.130);最小三個是 C. elegans(+0.005)、S. cerevisiae(+0.016)、Picrophilus(+0.033)。

> 對照 0.2.0(hotfix 前):Homo sapiens Δ = +0.359、Mus Δ = +0.292。hotfix 後 Δ 為 +0.180 / +0.205。0.2.0 的 +0.359 大量來自 K562_EMBL_OS_TUM 反相關 label,移除該檔並做 channel reversal 後 Δ 收斂。

## Per-organism Tm rmse(13 物種,sorted by no_cond rmse_med)

| organism | n_protein | no_cond rmse | with_cond rmse | Δrmse | no_cond varies | with_cond varies |
|---|---:|---:|---:|---:|---:|---:|
| Geobacillus stearothermophilus | 578 | 2.533 | 2.373 | −0.160 | 0 | 0 |
| Danio rerio | 3,562 | 2.828 | 2.514 | −0.314 | 0 | 0 |
| Picrophilus torridus | 892 | 2.969 | 2.822 | −0.148 | 0 | 22 |
| Oleispira antarctica | 1,471 | 3.322 | 3.256 | −0.066 | 0 | 0 |
| **Mus musculus** | 5,788 | 3.542 | 3.011 | **−0.531** | 0 | 1,582 (27.3%) |
| Caenorhabditis elegans | 3,584 | 3.736 | 3.861 | +0.125 | 0 | 0 |
| Saccharomyces cerevisiae | 1,827 | 3.883 | 3.770 | −0.114 | 123 | 342 (18.7%) |
| Arabidopsis thaliana | 2,652 | 3.906 | 3.703 | −0.203 | 0 | 0 |
| Bacillus subtilis | 1,320 | 4.026 | 3.784 | −0.242 | 0 | 0 |
| **Homo sapiens** | 12,235 | 4.297 | 3.582 | **−0.715** | 0 | 10,118 (82.7%) |
| Escherichia coli | 1,811 | 4.408 | 4.322 | −0.086 | 0 | 1,258 (69.5%) |
| Thermus thermophilus | 1,075 | 4.616 | 4.343 | −0.273 | 0 | 630 (58.6%) |
| **Drosophila melanogaster** | 1,653 | 4.791 | 4.110 | **−0.681** | 5 | 5 |

13 物種中 12 個 Δrmse_med < 0,只有 Caenorhabditis elegans 微 +0.125。Δrmse_med 最大三個是 Homo sapiens(−0.715)、Drosophila melanogaster(−0.681)、Mus musculus(−0.531)。

`pred_varies` 蛋白比例:9 個物種(Geobacillus / D. rerio / O. antarctica / C. elegans / A. thaliana / B. subtilis / Picrophilus / Drosophila — Picrophilus 22 / Drosophila 5)在 with_cond 仍 < 3%;5 個物種(Homo sapiens 82.7% / E. coli 69.5% / Thermus 58.6% / Mus musculus 27.3% / S. cerevisiae 18.7%)在 with_cond 出現顯著比例的條件變化預測。

## 摘要

- 4 個 target 全集指標皆改善(RMSE 下降 / R² 上升)
- 全集 Tm RMSE 5.448 → 5.103(Δ −0.345),全 4 個 target Spearman_row 提升 +0.072 ~ +0.132
- 全集 Tm Spearman_row 0.623 → 0.713(Δ +0.090),Spearman_protein 0.689 → 0.743(Δ +0.054)
- Per-protein Tm:62.3% 蛋白 RMSE 改善、37.7% 變差,中位 ΔTm_rmse = −0.279 °C
- `pred_std ≈ 0` 的 ≥2 row 蛋白:no_cond 38,395 / 38,448(99.9%)→ with_cond 23,902 / 38,448(62.2%)
- 13 物種中 12 個 Δrmse_med < 0(C. elegans 微 +0.125);Homo sapiens(−0.715)、Drosophila(−0.681)、Mus musculus(−0.531)幅度最大
- with_cond `pred_varies` 在 5 個多 dataset 物種顯著:Homo sapiens 82.7%、E. coli 69.5%、Thermus 58.6%、Mus musculus 27.3%、S. cerevisiae 18.7%
- 13 物種 Tm Spearman_protein Δ 全為正(+0.005 ~ +0.205);Mus musculus(+0.205)、Homo sapiens(+0.180)、E. coli(+0.130)幅度最大

## 重現

```bash
.venv/Scripts/python.exe src/analysis/condition_effect_4pl/compute.py
```

## 輸出檔

| 檔 | 內容 |
|---|---|
| `per_protein_paired.csv` | 38,448 列;每 ≥ 2 row 蛋白的 4 target × {no, wc} pred_std / residual_std / rmse + Δ 欄 |
| `per_organism_paired.csv` | 13 列;每物種 4 target × {no, wc} median rmse / median pred_std / pred_varies count |
| `per_organism_protein_spearman_Tm.csv` | 13 列;每物種跨蛋白 Tm Spearman_protein(no / wc / Δ) |
| `summary.json` | sources / overall metrics(4 target × {no, wc, Δ})/ protein-level Spearman / 13-物種 Tm Spearman_protein / per-protein Δ percentile(p10–p99 × 4 target) |
