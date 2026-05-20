# Effect of adding experimental conditions (TPP target set) — findings

## 問題

`predict_tpp_residual` 與 `predict_tpp_residual_with_conditions` 兩任務的 5-fold OOF row-level 預測,在加入實驗條件特徵前後,4 個 target(plateau / a / b / Tm)的全集指標、per-protein 配對 RMSE / pred_std 變化、per-organism 變化。target set = TPP(Savitski 三參數模型),Tm = a/b − 273.15(由 train_curve_predictor 在輸出 OOF 時一併寫入)。

對應 condition_effect_4pl(同 split / 同條件特徵集),只是 target 換成 TPP 三參數。

## 方法

讀兩 oof 檔:

- `src/result/predict_tpp_residual/row_level/oof_predictions.parquet`(no_cond)
- `src/result/predict_tpp_residual_with_conditions/row_level/oof_predictions.parquet`(with_cond)

兩檔 row 數皆 **181,090**(`tpp_status='ok'` 子集);`Protein ID`、`outer_fold`、4 個 `*_true` 欄位逐列驗證一致 → row-by-row 配對。指標分三層:全集 / per-protein(≥ 2 row,**37,102 蛋白**)/ per-organism(13)。`pred_varies` 定義為 `pred_std > 1e-6`。

## 全集指標

`Spearman_row` 是 row-level(181,090 列)Spearman ρ。`Spearman_protein` 是 protein-level — 對 **44,983** 個 unique Protein ID 各取所有 row 的 `*_true` 與 `*_pred` median 後跨蛋白算 ρ。

| target | metric | no_cond | with_cond | Δ |
|---|---|---:|---:|---:|
| **Tm** | RMSE | 4.356 | 3.962 | **−0.394** |
|  | MAE | 3.360 | 3.026 | −0.334 |
|  | R² | 0.675 | 0.731 | +0.056 |
|  | Spearman_row | 0.600 | 0.721 | **+0.121** |
|  | **Spearman_protein** | **0.671** | **0.737** | **+0.067** |
| **plateau** | RMSE | 0.124 | 0.113 | **−0.011** |
|  | MAE | 0.087 | 0.078 | −0.010 |
|  | R² | 0.243 | 0.371 | +0.128 |
|  | Spearman_row | 0.487 | 0.602 | +0.115 |
|  | Spearman_protein | 0.560 | 0.616 | +0.056 |
| **a** | RMSE | 34,170.6 | 33,051.7 | −1,118.9 |
|  | MAE | 18,982.7 | 17,659.0 | −1,323.7 |
|  | R² | 0.074 | 0.134 | +0.060 |
|  | Spearman_row | 0.412 | 0.526 | +0.114 |
|  | Spearman_protein | 0.468 | 0.562 | +0.094 |
| **b** | RMSE | 104.86 | 101.39 | −3.47 |
|  | MAE | 58.46 | 54.44 | −4.02 |
|  | R² | 0.061 | 0.122 | +0.061 |
|  | Spearman_row | 0.398 | 0.514 | +0.115 |
|  | Spearman_protein | 0.452 | 0.548 | +0.096 |

4 個 target 全部 RMSE 下降、R² / Spearman 上升。Tm RMSE 改善 0.394 °C(絕對降幅最大);plateau 改善幅度最大(R² +0.128)。

Tm:Spearman_row 0.600 → 0.721(Δ +0.121)、Spearman_protein 0.671 → 0.737(Δ +0.067)。

## Per-protein Tm 配對(37,102 ≥ 2 row 蛋白)

`Δrmse = Tm_rmse_wc − Tm_rmse_no` 分佈:

| pct | ΔTm_rmse | ΔTm_pred_std | ΔTm_residual_std |
|---:|---:|---:|---:|
| p10 | −1.766 | +0.000 | −0.960 |
| p25 | −0.932 | +0.000 | −0.007 |
| **p50** | **−0.236** | **+0.000** | **+0.000** |
| p75 | +0.360 | +0.812 | +0.000 |
| p90 | +1.030 | +1.865 | +0.000 |
| p95 | +1.529 | +2.291 | +0.313 |
| p99 | +2.833 | +3.317 | +1.153 |

| 區間 | 蛋白數 | 占比 |
|---|---:|---:|
| `Δrmse < 0`(改善) | 22,461 | 60.5% |
| `Δrmse > 0`(變差) | 14,641 | 39.5% |

`pred_std ≈ 0` 蛋白:

| 版本 | 蛋白數 | 占比 |
|---|---:|---:|
| no_cond | 36,972 | 99.6% |
| with_cond | 24,509 | 66.1% |

加入條件後 `pred_varies` 蛋白從 130 增至 12,593(33.9%)。`ΔTm_pred_std` p50 = 0 → 過半蛋白 row-level 變異不變。

## Per-organism Tm Spearman_protein(13 物種,sorted by no_cond ascending)

每物種對其所有 unique Protein ID 各取多 row median 後跨蛋白算 Spearman ρ。`n` = 該物種 unique Protein ID 數。

| organism | n | no_cond ρ | with_cond ρ | Δ |
|---|---:|---:|---:|---:|
| Bacillus subtilis | 1,529 | −0.048 | 0.197 | **+0.245** |
| Geobacillus stearothermophilus | 537 | −0.020 | 0.116 | +0.136 |
| Picrophilus torridus | 786 | 0.046 | 0.068 | +0.023 |
| Oleispira antarctica | 1,509 | 0.056 | 0.047 | **−0.009** |
| Thermus thermophilus | 1,006 | 0.073 | 0.221 | +0.148 |
| Arabidopsis thaliana | 3,072 | 0.101 | 0.257 | +0.156 |
| Danio rerio | 4,411 | 0.109 | 0.150 | +0.041 |
| Escherichia coli | 1,894 | 0.122 | 0.342 | +0.219 |
| Drosophila melanogaster | 1,619 | 0.135 | 0.244 | +0.109 |
| Mus musculus | 7,302 | 0.224 | 0.292 | +0.068 |
| Caenorhabditis elegans | 3,600 | 0.260 | 0.283 | +0.024 |
| **Homo sapiens** | 15,347 | **0.286** | **0.512** | **+0.226** |
| Saccharomyces cerevisiae | 2,371 | 0.310 | 0.422 | +0.112 |

12 / 13 物種 Δ 為正;Oleispira antarctica 微 −0.009(no_cond 0.056 → wc 0.047)。Δ 最大三個是 Bacillus subtilis(+0.245)、Homo sapiens(+0.226)、Escherichia coli(+0.219)。

## Per-organism Tm rmse(13 物種,sorted by no_cond rmse_med)

| organism | n_protein | no_cond rmse | with_cond rmse | Δrmse | no_cond varies | with_cond varies |
|---|---:|---:|---:|---:|---:|---:|
| Danio rerio | 3,996 | 1.658 | 1.428 | −0.229 | 0 | 0 |
| Oleispira antarctica | 1,311 | 2.587 | 2.490 | −0.097 | 0 | 0 |
| Geobacillus stearothermophilus | 203 | 2.808 | 2.701 | −0.107 | 0 | 0 |
| Mus musculus | 5,458 | 2.826 | 2.628 | −0.197 | 0 | 22.0% |
| Picrophilus torridus | 720 | 2.895 | 2.736 | −0.159 | 0 | 0 |
| Saccharomyces cerevisiae | 2,231 | 3.327 | 3.276 | −0.052 | 5.5% | 0 |
| Bacillus subtilis | 1,427 | 3.367 | 3.034 | −0.333 | 0 | 0 |
| Drosophila melanogaster | 1,378 | 3.404 | 3.296 | −0.108 | 0.3% | 0.3% |
| **Homo sapiens** | 12,031 | 3.645 | 3.004 | **−0.641** | 0 | 82.7% |
| Caenorhabditis elegans | 3,221 | 3.662 | 3.595 | −0.067 | 0 | 0 |
| Arabidopsis thaliana | 2,538 | 3.855 | 3.668 | −0.186 | 0 | 0 |
| Escherichia coli | 1,725 | 4.332 | 4.068 | −0.264 | 0 | 70.1% |
| Thermus thermophilus | 863 | 4.423 | 4.285 | −0.138 | 0.5% | 26.8% |

13 物種全部 Δrmse_med < 0(改善)。Δrmse_med 最大三個是 Homo sapiens(−0.641)、Bacillus subtilis(−0.333)、Escherichia coli(−0.264)。

`pred_varies` 蛋白比例:9 個物種(D. rerio / O. antarctica / Geobacillus / Picrophilus / S. cerevisiae / Bacillus / Drosophila / C. elegans / A. thaliana)在 with_cond 仍 < 1%;5 個物種(Homo sapiens 82.7% / E. coli 70.1% / Thermus 26.8% / Mus 22.0% / Drosophila 0.3%)在 with_cond 出現顯著比例的條件變化預測。

## 摘要

- 4 個 target 全集指標皆改善(RMSE 下降 / R² 上升)
- 全集 Tm RMSE 4.356 → 3.962(Δ −0.394),plateau / a / b 也都改善
- 全集 Tm Spearman_row 0.600 → 0.721(Δ +0.121),Spearman_protein 0.671 → 0.737(Δ +0.067)
- Per-protein Tm:60.5% 蛋白 RMSE 改善、39.5% 變差,中位 ΔTm_rmse = −0.236 °C
- `pred_std ≈ 0` 的 ≥2 row 蛋白:no_cond 99.6% → with_cond 66.1%
- 13 物種全部 Δrmse_med < 0;Homo sapiens(−0.641)、Bacillus subtilis(−0.333)、E. coli(−0.264)幅度最大
- with_cond `pred_varies` 在 5 個多 dataset 物種顯著:Homo sapiens 82.7%、E. coli 70.1%、Thermus 26.8%、Mus 22.0%、Drosophila 0.3%
- 13 物種 Tm Spearman_protein:12 個 Δ 為正(Oleispira 微 −0.009);Bacillus subtilis(+0.245)、Homo sapiens(+0.226)、E. coli(+0.219)幅度最大

## 與 4PL target set 對照(condition_effect_4pl)

同 split / 同條件特徵,只換 target 為 4PL:

| 量 | 4PL | TPP |
|---|---:|---:|
| n_paired | 190,526 | 181,090 |
| n_proteins (≥2 row) | 38,448 | 37,102 |
| Tm RMSE no_cond → wc | 5.448 → 5.103(Δ −0.345) | 4.356 → 3.962(Δ −0.394) |
| Tm Spearman_row no → wc | 0.623 → 0.713(Δ +0.090) | 0.600 → 0.721(Δ +0.121) |
| Tm Spearman_protein no → wc | 0.689 → 0.743(Δ +0.054) | 0.671 → 0.737(Δ +0.067) |
| Per-protein Δrmse < 0 | 62.3% | 60.5% |
| Per-protein p50 Δrmse | −0.279 °C | −0.236 °C |

兩 target set 條件特徵帶來的全集 Tm RMSE 絕對降幅相近(0.345 vs 0.394),Spearman_row 改善 TPP 較大(+0.121 vs +0.090)。

## 重現

```bash
.venv/Scripts/python.exe src/analysis/condition_effect_tpp/compute.py
```

## 輸出檔

| 檔 | 內容 |
|---|---|
| `per_protein_paired.csv` | 37,102 列;每 ≥ 2 row 蛋白的 4 target × {no, wc} pred_std / residual_std / rmse + Δ 欄 |
| `per_organism_paired.csv` | 13 列;每物種 4 target × {no, wc} median rmse / median pred_std / pred_varies count |
| `per_organism_protein_spearman_Tm.csv` | 13 列;每物種跨蛋白 Tm Spearman_protein(no / wc / Δ) |
| `summary.json` | sources / overall metrics(4 target × {no, wc, Δ})/ protein-level Spearman / 13 物種 Tm Spearman_protein / per-protein Δ percentile(p10–p99 × 4 target) |
