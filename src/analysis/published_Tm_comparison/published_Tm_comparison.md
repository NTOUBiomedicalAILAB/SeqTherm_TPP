# Published Tm comparison:fit_Tm / TPP fit / 模型預測 vs Meltome Atlas 發表 Tm

## 來源與對齊

- 發表 Tm:Jarzab et al., *Nat. Methods* 2020 supplementary Table S2
  (`41592_2020_801_MOESM4_ESM.xlsx`),77 個 sheet `ma_0001`–`ma_0077`,每 sheet 一個 dataset。
- 我方資料:`src/data/raw_proteinGroups_meta.parquet`(`fit_status == 'ok'` 190,526 row;
  另有 TPP 3-param fit 結果欄 `tpp_*`,`tpp_status == 'ok'` 181,090 row)。
- 模型 OOF:`src/result/predict_4pl{,_residual,_residual_with_conditions}/row_level/oof_predictions.parquet`,
  行序對齊 parquet `fit_status=='ok'`(用 Protein ID 逐行 assert 過)。
- Dataset 對齊:S1 (`MOESM3` 的 `Meltome data set` tab)的 `PRIDE TPP file name` 抽 PRIDE
  project_id (`P\d{6}|PP\d{6}|\d{8}`),跟 parquet `source_file` 同樣抽 project_id 後 join。
  77 個 ma_id 中 76 個對到 parquet;`ma_0006` (G.stearothermophilus) 因 S1 寫 `P023429`、
  parquet 為 `P023439`,不納入。
- Protein ID 對齊:S2 的 ID 為 `<UniProt>_<gene_name>` 格式,parquet 為純 UniProt accession,
  以 `split('_', 1)[0]` 取左半。
- QC:取 `parquet fit_status == 'ok'` ∩ `S2 published_Tm finite`,**n = 116,670**(覆蓋 76 個 ma_id);
  TPP 子集另外取 `tpp_status == 'ok'`,**n = 105,359**。

## 兩種 curve fit 模型

| | 4PL(現行) | TPP 3-param(Savitski 2014 / Bioconductor TPP package) |
|---|---|---|
| 模型 | `baseline + (plateau - baseline) / (1 + exp(-slope · (T - Tm)))` | `(1 - plateau) / (1 + exp(-(a/T_K - b))) + plateau`,T_K = T_C + 273.15 |
| 自由參數 | baseline, plateau, slope, Tm | plateau, a, b |
| Tm 定義 | 4PL inflection point(顯式參數) | `a/b - 273.15`(closed-form,對應 fold fraction = (1+plateau)/2) |
| 訊號標準化 | 由 baseline 吸收 | 假設首通道 = 1 |

## Overall(以 published_Tm 為 reference)

| 對比 | n | RMSE (°C) | MAE (°C) | bias mean | bias std | Pearson | Spearman | hit ≤ 2°C | hit ≤ 3°C |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **fit (4PL) vs published** | 116,670 | 3.550 | 2.307 | −0.948 | 3.421 | 0.877 | 0.845 | 0.631 | 0.798 |
| **TPP (3-param) vs published** | 105,359 | **2.486** | **1.610** | **−0.621** | **2.408** | **0.917** | **0.861** | **0.737** | **0.871** |
| fit (4PL) vs published \[TPP_ok 子集] | 105,359 | 3.262 | 2.144 | −1.176 | 3.043 | 0.880 | 0.832 | 0.647 | 0.821 |
| TPP vs fit (4PL) \[paired delta] | 105,359 | 1.673 | 0.936 | +0.555 | 1.578 | 0.970 | 0.967 | 0.887 | 0.957 |
| pred[predict_4pl] vs published | 116,670 | 4.976 | 3.734 | −1.519 | 4.738 | 0.673 | 0.412 | 0.369 | 0.529 |
| pred[predict_4pl] vs fit (4PL) | 116,670 | 5.695 | 4.167 | −0.571 | 5.667 | 0.609 | 0.381 | 0.351 | 0.508 |
| pred[predict_4pl_residual] vs published | 116,670 | 4.424 | 3.369 | −1.020 | 4.305 | 0.737 | 0.494 | 0.392 | 0.563 |
| pred[predict_4pl_residual] vs fit (4PL) | 116,670 | 5.226 | 3.811 | −0.073 | 5.225 | 0.680 | 0.494 | 0.385 | 0.553 |
| pred[predict_4pl_residual_with_conditions] vs published | 116,670 | 4.398 | 3.347 | −1.227 | 4.224 | 0.755 | 0.573 | 0.397 | 0.572 |
| pred[predict_4pl_residual_with_conditions] vs fit (4PL) | 116,670 | 4.828 | 3.412 | −0.280 | 4.820 | 0.737 | 0.645 | 0.433 | 0.616 |

bias 定義 = (我方值 − published_Tm),負數 = 我方系統性低於 published。
TPP_ok 子集行的 fit/pred 數字會跟全集 116,670 略不同,僅供同 row 對照。

## Per-organism(僅列 n ≥ 50)

「fit」= fit_Tm (4PL) vs published(全集 n);「TPP」= tpp_Tm vs published(tpp_status=ok 子集 n);
「pred(w/c)」= pred[predict_4pl_residual_with_conditions] vs published(全集 n)。

| organism | n | fit RMSE | fit bias | fit Pear | TPP n | TPP RMSE | TPP bias | TPP Pear | pred(w/c) RMSE | pred(w/c) bias | pred(w/c) Pear |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Arabidopsis thaliana | 2,364 | 2.304 | −0.517 | 0.902 | 2,273 | 1.661 | +0.594 | 0.943 | 4.599 | −0.858 | 0.403 |
| Bacillus subtilis | 1,263 | 4.064 | −2.323 | 0.843 | 1,177 | 1.789 | −1.100 | 0.934 | 4.499 | −2.033 | 0.304 |
| Caenorhabditis elegans | 2,928 | 3.008 | −0.706 | 0.865 | 2,480 | 1.870 | −0.553 | 0.921 | 4.499 | −0.323 | 0.308 |
| Danio rerio | 2,374 | 5.903 | −4.522 | 0.396 | 2,360 | 2.569 | −1.799 | 0.602 | 3.879 | −3.120 | 0.057 |
| Drosophila melanogaster | 1,622 | 4.021 | +1.610 | 0.852 | 1,317 | 1.570 | +0.799 | 0.959 | 3.985 | +1.242 | 0.421 |
| Escherichia coli | 2,408 | 2.650 | −0.118 | 0.923 | 1,902 | 1.032 | −0.331 | 0.980 | 4.630 | −0.302 | 0.478 |
| Homo sapiens | 87,489 | 3.508 | −0.802 | 0.782 | 80,082 | 2.615 | −0.605 | 0.813 | 4.400 | −1.178 | 0.421 |
| Mus musculus | 11,771 | 3.735 | −1.732 | 0.765 | 9,927 | 2.266 | −1.023 | 0.828 | 4.357 | −2.060 | 0.354 |
| Oleispira antarctica | 1,234 | 3.262 | −1.940 | 0.833 | 1,154 | 2.087 | −1.214 | 0.893 | 4.417 | −1.958 | 0.217 |
| Picrophilus torridus | 846 | 2.519 | −1.104 | 0.906 | 677 | 1.904 | +0.205 | 0.930 | 4.807 | −0.718 | 0.333 |
| Saccharomyces cerevisiae | 1,216 | 3.898 | −0.517 | 0.833 | 1,154 | 1.596 | +0.188 | 0.933 | 3.428 | −0.569 | 0.534 |
| Thermus thermophilus | 1,155 | 2.455 | −1.181 | 0.929 | 856 | 1.661 | −0.733 | 0.966 | 5.356 | −0.414 | 0.357 |

## TPP fit 全量 QC(n = 277,940 row)

| status | n | % |
|---|---:|---:|
| ok | 181,090 | 65.15% |
| r2_below_threshold | 63,180 | 22.73% |
| converge_fail | 15,336 | 5.52% |
| b_at_bound | 10,112 | 3.64% |
| plateau_out_of_range | 8,211 | 2.95% |
| tm_out_of_range | 11 | 0.00% |

對照 `fit_status == 'ok'`(4PL)的 190,526 row,TPP 比 4PL 少約 9k row 通過 QC。
TPP_ok ∩ fit_ok n = 163,252,paired delta `tpp_Tm − fit_Tm`:mean +0.635、median +0.324、std 1.638。

## 輸出檔

- `paired_per_row.parquet`(116,670 列):`source_file`、`Protein ID`、`ma_id`、`fit_Tm`、
  `fit_R2`、`tpp_Tm`、`tpp_R2`、`tpp_status`、`pred_predict_4pl{,_residual,_residual_with_conditions}`、
  `published_Tm`、`pub_converged`、`pub_R2`、`pub_stability_class`、`pub_AUC`、`organism`。
- `metrics.json`:overall + per-organism 全部數字,含 config 與 TPP 子集。
- `compute.py`:重現腳本(全量分析)。
- `test_3param_fit.py` / `test_3param_fit.parquet` / `test_3param_fit.json`:正式跑全量前的隨機 3,000
  row 試算,結論跟全量一致(留作 audit trail)。
