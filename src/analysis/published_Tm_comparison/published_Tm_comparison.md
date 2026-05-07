# Published Tm comparison:fit / TPP fit / 4pl 與 tpp 預測 vs Meltome Atlas 發表 Tm

## 來源與對齊

- 發表 Tm:Jarzab et al., *Nat. Methods* 2020 supplementary Table S2
  (`41592_2020_801_MOESM4_ESM.xlsx`),77 個 sheet `ma_0001`–`ma_0077`,每 sheet 一個 dataset。
- 我方資料:`src/data/raw_proteinGroups_meta.parquet`,兩種 target set:
  - 4PL (`fit_*` 欄):`fit_status == 'ok'` 190,526 row
  - TPP 三參數 (`tpp_*` 欄,Savitski 2014):`tpp_status == 'ok'` 181,090 row
- 模型 OOF:6 個 variant
  - 4PL:`predict_4pl{,_residual,_residual_with_conditions}/row_level/oof_predictions.parquet`
  - TPP:`predict_tpp{,_residual,_residual_with_conditions}/row_level/oof_predictions.parquet`
  - 各 OOF 的 row order 對齊其 target_set 的 ok 子集(用 Protein ID 逐行 assert)
- Dataset 對齊:S1 (`MOESM3` 的 `Meltome data set` tab)的 `PRIDE TPP file name` 抽 PRIDE
  project_id (`P\d{6}|PP\d{6}|\d{8}`),跟 parquet `source_file` 同樣抽 project_id 後 join。
  77 個 ma_id 中 76 個對到 parquet;`ma_0006` (G.stearothermophilus) 因 S1 寫 `P023429`、
  parquet 為 `P023439`,不納入。
- Protein ID 對齊:S2 的 ID 為 `<UniProt>_<gene_name>` 格式,parquet 為純 UniProt accession,
  以 `split('_', 1)[0]` 取左半。
- QC:`parquet[qc_col] == 'ok'` ∩ `S2 published_Tm finite`
  - 4PL paired_qc: **n = 116,670**
  - TPP paired_qc: **n = 116,157**
  - cross_set_shared(4pl_ok ∩ tpp_ok ∩ pub): **n = 105,359**

## 兩種 curve fit 模型

| | 4PL(`fit_*`) | TPP 3-param(`tpp_*`,Savitski 2014 / Bioconductor TPP package) |
|---|---|---|
| 模型 | `baseline + (plateau - baseline) / (1 + exp(-slope · (T - Tm)))` | `(1 - plateau) / (1 + exp(-(a/T_K - b))) + plateau`,T_K = T_C + 273.15 |
| 自由參數 | baseline, plateau, slope, Tm | plateau, a, b |
| Tm 定義 | 4PL inflection point(顯式參數) | `a/b - 273.15`(closed-form,對應 fold fraction = (1+plateau)/2) |
| 訊號標準化 | 由 baseline 吸收 | 假設首通道 = 1 |

## Overall:[4PL set](n = 116,670,以 published_Tm 為 reference)

| 對比 | RMSE (°C) | MAE | bias mean | bias std | Pearson | Spearman | hit ≤ 2°C | hit ≤ 3°C |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **fit_4pl vs published** | 3.550 | 2.307 | −0.948 | 3.421 | 0.877 | 0.845 | 0.631 | 0.798 |
| pred[predict_4pl] vs published | 4.976 | 3.734 | −1.519 | 4.738 | 0.673 | 0.412 | 0.369 | 0.529 |
| pred[predict_4pl] vs fit_4pl | 5.695 | 4.167 | −0.571 | 5.667 | 0.609 | 0.381 | 0.351 | 0.508 |
| pred[predict_4pl_residual] vs published | 4.424 | 3.369 | −1.020 | 4.305 | 0.737 | 0.494 | 0.392 | 0.563 |
| pred[predict_4pl_residual] vs fit_4pl | 5.226 | 3.811 | −0.073 | 5.225 | 0.680 | 0.494 | 0.385 | 0.553 |
| pred[predict_4pl_residual_with_conditions] vs published | 4.398 | 3.347 | −1.227 | 4.224 | 0.755 | 0.573 | 0.397 | 0.572 |
| pred[predict_4pl_residual_with_conditions] vs fit_4pl | 4.828 | 3.412 | −0.280 | 4.820 | 0.737 | 0.645 | 0.433 | 0.616 |

## Overall:[TPP set](n = 116,157,以 published_Tm 為 reference)

| 對比 | RMSE (°C) | MAE | bias mean | bias std | Pearson | Spearman | hit ≤ 2°C | hit ≤ 3°C |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **fit_tpp vs published** | **2.636** | **1.710** | **−0.762** | 2.523 | **0.910** | **0.855** | **0.722** | **0.860** |
| pred[predict_tpp] vs published | 5.156 | 3.831 | −1.199 | 5.014 | 0.527 | 0.236 | 0.357 | 0.502 |
| pred[predict_tpp] vs fit_tpp | 5.135 | 3.847 | −0.436 | 5.116 | 0.519 | 0.225 | 0.361 | 0.505 |
| pred[predict_tpp_residual] vs published | 4.161 | 3.186 | −0.661 | 4.108 | 0.719 | 0.457 | 0.405 | 0.572 |
| pred[predict_tpp_residual] vs fit_tpp | 4.182 | 3.225 | +0.102 | 4.181 | 0.716 | 0.471 | 0.412 | 0.580 |
| pred[predict_tpp_residual_with_conditions] vs published | 4.156 | 3.175 | −0.846 | 4.069 | 0.726 | 0.508 | 0.412 | 0.585 |
| pred[predict_tpp_residual_with_conditions] vs fit_tpp | **3.710** | **2.845** | −0.084 | 3.709 | **0.785** | **0.654** | **0.455** | **0.633** |

bias 定義 = (我方值 − reference),負數 = 我方系統性低於 reference。

## Cross-set shared(4pl_ok ∩ tpp_ok ∩ pub,n = 105,359;同 row paired)

| 對比 | RMSE (°C) | MAE | bias mean | Pearson | Spearman | hit ≤ 2°C |
|---|---:|---:|---:|---:|---:|---:|
| fit_4pl vs published | 3.262 | 2.144 | −1.176 | 0.880 | 0.832 | 0.647 |
| **fit_tpp vs published** | **2.486** | **1.610** | **−0.621** | **0.917** | **0.861** | **0.737** |
| tpp_vs_4pl(paired delta) | 1.673 | 0.936 | +0.555 | 0.970 | 0.967 | 0.887 |

## Per-organism(僅列 n ≥ 50,4PL set / TPP set 並排)

「fit」= 直接 fit 對 published 的 RMSE / bias / Pearson;「pred(w/c)」= `predict_*_residual_with_conditions` 對 published。

### 4PL set

| organism | n | fit RMSE | fit bias | fit Pear | pred(w/c) RMSE | pred(w/c) bias | pred(w/c) Pear |
|---|---:|---:|---:|---:|---:|---:|---:|
| Arabidopsis thaliana | 2,364 | 2.304 | −0.517 | 0.902 | 4.599 | −0.858 | 0.403 |
| Bacillus subtilis | 1,263 | 4.064 | −2.323 | 0.843 | 4.499 | −2.033 | 0.304 |
| Caenorhabditis elegans | 2,928 | 3.008 | −0.706 | 0.865 | 4.499 | −0.323 | 0.308 |
| Danio rerio | 2,374 | 5.903 | −4.522 | 0.396 | 3.879 | −3.120 | 0.057 |
| Drosophila melanogaster | 1,622 | 4.021 | +1.610 | 0.852 | 3.985 | +1.242 | 0.421 |
| Escherichia coli | 2,408 | 2.650 | −0.118 | 0.923 | 4.630 | −0.302 | 0.478 |
| Homo sapiens | 87,489 | 3.508 | −0.802 | 0.782 | 4.400 | −1.178 | 0.421 |
| Mus musculus | 11,771 | 3.735 | −1.732 | 0.765 | 4.357 | −2.060 | 0.354 |
| Oleispira antarctica | 1,234 | 3.262 | −1.940 | 0.833 | 4.417 | −1.958 | 0.217 |
| Picrophilus torridus | 846 | 2.519 | −1.104 | 0.906 | 4.807 | −0.718 | 0.333 |
| Saccharomyces cerevisiae | 1,216 | 3.898 | −0.517 | 0.833 | 3.428 | −0.569 | 0.534 |
| Thermus thermophilus | 1,155 | 2.455 | −1.181 | 0.929 | 5.356 | −0.414 | 0.357 |

### TPP set

| organism | n | fit RMSE | fit bias | fit Pear | pred(w/c) RMSE | pred(w/c) bias | pred(w/c) Pear |
|---|---:|---:|---:|---:|---:|---:|---:|
| Arabidopsis thaliana | 2,287 | 1.662 | +0.598 | 0.944 | 4.615 | +0.319 | 0.204 |
| Bacillus subtilis | 1,381 | 2.025 | −1.172 | 0.927 | 4.367 | −1.249 | 0.218 |
| Caenorhabditis elegans | 2,712 | 2.353 | −0.811 | 0.884 | 4.022 | −0.459 | 0.194 |
| Danio rerio | 3,453 | 2.855 | −2.006 | 0.658 | 3.026 | −1.640 | 0.167 |
| Drosophila melanogaster | 1,347 | 1.572 | +0.804 | 0.959 | 3.081 | +0.323 | 0.221 |
| Escherichia coli | 2,487 | 1.234 | −0.571 | 0.980 | 4.543 | −0.013 | 0.420 |
| Homo sapiens | 86,694 | 2.768 | −0.743 | 0.807 | 4.240 | −0.901 | 0.287 |
| Mus musculus | 11,133 | 2.380 | −1.061 | 0.819 | 3.638 | −1.136 | 0.223 |
| Oleispira antarctica | 1,181 | 2.113 | −1.208 | 0.890 | 3.974 | −1.162 | 0.071 |
| Picrophilus torridus | 698 | 1.904 | +0.231 | 0.934 | 4.680 | +0.497 | 0.067 |
| Saccharomyces cerevisiae | 1,837 | 1.899 | −0.365 | 0.905 | 3.419 | +0.601 | 0.488 |
| Thermus thermophilus | 947 | 1.758 | −0.723 | 0.966 | 5.670 | −0.117 | 0.429 |

## 摘要

- **直接 fit vs published**:TPP 比 4PL 全面更接近 published(全集 RMSE 2.49 vs 3.26,Pearson 0.917 vs 0.880,bias |0.62| vs |1.18|;cross_set_shared n=105k subset)
- **預測 vs published**:兩 target set 各自最佳 variant(`*_residual_with_conditions`)RMSE 相近(4PL 4.40 / TPP 4.16),Pearson 4PL 0.755 / TPP 0.726
- **TPP 預測 vs fit_tpp**:`predict_tpp_residual_with_conditions` Pearson 0.785、Spearman 0.654、hit_2C 0.455(4PL 對應 0.737 / 0.645 / 0.433),指標相近、TPP 略勝
- **TPP `predict_tpp` (plain,non-residual) vs published**:RMSE 5.156 / Pearson 0.527 — 比 4PL 同位置(4.976 / 0.673)差,殘差化前 TPP 預測較難收斂
- bias 方向:6 個 variant 全為負(預測值系統性低於 published);TPP fit 的 bias 較 4PL fit 小

## 輸出檔

- `paired_per_row_4pl.parquet`(116,670 列):4PL set 的 row-level paired
  (`source_file`/`Protein ID`/`ma_id`/`fit_Tm`/`pred_predict_4pl{,_residual,_residual_with_conditions}`/`published_Tm`/`pub_*`/`organism`)。
- `paired_per_row_tpp.parquet`(116,157 列):TPP set,同欄位但 `tpp_Tm` + `pred_predict_tpp{,_residual,_residual_with_conditions}`。
- `metrics.json`:`config` + `sets.{4pl,tpp}.{fit_vs_published, pred[*]_vs_published, pred[*]_vs_fit, matched_ma_ids}` + `per_organism.{4pl,tpp}` + `cross_set_shared`。
- `compute.py`:重現腳本(以 `TARGET_PATHS` 描述兩 target set,各自 load OOF 並計算 paired metrics)。
- `test_3param_fit.py` / `test_3param_fit.parquet` / `test_3param_fit.json`:正式跑 TPP 全量前的隨機 3,000 row 試算(歷史 audit trail,結論跟全量一致)。
