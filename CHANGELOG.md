# Changelog

本專案所有重大變更皆會紀錄於此檔。

格式遵循 [Keep a Changelog](https://keepachangelog.com/zh-TW/1.1.0/),版本號採用 [Semantic Versioning](https://semver.org/lang/zh-TW/)。

## [Unreleased]

## [0.2.0] - 2026-05-04

### Added

- `src/data/raw_proteinGroups_meta.parquet` 新增 `mmseqs_cluster_id`(string)與 `cv_fold`(int8, 0–4)兩欄,schema 37 → 39 欄。MMseqs2 `easy-cluster --min-seq-id 0.3 -c 0.8 --cov-mode 0 --cluster-mode 0` 把 57,110 unique sequence 切成 26,460 cluster;同 cluster 必同 fold,greedy LPT-like 同時平衡 row 數與 organism 分佈(各 fold 62,415–62,416 row,std/mean ≈ 0)。下游可直接拿 `cv_fold` 做 group-aware 5-fold CV,fold 之間 sequence identity ≤ 30%,避免 homology data leakage。
- `src/data/raw_proteinGroups_meta.parquet` 新增 `fit_baseline / fit_plateau / fit_slope / fit_Tm / fit_R2 / fit_status` 六欄,schema 39 → 45 欄。每 row 用 `scipy.optimize.curve_fit` 擬合 4PL 模型 `f(T) = baseline + (plateau - baseline) / (1 + exp(-slope * (T - Tm)))`,以 7 級 QC status 標記擬合品質(優先序:converge_fail → r2_below_threshold → baseline_out_of_range → slope_at_bound → plateau_at_bound → tm_out_of_range → ok)。**162,268 列(52%)`fit_status='ok'`**,可作下游監督學習的乾淨 label。
- `src/scripts/build_mmseqs_cv5fold.py`:MMseqs2 cluster + 5-fold split 建置腳本(處理 Cygwin build 的 result2flat seg fault 與 CRLF TSV)。
- `src/scripts/fit_4pl.py`:per-row 4PL 擬合腳本(joblib 平行,寬 bounds 確保收斂 + 嚴 QC flag 撞界 fit;312k 列 ~2.4 min)。
- `doc/data_processing/cv5fold_split.md`:cv5fold split worklog。
- `doc/data_processing/fit_4pl.md`:4PL fit worklog。
- `src/analysis/replicate_noise/`:inter-replicate fit_Tm 噪音分析(`compute.py` 用兩個 collapse 規則計算每 protein 的 4 個 fit param 跨量測 std,輸出 4 份 CSV + summary.json + replicate_noise.md)。技術 collapsed 後全集 Tm_std median = 1.36 °C(raw 規則 1.45 °C),per-organism median 跨 0.009 – 3.65 °C(Homo sapiens 最高、Geobacillus stearothermophilus 最低)。
- `src/scripts/train_4pl_predictor.py`:ESM-C 600M embedding → 4 個 4PL 參數的 MLP 回歸預測器(shared trunk + 4 per-param head)。5-fold group-aware CV;每 outer fold 各跑 50 trial Optuna(TPE + MedianPruner)搜 architecture / lr / weight_decay / batch_size,用 inner_val 做 early stopping,outer test 只用於 OOF 預測(無 leakage)。`--residual` 把 target 改為扣 per-organism mean 的殘差;`--use-conditions` 把 strain_tissue / cells_or_lysate / lysis_conditions one-hot 串到 input。
- `src/result/predict_4pl/{row_level,protein_level}/`:baseline ablation(ESM-C only,raw target z-space)的 OOF predictions / per-fold model 權重 / best params / target stats / metrics。row_level Tm R²=0.589 RMSE=6.07 °C Spearman=0.476;protein_level Tm R²=0.647 RMSE=6.07 °C Spearman=0.601。
- `src/result/predict_4pl_residual/{row_level,protein_level}/`:residual ablation(target − per-organism mean)。row_level Tm R²=0.701 RMSE=5.19 °C Spearman=0.568;protein_level Tm R²=0.784 RMSE=4.75 °C Spearman=0.710。
- `src/result/predict_4pl_residual_with_conditions/row_level/`:residual + 條件特徵 ablation。Tm R²=0.761 RMSE=4.63 °C Spearman=0.739。
- `doc/data_processing/predict_4pl.md`:predictor worklog,含 5 ablation 結果表與 3 個 result 目錄的指令對應。

### Changed

- `.gitattributes`:新增 `src/result/**/*.pt` 與 `src/result/**/*.parquet` 的 Git LFS 規則(model 權重與 OOF predictions);移除 prior commit 已不存在的 `src/data/proteinGroups_4pl_*.parquet` 規則。

## [0.1.0] - 2026-05-03

### Added

- `src/data/raw_proteinGroups_meta.parquet`:Meltome Atlas 訓練資料集,**312,078 列 × 37 欄**,per-replicate long form,涵蓋 13 物種(含 D. melanogaster、human body fluids)、58,528 unique Protein ID。Reporter intensity 已 per-curve normalize 為 `RI[i] / RI[first non-zero]`,sequence/Sequence length/Mol. weight [kDa]/Gene names 從 UniProt(active + UniParc inactive recovery)補齊。
- `src/data/proteinGroups_esmc600m.npy`:對 57,110 unique sequence 跑 ESM-C 600M 產出 mean-pooled 1,152-dim embedding,依 parquet row 順序展開為 `(312078, 1152)` float32 array,1.37 GB。**與 parquet row 直接索引對齊,不需 index 檔**。
- `src/scripts/build_raw_proteinGroups_meta.py`:從 60 個 MaxQuant `proteinGroups_*.xlsx` + supplementary metadata 建出 raw parquet 的腳本(含 metadata 嚴格匹配 / Reporter intensity 0-vs-1-indexed 自動對齊 / Reverse/CON/REV/Only-by-site 過濾 / RI > 5 non-zero QC)。
- `src/scripts/fill_uniprot.py`:UniProt 補欄(active + inactive recovery 同檔兩階段)。Phase 1 走 `/uniprotkb/accessions` 批次與 `/{acc}.json` isoform 單筆;Phase 2 對 inactive entry 用 `/search` 分類,MERGED 跟 mergeDemergeTo 重抓、DELETED 用 UniParc 歸檔序列恢復。兩 cache 支援斷點續跑。
- `src/scripts/build_esmc_embeddings.py`:ESM-C 600M embedding 建置腳本(GPU、前 2,048 殘基 truncate、checkpoint 續跑、依 parquet row 對齊輸出)。
- `doc/data_processing/raw_dataset_pipeline.md`:raw_proteinGroups_meta 建置 worklog。
- `doc/data_processing/embedding_esmc600m.md`:ESM-C 600M embedding worklog。
- `requirements.txt`:鎖定推論環境依賴(torch 2.7+cu128、esm 3.2.1 等)。
- `.gitattributes`:以 Git LFS 追蹤 `src/data/*.npy`。

[Unreleased]: http://100.124.213.119:6610/SeqTherm_TPP/~compare?from=v0.2.0&to=main
[0.2.0]: http://100.124.213.119:6610/SeqTherm_TPP/~tags/v0.2.0
[0.1.0]: http://100.124.213.119:6610/SeqTherm_TPP/~tags/v0.1.0
