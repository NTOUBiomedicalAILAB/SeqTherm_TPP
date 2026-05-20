# Changelog

本專案所有重大變更皆會紀錄於此檔。

格式遵循 [Keep a Changelog](https://keepachangelog.com/zh-TW/1.1.0/),版本號採用 [Semantic Versioning](https://semver.org/lang/zh-TW/)。

## [Unreleased]

### Added

- `src/data/.afdb_cif/`:50,251 個 AlphaFold v6 monomer structure(`.cif.gz`),涵蓋 dataset 中 56,670 個 UniProt accession 的 88.8%。Per-organism 覆蓋率:Geobacillus stearothermophilus 0.1%、Danio rerio 55.9%、其餘 11 物種 95.0–99.9%。透過 Git LFS 入庫(總計 4.8 GB),`.gitattributes` 加 `src/data/.afdb_cif/*.cif.gz filter=lfs diff=lfs merge=lfs -text` 規則。
- `doc/exploration/`(11 個 markdown 檔):v1.0.0 release 後在 `dev/SSW020` 上的探索性實驗紀錄。`00_summary.md` 列共用 hyperparams、各章索引與 9 點最終結論;01–10 各檔分別涵蓋 cross-species LOO、triplet median-Tm classification、per-target within-organism R²、loss design ablation、scalar feature additions、predicted curve visualization、AFDB 14 維結構特徵 ablation、single vs multi-task heads、curve→IDP stacked classifier、ESM-C→IDP direct classifier。01–06 段對應實驗腳本與 OOF 已收尾刪除;07–10 段結果(`src/result/eval_*/`)留存於本地,腳本未入庫。

## [1.0.0] - 2026-05-07

### Added

- `src/data/raw_proteinGroups_meta.parquet` 新增 `tpp_plateau / tpp_a / tpp_b / tpp_Tm / tpp_R2 / tpp_status` 六欄,schema 45 → 51 欄。每 row 用 Savitski 2014 / Bioconductor TPP package 的 3-param sigmoid `f(T_K) = (1 - plateau) / (1 + exp(-(a/T_K - b))) + plateau` 擬合(內部 Kelvin),`tpp_Tm = a/b - 273.15`。**181,090 列(65.15%)`tpp_status='ok'`**。tpp_Tm median 49.69 °C、tpp_R2 median 0.965。
- `src/scripts/fit_tpp.py`:per-row TPP 3-param sigmoid 擬合腳本(joblib 平行,277,940 列 ~8 min);QC 對齊 `fit_4pl.py`(R² ≥ 0.8、plateau ∈ [-0.3, 1.3]、b 不撞界、Tm 在 [TMT126 − 5, TMT131L + 5])。
- `src/analysis/published_Tm_comparison/`:配對 Meltome Atlas Supplementary Table S2 published Tm 與我方 fit_Tm / tpp_Tm / 各 4PL+TPP predictor variant 的 row-level 對比。Dataset 對齊靠 PRIDE project_id(76 / 77 ma_id 對到 parquet,`ma_0006` 因 paper typo 不納);Protein ID 取 UniProt accession。`compute.py` 含 `TargetPath` registry 同時跑 4PL/TPP 兩套。配對 row 數 4PL=116,670 / TPP=116,157;cross_set_shared(4pl_ok ∩ tpp_ok ∩ pub)=105,359。直接 fit 對 published 的 RMSE:`fit_Tm` 3.55 °C(Pearson 0.877)、`tpp_Tm` **2.49 °C**(Pearson **0.917**),tpp 在每個 per-organism 子集都優於 4PL。輸出:`paired_per_row_{4pl,tpp}.parquet`、`metrics.json`(nested:`config / sets.<name> / per_organism.<name> / cross_set_shared`)、`published_Tm_comparison.md`,並保留正式跑全量前的隨機 3,000 row 試算 audit trail(`test_3param_fit.{py,parquet,json}`)。
- `src/analysis/condition_effect_4pl/`(原 `condition_effect/`,於本 commit 改名):paired 對照 `predict_4pl_residual` 與 `predict_4pl_residual_with_conditions` 兩 OOF。190,526 列 row-by-row 配對(`Tm_true` / `outer_fold` 完全一致),per-protein(≥ 2 row,38,448 蛋白)算 pred_std / residual_std / rmse 前後 + Δ;13 物種 Tm Spearman_protein Δ 全為正(範圍 +0.005 ~ +0.205,Mus musculus / Homo sapiens / E. coli 幅度最大)。輸出:`per_protein_paired.csv`、`per_organism_paired.csv`、`per_organism_protein_spearman_Tm.csv`、`summary.json`、`condition_effect_4pl.md`。`compute.py` 含 row 對齊驗證 + 4 target × 全集 / per-protein / per-organism 三層指標。
- `src/analysis/replicate_noise_4pl/`(原 `replicate_noise/`,於本 commit 改名)加 OOF residual spread 分析:讀 `predict_4pl_residual_with_conditions/row_level/oof_predictions.parquet`,以同樣 raw / technical_collapsed 兩條 collapse rule 對 4 個 fit param 殘差(`fit_param − pred`)算 per-protein std,輸出 `tm_residual_std_per_{organism,protein}_{raw,technical}.csv`(4 個新檔),`summary.json` 加 `residual_*` 兩段,`replicate_noise_4pl.md` 加殘差段。技術 collapsed 全集 fit Tm_std median 1.33 → residual median 1.25 °C(Δ −0.08);Homo sapiens Δ tech median −0.67(條件特徵對該物種多 source_file 的 cross-condition spread 解釋最強)。
- `src/result/predict_tpp/{row_level,protein_level}/`:plain TPP 三參數 ablation 5-fold OOF。row Tm hit_2C 0.333、protein Tm hit_2C 0.274。
- `src/result/predict_tpp_residual/{row_level,protein_level}/`:per-organism residual ablation 5-fold OOF。row Tm hit_2C 0.395、protein Tm hit_2C 0.372。
- `src/result/predict_tpp_residual_with_conditions/row_level/`:residual + condition one-hot ablation 5-fold OOF。Tm hit_2C 0.435,plateau R² 0.371(該 target set 殘差扣物種後 within-organism R² 0.317)、a R² 0.134、b R² 0.122。
- `src/analysis/condition_effect_tpp/`:對應 `condition_effect_4pl` 的 TPP target set 版本。n_paired=181,090、n_proteins(≥ 2 row)=37,102。Tm RMSE 4.36 → 3.96(Δ −0.39);Tm Spearman_protein 0.671 → 0.737(Δ +0.067);13 物種中 12 個 Δρ 為正(Oleispira antarctica 微 −0.009);Bacillus subtilis Δρ +0.245、Homo sapiens +0.226、E. coli +0.219 為三大改善。
- `src/analysis/replicate_noise_tpp/`:對應 `replicate_noise_4pl` 的 TPP target set 版本。technical_collapsed Tm_std median:fit 0.979 °C、residual 0.948 °C(Δ −0.031);較 4PL 對應數字(1.327 / 1.246 °C)低約 26%。Homo sapiens Δ tech median −0.693。

### Changed

- `src/scripts/train_4pl_predictor.py` → **`src/scripts/train_curve_predictor.py`**(`git mv`,75 % similarity)。引入 `TargetSet` dataclass + `TARGET_SETS` registry,經 `--target-set {4pl,tpp}` 切換 target column / QC column / log-transform 對象 / Huber-vs-MSE / Tm 是直接 column 還是從 a/b 推。預設 `--target-set 4pl` 行為與舊版完全一致(190,526 row、4 個 target、Huber on Tm)。`--target-set tpp` 篩 `tpp_status=='ok'` 的 181,090 row,3 個 target(plateau / a / b),loss 全 MSE,Tm 從 `a/b − 273.15` 推導後存為 OOF 的 `Tm_true` / `Tm_pred` 欄,下游分析讀法統一。Output dir 預設 `src/result/predict_<target_set>/`,可被 `--out-base` 覆寫。Smoke-tested 兩條路徑各 1 trial / 2 epochs / fold 0,schema 對齊。
- `src/analysis/condition_effect/` → `src/analysis/condition_effect_4pl/`(`git mv` folder + `condition_effect.md` → `condition_effect_4pl.md`,內容除 docstring 路徑無更動)。同模式對 `replicate_noise/` → `replicate_noise_4pl/`。
- `src/analysis/published_Tm_comparison/compute.py`:重構為 `TargetPath` registry 驅動的雙 set 流程,`metrics.json` 由 flat key 改為 nested(`config / sets.<name> / per_organism.<name> / cross_set_shared`);`paired_per_row.parquet` 拆成 `paired_per_row_4pl.parquet` + `paired_per_row_tpp.parquet`(原檔保留)。

## [0.2.1] - 2026-05-05

Hotfix:Meltome Atlas 資料的兩個方向性問題(K562_EMBL_OS_TUM 內部 lab 矛盾 + 大多數檔 RI channel order 與 canonical 反向)於同一輪 pipeline rerun 中合併處理。Canonical 定義:Meltome Atlas paper(Jarzab et al. 2020, *Nature Methods*)Methods §"Inference of protein melting points" 規定除以最低 T 通道(該通道 → 1.0),Bioconductor TPP package `fctSigmoidTR.R` 的 sigmoid 公式 `(1-Pl)/(1+exp(-(a/x-b))) + Pl` 從 1.0 降到 Pl(下降型)。

### Fixed

- **K562_EMBL_OS_TUM 內部 lab 方向矛盾**:該檔 EMBL + OS lab(共 21,761 列、ok 18,648 列)RI 為下降型(78.4% RI9 < RI0)、TUM lab(12,377 列)為上升型(97.4%),per-lab 同蛋白 fit_Tm vs 其他 HS 檔 Spearman ρ:EMBL=−0.72、OS=−0.71、TUM=+0.60。**3 lab 在同一檔內方向不一致,無法以 per-file unification 處理**,整體移除。
- **Channel direction unification**(其餘 59 檔):89 個 (file, suffix) pair 中 4 個 canonical(4 個 body fluids 檔)、85 個 anti-canonical(raw RI 隨 channel index 上升,即 RI 0..9 對應的 TMT 標籤順序與假設的 TMT126→131L 相反 — 幾乎全部 cell-line 與非 HS 物種檔)。`build_raw_proteinGroups_meta.py` 加 per (file, suffix) direction detection,anti-canonical block 將 10 個 RI 通道反序寫入 parquet,使 RI[0] 統一對應 TMT126 = 最低 T。修復後 26 個 HS 檔 cross-file 同蛋白 fit_Tm Spearman ρ 全為正(範圍 +0.18 ~ +0.77,修復前 −0.27 ~ +0.70 混合)、body fluids 4 檔對 cell-line 由 ρ −0.08 ~ −0.26 轉為 +0.18 ~ +0.44。

### Removed

- `src/data/.Meltome_atlas/proteinGroups_K562_cells_EMBL_OS_TUM.xlsx`(18.1 MB):整檔移除。

### Changed

- `src/scripts/build_raw_proteinGroups_meta.py`:加 `detect_channel_direction()` 與 `report_ri_direction()`,在 `process_file` 處理每筆 (file, suffix) 後反轉 anti-canonical block 並寫入 `.ri_direction_audit.json`。`group_fallback_pattern` 中 K562_EMBL_OS_TUM 的三段 hardcode 註解保留為 dead code,標註移除原因。
- `src/data/raw_proteinGroups_meta.parquet`:全 pipeline 重跑(build 含反轉 → fill_uniprot → drop_null_seq → normalize → cv5fold → fit_4pl)。312,078 → **277,940** 列(K562_EMBL_OS_TUM 34,138 列 + sequence 仍 null 540 列);unique Protein ID 58,528 → **56,643**;unique sequence 57,110 → **55,421**;`fit_status='ok'` 162,268(52%)→ **190,526(68.6%)**;5-fold ok %:48–55% → **63–71%**。fit_plateau median 由舊版的 ~9(anti-canonical fit artifact)→ **0.09**(canonical TPP fold-change 預期 ~0.1);fit_Tm median 49 → **50.2 °C**(物理 Tm 分布)。
- `src/data/raw_proteinGroups_meta.parquet` 的 `cv_fold` 重算:cluster 26,460 → 26,099,5-fold row 數 62,415–62,416 → 55,588(全相等)。
- `src/data/proteinGroups_esmc600m.npy`:`(312078, 1152)` → `(277940, 1152)` float32,1.37 GB → 1.22 GB。用舊 npy 的 sequence → embedding 對應表 reindex,跳過 GPU 重跑(新 parquet 的所有 unique sequence 都在舊 npy 內;spot-check 5 row 對應正確)。
- `src/result/predict_4pl/{row_level,protein_level}/`:重訓。Tm row R²=0.563 RMSE=6.08 °C(舊 0.589 / 6.07);protein R²=0.621 RMSE=5.94 °C(舊 0.647 / 6.07)。
- `src/result/predict_4pl_residual/{row_level,protein_level}/`:重訓。Tm row R²=0.649 RMSE=5.45 °C(舊 0.701 / 5.19);protein R²=0.715 RMSE=5.15 °C(舊 0.784 / 4.75)。
- `src/result/predict_4pl_residual_with_conditions/row_level/`:重訓。Tm R²=0.692 RMSE=5.10 °C(舊 0.761 / 4.63)。Tm hit_2C 0.397 → 0.399、hit_3C 0.550 → 0.549。0.2.0 的 95% label 為 anti-canonical artifact,雖非物理量但內部一致,模型可學到較高 R²;canonical 後 label 為物理 Tm,跨 cell type / lysate 條件存在真實生物變異,擬合難度增加 — 直接證據:cross-file 同蛋白 fit_Tm 在新版本全正(+0.18 ~ +0.77),舊版本混合(−0.27 ~ +0.70)。
- `src/analysis/replicate_noise/`:重算 inter-replicate spread。≥2 row 蛋白 raw 32,633 → **38,448**;technical 28,395 → **35,621**;技術 collapsed Tm_std median 1.36 → **1.33 °C**;殘差 median 1.31 → **1.25 °C**。
- `src/analysis/condition_effect/`:重算 +conditions 前後對照。`n_paired_rows` 162,268 → **190,526**;Tm Spearman_protein Δ +0.088 → **+0.054**;Homo sapiens Spearman_protein Δ +0.359 → **+0.180**(0.2.0 的 +0.359 大量來自 anti-correlated K562_EMBL_OS_TUM label,該檔移除 + 全資料 canonical 化後 Δ 收斂);13 物種 Δρ 全為正(+0.005 ~ +0.205)。

### Added

- `src/data/.ri_direction_audit.json`:per (file, suffix) channel direction detection 結果(direction、median(RI[9]/RI[0])、n_rows_for_decision、n_rows_kept)。
- 本機快照(不入庫,gitignored):`src/data/raw_proteinGroups_meta.backup_pre_drop_K562_EMBL.parquet`(194 MB)、`src/data/.proteinGroups_esmc600m.backup_pre_drop_K562_EMBL.npy`(1.37 GB)— 移除前的 parquet 與 embedding 快照,作本機追溯用。
- 文件加 2026-05-05 hotfix 段:`raw_dataset_pipeline.md` / `cv5fold_split.md` / `fit_4pl.md` / `embedding_esmc600m.md` / `predict_4pl.md`,記錄變更原因與新舊數字對照。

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

[Unreleased]: http://100.124.213.119:6610/SeqTherm_TPP/~compare?from=v1.0.0&to=main
[1.0.0]: http://100.124.213.119:6610/SeqTherm_TPP/~tags/v1.0.0
[0.2.1]: http://100.124.213.119:6610/SeqTherm_TPP/~tags/v0.2.1
[0.2.0]: http://100.124.213.119:6610/SeqTherm_TPP/~tags/v0.2.0
[0.1.0]: http://100.124.213.119:6610/SeqTherm_TPP/~tags/v0.1.0
