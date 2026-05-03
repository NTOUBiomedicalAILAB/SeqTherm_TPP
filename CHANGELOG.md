# Changelog

本專案所有重大變更皆會紀錄於此檔。

格式遵循 [Keep a Changelog](https://keepachangelog.com/zh-TW/1.1.0/),版本號採用 [Semantic Versioning](https://semver.org/lang/zh-TW/)。

## [Unreleased]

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

[Unreleased]: http://100.124.213.119:6610/SeqTherm_TPP/~compare?from=v0.1.0&to=main
[0.1.0]: http://100.124.213.119:6610/SeqTherm_TPP/~tags/v0.1.0
