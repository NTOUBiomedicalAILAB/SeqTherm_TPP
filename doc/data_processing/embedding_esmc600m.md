# proteinGroups_esmc600m:per-row ESM-C 600M sequence embedding

## 2026-05-05 hotfix:Channel direction unification + K562_EMBL_OS_TUM 移除 後重建

新 parquet 的所有 unique sequence 都已存在於舊 npy 中(K562_EMBL_OS_TUM 整檔丟、其餘 anti-canonical 檔做 RI 通道反轉,sequence 集合對應減少;反轉只動 RI 數值,不影響 sequence)。建立 sequence → embedding 對應表後直接 reindex,新 npy = `(277940, 1152)` float32 = 1.22 GB。spot-check 5 row 對應正確。耗時 < 1 min(IO 為主),GPU 不需重跑。

| 項目 | hotfix 前 (0.2.0) | hotfix 後 (0.2.1) |
|---|---:|---:|
| 總列數 | 312,078 | 277,940 |
| unique sequence | 57,110 | 55,421 |
| 截斷 (len > 2048) | 1,030 (1.8%) | 972 (1.8%) |
| .npy 大小 | 1.37 GB | 1.22 GB |

舊 embedding 已備份於 `src/data/.proteinGroups_esmc600m.backup_pre_drop_K562_EMBL.npy`(1.37 GB,隱藏)。

## 2026-05-03 從 unique sequence 建 row-aligned (N, 1152) float32 array

**輸入**
- `src/data/raw_proteinGroups_meta.parquet`(312,078 列,sequence 欄已補完無 null)
- `esm-sdk` ESMC 600M model(`from esm.models.esmc import ESMC; ESMC.from_pretrained('esmc_600m')`)
- GPU:NVIDIA RTX 5070 Ti(CUDA 12.8 / torch 2.7.1+cu128 via `.venv`)

**過程**

```bash
.venv/Scripts/python.exe src/scripts/build_esmc_embeddings.py
```

腳本邏輯(`build_esmc_embeddings.py` module docstring 有完整說明):
1. 從 parquet 抽 unique sequence(57,110 個),前 2,048 殘基 truncate(9.8%/5,597 個被截)
2. 對每條跑 ESMC 600M forward,取 residue tokens(去頭 BOS、去尾 EOS)的 mean-pool → 1,152-dim float32
3. 每 1,000 條寫一次 checkpoint(`.proteinGroups_esmc600m.checkpoint.npy` + `.checkpoint_seqs.json`),斷點續跑時 prefix-match 不重做
4. 對 parquet row 順序展開:`per_row_emb = unique_emb[df['sequence'].map(seq_to_idx).to_numpy()]`,寫到 `proteinGroups_esmc600m.npy`,checkpoint 自動清掉

**輸出**
- `src/data/proteinGroups_esmc600m.npy` — shape `(312078, 1152)` float32,1.37 GB
- 與 `raw_proteinGroups_meta.parquet` row 順序對齊,**不附 index parquet**(同 row 直接索引即可)

**結果**
- 編碼時間 33.5 min(28.4 seq/s),0 zero row,0 NaN/inf,L2 norm 範圍 0.647–1.902(median 0.957)
- 1,030 unique sequence 長度 > 2048(1.8%)做 N-terminus truncate;舊 doc 寫的 5,597 / 9.8% 為錯誤統計,以本數為準
- 同 Protein ID 多 row 的 embedding L2 diff = 0(同 sequence → 同 vector,正確)
- 不同 Protein ID 之間 L2 distance 觀測值 0.32–1.04(分離度合理)

**注意事項**
- 序列長度 > 2048 用 N-terminus truncate;若下游模型對長序列敏感,考慮改 sliding window 或中段 truncate(本檔不處理)
- ESMC 600M `out.embeddings` shape 是 `(1, L+2, 1152)`,index 0 是 BOS、index -1 是 EOS,pooling 必須切掉這兩個位置(`[0, 1:-1]`)
- 552 個 sequence 為 null 的 row 已在 raw_proteinGroups_meta 階段就丟棄,本步驟不再處理;array 與 parquet 列數須完全一致
