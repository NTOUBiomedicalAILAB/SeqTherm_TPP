# cv5fold_split:MMseqs2 序列分群 + group-aware 5-fold CV

## 2026-05-03 加 mmseqs_cluster_id 與 cv_fold 兩欄

**輸入**
- `src/data/raw_proteinGroups_meta.parquet`(312,078 列 × 37 欄,57,110 unique sequence,13 organism)
- MMseqs2 binary(`C:\Program Files\MMseqs2\bin\mmseqs.exe`,Windows / Cygwin build)

**過程**

```bash
.venv/Scripts/python.exe src/scripts/build_mmseqs_cv5fold.py
```

腳本邏輯(`build_mmseqs_cv5fold.py` module docstring 有完整說明):
1. 抽 unique sequence(57,110 條),寫成 FASTA(header = Protein ID)
2. `mmseqs easy-cluster --min-seq-id 0.3 -c 0.8 --cov-mode 0 --cluster-mode 0 --threads 8`
3. 從 `cluster.tsv` 反查 sequence → cluster representative
4. Greedy LPT-like:cluster 由大到小依序試丟每個 fold,選使「全 fold 加總 row 偏離 + 0.5 × 全 fold 加總 organism 偏離」最小者
5. row 順序保持(esmc .npy row-aligned 不破壞),寫回 parquet

注意點:
- MMseqs2 (Cygwin build) `result2flat` 階段 seg fault 但 `cluster.tsv` 已產出,腳本以「TSV 是否存在」為成功判準
- TSV 行尾為 `\r\n` 且每欄後綴帶 `\r`;讀取必須 `open(newline='')` 關掉 universal newlines,否則 `\r` 會在 read 階段就被 Python 轉成 `\n` 導致欄位錯位

**輸出**
- `src/data/raw_proteinGroups_meta.parquet`(現 39 欄):新增 `mmseqs_cluster_id`(string,cluster representative Protein ID)、`cv_fold`(int8, 0–4)

**結果**
- 26,460 cluster(其中 2,899 singletons / 11%),最大 cluster 821 row、median 4 row
- 5-fold row 數:62,415 / 62,415 / 62,416 / 62,416 / 62,416(std/mean = 0.0000)
- 13 物種跨 fold row 數差異 ≤ 1
- 同 cluster 必同 fold(`max distinct folds within any cluster = 1`)

**注意事項**
- 同 cluster 內所有蛋白序列 identity ≥ 30%、雙向 coverage ≥ 80%;train / val / OOF 之間 sequence identity 上限 < 30%,`cv_fold` 可直接作 group-aware 5-fold CV split,避免 homology data leakage
- LPT 權重 0.5 是經驗值(rows 偏離較重要避免某 fold 太瘦);若下游對 organism balance 更敏感可調高
