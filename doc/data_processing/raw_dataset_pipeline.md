# raw_proteinGroups_meta:Meltome Atlas 訓練資料

## 2026-05-03 從 xlsx 建出 row-aligned per-curve normalized parquet

**輸入**
- `src/data/.Meltome_atlas/proteinGroups_*.xlsx`(60 個 MaxQuant 輸出,13 物種)
- `src/data/.Meltome_atlas/41592_2020_801_MOESM3_ESM.xlsx`(Jarzab 2020 supplementary,128 列 metadata × 3 sheets)
- UniProt REST API(`/uniprotkb/accessions`、`/{acc}.json`、`/search`、`/uniparc/{UPI}.json`)

**過程**

```bash
# 1. xlsx → per-replicate long-form parquet(QC + metadata join + Reporter intensity 對齊)
.venv/Scripts/python.exe src/scripts/build_raw_proteinGroups_meta.py

# 2. UniProt 補 sequence/length/mass/gene(phase 1 active + phase 2 inactive recovery 同檔)
python src/scripts/fill_uniprot.py

# 3. 丟 552 列 sequence 仍為 null 的 row(備份後就地改寫)
python -c "import shutil, pandas as pd
p = 'src/data/raw_proteinGroups_meta.parquet'
shutil.copy(p, 'src/data/raw_proteinGroups_meta.backup_pre_drop_null_seq.parquet')
df = pd.read_parquet(p)
df[df['sequence'].notna()].reset_index(drop=True).to_parquet(p, index=False)"

# 4. Per-curve normalization:rel[i] = RI[i] / RI[first non-zero channel]
python -c "import numpy as np, pandas as pd
p = 'src/data/raw_proteinGroups_meta.parquet'
df = pd.read_parquet(p)
RI = [f'Reporter intensity {i}' for i in range(10)]
m = df[RI].to_numpy(dtype=float)
df[RI] = m / m[np.arange(len(m)), (m > 0).argmax(axis=1)][:, None]
df.to_parquet(p, index=False)"
```

關鍵實作細節在 `build_raw_proteinGroups_meta.py` 與 `fill_uniprot.py` 的 module docstring;這裡只列重現步驟。

**輸出**
- `src/data/raw_proteinGroups_meta.parquet` — 312,078 列 × 37 欄,~190 MB
- `src/data/.uniprot_cache.json` / `.uniprot_inactive_cache.json` — 斷點續跑用
- `src/data/raw_proteinGroups_meta.backup_pre_drop_null_seq.parquet` — drop 前快照

**結果**
- 13 物種、58,528 unique Protein ID
- sequence 填補:phase 1 後 312,630 → 19,640 null → phase 2(inactive recovery)→ 552 null → drop 後 0
- per-curve normalization 後 312,078/312,078 列「第一個非 0 通道 == 1.0」
- 仍標 `replicate=null` 的 52,651 列(D.rerio、S.cerevisiae、K562_EMBL_OS_TUM 共 12 個 (file, suffix) 對 metadata 無法高信心對應,只填非 replicate 欄)

**注意事項**
- 1-indexed Reporter intensity 檔(D.rerio、S.cerevisiae、K562_EMBL_OS_TUM)已在 build 階段對齊到輸出 0..9,下游不需再判斷
- 5,182 個 inactive accession 主因:G. stearothermophilus 整套舊 proteome 被 UniProt 標 "Redundant proteome" 下架;D. rerio 大量 ENSEMBL/EMBL 上游條目被刪
- `condition='native'` 是 Meltome 訓練集的固定值,若未來加入 perturbation dataset 要在這層調整
