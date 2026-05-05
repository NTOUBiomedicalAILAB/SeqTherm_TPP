# raw_proteinGroups_meta:Meltome Atlas 訓練資料

## 2026-05-05 hotfix:統一 RI channel 方向 + 移除 K562_EMBL_OS_TUM

**原因**

Canonical TPP 定義:Meltome Atlas paper(Jarzab et al. 2020, *Nature Methods*)Methods §"Inference of protein melting points" 規定除以最低 T 通道(該通道 → 1.0),Bioconductor TPP package `fctSigmoidTR.R` 的 sigmoid 公式 `(1-Pl)/(1+exp(-(a/x-b))) + Pl` 從 1.0 降到 Pl(下降型 melting curve)。實際資料兩個方向性問題:

1. **K562_EMBL_OS_TUM 內部 lab 矛盾**:該檔 EMBL + OS lab(共 21,761 列、ok 18,648 列)RI 為下降型(78.4% RI9 < RI0)、TUM lab(12,377 列)為上升型(97.4%),per-lab 同蛋白 fit_Tm vs 其他 HS 檔 Spearman ρ:EMBL=−0.72、OS=−0.71、TUM=+0.60。3 lab 在同一檔內方向不一致,**無法以 per-file unification 處理**,整體移除。
2. **其餘 59 檔的 channel order 與 canonical 反向**:89 個 (file, suffix) pair 中 4 個 canonical(4 個 body fluids 檔)、85 個 anti-canonical(raw RI 隨 channel index 上升,即 RI 0..9 對應的 TMT 標籤順序與假設的 TMT126→131L 相反 — 幾乎全部 cell-line 與非 HS 物種檔)。修復:反轉 anti-canonical 檔的 channel 順序使其對齊 canonical。實證:反轉後 cross-file fit_Tm 全正相關(+0.18 ~ +0.77,反轉前 −0.27 ~ +0.70)、fit_plateau median 從 ~9 → 0.09(對齊 canonical TPP fold-change 預期)、ok 比例 52% → 68.6%。

**動作**

```bash
rm src/data/.Meltome_atlas/proteinGroups_K562_cells_EMBL_OS_TUM.xlsx
# build_raw_proteinGroups_meta.py 加 detect_channel_direction():每 (file, suffix)
# 計算 median(RI[9] / RI[0]) > 1.0 即 anti-canonical,該 block 的 RI 通道反序寫入 parquet
# K562_EMBL_OS_TUM hardcoded fallback pattern 註解保留為 dead code
# 全 pipeline 重跑(build 含反轉 → fill_uniprot → drop_null_seq → normalize → cv5fold → fit_4pl)
# ESM-C embedding npy 由舊 npy 的 sequence → embedding 對應表 reindex,免重跑 GPU
```

reversal 結果寫到 `src/data/.ri_direction_audit.json`(每 (file, suffix) 紀錄 direction、median ratio、n_rows)。

**diff(vs 0.2.0 pre-hotfix)**

| 項目 | hotfix 前 (0.2.0) | hotfix 後 (0.2.1) |
|---|---:|---:|
| xlsx 個數 | 60 | 59 |
| 總列數 | 312,078 | **277,940** |
| unique Protein ID | 58,528 | **56,643** |
| unique sequence | 57,110 | **55,421** |
| `fit_status='ok'` 列 | 162,268(52.0%)| **190,526(68.6%)** |
| 5-fold ok % 範圍 | 48–55% | **63–71%** |
| fit_Tm median | 49 °C | **50.2 °C** |
| fit_plateau median | ~9(anti-canonical artifact)| **0.09(canonical TPP)** |
| Cross-file Tm ρ 範圍(HS 26 檔) | −0.27 ~ +0.70(混合)| **+0.18 ~ +0.77(全正)** |
| Body fluids vs 其他 HS ρ | −0.08 ~ −0.26 | **+0.18 ~ +0.44** |

**未反轉的 4 個檔(原始即 canonical,與 paper 對齊)**

- `proteinGroups_human_body_fluids_blood_plasma_P014819.xlsx`(median ratio 0.556)
- `proteinGroups_human_body_fluids_breast_milk_P014818.xlsx`(0.707)
- `proteinGroups_human_body_fluids_seminal_plasma_P014428.xlsx`(0.814)
- `proteinGroups_human_body_fluids_saliva_P014425.xlsx`(0.950)

**輸出 backup**(追溯異常)
- `src/data/raw_proteinGroups_meta.backup_pre_drop_K562_EMBL.parquet`(194 MB,含 K562_EMBL_OS_TUM 與 anti-canonical 的舊 parquet)
- `src/data/.proteinGroups_esmc600m.backup_pre_drop_K562_EMBL.npy`(1.37 GB,舊 embedding)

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
