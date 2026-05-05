# ESMStabP baseline:在我們資料上重訓 SOTA 架構

本工作紀錄如何在 `raw_proteinGroups_meta.parquet`(SeqTherm_TPP 0.2.1 資料)上,以
ESMStabP(Ramos et al.,Iowa State University,**preprint / unpublished**)的架構
訓練一個 baseline,用來跟我們自家 `predict_4pl*` 系列做 apples-to-apples 比較。

ESMStabP 原始 repo:https://github.com/marcusramos2024/ESMStabP(尚未在期刊正式發表,
依該 repo `README.md` 自述為 SOTA;repo 內有 `ESMStabP.pdf` 為 manuscript draft)

## 架構對齊

依 `external/ESMStabP/ESMStabP/train.py`:

| 項目 | 值 |
|---|---|
| Backbone | `facebook/esm2_t33_650M_UR50D`,layer 33 mean-pool over residue tokens |
| Embedding 維度 | 1280 |
| Scalar feature(5 個) | `growth_temp`、`lysate`、`cell`、`thermophilic`、`nonThermophilic` |
| Total feature 維度 | 1285 |
| Regressor | `sklearn.ensemble.RandomForestRegressor`(default 參數) |
| Target | fit_Tm(°C) |

## 對 ESMStabP 原 setup 的兩個 deviation

| 項目 | ESMStabP 原 | 本 baseline |
|---|---|---|
| CV split | `KFold(shuffle=True, random_state=42)`(隨機) | `cv_fold` 欄(MMseqs group-aware,fold 之間 sequence identity ≤ 30%) |
| Target | DeepStabP / DeepTM / TemBERTure 的 `label_tm`(整數) | 我們的 `fit_Tm`(4PL fit,float,canonical 物理 Tm) |

deviation 動機:
1. **group-aware CV**:跟 `src/result/predict_4pl*/` 系列同一套 split,確保比較對等(cross-CV homology leakage 隔離)
2. **target = fit_Tm**:這是本專案訓練資料的 ground truth,不能換成他們的 label_tm

其他部分(feature 集合、模型、超參)完全照 ESMStabP train.py。

## thermophilic / nonThermophilic 閾值

依 ESMStabP 訓練資料 `external/ESMStabP/Dataset Assembly/Base Datasets/DeepStabP.csv`:
- `thermophilic=1` 的 row 全部 `growth_temp == 70`(僅該值)
- `nonThermophilic=1` 的 row `growth_temp` range 2–27
- 兩個都 0 的 row `growth_temp ∈ {31, 36, 60}`(mesophilic)

對齊閾值:
- `thermophilic = (ogt_C >= 70)`
- `nonThermophilic = (ogt_C <= 27)`

13 物種落點:

| 物種 | OGT (°C) | thermophilic | nonThermophilic |
|---|---:|:---:|:---:|
| Thermus thermophilus | 70 | 1 | 0 |
| Picrophilus torridus | 60 | 0 | 0 |
| Geobacillus stearothermophilus | 60 | 0 | 0 |
| Homo sapiens | 37 | 0 | 0 |
| Mus musculus | 37 | 0 | 0 |
| Escherichia coli | 37 | 0 | 0 |
| Bacillus subtilis | 30 | 0 | 0 |
| Saccharomyces cerevisiae | 30 | 0 | 0 |
| Danio rerio | 28 | 0 | 0 |
| Drosophila melanogaster | 25 | 0 | 1 |
| Arabidopsis thaliana | 22 | 0 | 1 |
| Caenorhabditis elegans | 20 | 0 | 1 |
| Oleispira antarctica | 4 | 0 | 1 |

## Pipeline

```bash
# 1. 對 raw_proteinGroups_meta.parquet 的 unique sequence 跑 ESM2 t33 650M layer-33 embedding
.venv/Scripts/python.exe src/scripts/build_esm2_t33_embeddings.py
# → src/data/proteinGroups_esm2_t33_650m.npy  shape (n_rows, 1280) float32

# 2. RF training:用 cv_fold 5-fold OOF 預測,寫入 src/result/esmstabp/row_level/
.venv/Scripts/python.exe src/scripts/run_esmstabp.py
```

## 輸出

`src/result/esmstabp/row_level/`:

| 檔 | 內容 |
|---|---|
| `oof_predictions.parquet` | 190,526 列(`fit_status='ok'`),Protein ID / organism / outer_fold / Tm_true / Tm_pred |
| `metrics.json` | overall + per-fold + per-organism R² / RMSE / MAE / Pearson / Spearman / Tm_hit_2C / Tm_hit_3C,含 config 紀錄 |
| `model_fold_{0..4}.joblib` | 5 個 RF 模型(joblib dump) |

schema 與 `src/result/predict_4pl*/row_level/` 對齊,下游分析(condition_effect、replicate_noise、之後的 baseline_comparison)讀法一致。

## 預期比較

訓練完成後可在 `src/analysis/baseline_comparison/`(待建)做 paired 對比:

- ESMStabP RF 1280-dim ESM2 + 5 scalar  vs 我們 ESM-C 600M 1152-dim + 30 condition one-hot
- 同一 cv_fold split、同一 target、同一評估指標
- 主要看 Tm RMSE / Spearman / hit_rate per organism + 整體
