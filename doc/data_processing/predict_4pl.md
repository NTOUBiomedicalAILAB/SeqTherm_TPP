# predict_4pl:ESM-C 600M → 4 個 4PL 參數的回歸預測器

## 2026-05-05 hotfix:Channel direction unification + K562_EMBL_OS_TUM 移除 後 3 config 全重訓

從 canonical 資料(277,940 列、`fit_status='ok'` 190,526 列)+ row-aligned npy `(277940, 1152)` 重訓。腳本邏輯、Optuna 搜尋空間、模型結構、loss 都不變。

5 個 config 的 OOF Tm 指標:

| config | n | Tm R² | Tm RMSE °C | Tm Spearman | Tm hit_2C | Tm hit_3C |
|---|---:|---:|---:|---:|---:|---:|
| row_level non-residual | 190,526 | 0.563 | 6.08 | 0.511 | 32.7% | 46.3% |
| protein_level non-residual | 46,601 | 0.621 | 5.94 | 0.552 | 33.2% | 46.8% |
| row_level residual | 190,526 | 0.649 | 5.45 | 0.623 | 35.7% | 50.0% |
| protein_level residual | 46,601 | 0.715 | 5.15 | 0.689 | 36.9% | 51.8% |
| row_level residual + conditions | 190,526 | 0.692 | 5.10 | 0.713 | 39.9% | 54.9% |

**vs 0.2.0(hotfix 前)**:5 個 config 的 R² 全部下降、RMSE 全部上升。例如 row residual+cond:R² 0.761 → 0.692、RMSE 4.63 → 5.10、Spearman 0.739 → 0.713、hit_2C 39.7% → 39.9%、hit_3C 55.0% → 54.9%。

**為何指標較舊版本低是預期的:**

- 0.2.0 的 fit_Tm 95% 來自 anti-canonical 檔,擬合得出的是上升 sigmoid 的 inflection,與物理 Tm 反相關;雖非物理量但內部一致,模型可學到高 R²。
- 0.2.1 的 fit_Tm 為 canonical 物理 Tm,**所有檔對齊到同一物理量**。模型預測物理 Tm,難度高於 anti-canonical artifact(物理 Tm 在不同 cell type / lysate / 條件之間有真實生物變異)。
- 直接證據:cross-file 同蛋白 fit_Tm Spearman ρ 在 0.2.1 是全正(+0.18 ~ +0.77),0.2.0 是混合(−0.27 ~ +0.70)。0.2.0 的高 R² 來自 cross-file 不一致 label 的 artifact;hit_2C / hit_3C(物理單位 °C 內的命中率)只小幅變動,顯示模型在「±2-3°C 鄰域」表現差異不大。

per-organism Tm R²(with_cond row,sorted by R²):

| organism | n | Tm R² | Tm Spearman | hit_2C |
|---|---:|---:|---:|---:|
| Danio rerio | 12,443 | −0.008 | 0.143 | 48.6% |
| Geobacillus stearothermophilus | 1,994 | 0.016 | 0.231 | 44.0% |
| Caenorhabditis elegans | 11,539 | 0.068 | 0.324 | 29.2% |
| Oleispira antarctica | 5,359 | 0.074 | 0.263 | 35.3% |
| Picrophilus torridus | 3,094 | 0.092 | 0.324 | 41.2% |
| Thermus thermophilus | 4,833 | 0.097 | 0.324 | 25.2% |
| Bacillus subtilis | 4,333 | 0.104 | 0.348 | 29.5% |
| Escherichia coli | 9,649 | 0.158 | 0.393 | 30.6% |
| Arabidopsis thaliana | 9,535 | 0.164 | 0.416 | 31.9% |
| Saccharomyces cerevisiae | 6,363 | 0.173 | 0.380 | 33.2% |
| Drosophila melanogaster | 6,123 | 0.179 | 0.445 | 28.1% |
| Mus musculus | 19,026 | 0.188 | 0.477 | 38.3% |
| Homo sapiens | 96,235 | 0.230 | 0.524 | 44.6% |

`condition_effect` 分析:全集 Tm Spearman_protein Δ +0.054;Homo sapiens Spearman_protein Δ +0.180(0.2.0 受 anti-canonical label artifact 影響測得 +0.359,canonical 後收斂至 +0.180);13 物種 Δρ 全為正(+0.005 ~ +0.205)。

## 2026-05-04 5-fold + Optuna,3 個 ablation config

**輸入**
- `src/data/raw_proteinGroups_meta.parquet`(312,078 列 × 45 欄,`fit_status='ok'` 162,268 列)
- `src/data/proteinGroups_esmc600m.npy`((312,078, 1152) float32 row-aligned ESM-C embedding)
- group-aware 5-fold split(`cv_fold` 欄,fold 之間 sequence identity ≤ 30%)

**過程**

```bash
# baseline: ESM-C only,raw target z-space
.venv/Scripts/python.exe src/scripts/train_4pl_predictor.py

# residual: target − per-organism mean(從 train 算)
.venv/Scripts/python.exe src/scripts/train_4pl_predictor.py \
    --residual --out-base src/result/predict_4pl_residual

# residual + conditions: 串 strain_tissue/cells_or_lysate/lysis_conditions one-hot 進 input
.venv/Scripts/python.exe src/scripts/train_4pl_predictor.py \
    --residual --use-conditions --levels row_level \
    --out-base src/result/predict_4pl_residual_with_conditions
```

模型:**1152(or 1152+30 one-hot)→ shared trunk(1–3 層,Optuna 搜)→ 4 個 per-param head**(MLP 1152→64→1)。
Loss:Huber(δ=1.0) 對 `fit_Tm`,MSE 對其他三個 param,z-space 等權加總。target transform:`baseline`/`Tm` 直接 z-score,`plateau`/`slope` log 後 z-score(殘差模式則先扣 organism mean)。

每 outer fold:
- inner_val = (outer + 1) % 5,留給 Optuna 與 final retrain 的 early stopping
- Optuna 50 trial / fold,TPE sampler + MedianPruner,搜 n_layers ∈ [1,3]、hidden_dim ∈ [128, 1024] log、dropout ∈ [0, 0.5]、lr ∈ [1e-5, 1e-2] log、weight_decay ∈ [1e-6, 1e-2] log、batch_size ∈ {512, 1024, 2048, 4096, 8192}
- best_params 重訓 on `cv_fold ∉ {outer, inner_val}`(3 fold),early stopping val = inner_val,outer test 只用於最終 OOF 預測
- max_epochs=100,patience=10

GPU 加速:全 fold 張量一次推到 GPU、直接 tensor 索引 batching(免 DataLoader CPU↔GPU 來回),TF32 + cudnn benchmark。RTX 5070 Ti 上 250 trials / granularity 約 16 min。

**輸出**

```
src/result/
├── predict_4pl/
│   ├── row_level/         (n=162,268)
│   └── protein_level/     (n=42,437,Protein ID 取中位數 collapse)
├── predict_4pl_residual/
│   ├── row_level/
│   └── protein_level/
└── predict_4pl_residual_with_conditions/
    └── row_level/         (protein_level 不適用,collapse 後條件失意義)
```

每個 `<level>/` 含:`model_fold_{0..4}.pt`、`best_params_fold_{0..4}.json`、`target_stats_fold_{0..4}.json`、`oof_predictions.parquet`、`metrics.json`(per-target R²/RMSE/MAE/Spearman + per-organism Tm 細項)。

**結果**

5 個 config 的 OOF Tm 指標(hit_2C / hit_3C 的閾值對標 inter-replicate noise median 1.36 °C):

| config | Tm R² | Tm RMSE (°C) | Tm Spearman | Tm hit_2C | Tm hit_3C |
|---|--:|--:|--:|--:|--:|
| row_level non-residual | 0.589 | 6.07 | 0.476 | 29.3% | 42.5% |
| protein_level non-residual | 0.647 | 6.07 | 0.601 | 31.9% | 45.6% |
| row_level residual | 0.701 | 5.19 | 0.568 | 31.8% | 46.3% |
| protein_level residual | 0.784 | 4.75 | 0.710 | 37.3% | 52.6% |
| row_level residual + conditions | 0.761 | 4.63 | 0.739 | 39.7% | 55.0% |

baseline / plateau / slope 三個非 Tm target 的進步在 `metrics.json` 內(plateau R² 從 −0.16 → +0.12 是改善幅度最大的)。

**注意事項**
- `protein_level` 不能加 `--use-conditions`(同 protein 跨條件 collapse 後條件失去意義);腳本會 skip 並印警告
- residual mode 的 `target_stats_fold_*.json` 會帶 `organism_means` 欄位,反 transform 必須 per row 加回對應 organism 的 mean
