# predict_4pl:ESM-C 600M → 4 個 4PL 參數的回歸預測器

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
