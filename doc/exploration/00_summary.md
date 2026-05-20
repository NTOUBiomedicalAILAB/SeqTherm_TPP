# Post-v1.0.0 探索紀錄總覽(2026-05-06 ~ 05-09)

v1.0.0 release(`predict_4pl*` + `predict_tpp*` 共 6 變體 + `published_Tm_comparison` 對 Meltome S2)之後執行的一系列探索性實驗,本資料夾按主題拆檔記錄已驗證的事實與當時判斷。版本對應 `v1.0.0` (`3e714df`)上的 `dev/SSW020`。

**01–06 段**(loss / feature / generalization 類)之腳本、OOF、分析資料夾於收尾時刪除,因不擬納入 v1.x 主線。
**07–10 段**(AFDB 起)結果留存於 `src/result/eval_*/`,腳本未入庫(tmp_ 與 `src/scripts/` 中 untracked)。

## 共用實驗設定

固定 hyperparams(從 `predict_4pl_residual_with_conditions/best_params_fold_*.json` 中位):

```
n_layers=1, hidden_dim=600, dropout=0.4, lr=8e-4, weight_decay=1e-4,
batch_size=1024, max_epochs=80, early_stop_patience=10, val=train 隨機 10%
```

除非另註,所有 ablation 都用這套 + non-residual + condition one-hot + row_level + ESM-C 600M 1152-dim embedding。Single-target ablation(08)是例外,沿用 Optuna 50-trial。

## 各實驗索引

| # | 主題 | 一句話結論 |
|---|---|---|
| 01 | [Cross-species generalization](01_cross_species_generalization.md) | 極端 OGT 物種(Thermus / Picrophilus / Geobacillus)cross-species LOO 顯著外推偏離(RMSE > 16°C) |
| 02 | [Triplet median-Tm classification](02_triplet_median_tm_classification.md) | Ranking 訊號絕大多數來自物種間 OGT 差異;同物種 triplet acc ≈ chance |
| 03 | [Per-target within-organism R²](03_per_target_within_organism_r2.md) | slope R²_within_org = −0.001;只 4PL Tm(0.184)與 TPP plateau(0.317)有實質 sequence-level 訊號 |
| 04 | [Loss design ablation](04_loss_design_ablation.md) | clip / uncertainty weighting 對 ranking 皆無影響;clip_p1 表面改善為 outlier 移除造成的計算偽影 |
| 05 | [Scalar feature additions](05_scalar_feature_additions.md) | length / MW / aa freq 與 ESM-C 訊息冗餘 |
| 06 | [Predicted curve visualization](06_predicted_curve_visualization.md) | 探索性視覺化,未產生新 metric |
| 07 | [AFDB structural features ablation](07_afdb_structural_features_ablation.md) | 14 維 pLDDT/SSE/geom 特徵未能改善 ESM-C 已捕捉的訊號 |
| 08 | [Single vs multi-task heads](08_single_vs_multitask_heads.md) | 7 個 param 拆開單跑未超越 multi-task,變動 ±0.01 R² |
| 09 | [Curve → IDP stacked classifier](09_curve_to_idp_stacked_classifier.md) | 4pl/curve MLP AUROC 0.865;raw tpp/plateau 直接作為分數 MCC 反而最高 |
| 10 | [ESM-C → IDP direct classifier](10_esmc_to_idp_direct_classifier.md) | AUROC 0.996 / MCC 0.92,顯著優於經 curve 中介的 stacked classifier |

## 最終結論

下列方向已用實驗排除,不進 v1.x 主線:

1. **species-specific training**:與混訓 baseline 表現相當,無額外價值
2. **cross-species LOO**:極端 OGT 物種無法外推(訓練集未涵蓋 60–70°C OGT 區間),需更多 thermophile 資料方能改善
3. **triplet ranking**:測試出來的 ranking 訊號絕大多數來自物種間 OGT 差異,不是 sequence-level Tm 預測
4. **loss tweaks(plateau clip / uncertainty weighting)**:對 plateau / slope / baseline prediction 無影響;clip_p1 表面改善 R² 為 outlier 移除造成的計算偽影
5. **簡單 scalar features(length / MW / aa freq)**:與 ESM-C 訊息冗餘
6. **per-target prediction quality**:除 4PL Tm(R²_within_org 0.184)與 TPP plateau(0.317)外,其餘 target 的模型輸出基本上等同於物種平均
7. **AFDB 14 維結構特徵**:未能改善 ESM-C 已捕捉的訊號(ΔR² ≤ +0.005、ΔAUROC ≤ +0.002);若要顯著提升,可能需要 per-residue / DSSP+SASA / contact map 等更重的結構表徵
8. **single-target 拆分**:未超越 multi-task,multi-task 亦未拖累任一 head;tpp/a、b 共享 trunk 略有助益
9. **curve params 作為 IDP 中介**:stacked MLP AUROC 0.865 / MCC 0.25,顯著低於 ESM-C 直接預測(AUROC 0.996 / MCC 0.92);curve 不適合作為 IDP 中介,raw tpp/plateau 已是最佳閾值分類器
