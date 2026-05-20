# Predicted melt-curve visualization(已刪)

執行了兩組探索性視覺化,結果僅用於人眼檢查,未產生新 metric:

- **`src/analysis/example_curves/`**:12 條 melting curve overlay,黑點 = 原始 TMT 量測,紅實/虛線 = 4PL fit / pred,藍實/虛線 = TPP fit / pred(per-organism colored scatter)。Thermus / Picrophilus 等 thermophiles 的模型預測曲線明顯左移至 mesophilic 範圍,與 [01 cross-species LOO](01_cross_species_generalization.md) 結果一致。
- **`src/analysis/predicted_Tm_scatter/`**:對 6 個 OOF variant 各畫 per-organism 彩色散點(Tm_true vs Tm_pred)及與 Meltome published Tm 對比,共 14 張 PNG。確認 v1.0.0 paper 用圖時的 layout 設計(per-organism colored scatter + 底部 horizontal legend + paper-style axis labels),實際發表用圖未採用。
