# Cross-species generalization 兩個極端 regime

腳本(已刪):`src/scripts/eval_generalize.py`
分析(已刪):`src/analysis/eval_generalize/`

兩個 regime 對 `predict_*_residual_with_conditions/row_level` 的 per-organism baseline_kfold 並列:

- **cross-species LOO**:13 個物種輪流作為 held-out test,train 使用其餘 12 個。non-residual(LOO 時 held-out 無 organism mean)。
- **species-specific 5-fold**:5 個 row 數 ≥ 5,000 物種(Homo / Mus / Danio / C. elegans / Sacch),5-fold CV 在該物種內。

關鍵 Tm 表現(°C):

| organism | baseline_kfold RMSE | cross_loo RMSE | cross_loo bias | species_kfold RMSE |
|---|---:|---:|---:|---:|
| Homo sapiens (4PL) | 5.05 | 6.50 | −3.00 | 5.05 |
| Mus musculus (4PL) | 4.91 | 5.30 | +1.03 | 5.00 |
| Danio rerio (TPP) | 2.20 | 2.79 | −1.04 | 2.38 |
| Thermus thermophilus (4PL) | 5.48 | **30.6** | **−30.0** | — |
| Picrophilus torridus (4PL) | 4.16 | **21.3** | **−20.9** | — |
| Geobacillus stearothermophilus (4PL) | 4.19 | **17.3** | **−16.7** | — |

事實:
- `species_kfold ≈ baseline_kfold`(5 個 ≥5k 物種兩 target set 各指標差距 < 0.2 RMSE,Spearman < 0.05) — 限制只用同物種訓練不會比混訓更好或更差
- `cross_loo` mesophilic 物種 RMSE +0.3 ~ +6 °C、Spearman 顯著下降(Homo 0.524→0.199)
- **extreme OGT 物種**(Thermus 70°C OGT、Picrophilus 60°C、Geobacillus 60°C)在 cross_loo 外推顯著偏離:Tm RMSE > 16°C、bias < −15°C、hit_2C = 0,模型將這些物種的 Tm 估算至訓練分布中位
