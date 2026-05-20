# Triplet median-Tm classification

腳本(已刪):`src/scripts/train_triplet_median.py`
分析(已刪):`src/analysis/eval_triplet_median/`

任務:抽 3 個 Protein ID(per-protein median Tm,pairwise gap 全 ≥ 4°C),concat 三條 ESM-C embedding(隨機重排),預測 median-Tm 在 shuffle 後位置(0/1/2)。chance = 1/3。

設定:5-fold group-aware CV、100k train + 20k val + 20k test triplet/fold、2-layer MLP hidden=512 dropout=0.3、Adam lr=1e-3 batch=512 max_epochs=30 early_stop=5。

| target set | overall test acc | per-fold range |
|---|---:|---:|
| 4pl | 0.5526 | 0.529–0.565 |
| tpp | 0.5908 | 0.569–0.608 |

切片:

| min pairwise gap (°C) | 4pl acc | tpp acc |
|---|---:|---:|
| 4–6 | 0.474 | 0.514 |
| 6–8 | 0.536 | 0.593 |
| 8–10 | 0.602 | 0.673 |
| 10–15 | 0.702 | 0.788 |
| 15+ | 0.831 | 0.886 |

| n_unique_organisms in triplet | 4pl acc | tpp acc |
|---|---:|---:|
| 1(同物種) | 0.357 | 0.359 |
| 2 | 0.486 | 0.526 |
| 3 | 0.586 | 0.621 |

事實:
- 同物種 triplet acc ≈ chance(+2.4 pp);跨 3 物種 +25 ~ +29 pp — ranking 訊號絕大多數來自物種間 OGT 差異
- TPP 全面優於 4PL 約 +4 pp
- 兩 target set acc 隨 gap 單調上升,15+°C 接近 ceiling
