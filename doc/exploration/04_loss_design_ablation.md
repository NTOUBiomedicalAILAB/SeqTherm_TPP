# Loss design ablation

腳本(已刪):`src/scripts/eval_loss_ablation.py`
資料(已刪):`src/result/eval_loss_ablation/`

對 `predict_4pl_residual_with_conditions/row_level` 用固定 hyperparams 跑 4 個 loss config,檢驗 loss 設計能否解鎖 baseline / plateau / slope 預測:

| config | baseline R² | plateau R² | slope R² | Tm R² | plateau ρ | Tm ρ |
|---|---:|---:|---:|---:|---:|---:|
| baseline_fixed(原 loss) | 0.145 | 0.052 | 0.051 | 0.693 | 0.556 | 0.715 |
| clip_p1(plateau / slope clip [p1, p99]) | 0.137 | **0.187** | 0.049 | 0.692 | 0.558 | 0.716 |
| uw(Kendall 2018 learnable log σ²) | 0.151 | 0.051 | 0.046 | 0.686 | 0.555 | 0.712 |
| clip_p1 + uw | 0.149 | 0.193 | 0.049 | 0.690 | 0.558 | 0.713 |

事實:
- **Spearman 全部 4 target × 4 config 變化 < 0.005** — ranking 能力未被任何 loss 設計影響
- plateau R² 0.052 → 0.187 為 outlier clip 縮小 SS_tot 造成的 accounting artifact(plateau max 從 196 截斷至 1.35,SS_tot 縮 16×,模型未學到新 signal)
- uncertainty weighting 未脫離等權的 local optimum,Tm 反而微幅下降
- slope / baseline 對所有 loss tweaks 無響應
