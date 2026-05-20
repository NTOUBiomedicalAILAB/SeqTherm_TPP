# Simple scalar feature additions

延續 [04 loss design ablation](04_loss_design_ablation.md) 的 `clip_p1` 設定,加 scalar features:

| 加 features | feature dim | baseline R² | plateau R² | slope R² | Tm R² |
|---|---:|---:|---:|---:|---:|
| 無(對照 = clip_p1) | 1182 | 0.137 | 0.187 | 0.049 | 0.692 |
| log(Sequence length) + log(MW) | 1184 | 0.149 | 0.193 | 0.049 | 0.695 |
| 20-d aa frequency | 1202 | 0.143 | 0.190 | 0.050 | 0.693 |
| length + MW + aa freq | 1204 | 0.152 | 0.181 | 0.054 | 0.695 |

事實:
- 每格 ΔR² < 0.02、ΔSpearman < 0.01,fold-level 雜訊範圍
- ESM-C 600M mean-pool embedding 已隱含 length / MW / aa freq 的訊息(或這些 scalar 與 plateau / slope 預測無直接關聯)
- 簡單 scalar features 未能突破現有 ceiling
