# Per-target noise floor 與模型 vs mean baseline

`predict_4pl_residual_with_conditions/row_level` n=190,526:

| target | model RMSE | inter-replicate floor median | model / floor | R²_global | **R²_within_organism** |
|---|---:|---:|---:|---:|---:|
| baseline | 0.164 | 0.067 | 2.45× | 0.165 | 0.053 |
| plateau | 1.050 | 0.039 | 26.7× | 0.038 | 0.029 |
| slope | 0.817 | 0.079 | 10.4× | 0.052 | **−0.001** |
| Tm | 5.10 | 1.33 | 3.85× | 0.692 | **0.184** |

`predict_tpp_residual_with_conditions/row_level` n=181,090:

| target | R²_global | R²_within_organism |
|---|---:|---:|
| plateau | 0.371 | **0.317** |
| a | 0.134 | 0.040 |
| b | 0.122 | 0.041 |

事實:
- **slope 模型 R²_within_org = −0.001**:扣除物種平均後,模型表現未優於「以該物種 slope 平均作預測」的基線
- 4PL plateau / baseline:R²_within_org < 0.06,模型輸出主要等同於物種平均
- 4PL Tm:R²_within_org = 0.184,有實質 sequence-level 訊號
- **TPP plateau:R²_within_org = 0.317**,跨 target set 最高的 within-organism R²;對應的 a / b / Tm R²_within_org 皆 ≤ 0.04
- inter-replicate noise floor(label 跨 replicate 的 std median)顯示 plateau / slope label 重複性極高(< 0.1),理論上仍有可學的 signal;現有模型架構未能捕捉
