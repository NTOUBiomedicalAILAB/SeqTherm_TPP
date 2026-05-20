# ESM-C → IDP direct classifier(對照組)

腳本:`tmp_idp_from_emb.py`
資料:`src/result/eval_idp_classifier/oof_emb_{4pl_qc,tpp_qc,all}.parquet`

跳過 curve params,直接從 ESM-C 600M 1152-d embedding 接 MLP(2-layer hidden=256 dropout=0.3)→ IDP。protein-level、cv_fold 沿用,IDP label 同 [09 stacked classifier](09_curve_to_idp_stacked_classifier.md)。

| setup | n | n_IDP | AUROC | AUPR | MCC@0.5 | MCC* | thr* |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4pl_qc(同 4pl/curve 比) | 34,477 | 828 | **0.9954** | **0.965** | +0.804 | **+0.922** | 0.998 |
| tpp_qc(同 tpp/curve 比) | 33,197 | 763 | 0.9963 | 0.951 | +0.686 | +0.900 | 0.999 |
| all(不篩 QC) | 41,087 | 1,146 | 0.9960 | 0.959 | +0.760 | +0.919 | 0.982 |

對照彙整:

| approach | AUROC | AUPR | MCC* |
|---|---:|---:|---:|
| **ESM-C → IDP**(直接) | **0.995** | **0.96** | **+0.92** |
| 4pl/curve → IDP(stacked MLP) | 0.865 | 0.13 | +0.25 |
| tpp/plateau (raw) | 0.824 | 0.17 | +0.27 |

事實:
- ESM-C 對 IDP 已具備強編碼能力:AUPR 0.96(於 2.3% positive 下,53× lift over base rate)、MCC 0.92
- 經 curve params 路徑相當於將 1152 維壓縮至 4 維再預測 IDP,判別力僅保留約 1/4
- 先前 [08 single-target](08_single_vs_multitask_heads.md) / [09 stacked classifier](09_curve_to_idp_stacked_classifier.md) 觀察到「IDP plateau ρ 高於 struct」、「plateau→IDP AUROC 0.7」為 ESM-C 與 IDP-ness 共享訊號的下游表現,不代表 curve 可取代 sequence-based IDP predictor
