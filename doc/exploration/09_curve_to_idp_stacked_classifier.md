# Curve → IDP stacked classifier

腳本:`tmp_idp_head.py`
資料:`src/result/eval_idp_classifier/oof_{4pl,tpp}_{plateau_only,curve}.parquet`

驗證假設「IDP 蛋白 plateau 較高」:用 4pl/tpp curve OOF 預測值當輸入,接小 MLP(2-layer hidden=64 dropout=0.3)二元分類 IDP(label = `plddt_mean < 50` vs `> 70`,中段 / no_AFDB 排除),protein-level、5-fold OOF 沿用 outer_fold,正例 ~2.3–2.4%。

| setup | n | n_IDP | AUROC | AUPR | MCC@0.5 | MCC* | thr* |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4pl/plateau_only(MLP) | 34,477 | 828 | 0.685 | 0.068 | +0.008 | +0.163 | 0.512 |
| **4pl/curve(MLP, 4d)** | 34,477 | 828 | **0.865** | 0.134 | +0.207 | **+0.248** | 0.723 |
| tpp/plateau_only(MLP) | 33,197 | 763 | 0.820 | 0.140 | n/a | +0.245 | 0.530 |
| tpp/curve(MLP, 3d) | 33,197 | 763 | 0.825 | 0.084 | +0.143 | +0.209 | 0.480 |

對照(無模型,raw plateau_pred 當分數):

| setup | AUROC | MCC* | thr* |
|---|---:|---:|---:|
| 4pl/plateau (raw) | 0.745 | +0.204 | 0.209 |
| **tpp/plateau (raw)** | **0.824** | **+0.267** | 0.239 |

事實:
- 假設成立:於有結構蛋白集合中,IDP plateau 中位數約為結構化蛋白的 2 倍;Spearman(pLDDT, plateau) = −0.19(4pl)/ −0.22(tpp)
- per-organism 樣本數 ≥ 30 的 7 個物種中 6 個 AUROC 0.62–0.82(Mus 0.81、Sacc 0.80、Danio 0.77、Homo 0.74),僅 Drosophila 反向(AUROC 0.35,IDP plateau 反而偏低)
- **tpp/plateau 直接作為分數的 MCC* 0.267 > 4pl/curve MLP 的 0.248** — 無需訓練,單一 raw 特徵閾值即達最佳;tpp plateau 已被約束至 [0,1] 與 IDP 高度共線
- 4pl/curve 的 4 維 MLP 較 4pl/plateau alone 提升明顯(MCC +0.04),slope/baseline/Tm 皆攜帶 IDP 訊號
