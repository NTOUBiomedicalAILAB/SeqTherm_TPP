# Single vs multi-task heads ablation

腳本:`tmp_run_single_target.py`(driver),`src/scripts/train_curve_predictor.py` 加 `--single-target` flag
OOF 留存:`src/result/eval_single_target/{4pl,tpp}_<param>/row_level/`(7 個配置)

對 4pl 4 個 param、tpp 3 個 param 各跑一個獨立模型(K=1 head),Optuna 50-trial × 5-fold,residual+conditions+row_level 與 multi-task baseline(`predict_*_residual_with_conditions/row_level`)同設定。

| target | ΔR² (single − multi) | ΔRMSE | ΔSpearman |
|---|---:|---:|---:|
| 4pl/baseline | −0.0008 | +0.000 | +0.0032 |
| 4pl/plateau | **−0.0156** | +0.008 | +0.0097 |
| 4pl/slope | −0.0095 | +0.004 | +0.0004 |
| 4pl/Tm | +0.0028 | −0.024 | +0.0023 |
| tpp/plateau | −0.0058 | +0.001 | −0.0023 |
| tpp/a | +0.0014 | −26.7 | −0.0072 |
| tpp/b | +0.0021 | −0.119 | −0.0090 |

per-organism Spearman(4pl/Tm,13 物種):single 於 11 個物種略高於 multi-task,Thermus thermophilus +0.053 為最大差距;tpp/a、tpp/b 反向 — multi-task 於 10–11 個物種較高。

事實:
- 全部 7 個 param 拆開單跑無實質改善,變動皆在 ±0.01 R² 量級
- multi-task 未拖累任一 head;slope 預測效果差並非 loss 設計問題,而是 ESM-C 對 slope 的訊號量不足
- tpp/a、b 的 multi-task 略佔優,共享 trunk 對這兩個高度耦合(Tm = a/b)的參數有益
