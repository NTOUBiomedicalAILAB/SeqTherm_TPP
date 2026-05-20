# AFDB structural features ablation

腳本(未入庫):`tmp_ablate_struct.py` + `src/scripts/{check_afdb_coverage,download_afdb_cif,extract_afdb_features}.py`
資料留存:`src/data/.afdb_cif/`(50,251 CIF.gz,LFS)、`proteinGroups_afdb_features.npy`(14 維 per-row)、`afdb_coverage.csv`、`afdb_features_audit.json`
OOF 留存:`src/result/eval_struct_ablation/`(5 configs)

AFDB v6 monomer CIF 覆蓋 56,670 個 UniProt accession 的 88.8%(50,344);Geobacillus 0.1%、Danio rerio 55.9%、其餘物種 95–99.9%。每個蛋白抽 14 維特徵:

- pLDDT 7 維(mean/median/std/p10/p90/frac<50/frac>90)
- SSE 3 維(helix/sheet/coil 比例,biotite annotate_sse)
- Geom 3 維(rg/n_residues/log_n_residues)
- has_structure mask 1 維

對 4PL/residual+conditions/row_level 做 5 config × 5-fold ablation:

| config | feat dim | Tm R² | Tm Spearman | Tm RMSE | plateau AUROC@0.3 |
|---|---:|---:|---:|---:|---:|
| baseline (ESM-C+cond) | 1182 | 0.692 | 0.716 | 5.10 | 0.806 |
| +pLDDT (7d) | 1189 | 0.695 | 0.717 | 5.07 | 0.804 |
| +SSE (3d) | 1185 | 0.696 | 0.718 | 5.06 | 0.807 |
| +geom (3d) | 1185 | 0.697 | 0.718 | 5.06 | 0.807 |
| +all (14d) | 1196 | 0.697 | 0.718 | 5.06 | 0.806 |

事實:
- 全部結構特徵組合對 Tm 提升 ΔR² ≤ +0.005、ΔSpearman ≤ +0.002、ΔRMSE ≥ −0.04°C — fold-level 雜訊範圍
- plateau AUROC 變動全在 ±0.002,「+all」反而最低
- 輕量 14 維結構特徵未能改善 ESM-C 已捕捉的訊號;若要顯著提升,可能需要 per-residue pLDDT pooling、full DSSP+SASA、contact map / 距離分布
