"""比較 Meltome Atlas 發表 Tm vs 我們 fit_Tm vs 模型預測 Tm。

published Tm 來源:Jarzab et al. 2020 supplementary Table S2
  41592_2020_801_MOESM4_ESM.xlsx,77 個 sheet ma_0001-ma_0077,每個 sheet
  對應一個 dataset (organism + replicate),欄位:Protein ID / Melting point [°C] /
  Curve fit converged / R2 of curve fit。

dataset 對齊靠 PRIDE project ID (P\\d{6}|PP\\d{6}|\\d{8}):從 S1 (MOESM3) 的
'Meltome data set' tab 抽 ma_id ↔ project_id,跟 raw_proteinGroups_meta.parquet
的 source_file 用 project_id join。ma_0006 (G.stearothermophilus) 的 project_id
P023429 在 Meltome S1 與我們資料 P023439 不一致(疑似 paper typo),不納入比較。

輸出:
  paired_per_protein.parquet — 逐 row paired (published_Tm, fit_Tm, Tm_pred×3)
  metrics.json — 三組對比的 RMSE/MAE/Pearson/Spearman/hit_2C/hit_3C
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import mean_absolute_error, mean_squared_error

ROOT = Path(__file__).resolve().parents[3]
ATLAS_DIR = ROOT / 'src' / 'data' / '.Meltome_atlas'
S1_PATH = ATLAS_DIR / '41592_2020_801_MOESM3_ESM.xlsx'
S2_PATH = ATLAS_DIR / '41592_2020_801_MOESM4_ESM.xlsx'
PARQUET_PATH = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'
PREDICT_DIR = ROOT / 'src' / 'result'
OUT_DIR = ROOT / 'src' / 'analysis' / 'published_Tm_comparison'

PROJECT_ID_RE = re.compile(r'(P{1,2}\d{6}|\d{8})')
MODEL_VARIANTS = [
    'predict_4pl',
    'predict_4pl_residual',
    'predict_4pl_residual_with_conditions',
]


def build_ma_to_source_file_map() -> dict[str, str]:
    """以 PRIDE project_id 對齊 S1 ma_id → parquet source_file。"""
    s1 = pd.read_excel(S1_PATH, sheet_name='Meltome data set')
    s1['ma_id'] = s1['Dataset ID'].str.replace(':', '_', regex=False)
    s1['proj_id'] = s1['PRIDE TPP file name'].astype(str).str.extract(PROJECT_ID_RE, expand=False)

    df = pd.read_parquet(PARQUET_PATH, columns=['source_file'])
    parquet_files = pd.Series(df['source_file'].unique())
    parquet_pid = parquet_files.str.extract(PROJECT_ID_RE, expand=False)
    proj_to_file = dict(zip(parquet_pid, parquet_files))
    proj_to_file.pop(None, None)

    s1['matched_file'] = s1['proj_id'].map(proj_to_file)
    n_matched = int(s1['matched_file'].notna().sum())
    print(f'S1 matched by project_id: {n_matched}/{len(s1)}')
    return dict(zip(s1['ma_id'], s1['matched_file']))


def load_published_tm(ma_to_file: dict[str, str]) -> pd.DataFrame:
    """讀 S2 全部 ma_XXXX sheet,合成 (source_file, Protein ID, published_Tm, ...)."""
    rows: list[pd.DataFrame] = []
    xls = pd.ExcelFile(S2_PATH)
    skipped: list[str] = []
    for sheet in xls.sheet_names:
        if not sheet.startswith('ma_'):
            continue
        source_file = ma_to_file.get(sheet)
        if source_file is None:
            skipped.append(sheet)
            continue
        sub = pd.read_excel(S2_PATH, sheet_name=sheet)
        # 統一欄名(原表 °C 字元編碼有亂碼)
        sub.columns = [
            'Protein ID' if c == 'Protein ID'
            else 'published_Tm' if 'Melting point' in c
            else 'pub_stability_class' if c == 'Protein stability class'
            else 'pub_AUC' if c == 'AUC'
            else 'pub_converged' if c == 'Curve fit converged'
            else 'pub_R2' if c == 'R2 of curve fit'
            else c
            for c in sub.columns
        ]
        # S2 的 Protein ID 是 '<UniProt>_<gene_name>',我們 parquet 只存 UniProt
        sub['Protein ID'] = sub['Protein ID'].astype(str).str.split('_', n=1).str[0]
        sub['ma_id'] = sheet
        sub['source_file'] = source_file
        rows.append(sub)
    print(f'S2 loaded sheets: {len(rows)}, skipped (no parquet match): {len(skipped)} -> {skipped}')
    return pd.concat(rows, ignore_index=True)


def load_oof_predictions() -> pd.DataFrame:
    """各 model variant 的 OOF Tm_pred。OOF row order 對齊 parquet[fit_status=='ok']。
    順帶把同 row 的 TPP 3-param fit 結果(tpp_Tm/tpp_R2/tpp_status)帶出來。"""
    df = pd.read_parquet(PARQUET_PATH,
                         columns=['source_file', 'Protein ID', 'fit_status', 'fit_Tm', 'fit_R2',
                                  'tpp_Tm', 'tpp_R2', 'tpp_status'])
    df_ok = df[df['fit_status'] == 'ok'].reset_index(drop=True)
    out = df_ok[['source_file', 'Protein ID', 'fit_Tm', 'fit_R2',
                 'tpp_Tm', 'tpp_R2', 'tpp_status']].copy()

    for variant in MODEL_VARIANTS:
        path = PREDICT_DIR / variant / 'row_level' / 'oof_predictions.parquet'
        oof = pd.read_parquet(path)
        if len(oof) != len(df_ok):
            raise ValueError(f'{variant}: OOF rows {len(oof)} != df_ok {len(df_ok)}')
        # 行序對齊驗證:Protein ID 應一致
        mismatch = (oof['Protein ID'].values != df_ok['Protein ID'].values).sum()
        if mismatch > 0:
            raise ValueError(f'{variant}: Protein ID order mismatch in {mismatch} rows')
        out[f'pred_{variant}'] = oof['Tm_pred'].to_numpy()

    return out


def compute_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    res = y_pred - y_true
    return {
        'n': int(len(y_true)),
        'RMSE': float(np.sqrt(mean_squared_error(y_true, y_pred))),
        'MAE': float(mean_absolute_error(y_true, y_pred)),
        'bias_mean': float(res.mean()),
        'bias_std': float(res.std()),
        'Pearson': float(pearsonr(y_true, y_pred).statistic),
        'Spearman': float(spearmanr(y_true, y_pred).statistic),
        'hit_2C': float((np.abs(res) <= 2.0).mean()),
        'hit_3C': float((np.abs(res) <= 3.0).mean()),
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    ma_to_file = build_ma_to_source_file_map()
    pub = load_published_tm(ma_to_file)
    print(f'\npublished rows: {len(pub)}')
    print(f'  with non-NaN Tm: {pub["published_Tm"].notna().sum()}')
    print(f'  converged=True:  {(pub["pub_converged"] == True).sum()}')

    pred = load_oof_predictions()
    print(f'\nOOF rows: {len(pred)} (parquet fit_status==ok)')

    # inner join on (source_file, Protein ID)
    paired = pred.merge(
        pub[['source_file', 'Protein ID', 'ma_id', 'published_Tm',
             'pub_converged', 'pub_R2', 'pub_stability_class', 'pub_AUC']],
        on=['source_file', 'Protein ID'],
        how='inner',
    )
    print(f'\npaired rows (parquet ok ∩ S2): {len(paired)}')

    # QC mask:published Tm 必須是 finite
    qc_mask = paired['published_Tm'].notna() & np.isfinite(paired['published_Tm'])
    print(f'  with finite published_Tm: {qc_mask.sum()}')

    paired_qc = paired[qc_mask].reset_index(drop=True)
    paired_qc.to_parquet(OUT_DIR / 'paired_per_row.parquet', index=False)
    print(f'wrote {OUT_DIR / "paired_per_row.parquet"}')

    pub_tm = paired_qc['published_Tm'].to_numpy(dtype=np.float64)
    fit_tm = paired_qc['fit_Tm'].to_numpy(dtype=np.float64)

    metrics: dict[str, dict] = {
        'config': {
            'n_paired_total': int(len(paired)),
            'n_paired_qc': int(len(paired_qc)),
            'qc_filter': 'parquet fit_status==ok AND published_Tm finite',
            'matched_ma_ids': sorted(paired_qc['ma_id'].unique().tolist()),
            'n_ma_ids_in_paired': int(paired_qc['ma_id'].nunique()),
        },
        # fit_Tm vs published_Tm:把 published 當 ground truth
        'fit_vs_published': compute_metrics(pub_tm, fit_tm),
    }

    # TPP 3-param 比 fit_4PL,僅取 tpp_status=='ok' 的 row(同子集再算 fit 對比方便平行對照)
    tpp_ok = paired_qc[(paired_qc['tpp_status'] == 'ok')
                       & paired_qc['tpp_Tm'].notna()].reset_index(drop=True)
    if len(tpp_ok):
        pub_t = tpp_ok['published_Tm'].to_numpy(dtype=np.float64)
        fit_t = tpp_ok['fit_Tm'].to_numpy(dtype=np.float64)
        tpp_t = tpp_ok['tpp_Tm'].to_numpy(dtype=np.float64)
        metrics['tpp_subset_n'] = int(len(tpp_ok))
        metrics['tpp_vs_published'] = compute_metrics(pub_t, tpp_t)
        metrics['fit_vs_published[tpp_ok_subset]'] = compute_metrics(pub_t, fit_t)
        metrics['tpp_vs_fit[paired_delta]'] = compute_metrics(fit_t, tpp_t)

    for variant in MODEL_VARIANTS:
        pred_tm = paired_qc[f'pred_{variant}'].to_numpy(dtype=np.float64)
        metrics[f'pred[{variant}]_vs_published'] = compute_metrics(pub_tm, pred_tm)
        metrics[f'pred[{variant}]_vs_fit'] = compute_metrics(fit_tm, pred_tm)

    # per-organism breakdown(藉 source_file 取 organism 標籤)
    df_meta = pd.read_parquet(PARQUET_PATH, columns=['source_file', 'organism']).drop_duplicates()
    sf_to_org = dict(zip(df_meta['source_file'], df_meta['organism']))
    paired_qc['organism'] = paired_qc['source_file'].map(sf_to_org)

    per_org: dict[str, dict] = {}
    for org, sub in paired_qc.groupby('organism'):
        if len(sub) < 50:
            continue
        pub_o = sub['published_Tm'].to_numpy(dtype=np.float64)
        fit_o = sub['fit_Tm'].to_numpy(dtype=np.float64)
        per_org[str(org)] = {
            'n': int(len(sub)),
            'fit_vs_published': compute_metrics(pub_o, fit_o),
        }
        sub_tpp = sub[(sub['tpp_status'] == 'ok') & sub['tpp_Tm'].notna()]
        if len(sub_tpp) >= 50:
            per_org[str(org)]['tpp_subset_n'] = int(len(sub_tpp))
            per_org[str(org)]['tpp_vs_published'] = compute_metrics(
                sub_tpp['published_Tm'].to_numpy(dtype=np.float64),
                sub_tpp['tpp_Tm'].to_numpy(dtype=np.float64))
        for variant in MODEL_VARIANTS:
            pred_o = sub[f'pred_{variant}'].to_numpy(dtype=np.float64)
            per_org[str(org)][f'pred[{variant}]_vs_published'] = compute_metrics(pub_o, pred_o)
    metrics['per_organism'] = per_org

    (OUT_DIR / 'metrics.json').write_text(json.dumps(metrics, indent=2), encoding='utf-8')
    print(f'wrote {OUT_DIR / "metrics.json"}')

    # 摘要打印
    print('\n=== summary (n =', len(paired_qc), ') ===')
    print(f'{"target":<55} {"RMSE":>7} {"MAE":>7} {"bias":>7} {"Pear":>6} {"Spear":>6} {"hit2C":>6}')
    for k, v in metrics.items():
        if not isinstance(v, dict) or 'RMSE' not in v:
            continue
        print(f'{k:<55} {v["RMSE"]:>7.3f} {v["MAE"]:>7.3f} {v["bias_mean"]:>+7.3f} '
              f'{v["Pearson"]:>6.3f} {v["Spearman"]:>6.3f} {v["hit_2C"]:>6.3f}')


if __name__ == '__main__':
    main()
