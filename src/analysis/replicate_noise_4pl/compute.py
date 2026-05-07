"""Inter-replicate fit_Tm noise (label noise floor for downstream Tm predictors).

兩個 collapse 規則(同 protein 的多筆量測在不同層級取中位後算 spread):

  technical_collapsed
    rule:  same (Protein ID, source_file) -> 1 record (median of R1/R2/R3 etc.)
    spread: cross-source_file 的 fit_Tm std,只反映「跨實驗條件」變異
    意義:  下游模型若從 sequence 預測 Tm,這就是物理上能達到的 RMSE 下限

  raw_replicates
    rule:  no collapse (every ok row independently)
    spread: 所有 replicate 的 std,含技術 rep 噪音 + 跨條件
    意義:  比較 technical 噪音是否被技術 rep 主導

對 4 個 fit param(baseline / plateau / slope / Tm)都計算。

額外:對 ESM-C +condition 模型 (predict_4pl_residual_with_conditions) 的 OOF
預測殘差 (Tm_true - Tm_pred) 也跑同一套 spread,評估加入 condition 後
能解釋多少 cross-condition spread(原始 tech median > 1 °C 的物種殘差 spread 是否降低)。

輸出:
  tm_std_per_protein_*.csv          — 每蛋白(原始 fit_Tm)的 spread
  tm_std_per_organism_*.csv         — 每 organism 的 fit_Tm spread summary
  tm_residual_std_per_protein_*.csv — 每蛋白(模型殘差)的 spread
  tm_residual_std_per_organism_*.csv — 每 organism 的殘差 spread summary
  summary.json                      — 全集百分位(原始 + 殘差,兩 collapse 規則)

執行:.venv/Scripts/python.exe src/analysis/replicate_noise_4pl/compute.py
"""
from __future__ import annotations

import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
PARQUET = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'
OOF_PARQUET = ROOT / 'src' / 'result' / 'predict_4pl_residual_with_conditions' / 'row_level' / 'oof_predictions.parquet'
OUT_DIR = Path(__file__).resolve().parent

PARAM_COLS = ['fit_baseline', 'fit_plateau', 'fit_slope', 'fit_Tm']
PRED_TO_FIT = {'baseline_pred': 'fit_baseline',
               'plateau_pred': 'fit_plateau',
               'slope_pred': 'fit_slope',
               'Tm_pred': 'fit_Tm'}
PERCENTILES = [10, 25, 50, 75, 90, 95, 99]


def load_ok_rows() -> pd.DataFrame:
    df = pd.read_parquet(PARQUET, columns=['Protein ID', 'organism', 'source_file',
                                            'fit_status', *PARAM_COLS])
    return df[df['fit_status'] == 'ok'].drop(columns='fit_status').reset_index(drop=True)


def load_residual_rows(ok_rows: pd.DataFrame) -> pd.DataFrame:
    """讀 OOF 預測,1:1 對齊 ok_rows,組成 residual = true - pred 的 pseudo-fit DataFrame。

    回傳的欄位名與 ok_rows 一致(Protein ID/organism/source_file/fit_*),但 fit_* 改為殘差,
    這樣可以直接餵給原本的 collapse / spread pipeline。
    """
    pred = pd.read_parquet(OOF_PARQUET)
    if len(pred) != len(ok_rows):
        raise ValueError(f'oof rows {len(pred)} != ok rows {len(ok_rows)}')
    pid_match = (pred['Protein ID'].values == ok_rows['Protein ID'].values).all()
    if not pid_match:
        raise ValueError('Protein ID alignment broken between oof predictions and ok rows')
    if not np.allclose(pred['Tm_true'].values, ok_rows['fit_Tm'].values, atol=1e-3):
        raise ValueError('Tm_true in oof does not match fit_Tm in ok rows')

    residual = ok_rows[['Protein ID', 'organism', 'source_file']].copy()
    for pred_col, fit_col in PRED_TO_FIT.items():
        residual[fit_col] = ok_rows[fit_col].values - pred[pred_col].values
    return residual


def collapse_within_source_file(ok_rows: pd.DataFrame) -> pd.DataFrame:
    """Same (Protein ID, source_file) → 1 row(取 median);保留 organism 同步傳遞。"""
    return (ok_rows.groupby(['Protein ID', 'source_file', 'organism'], as_index=False)
            .agg({col: 'median' for col in PARAM_COLS}))


def compute_per_protein_spread(measurements: pd.DataFrame) -> pd.DataFrame:
    """每 Protein ID 的 spread(std + range);只保留 ≥ 2 measurement 的 protein。"""
    counts = measurements.groupby('Protein ID').size()
    multi_proteins = counts[counts >= 2].index
    multi_only = measurements[measurements['Protein ID'].isin(multi_proteins)]

    aggregated = multi_only.groupby('Protein ID', as_index=False).agg(
        n_measurements=('fit_Tm', 'size'),
        organism=('organism', 'first'),
        Tm_std=('fit_Tm', 'std'),
        Tm_range=('fit_Tm', lambda s: s.max() - s.min()),
        baseline_std=('fit_baseline', 'std'),
        plateau_std=('fit_plateau', 'std'),
        slope_std=('fit_slope', 'std'),
    )
    return aggregated


def percentile_table(per_protein: pd.DataFrame) -> dict[int, dict[str, float]]:
    """回 {percentile: {column: value}};供 summary.json 用。"""
    columns = ['n_measurements', 'Tm_std', 'Tm_range', 'baseline_std', 'plateau_std', 'slope_std']
    table: dict[int, dict[str, float]] = {}
    for pct in PERCENTILES:
        row: dict[str, float] = {}
        for col in columns:
            row[col] = float(np.nanpercentile(per_protein[col], pct))
        table[pct] = row
    return table


def per_organism_summary(per_protein: pd.DataFrame) -> pd.DataFrame:
    """每 organism 的 Tm_std median / mean / proteins count。"""
    grouped = per_protein.groupby('organism').agg(
        n_proteins=('Tm_std', 'size'),
        Tm_std_median=('Tm_std', 'median'),
        Tm_std_mean=('Tm_std', 'mean'),
        Tm_std_p90=('Tm_std', lambda s: float(np.nanpercentile(s, 90))),
    ).sort_values('Tm_std_median').reset_index()
    return grouped


def report(label: str, per_protein: pd.DataFrame, per_organism: pd.DataFrame) -> None:
    print(f'\n=== {label} ===')
    print(f'proteins with >= 2 measurements: {len(per_protein)}')
    print(f'Tm_std median: {per_protein["Tm_std"].median():.3f} °C')
    print(f'Tm_std mean:   {per_protein["Tm_std"].mean():.3f} °C')

    print('\npercentile table:')
    print('  pct      n_meas    Tm_std   Tm_range  base_std  plat_std  slope_std')
    for pct in PERCENTILES:
        n = np.nanpercentile(per_protein['n_measurements'], pct)
        tm_s = np.nanpercentile(per_protein['Tm_std'], pct)
        tm_r = np.nanpercentile(per_protein['Tm_range'], pct)
        bs = np.nanpercentile(per_protein['baseline_std'], pct)
        ps = np.nanpercentile(per_protein['plateau_std'], pct)
        ss = np.nanpercentile(per_protein['slope_std'], pct)
        print(f'  p{pct:2d}    {n:>6.1f}   {tm_s:>7.3f}    {tm_r:>7.3f}    {bs:>6.3f}    {ps:>6.3f}    {ss:>6.3f}')

    print('\nper-organism Tm_std (sorted ascending median):')
    for _, row in per_organism.iterrows():
        print(f'  {row["organism"]:<35s}  n={int(row["n_proteins"]):>5d}  '
              f'median={row["Tm_std_median"]:.3f}  mean={row["Tm_std_mean"]:.3f}  '
              f'p90={row["Tm_std_p90"]:.3f}')


def run_spread_pipeline(measurements: pd.DataFrame, label: str) -> dict:
    """跑兩條 collapse rule、印 report、回傳 {raw_*, tech_*} 四個 DataFrame 給 caller 寫檔。"""
    print(f'\n############ {label} ############')

    raw_per_protein = compute_per_protein_spread(measurements)
    raw_per_organism = per_organism_summary(raw_per_protein)
    report(f'{label} :: raw_replicates (no collapse)', raw_per_protein, raw_per_organism)

    collapsed = collapse_within_source_file(measurements)
    print(f'\nafter collapsing same (Protein ID, source_file): {len(collapsed)} rows')
    tech_per_protein = compute_per_protein_spread(collapsed)
    tech_per_organism = per_organism_summary(tech_per_protein)
    report(f'{label} :: technical_collapsed (per-source_file median)',
           tech_per_protein, tech_per_organism)

    return {
        'raw_per_protein': raw_per_protein,
        'raw_per_organism': raw_per_organism,
        'tech_per_protein': tech_per_protein,
        'tech_per_organism': tech_per_organism,
    }


def main() -> None:
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

    if not PARQUET.exists():
        raise FileNotFoundError(f'parquet not found: {PARQUET}')

    print(f'load {PARQUET.name}')
    ok_rows = load_ok_rows()
    print(f'  ok rows: {len(ok_rows)}, unique Protein ID: {ok_rows["Protein ID"].nunique()}')

    fit_results = run_spread_pipeline(ok_rows, label='fit_Tm (raw labels)')

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fit_results['raw_per_protein'].to_csv(
        OUT_DIR / 'tm_std_per_protein_raw_replicates.csv', index=False)
    fit_results['tech_per_protein'].to_csv(
        OUT_DIR / 'tm_std_per_protein_technical_collapsed.csv', index=False)
    fit_results['raw_per_organism'].to_csv(
        OUT_DIR / 'tm_std_per_organism_raw_replicates.csv', index=False)
    fit_results['tech_per_organism'].to_csv(
        OUT_DIR / 'tm_std_per_organism_technical_collapsed.csv', index=False)

    summary = {
        'raw_replicates': {
            'n_proteins_ge_2_measurements': int(len(fit_results['raw_per_protein'])),
            'percentiles': percentile_table(fit_results['raw_per_protein']),
        },
        'technical_collapsed': {
            'n_proteins_ge_2_measurements': int(len(fit_results['tech_per_protein'])),
            'percentiles': percentile_table(fit_results['tech_per_protein']),
        },
    }

    if OOF_PARQUET.exists():
        print(f'\nload {OOF_PARQUET.relative_to(ROOT)}')
        residual_rows = load_residual_rows(ok_rows)
        residual_results = run_spread_pipeline(
            residual_rows, label='residual = fit_Tm − Tm_pred (+condition model OOF)')

        residual_results['raw_per_protein'].to_csv(
            OUT_DIR / 'tm_residual_std_per_protein_raw_replicates.csv', index=False)
        residual_results['tech_per_protein'].to_csv(
            OUT_DIR / 'tm_residual_std_per_protein_technical_collapsed.csv', index=False)
        residual_results['raw_per_organism'].to_csv(
            OUT_DIR / 'tm_residual_std_per_organism_raw_replicates.csv', index=False)
        residual_results['tech_per_organism'].to_csv(
            OUT_DIR / 'tm_residual_std_per_organism_technical_collapsed.csv', index=False)

        summary['residual_raw_replicates'] = {
            'n_proteins_ge_2_measurements': int(len(residual_results['raw_per_protein'])),
            'percentiles': percentile_table(residual_results['raw_per_protein']),
        }
        summary['residual_technical_collapsed'] = {
            'n_proteins_ge_2_measurements': int(len(residual_results['tech_per_protein'])),
            'percentiles': percentile_table(residual_results['tech_per_protein']),
        }
    else:
        print(f'\n[skip residual block] OOF parquet not found: {OOF_PARQUET}')

    (OUT_DIR / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(f'\nwrote outputs under {OUT_DIR}')


if __name__ == '__main__':
    main()
