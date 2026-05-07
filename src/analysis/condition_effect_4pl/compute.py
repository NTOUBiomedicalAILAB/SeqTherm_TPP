"""Effect of adding experimental conditions on predict_4pl_residual.

對照 (no_cond) vs (with_cond) 兩版 5-fold OOF row-level 預測。兩 oof row 順序與
四個 *_true 欄位已驗證完全一致(162,268 列),可做 row-by-row 配對。

對 4 個 target(baseline / plateau / slope / Tm)各算:

  overall(全 162,268 列)
    RMSE / MAE / R² / Spearman(no_cond / with_cond / Δ)

  per-protein(≥ 2 row,32,633 蛋白)
    pred_std         — 同 Protein ID pred std(配對前後)
    residual_std     — 同 Protein ID residual std(配對前後)
    rmse             — 同 Protein ID √mean(residual²)(配對前後)
    Δ 欄              — with_cond − no_cond,負值表示加入條件後降低
    pred_varies_flag — pred_std > 1e-6,前後分別計

  per-organism(13)
    中位 rmse / 中位 pred_std / pred_varies 比例,前後對照

執行:.venv/Scripts/python.exe src/analysis/condition_effect_4pl/compute.py
"""
from __future__ import annotations

import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[3]
NO_COND = ROOT / 'src' / 'result' / 'predict_4pl_residual' / 'row_level' / 'oof_predictions.parquet'
WITH_COND = (ROOT / 'src' / 'result' / 'predict_4pl_residual_with_conditions'
             / 'row_level' / 'oof_predictions.parquet')
OUT_DIR = Path(__file__).resolve().parent

TARGETS = ['baseline', 'plateau', 'slope', 'Tm']
PERCENTILES = [10, 25, 50, 75, 90, 95, 99]
PRED_VARIES_EPS = 1e-6


def load_paired_rows() -> pd.DataFrame:
    """讀兩 oof,驗證 row 對齊後合成單一 paired table。"""
    no_cond = pd.read_parquet(NO_COND)
    with_cond = pd.read_parquet(WITH_COND)

    if len(no_cond) != len(with_cond):
        raise ValueError(f'row count mismatch: {len(no_cond)} vs {len(with_cond)}')
    if not (no_cond['Protein ID'].values == with_cond['Protein ID'].values).all():
        raise ValueError('Protein ID order mismatch between two oof files')
    if not (no_cond['outer_fold'].values == with_cond['outer_fold'].values).all():
        raise ValueError('outer_fold order mismatch between two oof files')
    for target in TARGETS:
        if not np.array_equal(no_cond[f'{target}_true'].values, with_cond[f'{target}_true'].values):
            raise ValueError(f'{target}_true mismatch between two oof files')

    paired = no_cond[['Protein ID', 'organism', 'outer_fold']].copy()
    for target in TARGETS:
        true_vals = no_cond[f'{target}_true'].values
        paired[f'{target}_true'] = true_vals
        paired[f'{target}_pred_no'] = no_cond[f'{target}_pred'].values.astype(np.float64)
        paired[f'{target}_pred_wc'] = with_cond[f'{target}_pred'].values.astype(np.float64)
        paired[f'{target}_resid_no'] = paired[f'{target}_pred_no'] - true_vals
        paired[f'{target}_resid_wc'] = paired[f'{target}_pred_wc'] - true_vals
    return paired


def overall_metrics(paired: pd.DataFrame) -> dict[str, dict[str, dict[str, float]]]:
    """每 target × 兩版本的 RMSE / MAE / R² / Spearman + Δ。"""
    out: dict[str, dict[str, dict[str, float]]] = {}
    for target in TARGETS:
        true_arr = paired[f'{target}_true'].to_numpy()
        ss_tot = float(((true_arr - true_arr.mean()) ** 2).sum())
        target_block: dict[str, dict[str, float]] = {}
        for variant in ('no', 'wc'):
            pred_arr = paired[f'{target}_pred_{variant}'].to_numpy()
            resid = pred_arr - true_arr
            rmse = float(np.sqrt((resid ** 2).mean()))
            mae = float(np.abs(resid).mean())
            r2 = 1.0 - float((resid ** 2).sum()) / ss_tot if ss_tot > 0 else float('nan')
            spearman = float(spearmanr(true_arr, pred_arr).statistic)
            target_block[variant] = {'RMSE': rmse, 'MAE': mae, 'R2': r2, 'Spearman': spearman}
        target_block['delta'] = {
            metric: target_block['wc'][metric] - target_block['no'][metric]
            for metric in ('RMSE', 'MAE', 'R2', 'Spearman')
        }
        out[target] = target_block
    return out


def per_protein_paired(paired: pd.DataFrame) -> pd.DataFrame:
    """每蛋白(≥ 2 row)兩版本 pred_std / residual_std / rmse + Δ。"""
    counts = paired.groupby('Protein ID').size()
    multi_ids = counts[counts >= 2].index
    multi = paired[paired['Protein ID'].isin(multi_ids)].copy()

    agg_spec: dict[str, tuple[str, object]] = {
        'organism': ('organism', 'first'),
        'n_rows': ('outer_fold', 'size'),
    }
    for target in TARGETS:
        for variant in ('no', 'wc'):
            agg_spec[f'{target}_pred_std_{variant}'] = (f'{target}_pred_{variant}', 'std')
            agg_spec[f'{target}_resid_std_{variant}'] = (f'{target}_resid_{variant}', 'std')
            agg_spec[f'{target}_mse_{variant}'] = (
                f'{target}_resid_{variant}', lambda s: float((s ** 2).mean()))

    grouped = multi.groupby('Protein ID', as_index=False).agg(**agg_spec)

    for target in TARGETS:
        for variant in ('no', 'wc'):
            grouped[f'{target}_rmse_{variant}'] = np.sqrt(grouped[f'{target}_mse_{variant}'])
        grouped = grouped.drop(columns=[f'{target}_mse_no', f'{target}_mse_wc'])
        grouped[f'{target}_delta_rmse'] = (
            grouped[f'{target}_rmse_wc'] - grouped[f'{target}_rmse_no'])
        grouped[f'{target}_delta_pred_std'] = (
            grouped[f'{target}_pred_std_wc'] - grouped[f'{target}_pred_std_no'])
        grouped[f'{target}_delta_resid_std'] = (
            grouped[f'{target}_resid_std_wc'] - grouped[f'{target}_resid_std_no'])
    return grouped


def per_organism_paired(per_protein: pd.DataFrame) -> pd.DataFrame:
    """每物種前後 median rmse / pred_std + pred_varies 比例。"""
    rows = []
    for organism, sub in per_protein.groupby('organism'):
        record: dict[str, float | str | int] = {
            'organism': organism,
            'n_proteins': int(len(sub)),
        }
        for target in TARGETS:
            for variant in ('no', 'wc'):
                record[f'{target}_rmse_med_{variant}'] = float(
                    sub[f'{target}_rmse_{variant}'].median())
                record[f'{target}_pred_std_med_{variant}'] = float(
                    sub[f'{target}_pred_std_{variant}'].median())
                record[f'{target}_n_varies_{variant}'] = int(
                    (sub[f'{target}_pred_std_{variant}'] > PRED_VARIES_EPS).sum())
            record[f'{target}_delta_rmse_med'] = (
                record[f'{target}_rmse_med_wc'] - record[f'{target}_rmse_med_no'])
        rows.append(record)
    sort_key = 'Tm_rmse_med_no'
    return pd.DataFrame(rows).sort_values(sort_key).reset_index(drop=True)


def delta_percentiles(per_protein: pd.DataFrame) -> dict[str, dict[int, dict[str, float]]]:
    """Per-target Δrmse / Δpred_std / Δresid_std 分佈 percentile。"""
    out: dict[str, dict[int, dict[str, float]]] = {}
    for target in TARGETS:
        target_table: dict[int, dict[str, float]] = {}
        for pct in PERCENTILES:
            target_table[pct] = {
                'delta_rmse': float(np.nanpercentile(per_protein[f'{target}_delta_rmse'], pct)),
                'delta_pred_std': float(np.nanpercentile(per_protein[f'{target}_delta_pred_std'], pct)),
                'delta_resid_std': float(np.nanpercentile(per_protein[f'{target}_delta_resid_std'], pct)),
            }
        out[target] = target_table
    return out


def protein_level_medians(paired: pd.DataFrame) -> pd.DataFrame:
    """每 Protein ID 對 4 target 取 median(true / pred_no / pred_wc),保留 organism。"""
    cols: list[str] = []
    for target in TARGETS:
        cols += [f'{target}_true', f'{target}_pred_no', f'{target}_pred_wc']
    medians = paired.groupby(['Protein ID', 'organism'], as_index=False)[cols].median()
    return medians


def protein_level_spearman(per_protein_median: pd.DataFrame) -> dict[str, dict[str, float]]:
    """跨全集蛋白 Spearman ρ。"""
    out: dict[str, dict[str, float]] = {}
    for target in TARGETS:
        true_med = per_protein_median[f'{target}_true'].to_numpy()
        block: dict[str, float] = {'n_proteins': float(len(per_protein_median))}
        for variant in ('no', 'wc'):
            pred_med = per_protein_median[f'{target}_pred_{variant}'].to_numpy()
            block[variant] = float(spearmanr(true_med, pred_med).statistic)
        block['delta'] = block['wc'] - block['no']
        out[target] = block
    return out


def per_organism_protein_spearman(per_protein_median: pd.DataFrame) -> pd.DataFrame:
    """每物種跨蛋白 Spearman ρ(Tm),需該物種 ≥ 2 蛋白才算。"""
    rows = []
    for organism, sub in per_protein_median.groupby('organism'):
        n = len(sub)
        record: dict[str, float | str | int] = {'organism': organism, 'n_proteins': int(n)}
        if n < 2:
            for variant in ('no', 'wc'):
                record[f'Tm_spearman_protein_{variant}'] = float('nan')
            record['Tm_spearman_protein_delta'] = float('nan')
        else:
            true_med = sub['Tm_true'].to_numpy()
            no_rho = float(spearmanr(true_med, sub['Tm_pred_no'].to_numpy()).statistic)
            wc_rho = float(spearmanr(true_med, sub['Tm_pred_wc'].to_numpy()).statistic)
            record['Tm_spearman_protein_no'] = no_rho
            record['Tm_spearman_protein_wc'] = wc_rho
            record['Tm_spearman_protein_delta'] = wc_rho - no_rho
        rows.append(record)
    return pd.DataFrame(rows).sort_values('Tm_spearman_protein_no').reset_index(drop=True)


def report_overall(metrics: dict, protein_spearman: dict) -> None:
    print('\n=== overall (162,268 rows) ===')
    print(f'{"target":<10s}  {"metric":<10s}  {"no_cond":>10s}  {"with_cond":>10s}  {"Δ":>10s}')
    for target in TARGETS:
        for metric in ('RMSE', 'MAE', 'R2', 'Spearman'):
            no_val = metrics[target]['no'][metric]
            wc_val = metrics[target]['wc'][metric]
            delta = metrics[target]['delta'][metric]
            label = 'Spearman_row' if metric == 'Spearman' else metric
            print(f'{target:<10s}  {label:<10s}  {no_val:>10.4f}  {wc_val:>10.4f}  {delta:>+10.4f}')
        block = protein_spearman[target]
        print(f'{target:<10s}  {"Spearman_p":<10s}  {block["no"]:>10.4f}  {block["wc"]:>10.4f}  '
              f'{block["delta"]:>+10.4f}  (n_proteins={int(block["n_proteins"])})')


def report_per_protein(per_protein: pd.DataFrame) -> None:
    print('\n=== per-protein paired (32,633 ≥ 2 row proteins) — Tm only ===')
    n = len(per_protein)
    n_improved = int((per_protein['Tm_delta_rmse'] < 0).sum())
    n_worse = int((per_protein['Tm_delta_rmse'] > 0).sum())
    n_zero_no = int((per_protein['Tm_pred_std_no'] <= PRED_VARIES_EPS).sum())
    n_zero_wc = int((per_protein['Tm_pred_std_wc'] <= PRED_VARIES_EPS).sum())
    print(f'  Δrmse < 0 (improved): {n_improved} ({n_improved / n:.1%})')
    print(f'  Δrmse > 0 (worse):    {n_worse} ({n_worse / n:.1%})')
    print(f'  pred_std ≈ 0 蛋白:    no_cond={n_zero_no} ({n_zero_no / n:.1%})  '
          f'with_cond={n_zero_wc} ({n_zero_wc / n:.1%})')
    print(f'  Δrmse percentile (°C):')
    for pct in PERCENTILES:
        val = float(np.nanpercentile(per_protein['Tm_delta_rmse'], pct))
        print(f'    p{pct:2d}  {val:+.4f}')


def report_per_organism(per_organism: pd.DataFrame) -> None:
    print('\n=== per-organism Tm (sorted by no_cond rmse_med ascending) ===')
    print(f'  {"organism":<35s}  {"n":>5s}  {"no_rmse":>8s}  {"wc_rmse":>8s}  '
          f'{"Δ":>7s}  {"no_var%":>7s}  {"wc_var%":>7s}')
    for _, row in per_organism.iterrows():
        n = int(row['n_proteins'])
        no_var_pct = row['Tm_n_varies_no'] / n * 100
        wc_var_pct = row['Tm_n_varies_wc'] / n * 100
        print(f'  {row["organism"]:<35s}  {n:>5d}  '
              f'{row["Tm_rmse_med_no"]:>8.3f}  {row["Tm_rmse_med_wc"]:>8.3f}  '
              f'{row["Tm_delta_rmse_med"]:>+7.3f}  {no_var_pct:>6.1f}%  {wc_var_pct:>6.1f}%')


def main() -> None:
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

    if not NO_COND.exists():
        raise FileNotFoundError(f'oof not found: {NO_COND}')
    if not WITH_COND.exists():
        raise FileNotFoundError(f'oof not found: {WITH_COND}')

    print('load paired oof predictions')
    paired = load_paired_rows()
    print(f'  paired rows: {len(paired)}, unique Protein ID: {paired["Protein ID"].nunique()}')

    metrics = overall_metrics(paired)
    per_protein_median = protein_level_medians(paired)
    protein_spearman = protein_level_spearman(per_protein_median)
    report_overall(metrics, protein_spearman)

    organism_protein_spearman = per_organism_protein_spearman(per_protein_median)
    print('\n=== per-organism Tm Spearman_protein (sorted by no_cond ascending) ===')
    print(f'  {"organism":<35s}  {"n":>5s}  {"no":>7s}  {"wc":>7s}  {"Δ":>7s}')
    for _, row in organism_protein_spearman.iterrows():
        print(f'  {row["organism"]:<35s}  {int(row["n_proteins"]):>5d}  '
              f'{row["Tm_spearman_protein_no"]:>7.3f}  {row["Tm_spearman_protein_wc"]:>7.3f}  '
              f'{row["Tm_spearman_protein_delta"]:>+7.3f}')

    per_protein = per_protein_paired(paired)
    print(f'\nper-protein (≥ 2 row): {len(per_protein)} proteins')
    report_per_protein(per_protein)

    per_organism = per_organism_paired(per_protein)
    report_per_organism(per_organism)

    delta_pct = delta_percentiles(per_protein)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    per_protein.to_csv(OUT_DIR / 'per_protein_paired.csv', index=False)
    per_organism.to_csv(OUT_DIR / 'per_organism_paired.csv', index=False)
    organism_protein_spearman.to_csv(
        OUT_DIR / 'per_organism_protein_spearman_Tm.csv', index=False)
    summary = {
        'sources': {
            'no_cond': str(NO_COND.relative_to(ROOT)).replace('\\', '/'),
            'with_cond': str(WITH_COND.relative_to(ROOT)).replace('\\', '/'),
        },
        'n_paired_rows': int(len(paired)),
        'n_proteins_ge_2_row': int(len(per_protein)),
        'overall': metrics,
        'protein_level_spearman': protein_spearman,
        'per_organism_protein_spearman_Tm': organism_protein_spearman.to_dict(orient='records'),
        'per_protein_delta_percentiles': delta_pct,
    }
    (OUT_DIR / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(f'\nwrote outputs under {OUT_DIR}')


if __name__ == '__main__':
    main()
