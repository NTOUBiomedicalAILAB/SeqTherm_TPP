"""Fit 4-parameter logistic (4PL) per row of raw_proteinGroups_meta.parquet.

f(T) = baseline + (plateau - baseline) / (1 + exp(-slope * (T - Tm)))

Adds 6 columns(覆寫舊值若已存在會 raise):
  fit_baseline, fit_plateau, fit_slope, fit_Tm, fit_R2, fit_status

QC status(優先序由上到下):
  - converge_fail            curve_fit 拋例外
  - r2_below_threshold       R^2 < 0.8
  - baseline_out_of_range    baseline ∉ [0.5, 2.0](per-curve normalized 後 ≈ 1)
  - slope_at_bound           slope ≥ 4.9(撞 upper 5.0,pcov 不可信)
  - plateau_at_bound         plateau ≥ 199(撞 upper 200)
  - tm_out_of_range          Tm 不在該 row 的 [TMT126 - 5, TMT131L + 5]
  - ok                       通過全部

平行化:joblib n_jobs=-1。312k row 預估 5–10 min。

執行:.venv/Scripts/python.exe src/scripts/fit_4pl.py
"""
from __future__ import annotations

import io
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[2]
PARQUET = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'

TEMP_COLS = ['TMT126', 'TMT127L', 'TMT127H', 'TMT128L', 'TMT128H',
             'TMT129L', 'TMT129H', 'TMT130L', 'TMT130H', 'TMT131L']
INTENSITY_COLS = [f'Reporter intensity {i}' for i in range(10)]

NEW_COLS = ['fit_baseline', 'fit_plateau', 'fit_slope', 'fit_Tm', 'fit_R2', 'fit_status']

BASELINE_BOUNDS = (0.0, 5.0)
PLATEAU_BOUNDS = (-1.0, 200.0)
SLOPE_BOUNDS = (0.001, 5.0)
TM_BOUNDS_MARGIN = 30.0      # 給 curve_fit 寬鬆,QC 用 ±5 收緊

R2_MIN = 0.8
BASELINE_MIN, BASELINE_MAX = 0.5, 2.0
SLOPE_AT_BOUND = 4.9
PLATEAU_AT_BOUND = 199.0
TM_QC_MARGIN = 5.0

CURVE_FIT_MAXFEV = 5000


def four_pl(temperature: np.ndarray, baseline: float, plateau: float,
            slope: float, tm: float) -> np.ndarray:
    return baseline + (plateau - baseline) / (1.0 + np.exp(-slope * (temperature - tm)))


def fit_single_curve(temperature: np.ndarray, intensity: np.ndarray,
                     t_min: float, t_max: float) -> tuple[float, float, float, float, float, str]:
    """回 (baseline, plateau, slope, Tm, R^2, status);失敗時前五項為 NaN。"""
    p0 = (intensity[0], intensity[-1], 1.0, float(np.median(temperature)))
    bounds = (
        [BASELINE_BOUNDS[0], PLATEAU_BOUNDS[0], SLOPE_BOUNDS[0], t_min - TM_BOUNDS_MARGIN],
        [BASELINE_BOUNDS[1], PLATEAU_BOUNDS[1], SLOPE_BOUNDS[1], t_max + TM_BOUNDS_MARGIN],
    )
    try:
        popt, _ = curve_fit(four_pl, temperature, intensity,
                            p0=p0, bounds=bounds, maxfev=CURVE_FIT_MAXFEV)
    except (RuntimeError, ValueError):
        return (np.nan, np.nan, np.nan, np.nan, np.nan, 'converge_fail')

    baseline, plateau, slope, tm = popt
    predicted = four_pl(temperature, *popt)
    ss_res = float(((intensity - predicted) ** 2).sum())
    ss_tot = float(((intensity - intensity.mean()) ** 2).sum())
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    return (float(baseline), float(plateau), float(slope), float(tm), float(r2),
            classify_qc(baseline, plateau, slope, tm, r2, t_min, t_max))


def classify_qc(baseline: float, plateau: float, slope: float, tm: float,
                r2: float, t_min: float, t_max: float) -> str:
    """QC 優先序見 module docstring。"""
    if r2 < R2_MIN:
        return 'r2_below_threshold'
    if not (BASELINE_MIN <= baseline <= BASELINE_MAX):
        return 'baseline_out_of_range'
    if slope >= SLOPE_AT_BOUND:
        return 'slope_at_bound'
    if plateau >= PLATEAU_AT_BOUND:
        return 'plateau_at_bound'
    if not (t_min - TM_QC_MARGIN <= tm <= t_max + TM_QC_MARGIN):
        return 'tm_out_of_range'
    return 'ok'


def report_audit(df: pd.DataFrame) -> None:
    print('\n=== fit_status overall ===')
    status_counts = Counter(df['fit_status'])
    total = len(df)
    for status, count in status_counts.most_common():
        print(f'  {status:25s} {count:>7d}  ({count / total * 100:5.2f}%)')

    print('\n=== fit_status × organism ===')
    pivot = df.groupby(['organism', 'fit_status']).size().unstack(fill_value=0)
    print(pivot.to_string())

    ok_mask = df['fit_status'] == 'ok'
    if not ok_mask.any():
        print('\n[warn] no rows passed QC')
        return
    print('\n=== ok rows: parameter distribution ===')
    print(df.loc[ok_mask, ['fit_baseline', 'fit_plateau', 'fit_slope', 'fit_Tm', 'fit_R2']]
          .describe(percentiles=[0.1, 0.5, 0.9]).to_string())

    print('\n=== fit_status × cv_fold(ok 比例)===')
    fold_pivot = df.groupby(['cv_fold', 'fit_status']).size().unstack(fill_value=0)
    fold_pivot['ok_pct'] = (fold_pivot.get('ok', 0) / fold_pivot.sum(axis=1) * 100).round(2)
    print(fold_pivot[['ok', 'ok_pct']].to_string() if 'ok' in fold_pivot.columns else fold_pivot.to_string())


def main() -> None:
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

    if not PARQUET.exists():
        raise FileNotFoundError(f'parquet not found: {PARQUET}')

    print(f'load parquet {PARQUET.name}')
    df = pd.read_parquet(PARQUET)
    print(f'  shape: {df.shape}')

    if any(col in df.columns for col in NEW_COLS):
        existing = [c for c in NEW_COLS if c in df.columns]
        raise ValueError(f'columns already present, restore from backup first: {existing}')

    temperatures = df[TEMP_COLS].to_numpy(dtype=float)
    intensities = df[INTENSITY_COLS].to_numpy(dtype=float)
    t_mins = temperatures[:, 0]
    t_maxs = temperatures[:, -1]

    print(f'\nfit per-row 4PL (n_jobs=-1, maxfev={CURVE_FIT_MAXFEV})')
    fitted = Parallel(n_jobs=-1, verbose=5)(
        delayed(fit_single_curve)(temperatures[i], intensities[i], t_mins[i], t_maxs[i])
        for i in range(len(df))
    )

    fitted_arr = np.array(fitted, dtype=object)
    df['fit_baseline'] = fitted_arr[:, 0].astype(float)
    df['fit_plateau'] = fitted_arr[:, 1].astype(float)
    df['fit_slope'] = fitted_arr[:, 2].astype(float)
    df['fit_Tm'] = fitted_arr[:, 3].astype(float)
    df['fit_R2'] = fitted_arr[:, 4].astype(float)
    df['fit_status'] = fitted_arr[:, 5].astype(str)

    report_audit(df)

    print(f'\nwrite parquet (now {df.shape[1]} cols)')
    df.to_parquet(PARQUET, index=False)
    size_mb = PARQUET.stat().st_size / 1024 / 1024
    print(f'  size: {size_mb:.1f} MB')


if __name__ == '__main__':
    main()
