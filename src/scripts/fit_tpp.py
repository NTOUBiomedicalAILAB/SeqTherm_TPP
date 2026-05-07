"""Fit 3-param TPP sigmoid per row of raw_proteinGroups_meta.parquet。

對應 Savitski et al. 2014 / Bioconductor TPP package 的 melt curve(內部用 Kelvin):
    f(T_K) = (1 - plateau) / (1 + exp(-(a/T_K - b))) + plateau
    Tm_K = a / b(closed-form,a/T_K - b = 0 處 fold fraction = (1+plateau)/2)

加 6 欄(已存在則 raise):
  tpp_plateau, tpp_a, tpp_b, tpp_Tm, tpp_R2, tpp_status

QC status 優先序(對齊 fit_4pl.py 哲學):
  - converge_fail        curve_fit 拋例外
  - r2_below_threshold   R^2 < 0.8
  - plateau_out_of_range plateau ∉ [-0.3, 1.3]
  - b_at_bound           b ≥ 999 或 ≤ 0.002(撞 [0.001, 1000])
  - tm_out_of_range      Tm 不在 [TMT126 - 5, TMT131L + 5]
  - ok

執行:.venv/Scripts/python.exe src/scripts/fit_tpp.py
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

NEW_COLS = ['tpp_plateau', 'tpp_a', 'tpp_b', 'tpp_Tm', 'tpp_R2', 'tpp_status']

PLATEAU_BOUNDS = (-0.5, 1.5)
A_BOUNDS = (1.0, 1e6)
B_BOUNDS = (1e-3, 1e3)

R2_MIN = 0.8
PLATEAU_MIN, PLATEAU_MAX = -0.3, 1.3
B_AT_BOUND_HIGH = 999.0
B_AT_BOUND_LOW = 0.002
TM_QC_MARGIN = 5.0

CURVE_FIT_MAXFEV = 5000


def tpp_sigmoid_K(temperature_K: np.ndarray, plateau: float, a: float, b: float) -> np.ndarray:
    return (1.0 - plateau) / (1.0 + np.exp(-(a / temperature_K - b))) + plateau


def fit_single_curve(temperature_C: np.ndarray, intensity: np.ndarray,
                     t_min: float, t_max: float) -> tuple[float, float, float, float, float, str]:
    """回 (plateau, a, b, Tm_C, R^2, status);失敗時前五項為 NaN。"""
    temperature_K = temperature_C + 273.15
    p0 = (float(intensity[-1]), 5000.0, 15.0)
    bounds = (
        [PLATEAU_BOUNDS[0], A_BOUNDS[0], B_BOUNDS[0]],
        [PLATEAU_BOUNDS[1], A_BOUNDS[1], B_BOUNDS[1]],
    )
    try:
        popt, _ = curve_fit(tpp_sigmoid_K, temperature_K, intensity,
                            p0=p0, bounds=bounds, maxfev=CURVE_FIT_MAXFEV)
    except (RuntimeError, ValueError):
        return (np.nan, np.nan, np.nan, np.nan, np.nan, 'converge_fail')

    plateau, a, b = popt
    if b <= 0:
        return (float(plateau), float(a), float(b), np.nan, np.nan, 'invalid_b')
    tm_C = float(a / b - 273.15)
    pred = tpp_sigmoid_K(temperature_K, *popt)
    ss_res = float(((intensity - pred) ** 2).sum())
    ss_tot = float(((intensity - intensity.mean()) ** 2).sum())
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return (float(plateau), float(a), float(b), tm_C, float(r2),
            classify_qc(plateau, b, tm_C, r2, t_min, t_max))


def classify_qc(plateau: float, b: float, tm: float, r2: float,
                t_min: float, t_max: float) -> str:
    if r2 < R2_MIN:
        return 'r2_below_threshold'
    if not (PLATEAU_MIN <= plateau <= PLATEAU_MAX):
        return 'plateau_out_of_range'
    if b >= B_AT_BOUND_HIGH or b <= B_AT_BOUND_LOW:
        return 'b_at_bound'
    if not (t_min - TM_QC_MARGIN <= tm <= t_max + TM_QC_MARGIN):
        return 'tm_out_of_range'
    return 'ok'


def report_audit(df: pd.DataFrame) -> None:
    print('\n=== tpp_status overall ===')
    counts = Counter(df['tpp_status'])
    total = len(df)
    for status, count in counts.most_common():
        print(f'  {status:25s} {count:>7d}  ({count / total * 100:5.2f}%)')

    print('\n=== tpp_status × organism ===')
    pivot = df.groupby(['organism', 'tpp_status']).size().unstack(fill_value=0)
    print(pivot.to_string())

    ok_mask = df['tpp_status'] == 'ok'
    if not ok_mask.any():
        print('\n[warn] no rows passed QC')
        return
    print('\n=== ok rows: parameter distribution ===')
    print(df.loc[ok_mask, ['tpp_plateau', 'tpp_a', 'tpp_b', 'tpp_Tm', 'tpp_R2']]
          .describe(percentiles=[0.1, 0.5, 0.9]).to_string())

    # 跟 fit_Tm 對照(若存在)
    if 'fit_Tm' in df.columns and 'fit_status' in df.columns:
        both = df[(df['tpp_status'] == 'ok') & (df['fit_status'] == 'ok')]
        if len(both):
            d = both['tpp_Tm'].to_numpy() - both['fit_Tm'].to_numpy()
            print(f'\n=== ok ∩ fit_status==ok (n={len(both)}): tpp_Tm − fit_Tm ===')
            print(f'  mean={d.mean():+.3f}  std={d.std():.3f}  median={np.median(d):+.3f}')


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

    print(f'\nfit per-row TPP 3-param (n_jobs=-1, maxfev={CURVE_FIT_MAXFEV})')
    fitted = Parallel(n_jobs=-1, verbose=5)(
        delayed(fit_single_curve)(temperatures[i], intensities[i], t_mins[i], t_maxs[i])
        for i in range(len(df))
    )

    fitted_arr = np.array(fitted, dtype=object)
    df['tpp_plateau'] = fitted_arr[:, 0].astype(float)
    df['tpp_a'] = fitted_arr[:, 1].astype(float)
    df['tpp_b'] = fitted_arr[:, 2].astype(float)
    df['tpp_Tm'] = fitted_arr[:, 3].astype(float)
    df['tpp_R2'] = fitted_arr[:, 4].astype(float)
    df['tpp_status'] = fitted_arr[:, 5].astype(str)

    report_audit(df)

    print(f'\nwrite parquet (now {df.shape[1]} cols)')
    df.to_parquet(PARQUET, index=False)
    size_mb = PARQUET.stat().st_size / 1024 / 1024
    print(f'  size: {size_mb:.1f} MB')


if __name__ == '__main__':
    main()
