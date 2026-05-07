"""3-param TPP sigmoid 試 fit:看 4PL 與 TPP 模型的 Tm 是否系統性差 ~1°C。

TPP package(Savitski et al. 2014, Childs et al. 2019)的 melt curve:
    f(T) = (1 − plateau) / (1 + exp(−(a/T − b))) + plateau
    參數:plateau, a, b(3 個);訊號假設首通道 = 1。
    Tm = a / b(closed-form,a/T − b = 0 處 fold fraction = 0.5)。

抽 paired_per_row.parquet 隨機 3000 row(seed=0),用 raw 10-channel
TMT 訊號重 fit TPP 3-param,跟既有 fit_Tm(4PL) 與 published_Tm 三方對比。
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[3]
PARQUET = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'
PAIRED = ROOT / 'src' / 'analysis' / 'published_Tm_comparison' / 'paired_per_row.parquet'
OUT_DIR = ROOT / 'src' / 'analysis' / 'published_Tm_comparison'

TEMP_COLS = ['TMT126', 'TMT127L', 'TMT127H', 'TMT128L', 'TMT128H',
             'TMT129L', 'TMT129H', 'TMT130L', 'TMT130H', 'TMT131L']
INTENSITY_COLS = [f'Reporter intensity {i}' for i in range(10)]

N_SAMPLE = 3000
SEED = 0
PLATEAU_BOUNDS = (-0.5, 1.5)
A_BOUNDS = (1.0, 1e6)
B_BOUNDS = (1e-3, 1e4)
CURVE_FIT_MAXFEV = 5000


def tpp_sigmoid(temperature: np.ndarray, plateau: float, a: float, b: float) -> np.ndarray:
    return (1.0 - plateau) / (1.0 + np.exp(-(a / temperature - b))) + plateau


def fit_tpp_single(temperature_C: np.ndarray, intensity: np.ndarray) -> tuple[float, float, float, float, float, str]:
    """回 (plateau, a, b, Tm_C, R2, status)。TPP 模型內部用 Kelvin。"""
    temperature_K = temperature_C + 273.15
    p0 = (float(intensity[-1]), 5000.0, 15.0)
    bounds = (
        [PLATEAU_BOUNDS[0], A_BOUNDS[0], B_BOUNDS[0]],
        [PLATEAU_BOUNDS[1], A_BOUNDS[1], B_BOUNDS[1]],
    )
    try:
        popt, _ = curve_fit(tpp_sigmoid, temperature_K, intensity,
                            p0=p0, bounds=bounds, maxfev=CURVE_FIT_MAXFEV)
    except (RuntimeError, ValueError):
        return (np.nan, np.nan, np.nan, np.nan, np.nan, 'converge_fail')

    plateau, a, b = popt
    if b <= 0:
        return (plateau, a, b, np.nan, np.nan, 'invalid_b')
    tm = a / b - 273.15  # 轉回 °C
    pred = tpp_sigmoid(temperature_K, *popt)
    ss_res = float(((intensity - pred) ** 2).sum())
    ss_tot = float(((intensity - intensity.mean()) ** 2).sum())
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return (float(plateau), float(a), float(b), float(tm), float(r2), 'ok')


def main() -> None:
    paired = pd.read_parquet(PAIRED)
    print(f'paired rows: {len(paired)}')

    rng = np.random.default_rng(SEED)
    sample_idx = rng.choice(len(paired), size=min(N_SAMPLE, len(paired)), replace=False)
    sample = paired.iloc[sample_idx].reset_index(drop=True)
    print(f'sampled: {len(sample)}')

    # join raw TMT intensity / temp 回去(用 source_file + Protein ID)
    raw = pd.read_parquet(PARQUET, columns=['source_file', 'Protein ID', *TEMP_COLS, *INTENSITY_COLS])
    sample = sample.merge(raw, on=['source_file', 'Protein ID'], how='left')
    print(f'after merge raw: {len(sample)} (some Protein ID 在同一 source_file 可能多 row,取首筆)')
    sample = sample.drop_duplicates(subset=['source_file', 'Protein ID'], keep='first').reset_index(drop=True)
    print(f'dedup: {len(sample)}')

    results: list[tuple[float, float, float, float, float, str]] = []
    for _, row in sample.iterrows():
        t = row[TEMP_COLS].to_numpy(dtype=np.float64)
        y = row[INTENSITY_COLS].to_numpy(dtype=np.float64)
        if not (np.isfinite(t).all() and np.isfinite(y).all()):
            results.append((np.nan, np.nan, np.nan, np.nan, np.nan, 'bad_input'))
            continue
        results.append(fit_tpp_single(t, y))

    fit_df = pd.DataFrame(results, columns=['tpp_plateau', 'tpp_a', 'tpp_b', 'tpp_Tm', 'tpp_R2', 'tpp_status'])
    out = pd.concat([sample[['source_file', 'Protein ID', 'ma_id', 'fit_Tm', 'fit_R2',
                              'published_Tm', 'pub_R2']], fit_df], axis=1)

    n_ok = int((out['tpp_status'] == 'ok').sum())
    print(f'\nTPP fit ok: {n_ok}/{len(out)}')

    ok = out[(out['tpp_status'] == 'ok') & out['published_Tm'].notna()
             & np.isfinite(out['tpp_Tm'])].reset_index(drop=True)
    print(f'paired ok with published: {len(ok)}')

    pub = ok['published_Tm'].to_numpy(dtype=np.float64)
    fit4 = ok['fit_Tm'].to_numpy(dtype=np.float64)
    fit3 = ok['tpp_Tm'].to_numpy(dtype=np.float64)

    def stats(label: str, est: np.ndarray, ref: np.ndarray) -> dict:
        d = est - ref
        return {
            'label': label, 'n': int(len(est)),
            'RMSE': float(np.sqrt((d ** 2).mean())),
            'MAE': float(np.abs(d).mean()),
            'bias_mean': float(d.mean()),
            'bias_std': float(d.std()),
            'bias_median': float(np.median(d)),
            'Pearson': float(np.corrcoef(est, ref)[0, 1]),
        }

    summary = {
        'config': {'n_sample_target': N_SAMPLE, 'seed': SEED, 'n_paired_ok': int(len(ok))},
        '4PL_vs_published': stats('4PL vs published', fit4, pub),
        '3param_TPP_vs_published': stats('3param TPP vs published', fit3, pub),
        '3param_TPP_vs_4PL': stats('3param TPP vs 4PL (paired delta)', fit3, fit4),
    }

    out.to_parquet(OUT_DIR / 'test_3param_fit.parquet', index=False)
    (OUT_DIR / 'test_3param_fit.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(f'wrote test_3param_fit.parquet / test_3param_fit.json')

    print('\n=== summary ===')
    print(f'{"comparison":<35} {"n":>5} {"RMSE":>7} {"MAE":>7} {"bias":>8} {"std":>7} {"med":>8} {"Pear":>6}')
    for k, v in summary.items():
        if k == 'config':
            continue
        print(f'{v["label"]:<35} {v["n"]:>5} {v["RMSE"]:>7.3f} {v["MAE"]:>7.3f} '
              f'{v["bias_mean"]:>+8.3f} {v["bias_std"]:>7.3f} {v["bias_median"]:>+8.3f} {v["Pearson"]:>6.3f}')


if __name__ == '__main__':
    main()
