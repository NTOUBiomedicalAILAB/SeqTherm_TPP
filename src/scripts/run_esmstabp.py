"""ESMStabP baseline: Random Forest 回歸 fit_Tm,5-fold CV 用我們的 group-aware cv_fold。

對標 external/ESMStabP(Ramos et al.)的 train.py 架構:
  feature = ESM2 t33 650M layer-33 mean-pool (1280) + [growth_temp, lysate, cell,
            thermophilic, nonThermophilic] (5)  → 1285 dim
  model   = sklearn.ensemble.RandomForestRegressor(default)

差別:
  - CV split 用 raw_proteinGroups_meta.parquet 的 cv_fold 欄(MMseqs group-aware,
    fold 之間 sequence identity ≤ 30%),不用他們 train.py 的隨機 KFold。
    這樣才能跟我們的 src/result/predict_4pl* 系列做 apples-to-apples 對比。
  - target 用 fit_Tm(我們 4PL fit 出的物理 Tm)而不是他們的 label_tm。
  - thermophilic / nonThermophilic 用 ESMStabP DeepStabP 訓練資料的閾值切:
    thermophilic = (ogt_C >= 70),nonThermophilic = (ogt_C <= 27)。

只跑 row-level(ESMStabP 原本就是 row-level training)。

執行:.venv/Scripts/python.exe src/scripts/run_esmstabp.py
"""
from __future__ import annotations

import io
import json
import sys
import time
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score

ROOT = Path(__file__).resolve().parents[2]
PARQUET = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'
EMBED_NPY = ROOT / 'src' / 'data' / 'proteinGroups_esm2_t33_650m.npy'
OUT_DIR = ROOT / 'src' / 'result' / 'esmstabp' / 'row_level'

THERMOPHILIC_OGT_THRESHOLD = 70.0  # ESMStabP DeepStabP 訓練資料中 thermophilic=1 的 OGT 都 = 70
NONTHERMOPHILIC_OGT_THRESHOLD = 27.0  # 同資料 nonThermophilic=1 的 OGT range 2-27
N_FOLDS = 5
RF_RANDOM_STATE = 42
RF_N_JOBS = -2  # sklearn 慣例:-2 = 全核心減一,留一個給 OS / 其他事


def derive_features(df: pd.DataFrame) -> pd.DataFrame:
    """從 raw parquet 衍生 ESMStabP 5 個 scalar feature。"""
    out = pd.DataFrame(index=df.index)
    out['growth_temp'] = df['ogt_C'].astype(float)
    out['lysate'] = (df['cells_or_lysate'] == 'lysate').astype(int)
    out['cell'] = (df['cells_or_lysate'] == 'cells').astype(int)
    out['thermophilic'] = (df['ogt_C'] >= THERMOPHILIC_OGT_THRESHOLD).astype(int)
    out['nonThermophilic'] = (df['ogt_C'] <= NONTHERMOPHILIC_OGT_THRESHOLD).astype(int)
    return out


def assemble_feature_matrix(embeddings: np.ndarray, scalars: pd.DataFrame) -> np.ndarray:
    """concat (n, 1280) embedding 與 5 個 scalar → (n, 1285) float32。"""
    if len(embeddings) != len(scalars):
        raise ValueError(f'embedding rows {len(embeddings)} != scalar rows {len(scalars)}')
    scalar_arr = scalars[['growth_temp', 'lysate', 'cell',
                          'thermophilic', 'nonThermophilic']].to_numpy(dtype=np.float32)
    return np.concatenate([embeddings.astype(np.float32), scalar_arr], axis=1)


def evaluate(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    res = y_pred - y_true
    return {
        'R2': float(r2_score(y_true, y_pred)),
        'RMSE': float(np.sqrt(mean_squared_error(y_true, y_pred))),
        'MAE': float(mean_absolute_error(y_true, y_pred)),
        'Pearson': float(pearsonr(y_true, y_pred).statistic),
        'Spearman': float(spearmanr(y_true, y_pred).statistic),
        'Tm_hit_2C': float((np.abs(res) <= 2.0).mean()),
        'Tm_hit_3C': float((np.abs(res) <= 3.0).mean()),
    }


def per_organism_metrics(y_true: np.ndarray, y_pred: np.ndarray,
                         organism: pd.Series) -> dict[str, dict[str, float]]:
    out: dict[str, dict[str, float]] = {}
    for org, mask in organism.groupby(organism).groups.items():
        idx = list(mask)
        if len(idx) < 2:
            continue
        out[str(org)] = {
            'n': len(idx),
            'Tm_R2': float(r2_score(y_true[idx], y_pred[idx])),
            'Tm_Spearman': float(spearmanr(y_true[idx], y_pred[idx]).statistic),
            'Tm_hit_2C': float((np.abs(y_pred[idx] - y_true[idx]) <= 2.0).mean()),
            'Tm_hit_3C': float((np.abs(y_pred[idx] - y_true[idx]) <= 3.0).mean()),
        }
    return out


def main() -> None:
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

    if not PARQUET.exists():
        raise FileNotFoundError(f'parquet not found: {PARQUET}')
    if not EMBED_NPY.exists():
        raise FileNotFoundError(f'ESM2 embedding npy not found: {EMBED_NPY}\n'
                                f'先跑 src/scripts/build_esm2_t33_embeddings.py')

    print(f'load parquet {PARQUET.name}')
    df = pd.read_parquet(PARQUET)
    print(f'  total rows: {len(df)}')

    ok_mask = df['fit_status'] == 'ok'
    df_ok = df[ok_mask].reset_index(drop=False)  # keep original_index in 'index'
    print(f'  fit_status=ok: {len(df_ok)} rows')

    print(f'\nload embeddings {EMBED_NPY.name}')
    embeddings_all = np.load(EMBED_NPY, mmap_mode='r')
    print(f'  shape: {embeddings_all.shape}')
    if len(embeddings_all) != len(df):
        raise ValueError(f'embedding rows {len(embeddings_all)} != parquet rows {len(df)}')

    embeddings_ok = np.asarray(embeddings_all[df_ok['index'].to_numpy()])
    print(f'  ok embeddings: shape={embeddings_ok.shape}')

    scalars = derive_features(df_ok)
    print('\nESMStabP scalar feature distribution (ok rows):')
    print(f'  growth_temp:        {scalars["growth_temp"].describe()[["min","max","mean"]].to_dict()}')
    print(f'  lysate=1 / cell=1:  {int(scalars["lysate"].sum())} / {int(scalars["cell"].sum())}')
    print(f'  thermophilic=1:     {int(scalars["thermophilic"].sum())} '
          f'(OGT >= {THERMOPHILIC_OGT_THRESHOLD})')
    print(f'  nonThermophilic=1:  {int(scalars["nonThermophilic"].sum())} '
          f'(OGT <= {NONTHERMOPHILIC_OGT_THRESHOLD})')

    X = assemble_feature_matrix(embeddings_ok, scalars)
    y = df_ok['fit_Tm'].to_numpy(dtype=np.float64)
    folds = df_ok['cv_fold'].to_numpy(dtype=int)
    print(f'\nfeature matrix: shape={X.shape} dtype={X.dtype}')
    print(f'target fit_Tm:  mean={y.mean():.2f} std={y.std():.2f} min={y.min():.2f} max={y.max():.2f}')

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 5-fold OOF — 用 cv_fold 欄(group-aware);per-fold checkpoint 支援續跑
    oof_pred = np.full(len(y), np.nan, dtype=np.float64)
    fold_metrics: list[dict] = []
    for fold in range(N_FOLDS):
        train_mask = folds != fold
        test_mask = folds == fold
        n_train = int(train_mask.sum())
        n_test = int(test_mask.sum())
        model_path = OUT_DIR / f'model_fold_{fold}.joblib'
        pred_path = OUT_DIR / f'oof_pred_fold_{fold}.npy'

        if model_path.exists() and pred_path.exists():
            pred = np.load(pred_path)
            if len(pred) != n_test:
                raise ValueError(f'fold {fold} cached pred length {len(pred)} != n_test {n_test}'
                                 f' — possible cv_fold change, delete checkpoint to re-run')
            oof_pred[test_mask] = pred
            fold_eval = evaluate(y[test_mask], pred)
            fold_eval['fold'] = fold
            fold_eval['n_test'] = n_test
            fold_metrics.append(fold_eval)
            print(f'\n--- outer fold {fold} [resumed from checkpoint] (n_test={n_test}) ---')
            print(f'  R²={fold_eval["R2"]:.4f}  RMSE={fold_eval["RMSE"]:.4f}  '
                  f'Spearman={fold_eval["Spearman"]:.4f}  hit_2C={fold_eval["Tm_hit_2C"]:.3f}')
            continue

        print(f'\n--- outer fold {fold} (train={n_train}, test={n_test}) ---', flush=True)

        t0 = time.time()
        rf = RandomForestRegressor(random_state=RF_RANDOM_STATE, n_jobs=RF_N_JOBS, verbose=1)
        rf.fit(X[train_mask], y[train_mask])
        elapsed = time.time() - t0
        print(f'  RF fit done in {elapsed/60:.1f} min', flush=True)

        pred = rf.predict(X[test_mask])
        oof_pred[test_mask] = pred

        # 先寫 checkpoint(model + 該 fold 的 prediction),再算 metrics
        joblib.dump(rf, model_path)
        np.save(pred_path, pred)

        fold_eval = evaluate(y[test_mask], pred)
        fold_eval['fold'] = fold
        fold_eval['n_test'] = n_test
        fold_metrics.append(fold_eval)
        print(f'  R²={fold_eval["R2"]:.4f}  RMSE={fold_eval["RMSE"]:.4f}  '
              f'Spearman={fold_eval["Spearman"]:.4f}  hit_2C={fold_eval["Tm_hit_2C"]:.3f}', flush=True)

    # 整體 OOF metrics
    overall_eval = evaluate(y, oof_pred)
    overall_per_organism = per_organism_metrics(y, oof_pred, df_ok['organism'])

    print('\n=== overall OOF metrics ===')
    for k, v in overall_eval.items():
        print(f'  {k}: {v:.4f}')

    # 寫 oof predictions
    oof_df = pd.DataFrame({
        'Protein ID': df_ok['Protein ID'].values,
        'organism': df_ok['organism'].values,
        'outer_fold': folds,
        'Tm_true': y,
        'Tm_pred': oof_pred.astype(np.float32),
    })
    oof_df.to_parquet(OUT_DIR / 'oof_predictions.parquet', index=False)
    print(f'\nwrote {OUT_DIR / "oof_predictions.parquet"}')

    # 寫 metrics.json
    metrics = {
        'config': {
            'backbone': 'esm2_t33_650M_UR50D layer-33 mean-pool',
            'feature_dim': int(X.shape[1]),
            'embedding_dim': int(embeddings_ok.shape[1]),
            'scalar_features': ['growth_temp', 'lysate', 'cell', 'thermophilic', 'nonThermophilic'],
            'thermophilic_ogt_threshold': THERMOPHILIC_OGT_THRESHOLD,
            'nonthermophilic_ogt_threshold': NONTHERMOPHILIC_OGT_THRESHOLD,
            'model': 'sklearn.ensemble.RandomForestRegressor(default)',
            'cv': 'parquet cv_fold (MMseqs group-aware 5-fold)',
            'n_folds': N_FOLDS,
            'rf_random_state': RF_RANDOM_STATE,
        },
        'n_train_eval_rows': int(len(y)),
        'per_target': {'Tm': overall_eval},
        'Tm_hit_2C': overall_eval['Tm_hit_2C'],
        'Tm_hit_3C': overall_eval['Tm_hit_3C'],
        'per_fold': fold_metrics,
        'per_organism': overall_per_organism,
    }
    (OUT_DIR / 'metrics.json').write_text(json.dumps(metrics, indent=2), encoding='utf-8')
    print(f'wrote {OUT_DIR / "metrics.json"}')


if __name__ == '__main__':
    main()
