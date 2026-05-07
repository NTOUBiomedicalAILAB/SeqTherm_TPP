"""Train ESM-C 600M embedding -> melt-curve 參數的回歸模型,5-fold + Optuna per fold。

支援兩種 target set(`--target-set`):
  - 4pl: 4 個參數 (fit_baseline / fit_plateau / fit_slope / fit_Tm),Huber loss on Tm。
         QC 用 fit_status,Tm 是直接 target,從 column 取。
  - tpp: 3 個參數 (tpp_plateau / tpp_a / tpp_b,Savitski 2014 三參數),全 MSE loss(z-space)。
         QC 用 tpp_status,Tm = a/b - 273.15,在 metrics 階段從 a/b 推。

Pipeline:
  1. 載入 parquet + .npy,篩 <qc_col>='ok',兩種粒度(row-level / protein-level)分別處理
  2. 對 N target 套 transform:`log_idx` 對應的 col 先 log 再 z-score、其餘直接 z-score
     (標準化 stats 在每個 outer fold 的訓練子集計算)
  3. 5-fold outer CV;每 outer fold:
     - inner_val = (outer + 1) % 5,用作 Optuna 的 val
     - Optuna n_trials=50 minimize val total loss,TPESampler + MedianPruner
     - 用 best_params 重訓 on (cv_fold != outer),inner val 給 early stopping
     - 預測 cv_fold == outer → OOF
  4. Loss:Huber(δ=1.0) on `huber_idx` 的 target + MSE on others;等權加總(z-space)
  5. eval:per-target R²/RMSE/MAE,Tm 2°C / 3°C hit rate,per-organism breakdown

執行:.venv/Scripts/python.exe src/scripts/train_curve_predictor.py [--target-set 4pl|tpp] ...
"""
from __future__ import annotations

import argparse
import io
import json
import sys
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Callable

import numpy as np
import optuna
import pandas as pd
import torch
from optuna.pruners import MedianPruner
from optuna.samplers import TPESampler
from scipy.stats import spearmanr
from torch import nn

ROOT = Path(__file__).resolve().parents[2]
PARQUET = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'
EMBEDDING_NPY = ROOT / 'src' / 'data' / 'proteinGroups_esmc600m.npy'

LOG_FLOOR = 1e-3       # log 前 clamp 下限,給可能 ≤ 0 的參數(如 4PL plateau)

N_FOLDS = 5
N_OPTUNA_TRIALS = 50
MAX_EPOCHS = 100
EARLY_STOP_PATIENCE = 10
PRUNE_WARMUP = 5
SEED = 42

DEVICE = torch.device('cuda' if torch.cuda.is_available() else 'cpu')


# ---------- target set 抽象 ----------


@dataclass(frozen=True)
class TargetSet:
    """一個 melt-curve 參數化方案。

    cols          : parquet column 名(順序就是 model 輸出順序)
    short_names   : 印給 metrics / output schema 的短名
    log_idx       : 哪幾個 index 在 z-score 前先取 log(處理量級分布廣的參數)
    huber_idx     : 哪幾個 index 用 Huber loss(δ=1.0);其他用 MSE。z-space。
    qc_col        : parquet 上的 QC status 欄,'ok' 為 pass
    tm_idx        : Tm 是不是直接的 target;若是,給 index;若不是(例如 TPP 從 a/b 推),None
    derive_tm     : 當 tm_idx is None 時,從 raw target 矩陣 (N, K) 推 Tm 的 callable
    """
    name: str
    cols: tuple[str, ...]
    short_names: tuple[str, ...]
    log_idx: tuple[int, ...]
    huber_idx: tuple[int, ...]
    qc_col: str
    tm_idx: int | None
    derive_tm: Callable[[np.ndarray], np.ndarray] | None = None

    @property
    def n_targets(self) -> int:
        return len(self.cols)

    def is_log(self, i: int) -> bool:
        return i in self.log_idx

    def extract_tm(self, raw_targets: np.ndarray) -> np.ndarray:
        """從 raw target 矩陣取 Tm(直接 column 或推導)。"""
        if self.tm_idx is not None:
            return raw_targets[:, self.tm_idx].astype(np.float64)
        if self.derive_tm is None:
            raise ValueError(f'{self.name}: tm_idx is None but derive_tm not set')
        return self.derive_tm(raw_targets).astype(np.float64)


def _derive_tm_tpp(raw_targets: np.ndarray) -> np.ndarray:
    """TPP 3-param: Tm_C = a/b - 273.15 (a 在 col 1, b 在 col 2)."""
    return raw_targets[:, 1] / raw_targets[:, 2] - 273.15


TARGET_SETS: dict[str, TargetSet] = {
    '4pl': TargetSet(
        name='4pl',
        cols=('fit_baseline', 'fit_plateau', 'fit_slope', 'fit_Tm'),
        short_names=('baseline', 'plateau', 'slope', 'Tm'),
        log_idx=(1, 2),       # plateau, slope
        huber_idx=(3,),       # Tm
        qc_col='fit_status',
        tm_idx=3,
        derive_tm=None,
    ),
    'tpp': TargetSet(
        name='tpp',
        cols=('tpp_plateau', 'tpp_a', 'tpp_b'),
        short_names=('plateau', 'a', 'b'),
        log_idx=(1, 2),       # a, b 跨 4-5 量級
        huber_idx=(),         # Tm 不是直接 target,loss 全 MSE
        qc_col='tpp_status',
        tm_idx=None,
        derive_tm=_derive_tm_tpp,
    ),
}


# 由 main() 在啟動時設定;helper functions 讀取(避免層層傳遞)
_TARGET_SET: TargetSet | None = None


def target_set() -> TargetSet:
    if _TARGET_SET is None:
        raise RuntimeError('target_set 未設定;main() 應呼叫 _set_target_set 後再進 pipeline')
    return _TARGET_SET


def _set_target_set(ts: TargetSet) -> None:
    global _TARGET_SET
    _TARGET_SET = ts


# ---------- target transform ----------


@dataclass
class TargetStats:
    """每個 target 的 mean/std,反 transform 用。

    - Non-residual mode:`organism_means` 為 None;`mean`/`std` 是 z-score 用全域統計
    - Residual mode:`organism_means[org]` 是 per-organism 的 (log-if-applicable) 空間平均;
      `mean` 全 0、`std` 是殘差的全域標準差
    """
    mean: list[float]
    std: list[float]
    log_mask: list[bool]
    organism_means: dict[str, list[float]] | None = None


def log_if_applicable(targets: np.ndarray) -> np.ndarray:
    out = targets.astype(np.float64).copy()
    ts = target_set()
    for i in range(ts.n_targets):
        if ts.is_log(i):
            out[:, i] = np.log(np.maximum(out[:, i], LOG_FLOOR))
    return out


def fit_target_stats(targets: np.ndarray, organisms: np.ndarray | None = None) -> TargetStats:
    """targets: (N, K) 原始 target;organisms 給就走 residual mode。"""
    log_targets = log_if_applicable(targets)
    ts = target_set()
    log_mask = [ts.is_log(i) for i in range(ts.n_targets)]
    if organisms is None:
        return TargetStats(
            mean=log_targets.mean(axis=0).tolist(),
            std=log_targets.std(axis=0).tolist(),
            log_mask=log_mask,
        )
    organism_means = {}
    residuals = log_targets.copy()
    for org in np.unique(organisms):
        org_mask = organisms == org
        per_org_mean = log_targets[org_mask].mean(axis=0)
        organism_means[org] = per_org_mean.tolist()
        residuals[org_mask] -= per_org_mean
    return TargetStats(
        mean=[0.0] * ts.n_targets,
        std=residuals.std(axis=0).tolist(),
        log_mask=log_mask,
        organism_means=organism_means,
    )


def transform_targets(targets: np.ndarray, stats: TargetStats,
                      organisms: np.ndarray | None = None) -> np.ndarray:
    """raw target → z-space(residual mode 時先扣 organism mean)。"""
    out = log_if_applicable(targets)
    if stats.organism_means is not None:
        if organisms is None:
            raise ValueError('residual mode 需要 organisms 對應 row')
        for org, per_org_mean in stats.organism_means.items():
            org_mask = organisms == org
            out[org_mask] -= np.array(per_org_mean)
    out = (out - np.array(stats.mean)) / np.array(stats.std)
    return out.astype(np.float32)


def inverse_transform_targets(z_targets: np.ndarray, stats: TargetStats,
                              organisms: np.ndarray | None = None) -> np.ndarray:
    """z-space → raw 參數(residual mode 加回 organism mean)。"""
    out = z_targets.astype(np.float64) * np.array(stats.std) + np.array(stats.mean)
    if stats.organism_means is not None:
        if organisms is None:
            raise ValueError('residual mode 需要 organisms 對應 row')
        for org, per_org_mean in stats.organism_means.items():
            org_mask = organisms == org
            out[org_mask] += np.array(per_org_mean)
    ts = target_set()
    for i in range(ts.n_targets):
        if ts.is_log(i):
            out[:, i] = np.exp(out[:, i])
    return out.astype(np.float32)


# ---------- model ----------


class MlpPredictor(nn.Module):
    """Shared trunk + per-param head(數量 = target_set().n_targets)。"""

    def __init__(self, input_dim: int, n_layers: int, hidden_dim: int, dropout: float):
        super().__init__()
        n_targets = target_set().n_targets
        trunk_layers: list[nn.Module] = []
        prev_dim = input_dim
        for _ in range(n_layers):
            trunk_layers.extend([
                nn.Linear(prev_dim, hidden_dim),
                nn.ReLU(),
                nn.Dropout(dropout),
            ])
            prev_dim = hidden_dim
        self.trunk = nn.Sequential(*trunk_layers)
        self.heads = nn.ModuleList([
            nn.Sequential(nn.Linear(prev_dim, 64), nn.ReLU(), nn.Linear(64, 1))
            for _ in range(n_targets)
        ])

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        shared = self.trunk(x)
        per_head = [head(shared) for head in self.heads]
        return torch.cat(per_head, dim=1)        # (B, K)


# ---------- loss ----------


def compute_loss(predictions: torch.Tensor, targets: torch.Tensor) -> torch.Tensor:
    """Huber on `huber_idx` 的 target + MSE on 其他;等權加總(z-space)。"""
    ts = target_set()
    losses = []
    for i in range(ts.n_targets):
        if i in ts.huber_idx:
            losses.append(nn.functional.huber_loss(predictions[:, i], targets[:, i], delta=1.0))
        else:
            losses.append(nn.functional.mse_loss(predictions[:, i], targets[:, i]))
    return torch.stack(losses).sum()


# ---------- training ----------


@dataclass
class TrialParams:
    n_layers: int
    hidden_dim: int
    dropout: float
    lr: float
    weight_decay: float
    batch_size: int


def sample_trial_params(trial: optuna.Trial) -> TrialParams:
    return TrialParams(
        n_layers=trial.suggest_int('n_layers', 1, 3),
        hidden_dim=trial.suggest_int('hidden_dim', 128, 1024, log=True),
        dropout=trial.suggest_float('dropout', 0.0, 0.5),
        lr=trial.suggest_float('lr', 1e-5, 1e-2, log=True),
        weight_decay=trial.suggest_float('weight_decay', 1e-6, 1e-2, log=True),
        batch_size=trial.suggest_categorical('batch_size', [512, 1024, 2048, 4096, 8192]),
    )


def iterate_gpu_batches(features: torch.Tensor, targets: torch.Tensor, batch_size: int,
                        shuffle: bool, generator: torch.Generator | None):
    """Direct tensor 索引 batching;features/targets 已在 GPU,免 CPU↔GPU 傳輸。"""
    n_samples = features.size(0)
    if shuffle:
        permutation = torch.randperm(n_samples, device=features.device, generator=generator)
    else:
        permutation = torch.arange(n_samples, device=features.device)
    for start in range(0, n_samples, batch_size):
        idx = permutation[start:start + batch_size]
        yield features[idx], targets[idx]


def train_with_early_stopping(model: nn.Module,
                              features_train: torch.Tensor, targets_train: torch.Tensor,
                              features_val: torch.Tensor, targets_val: torch.Tensor,
                              params: TrialParams, max_epochs: int, patience: int,
                              trial: optuna.Trial | None) -> float:
    """訓練到 early stopping;回最佳 val loss(z-space sum)。trial 非 None 時做 Optuna pruning。
    所有 tensor 假設已在 GPU。"""
    optimizer = torch.optim.Adam(model.parameters(), lr=params.lr, weight_decay=params.weight_decay)
    generator = torch.Generator(device=features_train.device).manual_seed(SEED)
    best_val_loss = float('inf')
    epochs_without_improve = 0

    for epoch in range(max_epochs):
        model.train()
        for batch_features, batch_targets in iterate_gpu_batches(
                features_train, targets_train, params.batch_size, shuffle=True, generator=generator):
            optimizer.zero_grad(set_to_none=True)
            predictions = model(batch_features)
            loss = compute_loss(predictions, batch_targets)
            loss.backward()
            optimizer.step()

        val_loss = evaluate_loss(model, features_val, targets_val, params.batch_size)
        if trial is not None:
            trial.report(val_loss, step=epoch)
            if trial.should_prune():
                raise optuna.TrialPruned()

        if val_loss < best_val_loss - 1e-6:
            best_val_loss = val_loss
            epochs_without_improve = 0
        else:
            epochs_without_improve += 1
            if epochs_without_improve >= patience:
                break

    return best_val_loss


@torch.no_grad()
def evaluate_loss(model: nn.Module, features: torch.Tensor, targets: torch.Tensor,
                  batch_size: int) -> float:
    model.eval()
    total_loss = 0.0
    n_samples = 0
    for batch_features, batch_targets in iterate_gpu_batches(
            features, targets, batch_size, shuffle=False, generator=None):
        predictions = model(batch_features)
        total_loss += compute_loss(predictions, batch_targets).item() * batch_features.size(0)
        n_samples += batch_features.size(0)
    return total_loss / max(n_samples, 1)


@torch.no_grad()
def predict(model: nn.Module, features: torch.Tensor, batch_size: int = 4096) -> np.ndarray:
    model.eval()
    out_chunks = []
    for start in range(0, features.size(0), batch_size):
        out_chunks.append(model(features[start:start + batch_size]).cpu().numpy())
    return np.concatenate(out_chunks, axis=0)


# ---------- per-fold pipeline ----------


@dataclass
class FoldArtifacts:
    best_params: dict
    target_stats: TargetStats
    oof_predictions_z: np.ndarray
    oof_indices: np.ndarray
    model_state: dict


def make_objective(features_train: torch.Tensor, targets_train: torch.Tensor,
                   features_val: torch.Tensor, targets_val: torch.Tensor):
    input_dim = features_train.size(1)
    def objective(trial: optuna.Trial) -> float:
        torch.manual_seed(SEED + trial.number)
        params = sample_trial_params(trial)
        model = MlpPredictor(input_dim, params.n_layers, params.hidden_dim,
                             params.dropout).to(DEVICE)
        return train_with_early_stopping(model, features_train, targets_train,
                                         features_val, targets_val,
                                         params, MAX_EPOCHS, EARLY_STOP_PATIENCE, trial)
    return objective


def to_gpu(array: np.ndarray) -> torch.Tensor:
    return torch.from_numpy(array.astype(np.float32)).to(DEVICE)


def run_outer_fold(outer_fold: int, embeddings: np.ndarray, raw_targets: np.ndarray,
                   cv_folds: np.ndarray, organisms: np.ndarray | None,
                   n_trials: int, max_epochs: int) -> FoldArtifacts:
    """單一 outer fold:Optuna HPO → best params 重訓 → OOF predict。
    organisms 給就走 residual mode(per-organism mean 從 train 算,後續扣/加)。"""
    inner_val_fold = (outer_fold + 1) % N_FOLDS
    train_mask_inner = (cv_folds != outer_fold) & (cv_folds != inner_val_fold)
    val_mask = cv_folds == inner_val_fold
    test_mask = cv_folds == outer_fold

    organisms_train = organisms[train_mask_inner] if organisms is not None else None
    target_stats = fit_target_stats(raw_targets[train_mask_inner], organisms_train)
    targets_z_full = transform_targets(raw_targets, target_stats, organisms)

    print(f'  HPO: train={train_mask_inner.sum()} val={val_mask.sum()} test={test_mask.sum()}')
    # 一次把整 fold 用到的張量推到 GPU,後續 trial 直接索引
    features_train_gpu = to_gpu(embeddings[train_mask_inner])
    targets_train_gpu = to_gpu(targets_z_full[train_mask_inner])
    features_val_gpu = to_gpu(embeddings[val_mask])
    targets_val_gpu = to_gpu(targets_z_full[val_mask])

    study = optuna.create_study(
        direction='minimize',
        sampler=TPESampler(seed=SEED),
        pruner=MedianPruner(n_warmup_steps=PRUNE_WARMUP),
    )
    study.optimize(
        make_objective(features_train_gpu, targets_train_gpu, features_val_gpu, targets_val_gpu),
        n_trials=n_trials,
    )
    best_params = study.best_params
    print(f'  best params: {best_params}  best val loss: {study.best_value:.4f}')

    # 重訓:final train 仍用 train_mask_inner(3 folds),inner val 留給 early stopping。
    # 不讓 outer test 出現在 val signal,以維持 OOF honest(原本把 inner_val 也納入 train、
    # 用 outer test 當 val 會造成「訓練長度被 test loss 決定」的 leakage)
    torch.manual_seed(SEED)
    final_model = MlpPredictor(embeddings.shape[1], best_params['n_layers'],
                               best_params['hidden_dim'], best_params['dropout']).to(DEVICE)
    features_test_gpu = to_gpu(embeddings[test_mask])
    train_with_early_stopping(
        final_model, features_train_gpu, targets_train_gpu,
        features_val_gpu, targets_val_gpu,
        TrialParams(n_layers=best_params['n_layers'], hidden_dim=best_params['hidden_dim'],
                    dropout=best_params['dropout'], lr=best_params['lr'],
                    weight_decay=best_params['weight_decay'], batch_size=best_params['batch_size']),
        max_epochs=max_epochs, patience=EARLY_STOP_PATIENCE, trial=None,
    )

    oof_z = predict(final_model, features_test_gpu, batch_size=4096)
    final_target_stats = target_stats   # train_mask_inner 已涵蓋,沿用同一份 stats
    del features_train_gpu, targets_train_gpu, features_val_gpu, targets_val_gpu, features_test_gpu
    torch.cuda.empty_cache()

    return FoldArtifacts(
        best_params=best_params,
        target_stats=final_target_stats,
        oof_predictions_z=oof_z,
        oof_indices=np.where(test_mask)[0],
        model_state={k: v.cpu() for k, v in final_model.state_dict().items()},
    )


# ---------- granularity-level orchestration ----------


CONDITION_COLS = ['strain_tissue', 'cells_or_lysate', 'lysis_conditions']


def encode_condition_features(df_ok: pd.DataFrame) -> np.ndarray:
    """三個條件欄 → one-hot,串成一個 (N, K) float32 array。
    cardinality 小(26+2+2=30 上下),整個 df_ok fit 即可(每個 fold 都見過所有值)。"""
    one_hot_blocks = [pd.get_dummies(df_ok[col], prefix=col, dtype=np.float32).to_numpy()
                      for col in CONDITION_COLS]
    return np.concatenate(one_hot_blocks, axis=1)


def load_row_level(use_conditions: bool = False
                   ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, pd.DataFrame]:
    """回 (features, raw_targets, cv_folds, parquet_row_indices, df_ok)。
    use_conditions=True 時 features = ESM-C ⨁ one-hot(strain_tissue / cells_or_lysate / lysis_conditions)。
    QC 欄與 target 欄取自當前 target_set()。"""
    ts = target_set()
    df = pd.read_parquet(PARQUET)
    ok_mask = df[ts.qc_col] == 'ok'
    ok_indices = np.where(ok_mask)[0]

    embeddings_full = np.load(EMBEDDING_NPY)
    embeddings = embeddings_full[ok_indices]
    raw_targets = df.loc[ok_mask, list(ts.cols)].to_numpy(dtype=np.float64)
    cv_folds = df.loc[ok_mask, 'cv_fold'].to_numpy(dtype=np.int64)
    df_ok = df.loc[ok_mask].reset_index(drop=True)

    if use_conditions:
        condition_features = encode_condition_features(df_ok)
        features = np.concatenate([embeddings, condition_features.astype(np.float32)], axis=1)
        print(f'  condition features: {condition_features.shape[1]} one-hot dims '
              f'(strain_tissue {df_ok["strain_tissue"].nunique()}, '
              f'cells_or_lysate {df_ok["cells_or_lysate"].nunique()}, '
              f'lysis_conditions {df_ok["lysis_conditions"].nunique()})')
    else:
        features = embeddings
    return features, raw_targets, cv_folds, ok_indices, df_ok


def aggregate_protein_level(embeddings: np.ndarray, raw_targets: np.ndarray,
                            cv_folds: np.ndarray, df_ok: pd.DataFrame
                            ) -> tuple[np.ndarray, np.ndarray, np.ndarray, pd.DataFrame]:
    """同 Protein ID collapse:取中位數 target,任一 row 的 embedding(同序列必同 emb)、
    cv_fold(group-aware)。"""
    ts = target_set()
    df_with_targets = df_ok[['Protein ID', 'organism', 'cv_fold']].copy()
    for i, col in enumerate(ts.cols):
        df_with_targets[col] = raw_targets[:, i]
    df_with_targets['_row_in_ok'] = np.arange(len(df_with_targets))

    aggregated = (df_with_targets
                  .groupby('Protein ID', as_index=False, sort=False)
                  .agg({**{col: 'median' for col in ts.cols},
                        'cv_fold': 'first',
                        'organism': 'first',
                        '_row_in_ok': 'first'}))
    aggregated_embeddings = embeddings[aggregated['_row_in_ok'].to_numpy()]
    aggregated_targets = aggregated[list(ts.cols)].to_numpy(dtype=np.float64)
    aggregated_folds = aggregated['cv_fold'].to_numpy(dtype=np.int64)
    aggregated_meta = aggregated[['Protein ID', 'organism', 'cv_fold']].reset_index(drop=True)
    return aggregated_embeddings, aggregated_targets, aggregated_folds, aggregated_meta


def run_granularity(level_name: str, embeddings: np.ndarray, raw_targets: np.ndarray,
                    cv_folds: np.ndarray, meta_df: pd.DataFrame, n_trials: int,
                    max_epochs: int, folds: list[int], out_base: Path,
                    use_residual: bool) -> None:
    out_dir = out_base / level_name
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f'\n=== granularity: {level_name} (n={len(embeddings)}, residual={use_residual}) ===')

    organisms = meta_df['organism'].to_numpy() if use_residual else None
    oof_z_full = np.full_like(raw_targets, np.nan, dtype=np.float32)
    outer_fold_assigned = np.full(len(raw_targets), -1, dtype=np.int64)

    for outer_fold in folds:
        print(f'\n--- outer fold {outer_fold} ---')
        artifacts = run_outer_fold(outer_fold, embeddings, raw_targets, cv_folds,
                                   organisms, n_trials=n_trials, max_epochs=max_epochs)
        oof_z_full[artifacts.oof_indices] = artifacts.oof_predictions_z
        outer_fold_assigned[artifacts.oof_indices] = outer_fold

        (out_dir / f'best_params_fold_{outer_fold}.json').write_text(
            json.dumps(artifacts.best_params, indent=2), encoding='utf-8')
        (out_dir / f'target_stats_fold_{outer_fold}.json').write_text(
            json.dumps(asdict(artifacts.target_stats), indent=2), encoding='utf-8')
        torch.save(artifacts.model_state, out_dir / f'model_fold_{outer_fold}.pt')

    # 反 transform 用每個 outer fold 自己的 stats(residual mode 需 organism per row)
    oof_raw = np.full_like(raw_targets, np.nan, dtype=np.float32)
    for outer_fold in folds:
        stats_path = out_dir / f'target_stats_fold_{outer_fold}.json'
        stats = TargetStats(**json.loads(stats_path.read_text(encoding='utf-8')))
        mask = outer_fold_assigned == outer_fold
        org_mask = organisms[mask] if organisms is not None else None
        oof_raw[mask] = inverse_transform_targets(oof_z_full[mask], stats, org_mask)

    completed_mask = outer_fold_assigned >= 0
    write_oof_and_metrics(out_dir, raw_targets[completed_mask], oof_raw[completed_mask],
                          outer_fold_assigned[completed_mask],
                          meta_df.iloc[completed_mask].reset_index(drop=True))


def write_oof_and_metrics(out_dir: Path, true_targets: np.ndarray, pred_targets: np.ndarray,
                          outer_fold_assigned: np.ndarray, meta_df: pd.DataFrame) -> None:
    ts = target_set()
    pred_df = pd.DataFrame({
        'outer_fold': outer_fold_assigned,
        **{f'{name}_true': true_targets[:, i] for i, name in enumerate(ts.short_names)},
        **{f'{name}_pred': pred_targets[:, i] for i, name in enumerate(ts.short_names)},
    })
    # TPP 之類沒 Tm column 的 target set,把推導出來的 Tm 也存一欄,下游分析直接讀
    if ts.tm_idx is None:
        pred_df['Tm_true'] = ts.extract_tm(true_targets)
        pred_df['Tm_pred'] = ts.extract_tm(pred_targets)
    if 'Protein ID' in meta_df.columns:
        pred_df.insert(0, 'Protein ID', meta_df['Protein ID'].to_numpy())
    if 'organism' in meta_df.columns:
        pred_df.insert(1, 'organism', meta_df['organism'].to_numpy())
    pred_df.to_parquet(out_dir / 'oof_predictions.parquet', index=False)

    metrics = compute_metrics(true_targets, pred_targets, meta_df.get('organism'))
    (out_dir / 'metrics.json').write_text(json.dumps(metrics, indent=2), encoding='utf-8')

    print(f'\n  OOF metrics ({out_dir.name}):')
    for name in ts.short_names:
        block = metrics['per_target'][name]
        print(f'    {name:8s} R²={block["R2"]:.4f}  RMSE={block["RMSE"]:.4f}  MAE={block["MAE"]:.4f}')
    print(f'    Tm 2°C hit: {metrics["Tm_hit_2C"]:.4f}  3°C hit: {metrics["Tm_hit_3C"]:.4f}')


def compute_metrics(true_targets: np.ndarray, pred_targets: np.ndarray,
                    organism: pd.Series | None) -> dict:
    ts = target_set()
    per_target = {}
    for i, name in enumerate(ts.short_names):
        delta = pred_targets[:, i] - true_targets[:, i]
        ss_res = float((delta ** 2).sum())
        ss_tot = float(((true_targets[:, i] - true_targets[:, i].mean()) ** 2).sum())
        rho, _ = spearmanr(true_targets[:, i], pred_targets[:, i])
        per_target[name] = {
            'R2': 1.0 - ss_res / ss_tot if ss_tot > 0 else float('nan'),
            'RMSE': float(np.sqrt((delta ** 2).mean())),
            'MAE': float(np.abs(delta).mean()),
            'Spearman': float(rho),
        }

    tm_true = ts.extract_tm(true_targets)
    tm_pred = ts.extract_tm(pred_targets)
    tm_abs_delta = np.abs(tm_pred - tm_true)
    # 2°C / 3°C 閾值對標 inter-replicate noise(median 1.36 °C),3°C ≈ 2× 噪音為實務常用
    metrics = {'target_set': ts.name,
               'per_target': per_target,
               'Tm_hit_2C': float((tm_abs_delta <= 2).mean()),
               'Tm_hit_3C': float((tm_abs_delta <= 3).mean())}
    if organism is not None:
        per_organism = {}
        for org_name in sorted(organism.unique()):
            mask = (organism == org_name).to_numpy()
            tm_delta_o = tm_pred[mask] - tm_true[mask]
            ss_res = float((tm_delta_o ** 2).sum())
            ss_tot = float(((tm_true[mask] - tm_true[mask].mean()) ** 2).sum())
            rho, _ = spearmanr(tm_true[mask], tm_pred[mask])
            per_organism[org_name] = {
                'n': int(mask.sum()),
                'Tm_R2': 1.0 - ss_res / ss_tot if ss_tot > 0 else float('nan'),
                'Tm_Spearman': float(rho),
                'Tm_hit_2C': float((np.abs(tm_delta_o) <= 2).mean()),
                'Tm_hit_3C': float((np.abs(tm_delta_o) <= 3).mean()),
            }
        metrics['per_organism'] = per_organism
    return metrics


# ---------- main ----------


def main() -> None:
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
    parser = argparse.ArgumentParser()
    parser.add_argument('--target-set', choices=sorted(TARGET_SETS.keys()), default='4pl',
                        help='which melt-curve parameterization to predict')
    parser.add_argument('--levels', nargs='+', default=['row_level', 'protein_level'],
                        choices=['row_level', 'protein_level'])
    parser.add_argument('--n-trials', type=int, default=N_OPTUNA_TRIALS)
    parser.add_argument('--max-epochs', type=int, default=MAX_EPOCHS)
    parser.add_argument('--folds', nargs='+', type=int, default=list(range(N_FOLDS)))
    parser.add_argument('--residual', action='store_true',
                        help='predict (target - per-organism mean) instead of raw target')
    parser.add_argument('--use-conditions', action='store_true',
                        help='concat strain_tissue/cells_or_lysate/lysis_conditions one-hot to features (row_level only)')
    parser.add_argument('--out-base', type=Path, default=None,
                        help='override output dir (default: src/result/predict_<target_set>)')
    cli = parser.parse_args()

    _set_target_set(TARGET_SETS[cli.target_set])
    out_base = cli.out_base or ROOT / 'src' / 'result' / f'predict_{cli.target_set}'

    # GPU 加速設定:cudnn benchmark + TF32(MLP 沒卷積,benchmark 沒實際幫助但也不傷)
    torch.backends.cudnn.benchmark = True
    torch.set_float32_matmul_precision('high')

    print(f'device: {DEVICE}')
    print(f'target set: {cli.target_set}  (cols={target_set().cols}, qc={target_set().qc_col})')
    print(f'out base: {out_base}')
    print(f'load row-level data')
    features_row, raw_row, folds_row, _, df_ok = load_row_level(use_conditions=cli.use_conditions)
    print(f'  row-level: {len(features_row)} samples, feature dim {features_row.shape[1]}')

    if 'row_level' in cli.levels:
        run_granularity('row_level', features_row, raw_row, folds_row, df_ok,
                        n_trials=cli.n_trials, max_epochs=cli.max_epochs, folds=cli.folds,
                        out_base=out_base, use_residual=cli.residual)

    if 'protein_level' in cli.levels:
        if cli.use_conditions:
            print('\n[skip] protein_level + use_conditions 不適用(同 protein 跨條件 collapse 後條件失去意義)')
        else:
            embeddings_p, raw_p, folds_p, meta_p = aggregate_protein_level(
                features_row, raw_row, folds_row, df_ok)
            print(f'\n  protein-level: {len(embeddings_p)} samples')
            run_granularity('protein_level', embeddings_p, raw_p, folds_p, meta_p,
                            n_trials=cli.n_trials, max_epochs=cli.max_epochs, folds=cli.folds,
                            out_base=out_base, use_residual=cli.residual)


if __name__ == '__main__':
    main()
