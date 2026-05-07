"""比較 Meltome Atlas 發表 Tm vs 我們 fit_Tm / TPP_Tm / 模型預測 Tm。

published Tm 來源:Jarzab et al. 2020 supplementary Table S2
  41592_2020_801_MOESM4_ESM.xlsx,77 個 sheet ma_0001-ma_0077,每個 sheet
  對應一個 dataset (organism + replicate),欄位:Protein ID / Melting point [°C] /
  Curve fit converged / R2 of curve fit。

dataset 對齊靠 PRIDE project ID (P\\d{6}|PP\\d{6}|\\d{8}):從 S1 (MOESM3) 的
'Meltome data set' tab 抽 ma_id ↔ project_id,跟 raw_proteinGroups_meta.parquet
的 source_file 用 project_id join。ma_0006 (G.stearothermophilus) 的 project_id
P023429 在 Meltome S1 與我們資料 P023439 不一致(疑似 paper typo),不納入比較。

兩個 target set 各跑完整對比(以 published_Tm 為 reference):
  4pl: 篩 fit_status=='ok',fit_Tm 為直接 fit、predict_4pl{,_residual,_*_with_conditions} OOF Tm_pred
  tpp: 篩 tpp_status=='ok',tpp_Tm 為直接 fit、predict_tpp{,_residual,_*_with_conditions} OOF Tm_pred

輸出:
  paired_per_row_<set>.parquet — 各 set 的 paired (published_Tm, fit_*_Tm, pred_*…)
  metrics.json                 — 各 set overall + per-organism RMSE/MAE/bias/Pearson/Spearman/hit
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass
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


@dataclass(frozen=True)
class TargetPath:
    """一個 target set 的 QC 欄、直接 fit Tm 欄、與預測模型 variant 子目錄名。"""
    name: str                    # '4pl' / 'tpp'
    qc_col: str                  # parquet QC status column
    fit_tm_col: str              # parquet 上的直接 fit Tm column
    variants: tuple[str, ...]    # src/result/<variant>/row_level/oof_predictions.parquet


TARGET_PATHS: tuple[TargetPath, ...] = (
    TargetPath(
        name='4pl',
        qc_col='fit_status',
        fit_tm_col='fit_Tm',
        variants=('predict_4pl', 'predict_4pl_residual', 'predict_4pl_residual_with_conditions'),
    ),
    TargetPath(
        name='tpp',
        qc_col='tpp_status',
        fit_tm_col='tpp_Tm',
        variants=('predict_tpp', 'predict_tpp_residual', 'predict_tpp_residual_with_conditions'),
    ),
)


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


def load_oof_for_target(tp: TargetPath) -> tuple[pd.DataFrame, list[str]]:
    """各 variant 的 OOF Tm_pred,row 對齊 parquet[qc_col=='ok']。
    回 (table_with_pred_cols, found_variants);找不到 OOF 的 variant 跳過(允許部分 variant 缺)。"""
    df = pd.read_parquet(PARQUET_PATH,
                         columns=['source_file', 'Protein ID', tp.qc_col, tp.fit_tm_col])
    df_ok = df[df[tp.qc_col] == 'ok'].reset_index(drop=True)
    out = df_ok[['source_file', 'Protein ID', tp.fit_tm_col]].copy()
    print(f'  {tp.name}: {len(df_ok)} rows ({tp.qc_col}==ok)')

    found: list[str] = []
    for variant in tp.variants:
        path = PREDICT_DIR / variant / 'row_level' / 'oof_predictions.parquet'
        if not path.exists():
            print(f'    [skip {variant}] OOF not found')
            continue
        oof = pd.read_parquet(path)
        if len(oof) != len(df_ok):
            raise ValueError(f'{variant}: OOF rows {len(oof)} != df_ok {len(df_ok)}')
        if (oof['Protein ID'].values != df_ok['Protein ID'].values).any():
            raise ValueError(f'{variant}: Protein ID order mismatch with parquet[{tp.qc_col}==ok]')
        out[f'pred_{variant}'] = oof['Tm_pred'].to_numpy()
        found.append(variant)
        print(f'    + {variant}')
    return out, found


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


def metrics_block(paired_qc: pd.DataFrame, tp: TargetPath, found_variants: list[str]) -> dict:
    """單一 target set 的 metrics 區塊:fit_vs_pub + 各 variant pred_vs_pub / pred_vs_fit。"""
    pub_tm = paired_qc['published_Tm'].to_numpy(dtype=np.float64)
    fit_tm = paired_qc[tp.fit_tm_col].to_numpy(dtype=np.float64)
    block: dict = {
        'n_paired_qc': int(len(paired_qc)),
        f'fit_{tp.name}_vs_published': compute_metrics(pub_tm, fit_tm),
    }
    for variant in found_variants:
        pred = paired_qc[f'pred_{variant}'].to_numpy(dtype=np.float64)
        block[f'pred[{variant}]_vs_published'] = compute_metrics(pub_tm, pred)
        block[f'pred[{variant}]_vs_fit_{tp.name}'] = compute_metrics(fit_tm, pred)
    return block


def per_organism_block(paired_qc: pd.DataFrame, tp: TargetPath,
                       found_variants: list[str], min_n: int = 50) -> dict:
    """單一 target set 的 per-organism breakdown(僅列 n ≥ min_n)。"""
    out: dict = {}
    for org, sub in paired_qc.groupby('organism'):
        if len(sub) < min_n:
            continue
        pub_o = sub['published_Tm'].to_numpy(dtype=np.float64)
        fit_o = sub[tp.fit_tm_col].to_numpy(dtype=np.float64)
        record: dict = {
            'n': int(len(sub)),
            f'fit_{tp.name}_vs_published': compute_metrics(pub_o, fit_o),
        }
        for variant in found_variants:
            pred_o = sub[f'pred_{variant}'].to_numpy(dtype=np.float64)
            record[f'pred[{variant}]_vs_published'] = compute_metrics(pub_o, pred_o)
        out[str(org)] = record
    return out


def cross_set_shared_block(paired_4pl: pd.DataFrame, paired_tpp: pd.DataFrame) -> dict:
    """4pl_ok ∩ tpp_ok ∩ pub 子集上的 fit_TPP 與 fit_4PL 對 published 的並排比較,
    只用直接 fit 欄(不含預測)。"""
    shared = paired_4pl[['source_file', 'Protein ID', 'fit_Tm', 'published_Tm']].merge(
        paired_tpp[['source_file', 'Protein ID', 'tpp_Tm']],
        on=['source_file', 'Protein ID'],
        how='inner',
    )
    pub = shared['published_Tm'].to_numpy(dtype=np.float64)
    return {
        'n_shared': int(len(shared)),
        'fit_4pl_vs_published': compute_metrics(pub, shared['fit_Tm'].to_numpy(dtype=np.float64)),
        'fit_tpp_vs_published': compute_metrics(pub, shared['tpp_Tm'].to_numpy(dtype=np.float64)),
        'tpp_vs_4pl[paired_delta]': compute_metrics(
            shared['fit_Tm'].to_numpy(dtype=np.float64),
            shared['tpp_Tm'].to_numpy(dtype=np.float64)),
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    ma_to_file = build_ma_to_source_file_map()
    pub = load_published_tm(ma_to_file)
    print(f'\npublished rows: {len(pub)}')
    print(f'  with non-NaN Tm: {pub["published_Tm"].notna().sum()}')

    df_meta = pd.read_parquet(PARQUET_PATH, columns=['source_file', 'organism']).drop_duplicates()
    sf_to_org = dict(zip(df_meta['source_file'], df_meta['organism']))

    pub_cols = ['source_file', 'Protein ID', 'ma_id', 'published_Tm',
                'pub_converged', 'pub_R2', 'pub_stability_class', 'pub_AUC']

    metrics: dict = {
        'config': {
            'target_paths': [{'name': tp.name, 'qc_col': tp.qc_col, 'fit_tm_col': tp.fit_tm_col,
                              'variants': list(tp.variants)} for tp in TARGET_PATHS],
            'qc_filter': 'parquet[qc_col]==ok AND published_Tm finite',
        },
        'sets': {},
        'per_organism': {},
    }

    paired_per_set: dict[str, pd.DataFrame] = {}
    found_per_set: dict[str, list[str]] = {}
    for tp in TARGET_PATHS:
        print(f'\n=== load OOF for target_set={tp.name} ===')
        oof_table, found = load_oof_for_target(tp)
        paired = oof_table.merge(pub[pub_cols], on=['source_file', 'Protein ID'], how='inner')
        qc = paired['published_Tm'].notna() & np.isfinite(paired['published_Tm'])
        paired_qc = paired[qc].reset_index(drop=True)
        paired_qc['organism'] = paired_qc['source_file'].map(sf_to_org)
        paired_qc.to_parquet(OUT_DIR / f'paired_per_row_{tp.name}.parquet', index=False)
        print(f'  paired_qc: {len(paired_qc)} rows -> wrote paired_per_row_{tp.name}.parquet')

        metrics['sets'][tp.name] = metrics_block(paired_qc, tp, found)
        metrics['sets'][tp.name]['matched_ma_ids'] = sorted(paired_qc['ma_id'].unique().tolist())
        metrics['per_organism'][tp.name] = per_organism_block(paired_qc, tp, found)
        paired_per_set[tp.name] = paired_qc
        found_per_set[tp.name] = found

    if '4pl' in paired_per_set and 'tpp' in paired_per_set:
        metrics['cross_set_shared'] = cross_set_shared_block(
            paired_per_set['4pl'], paired_per_set['tpp'])

    (OUT_DIR / 'metrics.json').write_text(json.dumps(metrics, indent=2), encoding='utf-8')
    print(f'\nwrote {OUT_DIR / "metrics.json"}')

    print('\n=== summary ===')
    print(f'{"target":<55} {"n":>7} {"RMSE":>7} {"MAE":>7} {"bias":>7} {"Pear":>6} {"Spear":>6} {"hit2C":>6}')
    for set_name, block in metrics['sets'].items():
        for k, v in block.items():
            if not isinstance(v, dict) or 'RMSE' not in v:
                continue
            label = f'[{set_name}] {k}'
            print(f'{label:<55} {v["n"]:>7d} {v["RMSE"]:>7.3f} {v["MAE"]:>7.3f} '
                  f'{v["bias_mean"]:>+7.3f} {v["Pearson"]:>6.3f} {v["Spearman"]:>6.3f} {v["hit_2C"]:>6.3f}')
    if 'cross_set_shared' in metrics:
        print(f'\n--- cross_set_shared (4pl_ok ∩ tpp_ok ∩ pub, n={metrics["cross_set_shared"]["n_shared"]}) ---')
        for k, v in metrics['cross_set_shared'].items():
            if not isinstance(v, dict) or 'RMSE' not in v:
                continue
            print(f'{k:<55} {v["n"]:>7d} {v["RMSE"]:>7.3f} {v["MAE"]:>7.3f} '
                  f'{v["bias_mean"]:>+7.3f} {v["Pearson"]:>6.3f} {v["Spearman"]:>6.3f} {v["hit_2C"]:>6.3f}')


if __name__ == '__main__':
    main()
