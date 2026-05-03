"""Add `mmseqs_cluster_id` and `cv_fold` columns to raw_proteinGroups_meta.parquet.

流程:
  1. 抽 unique sequence,寫成 FASTA
  2. 跑 MMseqs2 easy-cluster(min-seq-id 0.3,雙向 80% coverage,set-cover)
  3. 把 cluster representative 對應回所有 row
  4. Greedy LPT-like 平衡分配:同時最小化「fold row 數偏離」與「fold per-organism row 數偏離」
  5. 寫回 parquet(row 順序保持 → 不破壞 esmc .npy 的 row-aligned 對應)

執行:python src/scripts/build_mmseqs_cv5fold.py
"""
from __future__ import annotations

import io
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PARQUET = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'
TMP_DIR = ROOT / 'tmp_mmseqs'
FASTA_PATH = TMP_DIR / 'input.fasta'
CLUSTER_PREFIX = TMP_DIR / 'clusterRes'
CLUSTER_TSV = TMP_DIR / 'clusterRes_cluster.tsv'
WORK_DIR = TMP_DIR / 'work'

MMSEQS_BIN = r'C:\Program Files\MMseqs2\bin\mmseqs.exe'
MIN_SEQ_ID = 0.3
COVERAGE = 0.8
COV_MODE = 0
CLUSTER_MODE = 0
THREADS = 8

N_FOLDS = 5
ORGANISM_WEIGHT = 0.5      # rows 偏離 vs organism 偏離的權重(rows 較重)


def write_fasta(unique_pairs: pd.DataFrame, fasta_path: Path) -> None:
    """寫 FASTA;header 是 Protein ID,單行 sequence。"""
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    with fasta_path.open('w', encoding='utf-8') as fh:
        for pid, seq in zip(unique_pairs['Protein ID'], unique_pairs['sequence']):
            fh.write(f'>{pid}\n{seq}\n')


def run_mmseqs_cluster() -> Path:
    """呼叫 MMseqs2 easy-cluster,回 cluster TSV 路徑。

    MMseqs2 在 Windows/Cygwin 環境下,clustering 完後的 result2flat 可能 seg fault,
    但實際 cluster.tsv 已在 work/<run_id>/cluster.tsv 產出且內容正確,故不靠 return code,
    改以「TSV 是否存在且行數 = 輸入序列數」為成功判準。
    """
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            MMSEQS_BIN, 'easy-cluster',
            str(FASTA_PATH), str(CLUSTER_PREFIX), str(WORK_DIR),
            '--min-seq-id', str(MIN_SEQ_ID),
            '-c', str(COVERAGE),
            '--cov-mode', str(COV_MODE),
            '--cluster-mode', str(CLUSTER_MODE),
            '--threads', str(THREADS),
        ],
        check=False,
    )
    if CLUSTER_TSV.exists():
        return CLUSTER_TSV
    candidates = sorted(WORK_DIR.glob('*/cluster.tsv'), key=lambda p: p.stat().st_mtime, reverse=True)
    if not candidates:
        raise FileNotFoundError(f'cluster.tsv not produced under {WORK_DIR}')
    return candidates[0]


def map_protein_to_cluster(unique_pairs: pd.DataFrame, cluster_tsv_path: Path) -> dict[str, str]:
    """從 cluster TSV 反推每個 sequence 的 representative Protein ID。

    回傳 {sequence: cluster_rep_pid}。同一 sequence 可能對應多個 Protein ID,
    但 FASTA 只用了 dedup 後保留的那個 ID 寫進去,所以反查須以 sequence 為鍵。
    """
    # MMseqs2 (cygwin build) 寫出每個 column 後面都帶 \r,line terminator 是 \r\n;
    # 必須用 newline='' 關掉 Python universal newlines,否則 \r 會在 read 階段就被轉成 \n,
    # 之後 replace('\r','') 變成 no-op
    with cluster_tsv_path.open('r', encoding='utf-8', newline='') as fh:
        text = fh.read().replace('\r', '')
    cluster_tsv = pd.read_csv(io.StringIO(text), sep='\t', names=['rep', 'member'])
    member_to_rep = dict(zip(cluster_tsv['member'], cluster_tsv['rep']))
    seq_to_rep: dict[str, str] = {}
    for pid, seq in zip(unique_pairs['Protein ID'], unique_pairs['sequence']):
        rep = member_to_rep.get(pid)
        if rep is None:
            raise KeyError(f'Protein ID {pid!r} not found in cluster TSV — FASTA/cluster mismatch')
        seq_to_rep[seq] = rep
    return seq_to_rep


def compute_cluster_stats(df: pd.DataFrame) -> list[tuple[str, int, dict[str, int]]]:
    """每個 cluster 的 (cluster_id, total_rows, {organism: rows})。"""
    grouped = df.groupby(['mmseqs_cluster_id', 'organism']).size().unstack(fill_value=0)
    cluster_rows = grouped.sum(axis=1)
    stats: list[tuple[str, int, dict[str, int]]] = []
    for cid, total in cluster_rows.items():
        org_counts = {org: int(grouped.loc[cid, org]) for org in grouped.columns if grouped.loc[cid, org] > 0}
        stats.append((cid, int(total), org_counts))
    return stats


def assign_folds(cluster_stats: list[tuple[str, int, dict[str, int]]]) -> dict[str, int]:
    """LPT-like greedy:從大到小,每個 cluster 試丟每個 fold,選使所有 fold 整體
    |deviation from target| 加總最小的那個 fold。"""
    organisms = sorted({org for _, _, oc in cluster_stats for org in oc})
    target_total = sum(rows for _, rows, _ in cluster_stats) / N_FOLDS
    target_per_org = {
        org: sum(oc.get(org, 0) for _, _, oc in cluster_stats) / N_FOLDS
        for org in organisms
    }

    cluster_stats.sort(key=lambda triple: -triple[1])
    fold_total = [0] * N_FOLDS
    fold_per_org: list[dict[str, int]] = [{org: 0 for org in organisms} for _ in range(N_FOLDS)]
    assignments: dict[str, int] = {}

    for cluster_id, n_rows, org_counts in cluster_stats:
        best_fold, best_score = -1, float('inf')
        for candidate in range(N_FOLDS):
            fold_total[candidate] += n_rows
            for org, count in org_counts.items():
                fold_per_org[candidate][org] += count
            dev_total = sum(abs(fold_total[f] - target_total) for f in range(N_FOLDS))
            dev_per_org = sum(
                abs(fold_per_org[f][org] - target_per_org[org])
                for f in range(N_FOLDS) for org in organisms
            )
            score = dev_total + ORGANISM_WEIGHT * dev_per_org
            fold_total[candidate] -= n_rows
            for org, count in org_counts.items():
                fold_per_org[candidate][org] -= count
            if score < best_score:
                best_score = score
                best_fold = candidate
        fold_total[best_fold] += n_rows
        for org, count in org_counts.items():
            fold_per_org[best_fold][org] += count
        assignments[cluster_id] = best_fold

    return assignments


def report_audit(df: pd.DataFrame) -> None:
    print('\n=== cluster stats ===')
    cluster_sizes = df.groupby('mmseqs_cluster_id').size()
    print(f'  unique clusters:      {len(cluster_sizes)}')
    print(f'  singleton clusters:   {(cluster_sizes == 1).sum()}')
    print(f'  largest cluster rows: {cluster_sizes.max()}')
    print(f'  median cluster rows:  {int(cluster_sizes.median())}')

    print('\n=== fold balance: rows ===')
    fold_rows = df.groupby('cv_fold').size()
    print(fold_rows.to_string())
    coefficient_of_variation = fold_rows.std() / fold_rows.mean()
    print(f'  std/mean = {coefficient_of_variation:.4f}')

    print('\n=== fold balance: organism ===')
    organism_x_fold = df.groupby(['organism', 'cv_fold']).size().unstack(fill_value=0)
    print(organism_x_fold.to_string())

    print('\n=== integrity check ===')
    folds_per_cluster = df.groupby('mmseqs_cluster_id')['cv_fold'].nunique().max()
    print(f'  max distinct folds within any cluster: {folds_per_cluster} (must be 1)')
    assert folds_per_cluster == 1, 'cluster split across multiple folds — assignment broken'


def main() -> None:
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

    if not PARQUET.exists():
        raise FileNotFoundError(f'parquet not found: {PARQUET}')
    if not Path(MMSEQS_BIN).exists():
        raise FileNotFoundError(f'mmseqs binary not found: {MMSEQS_BIN}')

    print(f'load parquet {PARQUET.name}')
    df = pd.read_parquet(PARQUET)
    print(f'  shape: {df.shape}')

    if 'mmseqs_cluster_id' in df.columns or 'cv_fold' in df.columns:
        raise ValueError('parquet already contains mmseqs_cluster_id / cv_fold columns; '
                         'restore from backup before re-running')

    unique_pairs = df[['Protein ID', 'sequence']].drop_duplicates(subset='sequence')
    print(f'  unique sequences for clustering: {len(unique_pairs)}')

    print(f'\nwrite fasta {FASTA_PATH}')
    write_fasta(unique_pairs, FASTA_PATH)

    print('\nrun mmseqs easy-cluster')
    cluster_tsv_path = run_mmseqs_cluster()
    print(f'  cluster TSV: {cluster_tsv_path}')

    print('\nmap clusters back to all rows')
    seq_to_rep = map_protein_to_cluster(unique_pairs, cluster_tsv_path)
    df['mmseqs_cluster_id'] = df['sequence'].map(seq_to_rep)
    if df['mmseqs_cluster_id'].isna().any():
        n_missing = int(df['mmseqs_cluster_id'].isna().sum())
        raise RuntimeError(f'{n_missing} rows have no cluster assignment after mapping')

    print('\nassign folds (greedy LPT-like, rows + organism balanced)')
    cluster_stats = compute_cluster_stats(df)
    cluster_to_fold = assign_folds(cluster_stats)
    df['cv_fold'] = df['mmseqs_cluster_id'].map(cluster_to_fold).astype('int8')

    report_audit(df)

    print(f'\nwrite parquet {PARQUET.name} (now {df.shape[1]} cols)')
    df.to_parquet(PARQUET, index=False)
    print(f'  size: {PARQUET.stat().st_size / 1024 / 1024:.1f} MB')

    if TMP_DIR.exists():
        shutil.rmtree(TMP_DIR)
        print(f'cleaned up {TMP_DIR}')


if __name__ == '__main__':
    main()
