"""Build per-row ESM-C 600M sequence embeddings for raw_proteinGroups_meta.parquet.

策略:
  1. 從 parquet 抽 unique sequence(避免重複計算)
  2. 每條 sequence 前 2048 殘基 truncate
  3. 對每條跑 ESM-C 600M(esm-sdk),取 residue tokens 的 mean-pool → 1152-dim
  4. 中斷續跑:每 checkpoint_every 條寫一次 .checkpoint.npy + .checkpoint_seqs.json
  5. 完成後依 parquet row 順序展開到 (n_rows, 1152) float32 array,
     寫到 src/data/proteinGroups_esmc600m.npy。row-aligned,無需 index 檔。

執行:.venv/Scripts/python.exe src/scripts/build_esmc_embeddings.py
"""
from __future__ import annotations

import io
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from esm.models.esmc import ESMC
from esm.sdk.api import ESMProtein, LogitsConfig

ROOT = Path(__file__).resolve().parents[2]
PARQUET = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'
OUT_NPY = ROOT / 'src' / 'data' / 'proteinGroups_esmc600m.npy'
CKPT_NPY = ROOT / 'src' / 'data' / '.proteinGroups_esmc600m.checkpoint.npy'
CKPT_SEQS = ROOT / 'src' / 'data' / '.proteinGroups_esmc600m.checkpoint_seqs.json'

MODEL_NAME = 'esmc_600m'
EMBED_DIM = 1152
TRUNC_LEN = 2048
CHECKPOINT_EVERY = 1000


def load_unique_sequences(df: pd.DataFrame) -> list[str]:
    """Return unique sequences in stable (first-occurrence) order."""
    return df['sequence'].drop_duplicates().tolist()


def truncate(seq: str, limit: int = TRUNC_LEN) -> str:
    return seq[:limit]


def load_checkpoint(unique_seqs: list[str]) -> tuple[np.ndarray, int]:
    """Resume if checkpoint exists and prefix-matches current unique_seqs order.

    Returns (per-unique embedding buffer, next index to compute).
    """
    if not (CKPT_NPY.exists() and CKPT_SEQS.exists()):
        return np.zeros((len(unique_seqs), EMBED_DIM), dtype=np.float32), 0
    cached_seqs = json.loads(CKPT_SEQS.read_text(encoding='utf-8'))
    cached_arr = np.load(CKPT_NPY)
    if cached_seqs != unique_seqs[:len(cached_seqs)]:
        print('  [warn] checkpoint sequences do not match current unique_seqs prefix; restart from 0')
        return np.zeros((len(unique_seqs), EMBED_DIM), dtype=np.float32), 0
    if cached_arr.shape != (len(cached_seqs), EMBED_DIM):
        print(f'  [warn] checkpoint shape mismatch {cached_arr.shape}; restart from 0')
        return np.zeros((len(unique_seqs), EMBED_DIM), dtype=np.float32), 0
    buf = np.zeros((len(unique_seqs), EMBED_DIM), dtype=np.float32)
    buf[:len(cached_seqs)] = cached_arr
    print(f'  [resume] loaded checkpoint with {len(cached_seqs)} entries')
    return buf, len(cached_seqs)


def save_checkpoint(buf: np.ndarray, completed: int, unique_seqs: list[str]) -> None:
    np.save(CKPT_NPY, buf[:completed])
    CKPT_SEQS.write_text(json.dumps(unique_seqs[:completed]), encoding='utf-8')


def encode_one(model: ESMC, sequence: str) -> np.ndarray:
    """Encode one truncated sequence and return mean-pooled 1152-dim float32 vector."""
    protein = ESMProtein(sequence=sequence)
    protein_tensor = model.encode(protein)
    out = model.logits(protein_tensor, LogitsConfig(sequence=False, return_embeddings=True))
    # out.embeddings shape: (1, L+2, 1152) — index 0 is BOS, index -1 is EOS
    pooled = out.embeddings[0, 1:-1].mean(dim=0)
    return pooled.float().cpu().numpy()


def main() -> None:
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

    if not torch.cuda.is_available():
        raise RuntimeError('CUDA not available — ESM-C 600M on CPU is impractical here')
    device = torch.device('cuda')
    print(f'device: {torch.cuda.get_device_name(0)}')

    print(f'\nload parquet {PARQUET.name}')
    df = pd.read_parquet(PARQUET)
    n_rows = len(df)
    print(f'  rows: {n_rows}')
    if df['sequence'].isna().any():
        n_null = df['sequence'].isna().sum()
        raise RuntimeError(f'{n_null} rows still have null sequence — drop them first')

    unique_seqs = load_unique_sequences(df)
    n_unique = len(unique_seqs)
    print(f'  unique sequences: {n_unique}')

    truncated = [truncate(s) for s in unique_seqs]
    n_truncated = sum(1 for s in unique_seqs if len(s) > TRUNC_LEN)
    print(f'  truncated to {TRUNC_LEN}: {n_truncated} sequences')

    buf, start_idx = load_checkpoint(unique_seqs)
    if start_idx >= n_unique:
        print('  all unique sequences already encoded in checkpoint')
    else:
        print(f'\nload model {MODEL_NAME} on {device}')
        model = ESMC.from_pretrained(MODEL_NAME).to(device).eval()

        print(f'\nencoding {n_unique - start_idx} sequences (resume from {start_idx})')
        t0 = time.time()
        with torch.no_grad():
            for i in range(start_idx, n_unique):
                buf[i] = encode_one(model, truncated[i])
                done = i + 1
                if done % 100 == 0 or done == n_unique:
                    elapsed = time.time() - t0
                    rate = (done - start_idx) / max(elapsed, 1e-6)
                    eta = (n_unique - done) / max(rate, 1e-6)
                    print(f'  [{done:>5d}/{n_unique}] '
                          f'rate {rate:.2f} seq/s | elapsed {elapsed/60:.1f} min | ETA {eta/60:.1f} min')
                if done % CHECKPOINT_EVERY == 0 and done < n_unique:
                    save_checkpoint(buf, done, unique_seqs)

    print('\nmap back to per-row array')
    seq_to_idx = {s: i for i, s in enumerate(unique_seqs)}
    row_idx = df['sequence'].map(seq_to_idx).to_numpy()
    if (row_idx < 0).any() or pd.isna(row_idx).any():
        raise RuntimeError('row_idx mapping failed — some rows did not match a unique sequence')
    per_row = buf[row_idx]
    print(f'  per-row embedding: shape={per_row.shape} dtype={per_row.dtype}')

    print(f'\nsave {OUT_NPY}')
    np.save(OUT_NPY, per_row)
    size_mb = OUT_NPY.stat().st_size / 1024 / 1024
    print(f'  written: {size_mb:.1f} MB')

    print('\nfinal sanity:')
    finite = np.isfinite(per_row).all()
    norms = np.linalg.norm(per_row, axis=1)
    print(f'  all finite: {finite}')
    print(f'  L2 norm:  min={norms.min():.3f} median={np.median(norms):.3f} max={norms.max():.3f}')

    if CKPT_NPY.exists():
        CKPT_NPY.unlink()
    if CKPT_SEQS.exists():
        CKPT_SEQS.unlink()
    print('\ncheckpoint cleaned up')


if __name__ == '__main__':
    main()
