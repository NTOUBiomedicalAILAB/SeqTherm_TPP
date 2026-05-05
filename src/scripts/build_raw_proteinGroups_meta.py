"""Build src/data/raw_proteinGroups_meta.parquet from Meltome Atlas xlsx files.

來源:
  - src/data/.Meltome_atlas/proteinGroups_*.xlsx           (59 files post K562_EMBL_OS_TUM hotfix, MaxQuant output)
  - src/data/.Meltome_atlas/41592_2020_801_MOESM3_ESM.xlsx (supplementary metadata)

輸出:src/data/raw_proteinGroups_meta.parquet (37-col schema, per-replicate long form)
     src/data/.ri_direction_audit.json (per (file, suffix) channel direction)

策略要點:
  1. Reporter intensity 優先用 `Reporter intensity corrected {i} {suffix}`,
     若該 (file, replicate) 無 corrected 欄則 fallback 到 `Reporter intensity {i} {suffix}`。
     audit 報告會列出每 (file, replicate) 用的是哪一種。
  2. (file, suffix) → metadata 採嚴格匹配,不確定一律不填(metadata 欄位 null,
     RI/Protein ID 等仍保留)。匹配優先序:
       a. xlsx column suffix 直接等於 metadata key (`PRIDE TPP file name` 去 `TPP_` 前綴)
       b. metadata key 去除 `H.sapiens_` 前綴與 `_R\\d+_` infix 後等於 suffix
       c. 兩者都含相同 P-number,且去 P-number 後字串相等
       d. curated map(經人工確認的高信心特例)
       e. 若該 xlsx 只有單一 replicate,fallback 用「filename 去 proteinGroups_/.xlsx」直接查 metadata key
       f. group_consensus fallback:對到一組 metadata key,若這組的非-replicate 欄位完全相同,
          填那些共識欄位,只把 `replicate` 留 null
  3. QC:去除 Reverse=='+'、Potential contaminant=='+'、Only identified by site=='+',
     以及 10 個 RI 中 non-zero 通道數 ≤ 5 的列(訊號太稀疏)。
  4. Protein ID 清理:優先 `Majority protein IDs`(canonical lead),fallback `Protein IDs`;
     剝 `sp|XXX|...` / `tr|XXX|...` 前綴只留 accession;過濾 REV__/CON__ decoy/contaminant。
  5. condition 欄全填 'native':Meltome Atlas 訓練集皆為 vehicle/未處理樣本,故統一標記。
  6. sequence 欄全填 null,留待後續 UniProt 階段補。
  7. **Channel direction unification (2026-05-05 hotfix)**:
     Meltome Atlas paper (Jarzab et al. 2020, Nature Methods) Methods §"Inference of protein
     melting points" 規定:「normalize absolute TMT reporter intensities with the reporter
     intensity corresponding to the lowest temperature channel」(除以最低 T 通道 → 1.0)。
     Bioconductor TPP package fctSigmoidTR.R 的 sigmoid 公式
     `(1 - Pl) * 1/(1+exp(-(a/x-b))) + Pl` 從 1.0 降到 Pl(下降型)。
     兩者共同定義 canonical:RI 隨 T 從 1.0 下降到 Pl。
     觀察:55/59 個檔的 raw median(RI[9]) / median(RI[0]) > 1(高 T 訊號 > 低 T 訊號 —
     anti-canonical),其餘 4 檔(全是 body fluids)< 1(canonical)。
     對策:逐 (file, suffix) 偵測 raw median(RI[9])/median(RI[0]),> 1 即把該 block 的
     10 個 RI 通道反序寫入 parquet,使寫入 parquet 的 RI[0] 統一對應 TMT126 = 最低 T。
     反轉後驗證:26 個 HS source_file 同蛋白 cross-file fit_Tm Spearman ρ 全為正
     (+0.18 ~ +0.77,反轉前 −0.27 ~ +0.70 混合);fit_plateau median 從 ~9 → 0.09(對齊
     canonical TPP fold-change 預期 ~0.1);fit_status='ok' 比例 52% → 68.6%。
     audit 結果寫到 .ri_direction_audit.json,parquet 本身不加 schema 欄位。
"""
from __future__ import annotations

import io
import json
import re
import sys
from collections import Counter
from enum import Enum
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SRC_DIR = ROOT / 'src' / 'data' / '.Meltome_atlas'
META_FILE = SRC_DIR / '41592_2020_801_MOESM3_ESM.xlsx'
OUT_PATH = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'
RI_DIRECTION_AUDIT = ROOT / 'src' / 'data' / '.ri_direction_audit.json'

RI_DIRECTION_THRESHOLD = 1.0  # median(RI[9]/RI[0]) > 此值 → anti-canonical → 反轉

META_SHEETS = ('Meltome data set', 'Workflow reproducibility', 'Inter-laborator reproducibility')

TMT_COLS = ['TMT126', 'TMT127L', 'TMT127H', 'TMT128L', 'TMT128H',
            'TMT129L', 'TMT129H', 'TMT130L', 'TMT130H', 'TMT131L']

RI_OUT_COLS = [f'Reporter intensity {i}' for i in range(10)]

SCHEMA_COLS = [
    'source_file', 'study', 'replicate', 'lab',
    'Protein ID', 'Gene names', 'organism', 'strain_tissue', 'ogt_C',
    'cells_or_lysate', 'lysis_conditions', 'condition',
    'melting_range', 'mass_spec',
    'Mol. weight [kDa]', 'Sequence length',
    *TMT_COLS,
    *RI_OUT_COLS,
    'sequence',
]

STR_COLS = ['source_file', 'study', 'replicate', 'lab', 'Protein ID', 'Gene names',
            'organism', 'strain_tissue', 'cells_or_lysate', 'lysis_conditions',
            'condition', 'melting_range', 'mass_spec', 'sequence']
FLOAT_COLS = ['ogt_C', 'Mol. weight [kDa]', 'Sequence length', *TMT_COLS, *RI_OUT_COLS]

QC_FLAG_COLS = ('Reverse', 'Potential contaminant', 'Only identified by site')
PASSTHROUGH_COLS = ('Protein IDs', 'Majority protein IDs', 'Gene names',
                    'Mol. weight [kDa]', 'Sequence length')

# Reporter intensity 欄位名稱 regex:capture (channel_index, suffix)。
# 同時涵蓋 `Reporter intensity {i} {suffix}` 與 `Reporter intensity corrected {i} {suffix}`。
RI_COLUMN_RE = re.compile(r'^Reporter intensity (?:corrected )?(\d+)\s+(.+)$')

# Protein ID 中的 sp|XXX|... 或 tr|XXX|... 前綴(包含尾段缺失的 sp|XXX 形式)。
PROTEIN_ID_PREFIX_RE = re.compile(r'^(?:sp|tr)\|([^|]+)(?:\|.*)?$')

# decoy / contaminant 前綴
DECOY_PREFIX_RE = re.compile(r'^(REV__|CON__)')


class MatchMode(str, Enum):
    """metadata join 結果的分類。"""
    EXACT = 'exact'
    STRIP_HSAPIENS_R = 'strip_hsap_R'
    PNUMBER_SWAP = 'pnumber_swap'
    CURATED = 'curated'
    FILENAME_FALLBACK = 'filename_fallback'
    GROUP_CONSENSUS = 'group_consensus'
    UNMATCHED = 'NONE'


CURATED_MAP: dict[tuple[str, str], str] = {
    # 檔名拼錯 P-number(P023439),xlsx 內欄位後綴與 metadata 都是 P023429,可信
    ('proteinGroups_G.stearothermophilus_P023439.xlsx',
     'P023429_G.sterarothermophilus'): 'G.stearothermophilus_P023429',
}


# ---------- metadata loading ----------


def load_metadata() -> dict[str, dict]:
    """Read supplementary metadata across all 3 sheets and return key-indexed dict.

    Key is `PRIDE TPP file name` with `TPP_` prefix stripped. 同 key 在多個 sheet 出現時
    以第一次為準並印警告。
    """
    sheets = pd.read_excel(META_FILE, sheet_name=None)
    out: dict[str, dict] = {}
    duplicate_counts: Counter = Counter()
    for sheet_name in META_SHEETS:
        if sheet_name not in sheets:
            print(f'  [warn] metadata sheet missing: {sheet_name}')
            continue
        df = sheets[sheet_name]
        for _, r in df.iterrows():
            tpp = r.get('PRIDE TPP file name')
            if pd.isna(tpp):
                continue
            key = str(tpp).removeprefix('TPP_')
            if key in out:
                duplicate_counts[key] += 1
                continue
            organism = r.get('Organism')
            # supplementary 把 5 個 body fluid 樣本 organism 標 "Human body fluids",
            # 實際生物學上是 Homo sapiens,這裡正規化以利下游按物種分組
            if isinstance(organism, str) and organism.strip() == 'Human body fluids':
                organism = 'Homo sapiens'
            out[key] = {
                'lab': r.get('Dataset source'),
                'organism': organism,
                'strain_tissue': r.get('Strain/tissue'),
                'ogt_C': r.get('OGT [°C]'),
                'cells_or_lysate': r.get('Cells/lysate'),
                'replicate': r.get('Replicate/experiment'),
                'lysis_conditions': r.get('Lysis conditions'),
                'melting_range': r.get('Melting range [°C]'),
                'mass_spec': r.get('Mass spectrometer'),
                **{tmt: r.get(tmt) for tmt in TMT_COLS},
            }
    if duplicate_counts:
        total = sum(duplicate_counts.values())
        print(f'  [warn] {total} duplicate metadata key occurrence(s) ignored '
              f'across {len(duplicate_counts)} unique key(s); keeping first per key')
        for key, count in duplicate_counts.most_common():
            print(f'    {key!r}: ignored {count} extra occurrence(s)')
    return out


# ---------- metadata matching ----------


def extract_pnumber(s: str) -> str | None:
    m = re.search(r'P(\d{6})', str(s))
    return m.group(1) if m else None


def strip_pnumber(s: str) -> str:
    return re.sub(r'_?P\d{6}_?', '', str(s)).strip('_')


def group_fallback_pattern(filename: str, suffix: str) -> str | None:
    """Return regex matching a set of metadata keys whose non-replicate fields are identical.

    Used for multi-replicate xlsx files whose column suffix doesn't directly match any
    metadata key (e.g. `DR_TPP_1` 對 `D.rerio_R1`)。回傳 None 表示沒有 fallback group。
    """
    if filename == 'proteinGroups_D.rerio.xlsx':
        return r'^D\.rerio_R\d+$'
    if filename == 'proteinGroups_S.cerevisiae.xlsx':
        return r'^S\.cerevisiae_R\d+$'
    # 2026-05-04 hotfix:整檔移除 proteinGroups_K562_cells_EMBL_OS_TUM.xlsx,因 EMBL/OS
    # 兩 lab 子集 Reporter intensity 方向相反(78.4% RI9 < RI0,其他 HS 檔 97.4% RI9 > RI0),
    # 導致 fit_Tm 與其他 23 個 Homo sapiens 檔同蛋白反相關(Spearman ρ = -0.625)。
    # xlsx 已從 src/data/.Meltome_atlas/ 刪除,glob 掃不到該檔,以下分支永不觸發。
    # 保留註解以記錄移除原因(避免未來有人試圖重新加入這份資料而不知問題所在)。
    # if filename == 'proteinGroups_K562_cells_EMBL_OS_TUM.xlsx':
    #     if 'EMBL' in suffix:
    #         return r'^K562_cells_EMBL_R\d+$'
    #     if 'OS' in suffix:
    #         return r'^K562_cells_OS_R\d+$'
    #     if 'TUM' in suffix:
    #         return r'^K562_cells_TUM_R\d+$'
    return None


def consensus_metadata(meta: dict[str, dict], pattern: str) -> dict | None:
    """Return shared metadata across all keys matching `pattern`, or None if disagree.

    `replicate` 欄位永遠回 None — 只有它在 group 內必然不同。
    """
    rx = re.compile(pattern)
    candidates = [v for k, v in meta.items() if rx.match(k)]
    if not candidates:
        return None
    fields = ('lab', 'organism', 'strain_tissue', 'ogt_C', 'cells_or_lysate',
              'lysis_conditions', 'melting_range', 'mass_spec', *TMT_COLS)
    consensus: dict = {'replicate': None}
    for f in fields:
        vals = [v.get(f) for v in candidates]
        normalised = [None if (isinstance(x, float) and pd.isna(x)) else x for x in vals]
        if len(set(normalised)) != 1:
            return None
        consensus[f] = normalised[0]
    return consensus


def match_metadata_key(filename: str, suffix: str, n_suffixes: int,
                       meta_keys: list[str]) -> tuple[MatchMode, str | None]:
    """Match a single (file, replicate-suffix) to a metadata key with explicit confidence.

    回傳 (mode, key);mode == UNMATCHED 時 key 為 None。
    """
    curated = CURATED_MAP.get((filename, suffix))
    if curated is not None:
        return MatchMode.CURATED, curated
    if suffix in meta_keys:
        return MatchMode.EXACT, suffix
    for mk in meta_keys:
        if not mk.startswith('H.sapiens_'):
            continue
        candidate = re.sub(r'_R\d+_', '_', mk[len('H.sapiens_'):])
        if candidate == suffix:
            return MatchMode.STRIP_HSAPIENS_R, mk
    pn = extract_pnumber(suffix)
    if pn is not None:
        for mk in meta_keys:
            if extract_pnumber(mk) == pn and strip_pnumber(mk) == strip_pnumber(suffix):
                return MatchMode.PNUMBER_SWAP, mk
    if n_suffixes == 1:
        base = filename.removeprefix('proteinGroups_').removesuffix('.xlsx')
        if base in meta_keys:
            return MatchMode.FILENAME_FALLBACK, base
    return MatchMode.UNMATCHED, None


def resolve_metadata(filename: str, suffix: str, n_suffixes: int,
                     meta: dict[str, dict]) -> tuple[MatchMode, str | None, dict]:
    """Combine `match_metadata_key` with group_consensus fallback.

    回傳 (mode, key_or_descriptor, metadata_dict);失敗時 metadata_dict 為 {}。
    """
    mode, mkey = match_metadata_key(filename, suffix, n_suffixes, list(meta.keys()))
    if mode is not MatchMode.UNMATCHED:
        return mode, mkey, meta.get(mkey, {}) if mkey else {}

    pattern = group_fallback_pattern(filename, suffix)
    if pattern is None:
        return MatchMode.UNMATCHED, None, {}
    consensus = consensus_metadata(meta, pattern)
    if consensus is None:
        return MatchMode.UNMATCHED, None, {}
    return MatchMode.GROUP_CONSENSUS, f'<consensus:{pattern}>', consensus


# ---------- xlsx column inspection ----------


def collect_replicate_suffixes(columns: list[str]) -> list[str]:
    """Return ordered unique replicate-suffix list from Reporter intensity column names."""
    seen: set[str] = set()
    ordered: list[str] = []
    for c in columns:
        m = RI_COLUMN_RE.match(str(c))
        if not m:
            continue
        suffix = m.group(2).strip()
        if suffix and suffix not in seen:
            seen.add(suffix)
            ordered.append(suffix)
    return ordered


def select_ri_columns(suffix: str, all_cols: list[str]) -> tuple[list[str] | None, str]:
    """Pick the 10 RI columns for this replicate, preferring `corrected`.

    Some files index channels 1..10 instead of 0..9 — auto-detect.
    回傳 (10 個欄位名 list, source_label);找不到完整 10 欄回 (None, 'missing')。
    """
    cols_set = set(all_cols)
    for index_range in (range(10), range(1, 11)):
        corrected = [f'Reporter intensity corrected {i} {suffix}' for i in index_range]
        if all(c in cols_set for c in corrected):
            return corrected, 'corrected'
        plain = [f'Reporter intensity {i} {suffix}' for i in index_range]
        if all(c in cols_set for c in plain):
            return plain, 'plain'
    return None, 'missing'


# ---------- per-file processing ----------


def apply_basic_qc(df: pd.DataFrame) -> pd.DataFrame:
    """Drop rows where any MaxQuant QC flag is set."""
    keep = pd.Series(True, index=df.index)
    for flag in QC_FLAG_COLS:
        if flag in df.columns:
            keep &= df[flag].fillna('') != '+'
    return df[keep]


def clean_protein_id(series: pd.Series) -> pd.Series:
    """Take first ID before semicolon and strip sp|XXX|... / tr|XXX|... prefixes."""
    first = series.astype(str).str.split(';').str[0]
    return first.str.replace(PROTEIN_ID_PREFIX_RE, lambda m: m.group(1), regex=True)


def extract_protein_ids(rest: pd.DataFrame) -> pd.Series:
    """Pick the canonical Protein ID per row, preferring `Majority protein IDs`."""
    if 'Majority protein IDs' in rest.columns:
        return clean_protein_id(rest['Majority protein IDs'])
    if 'Protein IDs' in rest.columns:
        return clean_protein_id(rest['Protein IDs'])
    return pd.Series([None] * len(rest), index=rest.index)


def assemble_block(filename: str, suffix: str, sub: pd.DataFrame, rest: pd.DataFrame,
                   ri_cols: list[str], metadata: dict) -> pd.DataFrame:
    """Build a long-form DataFrame block for one (file, replicate)."""
    n = len(sub)
    block: dict[str, object] = {
        'source_file': filename,
        'study': 'Meltome_Atlas',
        'replicate': metadata.get('replicate'),
        'lab': metadata.get('lab'),
        'Protein ID': rest['Protein ID'].values,
        'Gene names': rest['Gene names'].values if 'Gene names' in rest.columns else [None] * n,
        'organism': metadata.get('organism'),
        'strain_tissue': metadata.get('strain_tissue'),
        'ogt_C': metadata.get('ogt_C'),
        'cells_or_lysate': metadata.get('cells_or_lysate'),
        'lysis_conditions': metadata.get('lysis_conditions'),
        'condition': 'native',
        'melting_range': metadata.get('melting_range'),
        'mass_spec': metadata.get('mass_spec'),
        'Mol. weight [kDa]': (rest['Mol. weight [kDa]'].values
                              if 'Mol. weight [kDa]' in rest.columns else [None] * n),
        'Sequence length': (rest['Sequence length'].values
                            if 'Sequence length' in rest.columns else [None] * n),
        **{tmt: metadata.get(tmt) for tmt in TMT_COLS},
        **{f'Reporter intensity {i}': sub[ri_cols[i]].values for i in range(10)},
        'sequence': None,
    }
    return pd.DataFrame(block, columns=SCHEMA_COLS)


def detect_channel_direction(sub: pd.DataFrame, ri_cols: list[str]) -> tuple[str, float, int]:
    """逐 (file, suffix) 判定 raw RI 是 canonical(下降型)還是 anti-canonical(上升型)。

    回傳 (direction, median_ratio, n_rows_used)。direction ∈ {'canonical', 'anti_canonical'}。
    """
    arr = sub[ri_cols].fillna(0).to_numpy(dtype=float)
    valid = arr[:, 0] > 0
    if not valid.any():
        return 'canonical', float('nan'), 0
    ratios = arr[valid, -1] / arr[valid, 0]
    median_ratio = float(np.nanmedian(ratios))
    direction = 'anti_canonical' if median_ratio > RI_DIRECTION_THRESHOLD else 'canonical'
    return direction, median_ratio, int(valid.sum())


def process_file(path: Path, meta: dict[str, dict],
                 ri_source_log: dict[tuple[str, str], str],
                 ri_direction_log: dict[tuple[str, str], dict],
                 match_log: list[dict]) -> pd.DataFrame:
    """Read one xlsx, expand to per-replicate long form, and return DataFrame matching SCHEMA_COLS."""
    header = pd.read_excel(path, nrows=0)
    all_cols = list(header.columns)
    suffixes = collect_replicate_suffixes(all_cols)
    if not suffixes:
        print(f'  [{path.name}] no replicate suffix detected — skipped')
        return pd.DataFrame(columns=SCHEMA_COLS)

    ri_cols_per_suffix: dict[str, list[str]] = {}
    needed_ri_cols: list[str] = []
    for suffix in suffixes:
        ri_cols, source = select_ri_columns(suffix, all_cols)
        ri_source_log[(path.name, suffix)] = source
        if ri_cols is None:
            print(f'  [{path.name}] suffix {suffix!r}: 10 RI 欄位不齊全,跳過')
            continue
        ri_cols_per_suffix[suffix] = ri_cols
        needed_ri_cols.extend(ri_cols)

    if not ri_cols_per_suffix:
        return pd.DataFrame(columns=SCHEMA_COLS)

    base_cols = [c for c in (*PASSTHROUGH_COLS, *QC_FLAG_COLS) if c in all_cols]
    df = pd.read_excel(path, usecols=base_cols + needed_ri_cols)
    df = apply_basic_qc(df)

    blocks: list[pd.DataFrame] = []
    for suffix, ri_cols in ri_cols_per_suffix.items():
        mode, mkey, metadata = resolve_metadata(path.name, suffix, len(suffixes), meta)
        match_log.append({'source_file': path.name, 'suffix': suffix,
                          'mode': mode.value, 'meta_key': mkey})

        ri_values = df[ri_cols].apply(pd.to_numeric, errors='coerce')
        # QC:10 個 reporter intensity 中 non-zero 通道數須 > 5 (≥ 6 個 channel 有訊號)
        nonzero_count = (ri_values.fillna(0) > 0).sum(axis=1)
        keep_mask = nonzero_count > 5
        if not keep_mask.any():
            continue

        sub = ri_values[keep_mask]
        rest = df.loc[keep_mask, [c for c in PASSTHROUGH_COLS if c in df.columns]].copy()
        rest['Protein ID'] = extract_protein_ids(rest)
        # 過濾 decoy(REV__)/ contaminant(CON__),即使該檔沒有對應 QC 旗標欄
        valid = ~rest['Protein ID'].astype(str).str.match(DECOY_PREFIX_RE, na=False)
        if not valid.any():
            continue
        rest = rest[valid]
        sub = sub.loc[rest.index]

        # Channel direction unification (見 module docstring 第 7 點)
        direction, median_ratio, n_used = detect_channel_direction(sub, ri_cols)
        ri_direction_log[(path.name, suffix)] = {
            'direction': direction,
            'median_ri9_over_ri0': median_ratio,
            'n_rows_for_decision': n_used,
            'n_rows_kept': int(len(sub)),
        }
        if direction == 'anti_canonical':
            sub_arr = sub.to_numpy()
            sub = pd.DataFrame(sub_arr[:, ::-1], columns=ri_cols, index=sub.index)

        blocks.append(assemble_block(path.name, suffix, sub, rest, ri_cols, metadata))

    if not blocks:
        return pd.DataFrame(columns=SCHEMA_COLS)
    return pd.concat(blocks, ignore_index=True)


# ---------- output dtype normalisation ----------


def _normalise_string(value: object) -> str | None:
    if pd.isna(value):
        return None
    text = str(value).strip()
    return text or None


def normalise_dtypes(df: pd.DataFrame) -> pd.DataFrame:
    """Coerce string columns to clean str/None and float columns to numeric."""
    for c in STR_COLS:
        df[c] = df[c].apply(_normalise_string)
    for c in FLOAT_COLS:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    return df


# ---------- audit reports ----------


def report_ri_sources(ri_source_log: dict[tuple[str, str], str]) -> None:
    counts = Counter(ri_source_log.values())
    print('\n=== Reporter intensity source per (file, suffix) ===')
    print(f'  corrected: {counts.get("corrected", 0)}'
          f' | plain: {counts.get("plain", 0)}'
          f' | missing: {counts.get("missing", 0)}')
    fallback_pairs = [k for k, v in ri_source_log.items() if v == 'plain']
    if not fallback_pairs:
        return
    print('  使用 fallback `Reporter intensity` 的 (file, suffix):')
    for filename, suffix in fallback_pairs:
        print(f'    {filename:62s} | {suffix}')


def report_ri_direction(ri_direction_log: dict[tuple[str, str], dict]) -> None:
    counts = Counter(info['direction'] for info in ri_direction_log.values())
    print('\n=== Channel direction per (file, suffix) ===')
    print(f'  canonical (RI[9]/RI[0] ≤ {RI_DIRECTION_THRESHOLD}): {counts.get("canonical", 0)}')
    print(f'  anti_canonical (RI[9]/RI[0] >  {RI_DIRECTION_THRESHOLD}, channels reversed): '
          f'{counts.get("anti_canonical", 0)}')
    canonical_pairs = [(k, v) for k, v in ri_direction_log.items() if v['direction'] == 'canonical']
    if canonical_pairs:
        print('  canonical (未反轉) (file, suffix) 與 median(RI[9]/RI[0]):')
        for (filename, suffix), info in sorted(canonical_pairs):
            print(f'    {filename:62s} | {suffix:40s} | ratio={info["median_ri9_over_ri0"]:.3f}')


def report_match_modes(match_log: list[dict]) -> None:
    print('\n=== metadata match modes ===')
    print(Counter(m['mode'] for m in match_log))
    unmatched = [m for m in match_log if m['mode'] == MatchMode.UNMATCHED.value]
    if not unmatched:
        return
    print('  未對到 metadata (rows 保留,metadata 欄位 null):')
    for m in unmatched:
        print(f'    {m["source_file"]:62s} | {m["suffix"]}')


def report_organism_counts(df: pd.DataFrame) -> None:
    print('\n=== rows per organism ===')
    print(df['organism'].value_counts(dropna=False).to_string())
    print('\n=== unique Protein ID per organism ===')
    print(df.groupby('organism', dropna=False)['Protein ID'].nunique().to_string())


# ---------- entry point ----------


def validate_inputs() -> list[Path]:
    if not META_FILE.exists():
        raise FileNotFoundError(f'metadata workbook not found: {META_FILE}')
    files = sorted(SRC_DIR.glob('proteinGroups_*.xlsx'))
    if not files:
        raise FileNotFoundError(f'no proteinGroups_*.xlsx files in {SRC_DIR}')
    return files


def main() -> None:
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

    files = validate_inputs()
    print(f'load metadata from {META_FILE.name}')
    meta = load_metadata()
    print(f'  {len(meta)} unique meta keys')

    print(f'\nprocessing {len(files)} xlsx files...')
    ri_source_log: dict[tuple[str, str], str] = {}
    ri_direction_log: dict[tuple[str, str], dict] = {}
    match_log: list[dict] = []
    parts: list[pd.DataFrame] = []
    for i, path in enumerate(files, 1):
        block = process_file(path, meta, ri_source_log, ri_direction_log, match_log)
        parts.append(block)
        print(f'  [{i:2d}/{len(files)}] {path.name:62s} -> {len(block)} rows')

    big = pd.concat(parts, ignore_index=True)[SCHEMA_COLS]
    big = normalise_dtypes(big)
    print(f'\ntotal rows: {len(big)}')

    report_ri_sources(ri_source_log)
    report_ri_direction(ri_direction_log)
    report_match_modes(match_log)
    report_organism_counts(big)

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    big.to_parquet(OUT_PATH, index=False)
    size_mb = OUT_PATH.stat().st_size / 1024 / 1024
    print(f'\nwrote {OUT_PATH} ({size_mb:.1f} MB)')

    # 寫 channel direction audit JSON
    audit_payload = {
        f'{file}__{suffix}': info for (file, suffix), info in sorted(ri_direction_log.items())
    }
    RI_DIRECTION_AUDIT.write_text(json.dumps(audit_payload, indent=2), encoding='utf-8')
    print(f'wrote {RI_DIRECTION_AUDIT}')


if __name__ == '__main__':
    main()
