"""Fill UniProt-derived fields in src/data/raw_proteinGroups_meta.parquet.

兩階段:
  Phase 1 (active) — canonical accession 走 `/uniprotkb/accessions` 批次,
                     `-N` isoform 走 `/uniprotkb/{acc}.json` 單筆。
                     cache:.uniprot_cache.json
  Phase 2 (inactive recovery) — phase 1 仍拿不到 sequence 的 ID,以 `/uniprotkb/search`
                     分類為 MERGED 或 DELETED;MERGED 跟 mergeDemergeTo 重抓,
                     DELETED 用 uniParcId 查 UniParc 歸檔序列。
                     cache:.uniprot_inactive_cache.json

兩 cache 都支援斷點續跑。最後只填 parquet 中目前為 null 的格,不覆蓋既有值。

執行:python src/scripts/fill_uniprot.py
"""
from __future__ import annotations

import io
import json
import sys
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
PARQUET = ROOT / 'src' / 'data' / 'raw_proteinGroups_meta.parquet'
ACTIVE_CACHE_PATH = ROOT / 'src' / 'data' / '.uniprot_cache.json'
INACTIVE_CACHE_PATH = ROOT / 'src' / 'data' / '.uniprot_inactive_cache.json'

UNIPROT_BASE = 'https://rest.uniprot.org'
UNIPROTKB_FIELDS = 'accession,gene_primary,sequence,mass,length'
ACCESSIONS_BATCH = 100
SEARCH_BATCH = 25
HTTP_TIMEOUT = 60
HTTP_RETRY = 3
ACTIVE_SAVE_EVERY = 10        # canonical batches between cache writes
ISOFORM_SAVE_EVERY = 50       # isoform fetches between cache writes
SEARCH_SAVE_EVERY = 10        # search batches between cache writes
UNIPARC_SAVE_EVERY = 100      # uniparc fetches between cache writes


# ---------- cache i/o ----------


def load_cache(path: Path) -> dict[str, dict]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding='utf-8'))


def save_cache(path: Path, cache: dict[str, dict]) -> None:
    path.write_text(json.dumps(cache, ensure_ascii=False), encoding='utf-8')


# ---------- HTTP ----------


def request_with_retry(method: str, url: str, **kwargs) -> requests.Response | None:
    """3 次指數退避;最後一次仍失敗回 None,呼叫端負責標記為 failed-to-fetch。"""
    for attempt in range(HTTP_RETRY):
        try:
            response = requests.request(method, url, timeout=HTTP_TIMEOUT, **kwargs)
        except requests.RequestException as exc:
            print(f'    request error {exc!r}, attempt {attempt + 1}/{HTTP_RETRY}')
            time.sleep(2 ** attempt)
            continue
        if response.status_code == 200:
            return response
        print(f'    HTTP {response.status_code} on {url[:80]}, attempt {attempt + 1}/{HTTP_RETRY}')
        time.sleep(2 ** attempt)
    return None


# ---------- UniProtKB record extraction ----------


def extract_uniprotkb_record(entry: dict) -> dict:
    """從 UniProtKB JSON entry 抽出本腳本要的 4 欄。primary_accession 由呼叫端覆寫
    (isoform 查詢時 UniProt 會回 canonical 的 primary accession,但 cache 應該以
    被查詢的 isoform key 存回)。"""
    sequence_block = entry.get('sequence') or {}
    gene_primary = None
    for gene in entry.get('genes') or []:
        gene_value = (gene.get('geneName') or {}).get('value')
        if gene_value:
            gene_primary = gene_value
            break
    return {
        'found': True,
        'primary_accession': entry.get('primaryAccession'),
        'gene_primary': gene_primary,
        'sequence': sequence_block.get('value'),
        'length': sequence_block.get('length'),
        'mass_Da': sequence_block.get('molWeight'),
    }


# ---------- phase 1: active fetch ----------


def fetch_canonical_batch(accessions: list[str]) -> dict[str, dict]:
    """每批最多 ACCESSIONS_BATCH 個 canonical accession;回 {accession: record}。"""
    if not accessions:
        return {}
    response = request_with_retry(
        'GET',
        f'{UNIPROT_BASE}/uniprotkb/accessions',
        params={
            'accessions': ','.join(accessions),
            'fields': UNIPROTKB_FIELDS,
            'format': 'json',
            'size': len(accessions),
        },
    )
    if response is None:
        return {}
    records = {}
    for entry in response.json().get('results', []):
        record = extract_uniprotkb_record(entry)
        if record['primary_accession']:
            records[record['primary_accession']] = record
    return records


def fetch_isoform_single(accession: str) -> dict:
    """isoform 必須單筆查;404 視為「不存在」並回 found=False(屬正常分類,
    非錯誤吞 None)。"""
    response = request_with_retry('GET', f'{UNIPROT_BASE}/uniprotkb/{accession}.json')
    if response is None:
        return {'found': False, 'reason': 'request_failed'}
    if response.status_code == 404:
        return {'found': False, 'reason': 'not_found_404'}
    record = extract_uniprotkb_record(response.json())
    record['primary_accession'] = accession
    return record


def run_active_phase(unique_ids: list[str], active_cache: dict[str, dict]) -> None:
    """補 active_cache 中缺漏的 accession;直接 mutate cache。"""
    pending = [acc for acc in unique_ids if acc not in active_cache]
    canonical = [acc for acc in pending if '-' not in acc]
    isoforms = [acc for acc in pending if '-' in acc]
    print(f'  active phase pending: {len(pending)}'
          f' (canonical {len(canonical)} / isoform {len(isoforms)})')

    n_batches = (len(canonical) + ACCESSIONS_BATCH - 1) // ACCESSIONS_BATCH
    for i in range(0, len(canonical), ACCESSIONS_BATCH):
        batch = canonical[i:i + ACCESSIONS_BATCH]
        batch_index = i // ACCESSIONS_BATCH + 1
        print(f'  canonical batch {batch_index}/{n_batches}: {len(batch)} accs')
        records = fetch_canonical_batch(batch)
        for acc in batch:
            active_cache[acc] = records.get(acc, {'found': False, 'reason': 'not_in_batch_response'})
        if batch_index % ACTIVE_SAVE_EVERY == 0:
            save_cache(ACTIVE_CACHE_PATH, active_cache)
            print(f'    cache saved ({len(active_cache)} entries)')
    save_cache(ACTIVE_CACHE_PATH, active_cache)

    for j, acc in enumerate(isoforms, 1):
        active_cache[acc] = fetch_isoform_single(acc)
        if j % ISOFORM_SAVE_EVERY == 0:
            print(f'  isoform {j}/{len(isoforms)}')
            save_cache(ACTIVE_CACHE_PATH, active_cache)
    save_cache(ACTIVE_CACHE_PATH, active_cache)


# ---------- phase 2: inactive recovery ----------


def classify_inactive_batch(accessions: list[str]) -> dict[str, dict]:
    """search query 用 OR 拼接 accession;回 inactive 分類資訊(MERGED/DELETED 等)。"""
    if not accessions:
        return {}
    query = ' OR '.join(f'accession:{acc}' for acc in accessions)
    response = request_with_retry(
        'GET',
        f'{UNIPROT_BASE}/uniprotkb/search',
        params={'query': query, 'fields': 'accession,reviewed', 'format': 'json', 'size': len(accessions)},
    )
    if response is None:
        return {}
    classifications = {}
    for entry in response.json().get('results', []):
        accession = entry.get('primaryAccession')
        if not accession:
            continue
        if entry.get('entryType') != 'Inactive':
            classifications[accession] = {'inactive_type': 'ACTIVE_RECHECK'}
            continue
        inactive_reason = entry.get('inactiveReason') or {}
        classifications[accession] = {
            'inactive_type': inactive_reason.get('inactiveReasonType'),
            'merge_targets': inactive_reason.get('mergeDemergeTo') or [],
            'deleted_reason': inactive_reason.get('deletedReason'),
            'uni_parc_id': (entry.get('extraAttributes') or {}).get('uniParcId'),
        }
    return classifications


def fetch_uniparc_archive(uni_parc_id: str) -> dict | None:
    """UniParc 歸檔序列(無 gene_primary,只有 sequence/length/mass)。"""
    response = request_with_retry('GET', f'{UNIPROT_BASE}/uniparc/{uni_parc_id}.json')
    if response is None:
        return None
    sequence_block = response.json().get('sequence') or {}
    if not sequence_block.get('value'):
        return None
    return {
        'sequence': sequence_block['value'],
        'length': sequence_block.get('length'),
        'mass_Da': sequence_block.get('molWeight'),
    }


def run_inactive_phase(failed_ids: list[str], inactive_cache: dict[str, dict]) -> dict[str, dict]:
    """對 failed_ids 跑 classify + recovery;回 {accession: record} 表示已恢復的內容。
    inactive_cache 同時被 mutate 以支援續跑。"""
    pending = [acc for acc in failed_ids if acc not in inactive_cache]
    print(f'  classify pending: {len(pending)} (search batch {SEARCH_BATCH})')

    for i in range(0, len(pending), SEARCH_BATCH):
        batch = pending[i:i + SEARCH_BATCH]
        classifications = classify_inactive_batch(batch)
        for acc in batch:
            inactive_cache[acc] = classifications.get(acc, {'inactive_type': 'NOT_FOUND'})
        batch_index = i // SEARCH_BATCH + 1
        if batch_index % SEARCH_SAVE_EVERY == 0:
            save_cache(INACTIVE_CACHE_PATH, inactive_cache)
            print(f'    classified {i + len(batch)}/{len(pending)}')
    save_cache(INACTIVE_CACHE_PATH, inactive_cache)
    print(f'  classification tally: {tally_inactive(failed_ids, inactive_cache)}')

    merge_target_by_acc = {
        acc: inactive_cache[acc]['merge_targets'][0]
        for acc in failed_ids
        if inactive_cache.get(acc, {}).get('inactive_type') == 'MERGED'
        and inactive_cache.get(acc, {}).get('merge_targets')
    }
    unique_targets = sorted(set(merge_target_by_acc.values()))
    print(f'  merged targets to fetch: {len(unique_targets)}')
    target_records = {}
    for i in range(0, len(unique_targets), ACCESSIONS_BATCH):
        target_records.update(fetch_canonical_batch(unique_targets[i:i + ACCESSIONS_BATCH]))

    deleted_with_upi = [
        (acc, inactive_cache[acc]['uni_parc_id'])
        for acc in failed_ids
        if inactive_cache.get(acc, {}).get('inactive_type') == 'DELETED'
        and inactive_cache.get(acc, {}).get('uni_parc_id')
    ]
    print(f'  uniparc lookups: {len(deleted_with_upi)} (1-by-1)')
    uniparc_by_acc = {}
    for j, (acc, upi) in enumerate(deleted_with_upi, 1):
        upi_key = f'uniparc:{upi}'
        if upi_key in inactive_cache and 'sequence' in inactive_cache[upi_key]:
            uniparc_by_acc[acc] = inactive_cache[upi_key]
            continue
        archive = fetch_uniparc_archive(upi)
        if archive is not None:
            uniparc_by_acc[acc] = archive
            inactive_cache[upi_key] = archive
        if j % UNIPARC_SAVE_EVERY == 0:
            print(f'    uniparc {j}/{len(deleted_with_upi)}')
            save_cache(INACTIVE_CACHE_PATH, inactive_cache)
    save_cache(INACTIVE_CACHE_PATH, inactive_cache)

    recovered = {}
    for acc, target in merge_target_by_acc.items():
        if target in target_records:
            recovered[acc] = target_records[target]
    recovered.update(uniparc_by_acc)
    return recovered


def tally_inactive(failed_ids: list[str], inactive_cache: dict[str, dict]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for acc in failed_ids:
        kind = inactive_cache.get(acc, {}).get('inactive_type', 'UNKNOWN')
        counts[kind] = counts.get(kind, 0) + 1
    return counts


# ---------- parquet fill ----------


def build_field_lookups(records_by_acc: dict[str, dict]) -> dict[str, dict]:
    """Pivot {acc: record} → {field: {acc: value}} 方便用 Series.map 填欄。"""
    lookup_seq: dict[str, str] = {}
    lookup_length: dict[str, float] = {}
    lookup_mass_kda: dict[str, float] = {}
    lookup_gene: dict[str, str] = {}
    for acc, record in records_by_acc.items():
        if record.get('sequence'):
            lookup_seq[acc] = record['sequence']
        if record.get('length') is not None:
            lookup_length[acc] = float(record['length'])
        if record.get('mass_Da') is not None:
            lookup_mass_kda[acc] = float(record['mass_Da']) / 1000.0
        if record.get('gene_primary'):
            lookup_gene[acc] = record['gene_primary']
    return {
        'sequence': lookup_seq,
        'Sequence length': lookup_length,
        'Mol. weight [kDa]': lookup_mass_kda,
        'Gene names': lookup_gene,
    }


def fill_nulls_in_parquet(df: pd.DataFrame, lookups: dict[str, dict]) -> dict[str, tuple[int, int]]:
    """Fill only null cells. 回 {column: (before_null, after_null)} 供 audit。"""
    pid = df['Protein ID']
    null_counts: dict[str, tuple[int, int]] = {}
    for column, lookup in lookups.items():
        before = int(df[column].isna().sum())
        df[column] = df[column].where(df[column].notna(), pid.map(lookup))
        after = int(df[column].isna().sum())
        null_counts[column] = (before, after)
    return null_counts


def report_fill_counts(label: str, null_counts: dict[str, tuple[int, int]]) -> None:
    print(f'\n=== {label} ===')
    for column, (before, after) in null_counts.items():
        print(f'  {column:25s} null {before} -> {after}')


# ---------- main ----------


def main() -> None:
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

    if not PARQUET.exists():
        raise FileNotFoundError(f'parquet not found: {PARQUET}')

    print(f'load parquet {PARQUET.name}')
    df = pd.read_parquet(PARQUET)
    print(f'  shape: {df.shape}')

    unique_ids = sorted(df['Protein ID'].dropna().unique())
    print(f'  unique Protein ID: {len(unique_ids)}')

    print('\nphase 1: active fetch')
    active_cache = load_cache(ACTIVE_CACHE_PATH)
    print(f'  loaded active cache: {len(active_cache)} entries')
    run_active_phase(unique_ids, active_cache)

    active_records = {acc: record for acc, record in active_cache.items() if record.get('found')}
    print(f'\napply phase 1 fills...')
    null_counts_phase1 = fill_nulls_in_parquet(df, build_field_lookups(active_records))
    report_fill_counts('phase 1 fills', null_counts_phase1)

    failed_ids = sorted(df[df['sequence'].isna()]['Protein ID'].dropna().unique())
    if failed_ids:
        print(f'\nphase 2: inactive recovery for {len(failed_ids)} unique IDs still missing sequence')
        inactive_cache = load_cache(INACTIVE_CACHE_PATH)
        print(f'  loaded inactive cache: {len(inactive_cache)} entries')
        recovered_records = run_inactive_phase(failed_ids, inactive_cache)
        print(f'  recovered {len(recovered_records)} accessions via merge/uniparc')

        null_counts_phase2 = fill_nulls_in_parquet(df, build_field_lookups(recovered_records))
        report_fill_counts('phase 2 fills', null_counts_phase2)

    final_failed = sorted(df[df['sequence'].isna()]['Protein ID'].dropna().unique())
    print(f'\n=== final residual: {len(final_failed)} unique IDs still without sequence ===')
    if final_failed:
        residual_row_counts = (df[df['Protein ID'].isin(final_failed)]
                               .groupby('Protein ID').size().sort_values(ascending=False))
        print(residual_row_counts.head(20).to_string())
        if len(final_failed) > 20:
            print(f'  ... 共 {len(final_failed)} 個')

    df.to_parquet(PARQUET, index=False)
    print(f'\nwrote {PARQUET}')


if __name__ == '__main__':
    main()
