# SeqTherm_TPP

Predict protein melting temperature (Tm) and thermal stability curves from the Meltome Atlas proteome thermal stability dataset (Jarzab et al. 2020, *Nature Methods*).

## Usage

```bash
pip install -r requirements.txt
```

Pipeline (run in order):

```bash
# 1. Build raw parquet from 60 MaxQuant xlsx files
python src/scripts/build_raw_proteinGroups_meta.py

# 2. Fill metadata from UniProt
python src/scripts/fill_uniprot.py

# 3. MMseqs2 clustering + 5-fold split (prevents homology leakage)
python src/scripts/build_mmseqs_cv5fold.py

# 4. Per-row curve fitting: 4PL or TPP 3-param sigmoid
python src/scripts/fit_4pl.py
python src/scripts/fit_tpp.py

# 5. ESM-C 600M sequence embeddings (GPU)
python src/scripts/build_esmc_embeddings.py

# 6. Train curve-parameter predictor (--target-set {4pl,tpp})
python src/scripts/train_curve_predictor.py --target-set tpp
```

Analysis scripts live in `src/analysis/`, worklogs in `doc/data_processing/`. Full change history in [CHANGELOG.md](CHANGELOG.md).
