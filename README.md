# 7-integrate-py

OmniBenchmark Python-based integration/batch-correction modules. Currently implements Scanorama (`scanorama`).

## Setup

```bash
pixi install
pixi run check
```

## Usage

Arguments are parsed with [obkit](https://github.com/omnibenchmark/obkit),
omnibenchmark api 0.8.0. Run from the module root; inputs come from the INTG8
stage schema (`src/common/schema/INTG8.json`), the output path from
`--output corrected_tsv=PATH`, and `--n_neighbors`, `--sigma` and `--random_seed` are required. The batch
column is `batch_var` in `--properties_info`.

```bash
python scanorama.py \
  --embedding_tsv path/to/pc_exact_embedding.tsv \
  --loadings_tsv path/to/pc_exact_loadings.tsv \
  --normalized_selected_h5 path/to/normalized_selected.h5 \
  --rawdata_h5ad path/to/be1.h5ad \
  --properties_info path/to/be1_properties.yaml \
  --n_neighbors 20 \
  --sigma 15 \
  --random_seed 42 \
  --output corrected_tsv=out/in_scanorama_corrected.tsv
```

`--loadings_tsv` and `--normalized_selected_h5` are part of the stage contract
but not read.

## Output

`corrected_tsv`: the corrected embedding, one row per cell, in the same layout as the PCA input:

```
cell_id            corrected_dim1  corrected_dim2  ...  corrected_dim50
AAACCTGAGAAACCAT   0.312          -1.045           ...  0.008
```

## Entrypoints

| Entrypoint  | Script       | Method    |
|-------------|--------------|-----------|
| `scanorama` | scanorama.py | Scanorama |

## Parameters

No defaults; the plan passes all three (`in_scanorama` uses the values below).

| Parameter | Description                                    | Plan value |
|-----------|------------------------------------------------|------------|
| `n_neighbors` | Number of nearest neighbors used to identify mutual nearest neighbors across batches (scanorama's `knn`) | 20     |
| `sigma`   | Bandwidth for Gaussian correction kernel        | 15     |
| `random_seed` | Scanorama's `seed` (numpy and `random`) | 42     |
