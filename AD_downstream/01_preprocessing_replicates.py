from pathlib import Path
import re

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


BASE_DIR = Path(".")
REPLICATE_DIRS = {
    "replicate1": BASE_DIR / "combinereplicate",
    "replicate2": BASE_DIR / "01_data_check",
}
OUTPUT_FILE = Path("ADcombined_replicate1and2_notpoints.h5ad")


def parse_sample(file_path, replicate):
    """Parse metadata from names such as 4mAD_replicate1.h5ad."""
    type_name = re.sub(r"_replicate[12]$", "", file_path.stem)
    match = re.fullmatch(r"(.+?)(AD|WT)", type_name)
    if match is None:
        raise ValueError(f"Cannot parse age/group from filename: {file_path.name}")

    age, group = match.groups()
    return {
        "file": str(file_path),
        "group": group,
        "age": age,
        "type": type_name,
        "replicate": replicate,
        "sample_id": f"{type_name}_{replicate}",
    }


def find_samples():
    samples = []
    for replicate, data_dir in REPLICATE_DIRS.items():
        pattern = f"*_replicate{replicate[-1]}.h5ad"
        samples.extend(
            parse_sample(file_path, replicate)
            for file_path in sorted(data_dir.glob(pattern))
        )

    if not samples:
        input_dirs = "\n".join(str(path) for path in REPLICATE_DIRS.values())
        raise FileNotFoundError(
            "No input files were found. Check these directories:\n" + input_dirs
        )

    age_order = {"4m": 0, "8m": 1, "14m": 2}
    group_order = {"AD": 0, "WT": 1}
    return sorted(
        samples,
        key=lambda sample: (
            age_order.get(sample["age"], 99),
            group_order.get(sample["group"], 99),
            sample["replicate"],
            sample["type"],
        ),
    )


def load_and_merge(samples):
    all_adatas = []

    for sample in samples:
        print(f"Loading {sample['file']}")
        adata = ad.read_h5ad(sample["file"])

        # Remove this table immediately so it is never carried into concatenation.
        removed = adata.uns.pop("remain_reads_info", None)
        if removed is not None:
            print("  Removed adata.uns['remain_reads_info']")

        prefix = sample["sample_id"]
        adata.obs = adata.obs.copy()
        adata.obs["original_barcode"] = adata.obs.index.astype(str)
        adata.obs.index = prefix + "-" + adata.obs.index.astype(str)
        adata.obs["cell_barcode"] = adata.obs.index.astype(str)
        adata.obs["group"] = sample["group"]
        adata.obs["age"] = sample["age"]
        adata.obs["type"] = sample["type"]
        adata.obs["replicate"] = sample["replicate"]
        adata.obs["sample_id"] = sample["sample_id"]
        all_adatas.append(adata)

    merged = ad.concat(
        all_adatas,
        axis=0,
        join="outer",
        label="batch",
        keys=[sample["sample_id"] for sample in samples],
        fill_value=0,
        index_unique=None,
    )
    merged.uns.pop("remain_reads_info", None)
    return merged


def as_1d(values):
    if hasattr(values, "A1"):
        return values.A1
    if hasattr(values, "toarray"):
        return np.asarray(values).ravel()
    return np.asarray(values).ravel()


def filter_each_sample(adata_merged):
    adatas_by_sample = []

    for sample_id in adata_merged.obs["sample_id"].unique():
        print(f"\n--- Filtering sample_id: {sample_id} ---")
        adata_sample = adata_merged[
            adata_merged.obs["sample_id"] == sample_id
        ].copy()
        initial_cells = adata_sample.n_obs
        initial_genes = adata_sample.n_vars

        n_genes_by_cell = as_1d((adata_sample.X > 0).sum(axis=1))
        expressed_gene_mask = n_genes_by_cell >= 10
        print(
            "  Cells removed by <10 gene criterion: "
            f"{np.sum(~expressed_gene_mask)} / {initial_cells}"
        )

        if "total_counts" in adata_sample.obs:
            total_counts = adata_sample.obs["total_counts"].to_numpy()
        else:
            total_counts = as_1d(adata_sample.X.sum(axis=1))

        median = np.median(total_counts)
        mad = np.median(np.abs(total_counts - median))
        count_mask = (
            (total_counts >= median - 3 * mad)
            & (total_counts <= median + 3 * mad)
        )
        print(
            "  Cells removed by 3MAD total_count: "
            f"{np.sum(~count_mask)} / {initial_cells}"
        )

        cell_mask = expressed_gene_mask & count_mask
        retained_cells = int(np.sum(cell_mask))
        print(
            "  Cells retained after both filters: "
            f"{retained_cells} / {initial_cells} "
            f"({retained_cells / initial_cells:.2%})"
        )

        adata_sample = adata_sample[cell_mask].copy()
        n_cells_by_gene = as_1d((adata_sample.X > 0).sum(axis=0))
        gene_mask = n_cells_by_gene >= 10
        print(
            "  Genes removed (<10 cells): "
            f"{np.sum(~gene_mask)} / {initial_genes}"
        )

        adata_sample = adata_sample[:, gene_mask].copy()
        print(
            f"  After filtering: {adata_sample.n_obs} cells, "
            f"{adata_sample.n_vars} genes."
        )
        adatas_by_sample.append(adata_sample)

    filtered = ad.concat(adatas_by_sample, axis=0)
    filtered.uns.pop("remain_reads_info", None)
    print(f"\nFiltered adata shape: {filtered.shape}")
    return filtered


def filter_genes_by_max_count(adata_filtered):
    max_counts_per_sample = (
        adata_filtered.to_df()
        .groupby(adata_filtered.obs["sample_id"])
        .max()
    )
    keep_gene_mask = (max_counts_per_sample > 3).any(axis=0)
    filtered_genes = max_counts_per_sample.columns[keep_gene_mask]
    removed_genes = max_counts_per_sample.columns[~keep_gene_mask]

    print(
        "Genes retained with max_counts > 3 in at least one sample_id: "
        f"{keep_gene_mask.sum()} / {len(keep_gene_mask)}"
    )
    if len(removed_genes) > 0:
        print("Genes removed (max_counts <= 3 in all sample_ids):")
        for gene in removed_genes:
            print(gene)

    return adata_filtered[:, filtered_genes].copy()


def add_processed_layers(adata):
    adata.layers["totalRNA_raw"] = adata.X.copy()
    adata.layers["ntRNA_raw"] = adata.layers.pop("ntRNA")
    adata.layers["rbRNA_raw"] = adata.layers.pop("rbRNA")
    adata.layers["TE"] = (
        adata.layers["rbRNA_raw"] / adata.layers["totalRNA_raw"]
    )

    total_counts = as_1d(adata.layers["totalRNA_raw"].sum(axis=1))
    median_counts = np.median(total_counts)
    print(f"Median totalRNA_raw counts per cell: {median_counts:.2f}")

    scale_factor = median_counts / (total_counts + 1e-8)
    total_rna_raw = adata.layers["totalRNA_raw"]
    if sp.issparse(total_rna_raw):
        total_rna_norm = total_rna_raw.multiply(scale_factor[:, None])
    else:
        total_rna_norm = total_rna_raw * scale_factor[:, None]

    adata.layers["totalRNA_norm"] = total_rna_norm
    adata.layers["totalRNA_log"] = (
        total_rna_norm.log1p()
        if sp.issparse(total_rna_norm)
        else np.log1p(total_rna_norm)
    )

    if sp.issparse(total_rna_norm):
        adata.layers["rbRNA_norm"] = total_rna_norm.multiply(
            adata.layers["TE"]
        )
    else:
        adata.layers["rbRNA_norm"] = (
            total_rna_norm * adata.layers["TE"]
        )

    rb_rna_norm = adata.layers["rbRNA_norm"]
    adata.layers["rbRNA_log"] = (
        rb_rna_norm.log1p()
        if sp.issparse(rb_rna_norm)
        else np.log1p(rb_rna_norm)
    )

    for layer_name in list(adata.layers.keys()):
        if sp.issparse(adata.layers[layer_name]):
            adata.layers[layer_name] = adata.layers[layer_name].tocsr()

    adata.uns.pop("remain_reads_info", None)
    return adata


def main():
    samples = find_samples()
    print(pd.DataFrame(samples).to_string(index=False))

    adata = load_and_merge(samples)
    adata = filter_each_sample(adata)
    adata = filter_genes_by_max_count(adata)
    adata = add_processed_layers(adata)
    adata.write_h5ad(OUTPUT_FILE)
    print(f"\nSaved: {OUTPUT_FILE.resolve()}")


if __name__ == "__main__":
    main()
