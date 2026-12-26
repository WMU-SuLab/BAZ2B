import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scvelo as scv

# 1. Run from the project root with the ten velocyto files in the current directory.
INPUT = Path("data/pcw")
OUT = Path("result/PCW")
SAMPLES = "pcw9 pcw10 pcw11 pcw14 pcw15 pcw18 pcw20 pcw23 pcw26_o pcw26_n".split()
CLUSTERS = "8 5 2 10 12 26 19 7 37".split()
COLORS = {"Cones": "#ef6f6a", "NPCs": "#c3bc3f", "RPCs": "#55ad89", "Rods": "#baa094"}


# 2. Match velocyto cell IDs to the Seurat convention before building any graphs.
def cell_id(name, sample):
    match = re.search(r"[ACGT]{16}", name)
    return f"{sample}_{match.group()}-1" if match else name


def read_sample(sample, valid_ids):
    obj = ad.read_loom(f"run_count_{sample}.loom")
    if not {"spliced", "unspliced"}.issubset(obj.layers):
        raise ValueError(f"Missing spliced or unspliced counts in {sample}")
    obj.obs_names = [cell_id(name, sample) for name in obj.obs_names]
    keep = obj.obs_names.isin(valid_ids) & ~obj.obs_names.duplicated()
    print(f"{sample}: matched {keep.sum()} of {obj.n_obs} cells")
    if not keep.any():
        raise ValueError(f"No matched cells in {sample}. Check the barcode format.")
    return obj[keep, ~obj.var_names.duplicated()].copy()


def load_data():
    meta = pd.read_csv(INPUT / "pcw_metadata.csv", index_col=0, dtype={"seurat_clusters": str})
    umap = pd.read_csv(INPUT / "pcw_umap.csv", index_col=0)
    if not meta.index.is_unique or not umap.index.is_unique or umap.shape[1] != 2:
        raise ValueError("Expected unique cell IDs and two UMAP coordinate columns.")
    valid_ids = meta.index.intersection(umap.index)
    data = ad.concat({s: read_sample(s, valid_ids) for s in SAMPLES}, label="sample", join="inner")
    data.obs["celltype"] = meta.loc[data.obs_names, "identity.celltype"].astype("category")
    data.obs["seurat_clusters"] = meta.loc[data.obs_names, "seurat_clusters"].astype("category")
    data.obsm["X_umap"] = umap.loc[data.obs_names].to_numpy(dtype=float)
    if (not data.obs_names.is_unique or data.obs[["celltype", "seurat_clusters"]].isna().any().any()
            or not np.isfinite(data.obsm["X_umap"]).all()):
        raise ValueError("Check for duplicate barcodes, missing labels or invalid coordinates.")
    return data


# 3. Rebuild the neighbor graph and fit dynamics independently for each population.
def fit_velocity(data, root_column, root_label):
    roots = np.flatnonzero(data.obs[root_column] == root_label)
    if not roots.size:
        raise ValueError(f"Missing root population: {root_column} = {root_label}")
    sc.pp.pca(data, n_comps=30, use_highly_variable=True)
    sc.pp.neighbors(data, n_pcs=30, n_neighbors=30, use_rep="X_pca")
    scv.pp.moments(data, n_pcs=30, n_neighbors=30)
    scv.tl.recover_dynamics(data, n_jobs=8, show_progress_bar=False)
    scv.tl.velocity(data, mode="dynamical")
    scv.tl.velocity_graph(data, show_progress_bar=False)

    # Use the first matching cell as the explicit root for latent time.
    data.uns["iroot"] = int(roots[0])
    data.obs["velocity_root"] = 0.0
    data.obs.iloc[roots[0], data.obs.columns.get_loc("velocity_root")] = 1.0
    scv.tl.latent_time(data, root_key="velocity_root")


# 4. Plot velocity and latent time on the original Seurat UMAP.
def save_plot(filename):
    plt.savefig(OUT / filename, dpi=300, bbox_inches="tight")
    plt.close("all")


def plot_velocity(data, color, filename):
    scv.pl.velocity_embedding_stream(
        data, basis="umap", color=color, density=1.6, linewidth=1.2, arrow_size=1,
        arrow_color="black", alpha=0.8, legend_loc="right margin", figsize=(7, 7), show=False
    )
    save_plot(filename)


def plot_time(data, key, title, filename):
    scv.pl.scatter(data, basis="umap", color=key, color_map="plasma", title=title,
                   fontsize=14, figsize=(7, 7), show=False)
    save_plot(filename)


# 5. Overlay external module scores when available.
def plot_modules(data):
    path = INPUT / "output_data.xlsx"
    if not path.exists():
        print(f"Skipping module plots: {path} not found.")
        return
    modules = ["M1", "M2", "M3", "M7"]
    scores = pd.read_excel(path, index_col="Cell_ID")
    data.obs[modules] = scores.loc[data.obs_names, modules]
    sc.pl.umap(data, color=modules, color_map="plasma", ncols=2, vmin=0, vmax=10,
               frameon=False, show=False)
    save_plot("UMAP_ME2.pdf")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    data = load_data()

    # 6. Filter by shared counts, normalize layers and select highly variable genes.
    scv.pp.filter_genes(data, min_shared_counts=20)
    scv.pp.normalize_per_cell(data)
    sc.pp.log1p(data)
    sc.pp.highly_variable_genes(data, n_top_genes=2000)

    # Copy before fitting to avoid carrying full-population dynamics into the subset.
    missing = set(CLUSTERS) - set(data.obs["seurat_clusters"])
    if missing:
        raise ValueError(f"Missing Seurat clusters: {sorted(missing)}")
    sub = data[data.obs["seurat_clusters"].isin(CLUSTERS)].copy()

    # 7. Fit all matched cells with a retinal progenitor as the root.
    fit_velocity(data, "celltype", "RPCs")
    plot_velocity(data, "sample", "pcw_stream.png")
    plot_time(data, "latent_time", "Latent time", "pcw_lt_all.png")
    data.write_h5ad(OUT / "pcw_all.h5ad")
    del data

    # 8. Refit the selected clusters with a root cell from cluster 26.
    fit_velocity(sub, "seurat_clusters", "26")
    sub.uns["celltype_colors"] = [COLORS.get(c, "#999999") for c in sub.obs["celltype"].cat.categories]
    plot_velocity(sub, "celltype", "pcw_4cells_celltype_Velocity.svg")
    plot_time(sub, "latent_time", "Latent time", "pcw_lt_clusters_raw.svg")

    # 9. Retain the original reversed display scale separately from scVelo latent time.
    sub.obs["display_time"] = (1 - sub.obs["latent_time"]) ** 2.3
    plot_time(sub, "display_time", "Reversed latent time (power 2.3)", "pcw_lt_clusters.svg")
    table = sub.obs[["celltype", "sample", "display_time", "latent_time"]].copy()
    table.columns = ["CellType", "PCW_Time", "Latent_Time", "Latent_Time_Raw"]
    table.to_csv(OUT / "cell_pcw_lt.csv", index_label="Cell_ID")
    sub.write_h5ad(OUT / "pcw_subset.h5ad")
    plot_modules(sub)


if __name__ == "__main__":
    main()
