import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import albis as ab
from albis.simulation_sphere import make_marker_and_noise_genes

## VIASH START
par = {
    "input": "resources_test/datasets/MOBNEW/dataset_sp.h5ad",
    "output": "simulated_dataset.h5ad",
    "base": "domain",
    "cells_per_spot": 10.0,
    "n_slices": 3,
    "spot_spacing_um": 100.0,
    "spot_radius_um": 27.5,
    "seed": 1,
}
meta = {"name": "albis"}
## VIASH END

# ALBIS is a de novo simulator: it builds a 3D sphere of cells with spatial
# domains, draws NB counts per cell, places molecules, slices the sphere and
# aggregates molecules into Visium-like spots. It has no fitting step, so this
# component calibrates its parameters to the reference dataset:
#   - number of spatial domains   <- number of reference spatial clusters
#   - domain x cell type mixture  <- mean CARD cell type proportions per cluster
#   - number of genes / names     <- reference genes, matched by mean-expression rank
#   - number of spots             <- sphere radius chosen so the middle slice
#                                    holds at least as many spots as the reference
#   - gene mean distribution      <- log-normal fit to reference gene means
#   - NB dispersion (theta)       <- method-of-moments fit to reference counts
#   - library size                <- pilot run, then rescale baseline expression
# `base` is accepted for API compatibility: ALBIS always simulates the whole
# tissue in one pass, so `domain` and `tissue` give the same simulation.

rng = np.random.default_rng(par["seed"])

print("Read input files", flush=True)
input = ad.read_h5ad(par["input"])
counts = input.layers["counts"]
counts = counts.toarray() if sp.issparse(counts) else np.asarray(counts)
counts = counts.astype(float)
n_spots_ref, n_genes_ref = counts.shape

print("Estimate parameters from the reference", flush=True)
# spatial domains
clusters = input.obs["spatial_cluster"].to_numpy()
cluster_labels, cluster_sizes = np.unique(clusters, return_counts=True)
n_domains = len(cluster_labels)
if n_domains < 2:
    raise ValueError("ALBIS needs at least two spatial domains in the reference")

# domain x cell type mixture
if "celltype_proportions" in input.obsm:
    props = np.asarray(input.obsm["celltype_proportions"], dtype=float)
    mix_ref = (
        pd.DataFrame(props).groupby(clusters).mean().loc[cluster_labels].to_numpy()
    )
    mix_ref = np.clip(mix_ref, 1e-6, None)
else:
    # no deconvolution available: one cell type enriched per domain
    mix_ref = np.full((n_domains, n_domains), 0.3 / max(1, n_domains - 1))
    np.fill_diagonal(mix_ref, 0.7)
mix_ref = mix_ref / mix_ref.sum(axis=1, keepdims=True)
n_cell_types = mix_ref.shape[1]

# gene means and library size
gene_mean = counts.mean(axis=0)
expressed = gene_mean > 0
log_gene_mean = np.log(gene_mean[expressed])
gene_lognormal_sigma = float(np.std(log_gene_mean)) if expressed.sum() > 1 else 0.7
lib_ref = counts.sum(axis=1)
target_lib = float(np.mean(lib_ref))
lib_pos = lib_ref[lib_ref > 0]
cell_size_sigma = float(np.std(np.log(lib_pos))) if lib_pos.size > 1 else 0.35

# NB dispersion: theta_g = mu^2 / (var - mu) on size-factor normalised counts
size_factor = lib_ref / np.mean(lib_ref[lib_ref > 0])
size_factor[size_factor <= 0] = 1.0
norm = counts / size_factor[:, None]
mu = norm.mean(axis=0)
var = norm.var(axis=0, ddof=1)
ok = (mu > 0) & (var > mu)
if ok.sum() > 0:
    theta_g = np.clip(mu[ok] ** 2 / (var[ok] - mu[ok]), 0.05, 1000)
    theta = float(np.median(theta_g))
    q75, q25 = np.percentile(theta_g, [75, 25])
    theta_jitter = float(min((q75 - q25) / 1.349, theta / 2))
else:
    theta, theta_jitter = 100.0, 0.0  # no overdispersion in the reference
print(
    f"  domains={n_domains} cell_types={n_cell_types} genes={n_genes_ref} "
    f"spots={n_spots_ref} mean_lib={target_lib:.1f} theta={theta:.3f}",
    flush=True,
)

# gene panel: smallest marker panel that gives at least as many genes as the reference
marker_genes_per_type = 2
while True:
    gene_names, *_ = make_marker_and_noise_genes(
        n_cell_types=n_cell_types,
        marker_genes_per_type=marker_genes_per_type,
    )
    if len(gene_names) >= n_genes_ref:
        break
    marker_genes_per_type += 1

# tissue size: the middle slice is a disc of radius ~R, which should hold at
# least n_spots_ref spots on the hexagonal lattice (10% margin for the edge)
spacing = par["spot_spacing_um"]
hex_area = spacing**2 * np.sqrt(3) / 2
sphere_R = 1.1 * np.sqrt(n_spots_ref * hex_area / np.pi)
sphere_R = max(sphere_R, 2 * spacing)
n_slices = par["n_slices"]
if n_slices % 2 == 0:
    raise ValueError("n_slices must be odd so that one slice crosses the centre")
slab_thickness = 2 * sphere_R / n_slices
cell_density = par["cells_per_spot"] / (
    np.pi * par["spot_radius_um"] ** 2 * slab_thickness
)
n_cells = int(np.ceil(cell_density * 4 / 3 * np.pi * sphere_R**3))
print(f"  sphere_R={sphere_R:.0f}um n_cells={n_cells} n_slices={n_slices}", flush=True)


def run_albis(log_mu, domain_type_mix):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        sim = ab.simulate_3d_molecule_sphere_multires(
            sphere_R_um=sphere_R,
            n_cells=n_cells,
            n_domains=n_domains,
            n_cell_types=n_cell_types,
            domain_type_mix=domain_type_mix,
            marker_genes_per_type=marker_genes_per_type,
            base_gene_lognormal=(log_mu, gene_lognormal_sigma),
            cell_size_lognormal=(0.0, cell_size_sigma),
            theta=theta,
            theta_jitter=theta_jitter,
            n_slices=n_slices,
            slice_axes=("Z",),
            output_modalities=("spot",),
            capture_window_um=False,
            spot_spacing_um=spacing,
            spot_radius_um=par["spot_radius_um"],
            batch_sigma=0.0,  # a single slice is returned: no batch effect
            seed=par["seed"],
        )
    spots = sim["spot_adatas"]["Z"]
    spots = spots[
        (spots.obs["slice_id"].to_numpy() == n_slices // 2)
        & ~spots.obs["is_empty"].to_numpy().astype(bool)
    ].copy()
    return spots


def select_central_spots(spots, n):
    # keep the n spots closest to the slice centre: a compact tissue section
    xy = np.asarray(spots.obsm["spatial"])
    dist = np.linalg.norm(xy - xy.mean(axis=0), axis=1)
    return spots[np.sort(np.argsort(dist)[:n])].copy()


print("ALBIS pilot run (library size calibration)", flush=True)
# a low-expression pilot is enough to measure the capture rate: counts scale
# linearly with exp(log_mu), and the geometry is fixed by the seed
pilot_log_mu = 0.0
pilot = run_albis(pilot_log_mu, mix_ref)
if pilot.n_obs < n_spots_ref:
    raise RuntimeError(
        f"ALBIS produced {pilot.n_obs} spots, fewer than the {n_spots_ref} in the reference"
    )
pilot = select_central_spots(pilot, n_spots_ref)
pilot_lib = float(np.asarray(pilot.X.sum(axis=1)).mean())
log_mu = pilot_log_mu + np.log(target_lib / pilot_lib)

# match ALBIS domains to reference clusters by size rank
dom_ids = pilot.obs["domain_true"].str.slice(1).astype(int).to_numpy()
sim_sizes = np.bincount(dom_ids, minlength=n_domains)
sim_order = np.argsort(-sim_sizes, kind="stable")
ref_order = np.argsort(-cluster_sizes, kind="stable")
albis_to_ref = np.empty(n_domains, dtype=int)  # ALBIS domain -> reference cluster index
albis_to_ref[sim_order] = ref_order
domain_type_mix = mix_ref[albis_to_ref]

print("ALBIS simulation start", flush=True)
spots = run_albis(log_mu, domain_type_mix)
if spots.n_obs < n_spots_ref:
    raise RuntimeError(
        f"ALBIS produced {spots.n_obs} spots, fewer than the {n_spots_ref} in the reference"
    )
spots = select_central_spots(spots, n_spots_ref)

print("Generating output", flush=True)
X = sp.csr_matrix(spots.X).astype(np.int32)

# genes: drop surplus simulated genes at random, then give each simulated gene
# the name of the reference gene with the same mean-expression rank
keep = np.sort(rng.choice(X.shape[1], size=n_genes_ref, replace=False))
X = X[:, keep]
sim_rank = np.argsort(np.asarray(X.mean(axis=0)).ravel(), kind="stable")
ref_rank = np.argsort(gene_mean, kind="stable")
gene_order = np.empty(n_genes_ref, dtype=int)  # reference gene j <- simulated column
gene_order[ref_rank] = sim_rank
X = X[:, gene_order]

# spot coordinates in units of the spot spacing, aligned to the reference grid
xy = np.asarray(spots.obsm["spatial"], dtype=float) / spacing
xy = xy - xy.min(axis=0)
row = xy[:, 1] + float(input.obs["row"].min())
col = xy[:, 0] + float(input.obs["col"].min())

dom_ids = spots.obs["domain_true"].str.slice(1).astype(int).to_numpy()
spatial_cluster = cluster_labels[albis_to_ref[dom_ids]].astype(int)

obs = pd.DataFrame(
    {"row": row, "col": col, "spatial_cluster": spatial_cluster},
    index=[f"spot{i + 1}" for i in range(X.shape[0])],
)

output = ad.AnnData(
    layers={"counts": X},
    obs=obs,
    var=input.var.copy(),
    uns={**input.uns, "method_id": meta["name"]},
)

print("Write output files", flush=True)
output.write_h5ad(par["output"], compression="gzip")
