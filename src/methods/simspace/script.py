import os
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import ConvexHull
from simspace import spatial, util
from simspace.omics import scdesign_fit
from simspace.optimize import spatial_fit

## VIASH START
par = {
    "input": "resources_test/datasets/MOBNEW/dataset_sp.h5ad",
    "output": "simulated_dataset.h5ad",
    "base": "domain",
    "n_niches": 2,
    "population_size": 20,
    "generations": 10,
    "neighbor_distance": 3,
    "seed": 1,
}
meta = {"name": "simspace"}
## VIASH END

# SimSpace reference-based simulation, as in `simspace reference-based`:
#   1. spatial: fit the MRF parameters (niche / cell type affinities, densities,
#      smoothness) with an evolutionary algorithm so that the simulated layout
#      matches the reference's local label entropy and per-label Moran's I,
#      then sample a new layout from the fitted parameters.
#   2. expression: SimSpace's scDesign3 adapter, fitted on the reference counts
#      with mean ~ label, generates counts for the new layout.
# Spots are treated as SimSpace "cells" and `spatial_cluster` as the label.
# `base` is accepted for API compatibility. SimSpace models expression per label
# (its scDesign3 adapter fixes mean ~ label, which cannot be fitted with a single
# group) and simulates the whole layout in one pass, so `domain` and `tissue`
# give the same simulation.


def hull_area(xy):
    return float(ConvexHull(xy).volume)  # in 2D, volume is the area


def main():
    print("Read input files", flush=True)
    input = ad.read_h5ad(par["input"])
    counts = input.layers["counts"]
    counts = counts.toarray() if sp.issparse(counts) else np.asarray(counts)
    n_spots = input.n_obs

    labels = input.obs["spatial_cluster"].astype(int).astype(str).to_numpy()
    ref_meta = pd.DataFrame(
        {
            "label": labels,
            "row": input.obs["row"].to_numpy(dtype=float),
            "col": input.obs["col"].to_numpy(dtype=float),
        },
        index=[f"spot_{i + 1}" for i in range(n_spots)],
    )
    n_labels = ref_meta["label"].nunique()

    print("Compute reference spatial statistics", flush=True)
    xy_ref = ref_meta[["col", "row"]]
    morans_i = spatial.integrate_morans_I(ref_meta["label"], xy_ref, ref_meta["label"].unique())
    label_counts = ref_meta["label"].value_counts().sort_index()
    morans_i = np.asarray([morans_i[i] for i in np.argsort(-label_counts)])
    local_entropy = spatial.calculate_local_entropy(ref_meta["label"], xy_ref)
    entropy_density, _ = np.histogram(
        local_entropy, bins=[v / 4 for v in range(12)], density=True
    )
    target = np.hstack((entropy_density, morans_i))

    # lattice size: SimSpace keeps on average ~20% of lattice sites
    side = int(np.ceil(np.sqrt(n_spots / 0.2)))
    neighbors = spatial.generate_offsets(par["neighbor_distance"], "manhattan")

    print(f"SimSpace spatial fit on a {side}x{side} lattice", flush=True)
    params = spatial_fit(
        target=target,
        population_size=par["population_size"],
        generations=par["generations"],
        mutation_rate=0.2,
        crossover_rate=0.6,
        shape=(side, side),
        n_group=par["n_niches"],
        n_state=n_labels,
        custom_neighbor=neighbors,
        num_iterations=4,
        n_iter=6,
        replicate=1,
        seed=par["seed"],
        parallel=True,
        verbose=False,
    )

    print("SimSpace spatial simulation", flush=True)
    # grow the lattice until the layout has at least as many cells as spots
    for _ in range(10):
        sim = util.sim_from_params(
            params,
            shape=(side, side),
            num_iteration=4,
            n_iter=6,
            custom_neighbor=neighbors,
            step=0.2,
            seed=par["seed"],
        )
        n_sim = len(sim.meta)
        if n_sim >= n_spots:
            break
        side = int(np.ceil(side * np.sqrt(1.15 * n_spots / max(n_sim, 1))))
    else:
        raise RuntimeError(f"SimSpace produced {n_sim} cells, fewer than {n_spots} spots")

    sim_meta = sim.meta.reset_index(drop=True)
    # keep the n_spots cells closest to the lattice centre
    xy_sim = sim_meta[["col", "row"]].to_numpy(dtype=float)
    dist = np.linalg.norm(xy_sim - xy_sim.mean(axis=0), axis=1)
    sim_meta = sim_meta.iloc[np.sort(np.argsort(dist)[:n_spots])].reset_index(drop=True)

    # simulated label = reference label with the same frequency rank (SimSpace's mapping)
    rank_to_label = dict(
        enumerate(ref_meta["label"].value_counts().index, start=1)
    )
    sim_meta["fitted_celltype"] = sim_meta["state_rank"].map(rank_to_label)
    if sim_meta["fitted_celltype"].isna().any():
        raise ValueError("Simulated states could not be mapped to reference labels")

    # put the simulated coordinates on the reference grid scale (same tissue area)
    xy_sim = sim_meta[["col", "row"]].to_numpy(dtype=float)
    scale = np.sqrt(hull_area(xy_ref.to_numpy()) / hull_area(xy_sim))
    xy_sim = (xy_sim - xy_sim.min(axis=0)) * scale + xy_ref.min(axis=0).to_numpy()
    sim_meta["col"] = xy_sim[:, 0]
    sim_meta["row"] = xy_sim[:, 1]

    print("SimSpace expression simulation (scDesign3 adapter)", flush=True)
    workdir = tempfile.mkdtemp()
    fit_meta = ref_meta
    new_meta = sim_meta[["row", "col", "fitted_celltype"]].copy()
    meta_path = os.path.join(workdir, "reference_metadata.csv")
    count_path = os.path.join(workdir, "reference_counts.csv")
    fit_meta.to_csv(meta_path)
    pd.DataFrame(
        counts.T, index=input.var_names, columns=fit_meta.index
    ).to_csv(count_path)

    # the adapter writes its intermediate files to ./tmp
    cwd = os.getcwd()
    os.chdir(workdir)
    try:
        sim_count, _ = scdesign_fit(
            count_path,
            meta_path,
            "label",
            "row",
            "col",
            new_meta,
            seed=par["seed"],
            family="nb",
        )
    finally:
        os.chdir(cwd)
    if sim_count is None:
        raise RuntimeError("SimSpace scDesign3 adapter failed, see the R output above")

    # genes x cells -> cells x genes, reference gene order (genes scDesign3 filtered out are 0)
    sim_count = sim_count.reindex(index=input.var_names, fill_value=0)
    X = sp.csr_matrix(np.rint(sim_count.to_numpy(dtype=float).T).astype(np.int32))

    print("Generating output", flush=True)
    obs = pd.DataFrame(
        {
            "row": sim_meta["row"].to_numpy(dtype=float),
            "col": sim_meta["col"].to_numpy(dtype=float),
            "spatial_cluster": sim_meta["fitted_celltype"].astype(int).to_numpy(),
        },
        index=[f"spot{i + 1}" for i in range(n_spots)],
    )
    output = ad.AnnData(
        layers={"counts": X},
        obs=obs,
        var=input.var.copy(),
        uns={**input.uns, "method_id": meta["name"]},
    )

    print("Write output files", flush=True)
    output.write_h5ad(par["output"], compression="gzip")


if __name__ == "__main__":
    main()
