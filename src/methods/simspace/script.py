import os
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from simspace.omics import scdesign_fit

## VIASH START
par = {
    "input": "resources_test/spatialsimbench_mobnew/dataset_sp.h5ad",
    "output": "simulated_dataset.h5ad",
    "base": "domain",
    "seed": 1,
}
meta = {"name": "simspace"}
## VIASH END

# SimSpace's reference-based pipeline has two steps: an MRF that generates a
# new spatial layout, and a molecular-profile model that generates counts for
# that layout. The benchmark compares simulated and real spots one-to-one, so
# the layout step is skipped: the profile model (SimSpace's scDesign3 adapter,
# mean ~ label) is fitted on the reference counts and evaluated at the
# reference spots, with `spatial_cluster` as the label.
#
# `base` is accepted for API compatibility. The adapter fixes mean ~ label,
# which cannot be fitted with a single group, so `domain` and `tissue` give the
# same simulation.

print("Read input files", flush=True)
input = ad.read_h5ad(par["input"])
counts = input.layers["counts"]
counts = counts.toarray() if sp.issparse(counts) else np.asarray(counts)

ref_meta = pd.DataFrame(
    {
        "label": input.obs["spatial_cluster"].astype(int).astype(str).to_numpy(),
        "row": input.obs["row"].to_numpy(dtype=float),
        "col": input.obs["col"].to_numpy(dtype=float),
    },
    index=[f"spot_{i + 1}" for i in range(input.n_obs)],
)
new_meta = ref_meta.rename(columns={"label": "fitted_celltype"})[
    ["row", "col", "fitted_celltype"]
].reset_index(drop=True)

print("SimSpace expression simulation (scDesign3 adapter)", flush=True)
workdir = tempfile.mkdtemp()
meta_path = os.path.join(workdir, "reference_metadata.csv")
count_path = os.path.join(workdir, "reference_counts.csv")
ref_meta.to_csv(meta_path)
pd.DataFrame(counts.T, index=input.var_names, columns=ref_meta.index).to_csv(count_path)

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

# genes x spots -> spots x genes, in reference order (genes scDesign3 filtered out are 0)
sim_count = sim_count.reindex(index=input.var_names, fill_value=0)
X = sp.csr_matrix(np.rint(sim_count.to_numpy(dtype=float).T).astype(np.int32))

print("Generating output", flush=True)
output = ad.AnnData(
    layers={"counts": X},
    obs=input.obs[["row", "col"]].copy(),
    var=input.var.copy(),
    # dataset metadata only: the precomputed spatial statistics in input.uns are
    # recomputed by the metrics, and have keys anndata cannot write from Python
    uns={
        **{k: v for k, v in input.uns.items() if k.startswith("dataset_")},
        "method_id": meta["name"],
    },
)

print("Write output files", flush=True)
output.write_h5ad(par["output"], compression="gzip")
