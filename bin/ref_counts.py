#!/usr/bin/env python3
"""
Shared helper: put the raw counts of a single-cell reference in adata.X.

Public h5ad files store raw counts in different places:
  - layers['counts'] (Scanpy workflow, X = normalised)   -> --ref_counts_layer counts
  - X itself (GEO / CELLxGENE exports)                     -> --ref_counts_layer X
  - adata.raw.X (older Scanpy convention)                  -> --ref_counts_layer raw
cell2location (negative binomial) and RCTD need raw integer counts, so the
chosen matrix is checked and the run stops with a clear message otherwise.
"""
import numpy as np
import scipy.sparse as sp


REF_HINT = "set --ref_counts_layer to where the reference keeps them ('X', 'raw' or a layers[] name)"


def _check_counts(X, where, n_rows=2000, label="ref_counts_layer", hint=REF_HINT):
    sub = X[: min(n_rows, X.shape[0])]
    vals = sub.data if sp.issparse(sub) else np.asarray(sub).ravel()
    if vals.size == 0:
        raise SystemExit(f"{label} '{where}': the first {sub.shape[0]} cells have no non-zero values")
    vmin = float(vals.min())
    non_int = float(np.abs(vals - np.round(vals)).max())
    if vmin < 0 or non_int > 1e-6:
        raise SystemExit(
            f"{label} '{where}' does not look like raw counts "
            f"(min {vmin:.3g}, max deviation from an integer {non_int:.3g}). "
            f"cell2location and RCTD need raw integer counts: {hint}.")


def use_raw_counts(adata, where="counts", label="ref_counts_layer", hint=REF_HINT):
    """Return an AnnData whose X holds the raw counts found at `where`; layers are dropped."""
    if where == "raw":
        if adata.raw is None:
            raise SystemExit("ref_counts_layer 'raw': the reference has no adata.raw")
        out = adata.raw.to_adata()          # keeps obs; var = raw var (may contain more genes)
        out.obs = adata.obs.copy()
    elif where == "X":
        out = adata
    else:
        if where not in adata.layers:
            raise SystemExit(
                f"ref_counts_layer '{where}' not found in the reference "
                f"(layers: {list(adata.layers.keys()) or 'none'}; raw: {'yes' if adata.raw is not None else 'no'}). "
                f"Use 'X' if X holds the raw counts, or 'raw' for adata.raw.")
        adata.X = adata.layers[where]
        out = adata
    for k in list(out.layers.keys()):
        del out.layers[k]
    out.raw = None
    if not sp.issparse(out.X):
        out.X = sp.csr_matrix(out.X)
    _check_counts(out.X, where, label=label, hint=hint)
    out.layers["counts"] = out.X           # downstream code that still reads layers['counts'] keeps working
    print(f"Counts taken from '{where}': {out.n_obs} cells x {out.n_vars} genes")
    return out
