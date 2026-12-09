"""Research prototypes of candidate negative controls for spatial context transfer.

Status: RESEARCH PROTOTYPE - not part of the production benchmark.

Information classes
-------------------
training-only        uses `train` and `test` exactly like an ordinary prediction method
                     (`permuted_shift`, `permuted_shift_binned`, `wrong_cell_type`,
                     `wrong_context_shift`).
solution-dependent   additionally reads `solution` (held-out target expression). Only
                     `oracle_permuted_true_shift`; it must be reported separately and can never be
                     compared with prediction methods as if it were one.

None of the candidates sets `uns["control_mode"]`: that tag is reserved for `technical_duplicate`
and switches the metrics to a different scoring path.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import zlib

import anndata as ad
import numpy as np
import scipy.sparse as sp

from wp1_common import WP1_BASE_SEED

UNANNOTATED = "unannotated"
TRAINING_ONLY = "training_only"
SOLUTION_DEPENDENT = "solution_dependent"


class CandidateUnavailable(RuntimeError):
    """Raised when a candidate cannot be constructed from the available data (never substituted)."""


@dataclass
class Candidate:
    prediction: np.ndarray
    info_class: str
    stochastic: bool
    details: dict = field(default_factory=dict)


def _dense(x) -> np.ndarray:
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def make_rng(dataset_id: str, candidate_id: str, seed: int) -> np.random.Generator:
    """Deterministic generator keyed by (dataset, candidate, seed); recorded in every run table."""
    key = [WP1_BASE_SEED, zlib.crc32(dataset_id.encode()), zlib.crc32(candidate_id.encode()), int(seed)]
    return np.random.default_rng(np.random.SeedSequence(key))


# ---------------------------------------------------------------------------------------------
# Training-derived context-response vectors (same estimator as `methods/ct_mean_shift`)
# ---------------------------------------------------------------------------------------------


def context_shift_per_section(
    train: ad.AnnData, test: ad.AnnData, *, toward_context: str, min_cells: int = 30
) -> tuple[dict[str, np.ndarray], dict]:
    """Per-section shift `mean_c[ phi_bar(c, toward) - phi_bar(c, source) ]` over non-focal cell types.

    Mirrors `src/methods/ct_mean_shift/script.py` line by line (including its fallbacks), but lets
    the caller choose the context the shift points *toward*. With `toward_context=target_context`
    it reproduces `ct_mean_shift` exactly (asserted in `02_run_candidates.py`).
    """
    focal = str(train.uns["query_cell_type"])
    src_ctx = str(train.uns["source_context"])
    tr_ct = train.obs["cell_type"].astype(str).to_numpy()
    tr_ctx = train.obs["context"].astype(str).to_numpy()
    tr_sec = train.obs["section_id"].astype(str).to_numpy()
    phi = train.layers["normalized"]
    phi = phi.tocsr() if sp.issparse(phi) else sp.csr_matrix(phi)
    other_cts = sorted(set(tr_ct) - {focal})

    used: dict[str, list[str]] = {}

    def shifts_in_mask(where: np.ndarray, label: str) -> list[np.ndarray]:
        out = []
        for ct in other_cts:
            m_s = where & (tr_ct == ct) & (tr_ctx == src_ctx)
            m_t = where & (tr_ct == ct) & (tr_ctx == toward_context)
            if int(m_s.sum()) >= min_cells and int(m_t.sum()) >= min_cells:
                ms = np.asarray(phi[m_s].mean(axis=0)).ravel()
                mt = np.asarray(phi[m_t].mean(axis=0)).ravel()
                out.append(mt - ms)
                used.setdefault(label, []).append(ct)
        return out

    te_sec = test.obs["section_id"].astype(str).to_numpy()
    sections = sorted(set(te_sec))
    deltas: dict[str, np.ndarray] = {}
    for sec in sections:
        s_list = shifts_in_mask(tr_sec == sec, sec)
        if s_list:
            deltas[sec] = np.mean(s_list, axis=0)
    if len(deltas) < len(sections):
        if deltas:
            fallback = np.mean(list(deltas.values()), axis=0)
        else:
            pooled = shifts_in_mask(np.ones(train.n_obs, dtype=bool), "pooled")
            if not pooled:
                raise CandidateUnavailable(
                    f"no non-focal cell type has >= {min_cells} training cells in both {src_ctx!r} and {toward_context!r}"
                )
            fallback = np.mean(pooled, axis=0)
        for sec in sections:
            deltas.setdefault(sec, fallback)
    return deltas, {"cell_types_used": used, "min_cells": min_cells, "toward_context": toward_context}


def apply_shift(test: ad.AnnData, deltas: dict[str, np.ndarray]) -> np.ndarray:
    """`clip(phi_source + delta_section, 0)` - identical to how `ct_mean_shift` applies its shift."""
    te_sec = test.obs["section_id"].astype(str).to_numpy()
    phi = _dense(test.layers["normalized"]).astype(np.float64)
    pred = np.empty(phi.shape, dtype=np.float32)
    for sec, delta in deltas.items():
        rows = te_sec == sec
        pred[rows] = np.clip(phi[rows] + delta, 0.0, None).astype(np.float32)
    return pred


def expression_bins(train: ad.AnnData, genes_per_bin: int = 16) -> np.ndarray:
    """Assign each gene to a bin of similar training-derived expression in the focal source cells.

    Bins are equal-size groups of genes ranked by mean phi over the clean source focal cells in
    `train` (`obs["is_source"]`). Only training data is used.
    """
    is_source = train.obs["is_source"].to_numpy().astype(bool)
    mean_phi = np.asarray(_dense(train.layers["normalized"][is_source]).mean(axis=0)).ravel()
    order = np.argsort(mean_phi, kind="stable")
    n_bins = max(1, train.n_vars // genes_per_bin)
    bins = np.empty(train.n_vars, dtype=np.int64)
    for b, chunk in enumerate(np.array_split(order, n_bins)):
        bins[chunk] = b
    return bins


def permute_within_bins(n_genes: int, rng: np.random.Generator, bins: np.ndarray | None) -> np.ndarray:
    """Gene permutation `perm` (new[g] = old[perm[g]]), optionally restricted to within `bins`."""
    if bins is None:
        return rng.permutation(n_genes)
    perm = np.arange(n_genes)
    for b in np.unique(bins):
        idx = np.flatnonzero(bins == b)
        perm[idx] = idx[rng.permutation(len(idx))]
    return perm


# ---------------------------------------------------------------------------------------------
# Candidate 1 - permuted response (training-only)
# ---------------------------------------------------------------------------------------------


def permuted_shift(train: ad.AnnData, test: ad.AnnData, *, seed: int, binned: bool, genes_per_bin: int = 16) -> Candidate:
    """Right-sized context response applied to the wrong genes.

    Estimate the `ct_mean_shift` response vector delta (training data only), permute which gene
    receives which entry of delta (one permutation per seed, shared by all sections and draws) and
    add it to every source cell. With `binned=True` genes only swap with genes of similar
    source-cell expression.

    Preserved: every source cell's own profile and the cell-cell covariance; the exact multiset of
    shift values (so the response magnitude ||delta||, its sign balance and sparsity).
    Destroyed: the gene-specific identity of the response.
    """
    candidate_id = "permuted_shift_binned" if binned else "permuted_shift"
    deltas, info = context_shift_per_section(train, test, toward_context=str(train.uns["target_context"]))
    bins = expression_bins(train, genes_per_bin) if binned else None
    rng = make_rng(str(test.uns["dataset_id"]), candidate_id, seed)
    perm = permute_within_bins(test.n_vars, rng, bins)
    permuted = {sec: delta[perm] for sec, delta in deltas.items()}
    for sec in deltas:  # the permutation must preserve the multiset of shift values
        assert np.array_equal(np.sort(permuted[sec]), np.sort(deltas[sec]))
    details = {
        **info,
        "n_fixed_points": int((perm == np.arange(test.n_vars)).sum()),
        "delta_l2_per_section": {sec: float(np.linalg.norm(d)) for sec, d in deltas.items()},
        "n_bins": None if bins is None else int(bins.max() + 1),
    }
    return Candidate(apply_shift(test, permuted), TRAINING_ONLY, True, details)


# ---------------------------------------------------------------------------------------------
# Candidate 2 - wrong-context response (training-only, needs a third annotated context)
# ---------------------------------------------------------------------------------------------


def available_other_contexts(train: ad.AnnData) -> list[str]:
    exclude = {str(train.uns["source_context"]), str(train.uns["target_context"]), UNANNOTATED}
    return sorted(set(train.obs["context"].astype(str)) - exclude)


def wrong_context_shift(train: ad.AnnData, test: ad.AnnData, *, other_context: str | None = None) -> Candidate:
    """Response toward a context that is neither the source nor the target.

    Deterministic. Raises `CandidateUnavailable` when the dataset has no third annotated context -
    it never falls back to another dataset, to the target context or to an invented label.
    """
    others = available_other_contexts(train)
    if not others:
        raise CandidateUnavailable(
            "dataset has no annotated context other than source and target; wrong-context control cannot be built"
        )
    if other_context is None:
        # Deterministic, label-free choice: the other context with the most training cells.
        counts = train.obs["context"].astype(str).value_counts()
        other_context = max(others, key=lambda c: (int(counts.get(c, 0)), c))
    elif other_context not in others:
        raise CandidateUnavailable(f"{other_context!r} is not an eligible third context; eligible: {others}")
    deltas, info = context_shift_per_section(train, test, toward_context=other_context)
    return Candidate(apply_shift(test, deltas), TRAINING_ONLY, False, {**info, "eligible_contexts": others})


# ---------------------------------------------------------------------------------------------
# Candidate 3 - wrong cell type, technically comparable (training-only)
# ---------------------------------------------------------------------------------------------


def wrong_cell_type(train: ad.AnnData, test: ad.AnnData, *, seed: int, n_library_bins: int = 5, min_donors: int = 5) -> Candidate:
    """Observed profiles of non-focal cells living in the target context.

    For every (source cell, draw) row, copy the normalized profile of a randomly drawn training
    cell that (i) is NOT the focal cell type, (ii) lies in the target context, (iii) is in the same
    section and (iv) falls in the same library-size bin as the source cell.

    Preserved: a real single-cell profile (realistic sparsity and noise), the target context, the
    section, the library-size class and the normalization.
    Destroyed: the focal cell identity and the source cell's own state.
    """
    focal = str(train.uns["query_cell_type"])
    tgt_ctx = str(train.uns["target_context"])
    rng = make_rng(str(test.uns["dataset_id"]), "wrong_cell_type", seed)

    tr_ct = train.obs["cell_type"].astype(str).to_numpy()
    tr_ctx = train.obs["context"].astype(str).to_numpy()
    tr_sec = train.obs["section_id"].astype(str).to_numpy()
    tr_lib = train.obs["n_counts_modeled_genes"].to_numpy().astype(np.float64)
    tr_phi = train.layers["normalized"]
    te_sec = test.obs["section_id"].astype(str).to_numpy()
    te_lib = test.obs["n_counts_modeled_genes"].to_numpy().astype(np.float64)

    donor_ok = (tr_ct != focal) & (tr_ctx == tgt_ctx)
    if not donor_ok.any():
        raise CandidateUnavailable("no non-focal training cells in the target context")

    pred = np.empty((test.n_obs, test.n_vars), dtype=np.float32)
    donor_index = np.empty(test.n_obs, dtype=np.int64)
    n_fallback = 0
    for sec in np.unique(te_sec):
        rows = np.flatnonzero(te_sec == sec)
        donors = np.flatnonzero(donor_ok & (tr_sec == sec))
        if not len(donors):
            raise CandidateUnavailable(f"no eligible donors in section {sec!r}")
        # Library-size bins are defined on the query rows (source cells) of this section.
        edges = np.quantile(te_lib[rows], np.linspace(0, 1, n_library_bins + 1)[1:-1])
        row_bin = np.searchsorted(edges, te_lib[rows], side="right")
        donor_bin = np.searchsorted(edges, tr_lib[donors], side="right")
        for b in range(n_library_bins):
            r = rows[row_bin == b]
            if not len(r):
                continue
            pool = donors[donor_bin == b]
            if len(pool) < min_donors:
                pool = donors
                n_fallback += len(r)
            donor_index[r] = rng.choice(pool, size=len(r), replace=True)
    order = np.argsort(donor_index, kind="stable")
    picked = tr_phi[donor_index[order]]
    pred[order] = _dense(picked).astype(np.float32)

    composition = dict(zip(*np.unique(tr_ct[donor_index], return_counts=True)))
    details = {
        "donor_cell_type_counts": {k: int(v) for k, v in composition.items()},
        "n_donor_pool": int(donor_ok.sum()),
        "n_rows_library_bin_fallback": int(n_fallback),
        "median_library_size_query": float(np.median(te_lib)),
        "median_library_size_donor": float(np.median(tr_lib[donor_index])),
        "n_library_bins": n_library_bins,
    }
    return Candidate(pred, TRAINING_ONLY, True, details)


# ---------------------------------------------------------------------------------------------
# Solution-dependent reference - permuted TRUE response (analysis only, reported separately)
# ---------------------------------------------------------------------------------------------


def oracle_permuted_true_shift(
    train: ad.AnnData, test: ad.AnnData, solution: ad.AnnData, *, seed: int, genes_per_bin: int = 16
) -> Candidate:
    """SOLUTION-DEPENDENT. The observed mean response with its gene labels permuted (within bins).

    delta_true = mean phi(all target cells) - mean phi(all source cells), per section, read from the
    solution. It answers: "what does a response of exactly the true size, applied to the wrong
    genes, score?" It is a reference for interpreting the training-only permuted control and must
    never be used to calibrate or rank prediction methods as if it were leakage-free.
    """
    pop = solution.obs["population"].astype(str).to_numpy()
    sec = solution.obs["section_id"].astype(str).to_numpy()
    phi = _dense(solution.layers["normalized"]).astype(np.float64)
    te_sec = test.obs["section_id"].astype(str).to_numpy()
    deltas = {}
    for s in np.unique(te_sec):
        src, tgt = (pop == "source") & (sec == s), (pop == "target") & (sec == s)
        if not src.any() or not tgt.any():
            raise CandidateUnavailable(f"section {s!r} lacks source or target cells in the solution")
        deltas[s] = phi[tgt].mean(axis=0) - phi[src].mean(axis=0)
    bins = expression_bins(train, genes_per_bin)
    rng = make_rng(str(test.uns["dataset_id"]), "oracle_permuted_true_shift", seed)
    perm = permute_within_bins(test.n_vars, rng, bins)
    permuted = {s: d[perm] for s, d in deltas.items()}
    details = {"delta_l2_per_section": {s: float(np.linalg.norm(d)) for s, d in deltas.items()}, "n_bins": int(bins.max() + 1)}
    return Candidate(apply_shift(test, permuted), SOLUTION_DEPENDENT, True, details)


# ---------------------------------------------------------------------------------------------
# Output contract
# ---------------------------------------------------------------------------------------------


def to_prediction_adata(test: ad.AnnData, prediction: np.ndarray, method_id: str) -> ad.AnnData:
    """Wrap a prediction matrix in the task's prediction AnnData contract (`src/api/file_prediction.yaml`)."""
    assert prediction.shape == (test.n_obs, test.n_vars), "prediction must align with test rows x genes"
    assert np.isfinite(prediction).all(), "prediction contains non-finite values"
    assert (prediction >= 0).all(), "prediction must be non-negative in phi space"
    out = ad.AnnData(
        layers={"prediction": prediction.astype(np.float32)},
        obs=test.obs[["source_cell_id", "draw"]].copy(),
        var=test.var[[]].copy(),
        uns={
            "dataset_id": str(test.uns["dataset_id"]),
            "normalization_id": str(test.uns["normalization_id"]),
            "method_id": method_id,
        },
    )
    assert "control_mode" not in out.uns
    return out
