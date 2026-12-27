# utils.py
# Shared helper functions used across all project scripts.

import os
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse as sp


def ensure_dirs(*dirs):
    """Create all listed directories if they do not already exist."""
    for d in dirs:
        os.makedirs(d, exist_ok=True)


def print_section(title):
    """Print a clearly visible section header to stdout."""
    width = 60
    print()
    print("=" * width)
    print(f"  {title}")
    print("=" * width)


def find_genes(var_names, genes, label="", verbose=True):
    """
    Locate gene names in an AnnData .var_names index.

    Tries exact match first, then upper/lower/title-case variants so the
    code works regardless of whether gene names are ALL_CAPS (human) or
    Title_case (mouse).

    Parameters
    ----------
    var_names : array-like
        adata.var_names from the dataset.
    genes : list of str
        Gene names to look up.
    label : str
        Optional label printed in warning messages.
    verbose : bool
        Whether to print warnings for missing genes.

    Returns
    -------
    found : list of str
        Gene names exactly as they appear in var_names.
    missing : list of str
        Genes that could not be located under any case variant.
    """
    var_set = set(var_names)
    found, missing = [], []
    for gene in genes:
        matched = None
        for candidate in [gene, gene.upper(), gene.lower(), gene.capitalize()]:
            if candidate in var_set:
                matched = candidate
                break
        if matched:
            found.append(matched)
        else:
            missing.append(gene)

    if missing and verbose:
        prefix = f"[{label}] " if label else ""
        print(f"  {prefix}Warning: genes not found in dataset: {missing}")
        print(f"  This may reflect genuine absence or low expression (dropout).")

    return found, missing


def to_dense(mat):
    """
    Convert a matrix to a dense numpy float32 array.

    Handles scipy sparse matrices, numpy arrays, and numpy matrices.
    """
    if sp.issparse(mat):
        return mat.toarray().astype(np.float32)
    return np.asarray(mat, dtype=np.float32)


def get_layer(adata, layer="log_norm"):
    """
    Return the expression matrix as a dense float32 array.

    Parameters
    ----------
    adata : AnnData
    layer : str
        'log_norm' → adata.layers['log_norm']  (log-normalised, unscaled)
        'X'        → adata.X                   (usually scaled for PCA)

    Returns
    -------
    np.ndarray, shape (n_cells, n_genes)
    """
    if layer == "X":
        return to_dense(adata.X)
    if layer not in adata.layers:
        raise KeyError(
            f"Layer '{layer}' not found in adata. "
            "Available layers: " + str(list(adata.layers.keys()))
        )
    return to_dense(adata.layers[layer])


def save_fig(fig, path, dpi=150):
    """Save a matplotlib figure and close it."""
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {path}")


def summarise_adata(adata, label=""):
    """Print a brief summary of an AnnData object."""
    prefix = f"[{label}] " if label else ""
    print(f"  {prefix}{adata.n_obs:,} cells  x  {adata.n_vars:,} genes")
    for col in ["leiden", "cell_type", "astrocyte_cluster", "astrocyte_subtype"]:
        if col in adata.obs.columns:
            n = adata.obs[col].nunique()
            print(f"  {prefix}'{col}' — {n} unique values")


def resolve_isoform(var_names, isoform_map, isoform, verbose=True):
    """
    Resolve a named isoform to the identifier actually present in the dataset.

    Use this instead of substring-matching gene names. Ensembl IDs contain
    digits, so a test such as `"3" in gene` matches ENSMUSG00000063887
    (Nlgn1) and silently selects the wrong isoform -- the defect this
    helper exists to prevent.

    Parameters
    ----------
    var_names : array-like
        adata.var_names from the dataset.
    isoform_map : dict
        {isoform_name: [alias, ...]}, e.g. config.NLGN_ISOFORMS["mouse"].
    isoform : str
        Which isoform to resolve, e.g. "Nlgn3". Must be a key of isoform_map.
    verbose : bool
        Print which alias was matched.

    Returns
    -------
    str or None
        The identifier as it appears in var_names, or None if no alias of
        this isoform is present in the dataset.
    """
    if isoform not in isoform_map:
        raise KeyError(
            f"'{isoform}' is not a known isoform. "
            f"Known: {sorted(isoform_map)}"
        )

    found, _ = find_genes(var_names, isoform_map[isoform],
                          label=isoform, verbose=False)
    if not found:
        if verbose:
            print(f"  {isoform}: not present in dataset "
                  f"(tried {isoform_map[isoform]})")
        return None

    if verbose:
        print(f"  {isoform} resolved to: {found[0]}")
    return found[0]


def isoform_lookup(var_names, isoform_map, verbose=True):
    """
    Resolve every isoform in isoform_map that is present in the dataset.

    Returns
    -------
    dict
        {isoform_name: identifier_in_var_names} for isoforms that were found.
        Isoforms absent from the dataset are omitted.
    """
    resolved = {}
    for isoform in isoform_map:
        ident = resolve_isoform(var_names, isoform_map, isoform, verbose=verbose)
        if ident is not None:
            resolved[isoform] = ident
    return resolved


SYMBOL_COLUMN_NAMES = ("gene_symbol", "gene_symbols", "symbol",
                       "feature_name", "gene_name", "gene_names")


def symbol_column(adata):
    """Name of the var column holding gene symbols, or None."""
    for c in adata.var.columns:
        if c.lower() in SYMBOL_COLUMN_NAMES:
            return c
    return None


def resolve_symbols(adata, symbols, verbose=True, label=""):
    """
    Map gene SYMBOLS to the identifiers used in adata.var_names.

    Datasets distributed through CellxGene label genes with Ensembl IDs and
    keep symbols in a var column (usually 'feature_name'). Marker-gene lists
    are written as symbols, so matching them against var_names directly
    finds nothing -- silently. Any figure or score built from such a match
    is then simply absent, with no error raised.

    Returns
    -------
    found : dict
        {symbol: identifier_in_var_names}, preserving input order, for the
        symbols that could be resolved.
    missing : list of str
        Symbols not present under any accepted spelling.
    """
    var_set = set(adata.var_names)
    col = symbol_column(adata)

    sym_to_id = {}
    if col is not None:
        series = adata.var[col].astype(str)
        for ident, sym in zip(adata.var_names, series):
            sym_to_id.setdefault(sym, ident)
            sym_to_id.setdefault(sym.upper(), ident)
            sym_to_id.setdefault(sym.lower(), ident)

    found, missing = {}, []
    for sym in symbols:
        if sym in var_set:                       # var_names already symbols
            found[sym] = sym
            continue
        hit = None
        for cand in (sym, sym.upper(), sym.lower(), sym.capitalize()):
            if cand in sym_to_id:
                hit = sym_to_id[cand]
                break
        if hit is not None:
            found[sym] = hit
        else:
            missing.append(sym)

    if verbose and missing:
        tag = f" [{label}]" if label else ""
        print(f"  Symbols not found{tag}: {', '.join(missing)}")
    return found, missing


# ─────────────────────────────────────────────────────────────────────
# Display names for figures and tables
# ─────────────────────────────────────────────────────────────────────
def display_name(adata, identifier):
    """Human-readable gene symbol for `identifier`, for figure labels.

    Datasets keyed on Ensembl IDs otherwise produce figures and tables
    labelled 'ENSMUSG00000031302' instead of 'Nlgn3', which is unreadable
    for a reader and was how an earlier version of this pipeline shipped
    every Neuroligin figure. Falls back to the identifier itself when no
    symbol column is available.
    """
    col = symbol_column(adata)
    if col is None or identifier not in adata.var_names:
        return str(identifier)
    val = adata.var.loc[identifier, col]
    val = str(val).strip()
    return val if val and val.lower() not in ("nan", "none", "") else str(identifier)


def display_names(adata, identifiers):
    """display_name() over an iterable, preserving order."""
    return [display_name(adata, g) for g in identifiers]
