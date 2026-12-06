"""Cell types that may name a cluster, per tissue.

Rule: cell types of adult tumour tissue (immune, stromal, endothelial and epithelial) shared by every tissue,
plus the tissue's own epithelial types. Not candidates: bone-marrow and thymus precursors, erythrocytes and
platelets, cell types of other organs, the `tnbc_marker` node, and the PanglaoDB "myoepithelial cell" node, whose
only markers (ACTG2, MYL9, MYLK) are contractile genes shared with fibroblasts, pericytes and smooth muscle; myoepithelial
cells are represented by "basal_myoepithelial" (basal keratins KRT5/14/17 plus contractile genes). Names are normalised graph `cell_type` names
(scknife.utils.helpers.normalize_celltype); names absent from a graph are skipped.
"""
from __future__ import annotations

SHARED = [
    # T, NK and innate lymphoid cells
    "t cell", "cd4 t cell", "cd8 t cell", "t regulatory cell", "t cytotoxic cell", "t memory cell",
    "gamma delta t cell", "nk cell", "ilc",
    # B and plasma cells
    "b cell", "b cell naive", "plasma cell",
    # myeloid cells
    "myeloid cell", "monocytes", "macrophages", "mono mac", "mnp", "dc", "dendritic cell", "pdc",
    "plasmacytoid dendritic cell", "mast cell", "granulocytes", "neutrophils",
    # endothelial and perivascular cells
    "endothelial", "endothelial cell", "pericytes",
    # stromal cells
    "fibroblasts", "cafs", "smooth muscle cell", "adipocytes",
    # proliferating and generic epithelial cells
    "cycling cell", "epithelial", "epithelial cell", "epithelial cycling",
]

TISSUE_EXTRA = {
    "breast": ["basal cell", "basal_myoepithelial", "epithelial luminal mature",
               "epithelial luminal progenitor", "luminal epithelial cell", "mammary epithelial cell"],
    "colorectal": [],
    "lung": [],
}


def candidate_celltypes(tissue, available):
    """Cell types of `tissue` that are present in `available` (graph cell-type nodes), in the order of `available`."""
    if tissue not in TISSUE_EXTRA:
        raise ValueError(f"Unknown tissue: {tissue}; known: {sorted(TISSUE_EXTRA)}")
    allowed = set(SHARED) | set(TISSUE_EXTRA[tissue])
    return [c for c in available if c in allowed]
