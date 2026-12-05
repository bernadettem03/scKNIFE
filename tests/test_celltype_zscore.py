import pandas as pd


def _activity():
    # "ubiquitous" is high in every cluster; each of A, B, C is high in one cluster only
    cells = [f"c{i}" for i in range(6)]
    activity = pd.DataFrame(0.1, index=["ubiquitous", "A", "B", "C"], columns=cells)
    activity.loc["ubiquitous"] = [5.0, 5.2, 5.1, 4.9, 5.3, 5.0]
    activity.loc["A", ["c0", "c1"]] = 1.0
    activity.loc["B", ["c2", "c3"]] = 1.0
    activity.loc["C", ["c4", "c5"]] = 1.0
    labels = pd.Series([0, 0, 1, 1, 2, 2], index=cells)
    return activity, labels


def test_zscore_celltype_ignores_ubiquitous_node():
    from scknife.celltype import compute_cluster_marker_means, assign_cell_types
    activity, labels = _activity()
    raw, _ = assign_cell_types(compute_cluster_marker_means(activity, activity.index.tolist(), labels, method="highest_as"))
    z, _ = assign_cell_types(compute_cluster_marker_means(activity, activity.index.tolist(), labels))
    assert set(raw) == {"ubiquitous"}
    assert z.to_dict() == {0: "A", 1: "B", 2: "C"}


def test_unknown_method_rejected():
    import pytest
    from scknife.celltype import compute_cluster_marker_means
    activity, labels = _activity()
    with pytest.raises(ValueError):
        compute_cluster_marker_means(activity, activity.index.tolist(), labels, method="zscore")


def test_candidate_celltypes_breast():
    from scknife.celltype import candidate_celltypes
    nodes = ["myelocytes", "t cell", "mammary epithelial cell", "hepatocytes", "fibroblasts"]
    assert candidate_celltypes("breast", nodes) == ["t cell", "mammary epithelial cell", "fibroblasts"]
    assert "mammary epithelial cell" not in candidate_celltypes("lung", nodes)
