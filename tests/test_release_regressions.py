import numpy as np
import pandas as pd
import pytest
import anndata as ad
import networkx as nx
from scipy import sparse
from scknife import compute_activity_scores, run_full_pipeline, run_cellstate_assignment
from scknife.utils.helpers import store_H_to_obs
from scknife.preprocessing.gene_mapping import extract_expression_matrix
from scknife.signaling import activity_lr as lr


def test_activity_numeric_order_and_invalid_factors():
    a = ad.AnnData(np.ones((1, 1)))
    a.obs['H_graph_1'] = [20.]
    a.obs['H_graph_0'] = [10.]
    a.uns.update(W_graph=np.array([[1., 2.]]), node_names=['node'])
    compute_activity_scores(a)
    assert a.uns['activity_scores'].iloc[0, 0] == 50
    a.obs = a.obs.drop(columns='H_graph_0')
    with pytest.raises(ValueError, match='exactly once'):
        compute_activity_scores(a)


def test_refit_replaces_old_factors():
    a = ad.AnnData(np.ones((3, 2)))
    store_H_to_obs(a, np.ones((4, 3)), 'H_graph')
    store_H_to_obs(a, np.ones((2, 3))*2, 'H_graph')
    assert list(a.obs) == ['H_graph_0', 'H_graph_1']
    assert (a.obs.to_numpy() == 2).all()


def test_sparse_dense_seeded_pipeline_and_guard():
    a = ad.AnnData(np.random.default_rng(3).random((12, 5)),
                   var=pd.DataFrame(index=list('ABCDE')))
    g = nx.path_graph(list('ABCDEF'))
    b = a.copy(); b.X = sparse.csr_matrix(b.X)
    with pytest.raises(ValueError, match='Dense expression'):
        extract_expression_matrix(b, g, max_dense_bytes=1)
    args = dict(k=2, n_iter=4, tol=0, random_state=7, verbose=False)
    x = run_full_pipeline(a, g, **args)
    y = run_full_pipeline(b, g, **args)
    np.testing.assert_allclose(x.uns['W_graph'], y.uns['W_graph'])
    np.testing.assert_allclose(x.obs[['H_graph_0','H_graph_1']], y.obs[['H_graph_0','H_graph_1']])
    assert np.all(np.diff(x.uns['loss_history']) <= 1e-8)
    with pytest.raises(ValueError, match='nonnegative'):
        bad = a.copy(); bad.X[0,0] = -1
        extract_expression_matrix(bad, g)


def test_cellstate_custom_cluster_key():
    a = ad.AnnData(np.ones((4, 1)))
    a.obs['custom'] = ['alpha', 'alpha', 'beta', 'beta']
    activity = pd.DataFrame([[3,3,0,0],[0,0,4,4]], index=['s1','s2'], columns=a.obs_names)
    result, _, _ = run_cellstate_assignment(a, activity, ['s1','s2'], cluster_key='custom')
    assert result.obs.bgnmf_cell_state.tolist() == ['s1','s1','s2','s2']


def test_permutation_resume_and_input_invalidation(tmp_path, monkeypatch):
    monkeypatch.setattr(lr, 'DATA_DIR', tmp_path)
    activity = np.random.default_rng(4).random((8,2))
    labels = np.repeat([0,1],4)
    pairs = pd.DataFrame(dict(ligand_index=[0],receptor_index=[1],confidence=[1.],cofactor_weight=[1.]))
    specificity = np.ones((2,2))
    observed = np.full((2,2), 1e9)  # no null exceedances
    def run(n, force=False):
        return lr.run_permutations(activity, labels, observed, specificity, pairs, 2,n,2,force,'same-labels')[0]
    np.testing.assert_allclose(run(3), 1/4)
    resumed = run(7)
    np.testing.assert_allclose(resumed, run(7, True))
    with np.load(tmp_path/'permutation_checkpoint.npz') as saved:
        before = str(saved['input_signature'])
    activity[0,0] += 5
    changed = run(7)
    with np.load(tmp_path/'permutation_checkpoint.npz') as saved:
        assert before != str(saved['input_signature'])
    np.testing.assert_allclose(changed, run(7, True))
    assert (changed > 0).all()


def _signaling_inputs(tmp_path, timepoints):
    rng = np.random.default_rng(0)
    n = len(timepoints)
    cells = [f"c{i}" for i in range(n)]
    pd.DataFrame(rng.random((3, n)), index=["LIG", "REC", "X"], columns=cells).to_parquet(tmp_path / "act.parquet")
    obs = pd.DataFrame({
        "bgnmf_cell_type_zscore_celltype": (["A", "B", "C"] * n)[:n],
        "patient_id": "p1",
        "timepoint": timepoints,
        "expansion": (["E", "NE"] * n)[:n],
    }, index=cells)
    ad.AnnData(np.zeros((n, 1)), obs=obs).write_h5ad(tmp_path / "a.h5ad")
    pd.DataFrame({
        "ligand.symbol": ["LIG"], "receptor.symbol": ["REC"], "annotation": ["Secreted Signaling"],
        "evidence": ["KEGG"], "agonist": [None], "antagonist": [None],
        "co_A_receptor": [None], "co_I_receptor": [None],
        "interaction_name": ["LIG_REC"], "pathway_name": ["P"],
    }).to_csv(tmp_path / "db.csv", index=False)
    return tmp_path / "act.parquet", tmp_path / "a.h5ad", tmp_path / "db.csv"


def test_activity_lr_contrast_levels_from_arguments(tmp_path):
    import json
    from scknife import run_activity_lr
    inputs = _signaling_inputs(tmp_path, ["baseline", "treated"] * 30)
    out = tmp_path / "out"
    manifest = run_activity_lr(*inputs, out, permutations=5, checkpoint_every=5,
                               condition_levels=("baseline", "treated"), response_level="E")
    contrasts = json.loads(manifest.read_text())["descriptive_contrasts"]
    assert set(contrasts) == {"treated_vs_baseline", "E_vs_other"}
    for contrast in contrasts.values():
        for name in contrast["files"].values():
            assert (out / name).exists()
    assert (out / "RUN_COMPLETE").exists()


def test_activity_lr_without_contrasts_needs_no_condition_columns(tmp_path):
    import json
    from scknife import run_activity_lr
    inputs = _signaling_inputs(tmp_path, ["baseline", "treated"] * 30)
    manifest = run_activity_lr(*inputs, tmp_path / "out", permutations=3, checkpoint_every=3)
    assert json.loads(manifest.read_text())["descriptive_contrasts"] == {}


def test_activity_lr_missing_level_fails_before_permutations(tmp_path):
    from scknife import run_activity_lr
    inputs = _signaling_inputs(tmp_path, ["baseline", "treated"] * 30)
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="no cells with level"):
        run_activity_lr(*inputs, out, permutations=5, checkpoint_every=5, condition_levels=("Pre", "On"))
    assert not (out / "permutation_checkpoint.npz").exists()


def test_activity_lr_cell_type_absent_from_one_level_is_empty(tmp_path):
    from scknife import run_activity_lr
    # cell type C (every third cell) occurs only at "baseline"
    timepoints = ["baseline" if i % 3 == 2 else ("baseline" if i % 2 else "treated") for i in range(60)]
    inputs = _signaling_inputs(tmp_path, timepoints)
    out = tmp_path / "out"
    run_activity_lr(*inputs, out, permutations=3, checkpoint_every=3, condition_levels=("baseline", "treated"))
    treated = pd.read_csv(out / "communication_matrix_timepoint_treated.csv", index_col=0)
    assert treated.loc["C"].isna().all() and treated["C"].isna().all()
    assert treated.loc[["A", "B"], ["A", "B"]].notna().all().all()
