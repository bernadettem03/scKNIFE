from pathlib import Path

import networkx as nx

from scknife.graph.builders import construct_unified_graph
from scknife.utils.helpers import canonical_gene_symbol

ROOT = Path(__file__).resolve().parents[1]


def test_alias_maps_to_official_symbol():
    assert canonical_gene_symbol("Vimentin") == "VIM"
    assert canonical_gene_symbol("EpCAM") == "EPCAM"
    assert canonical_gene_symbol("KRT5") == "KRT5"


def test_merge_joins_alias_with_gene_node():
    markers = nx.Graph()
    markers.add_node("VIM", kind="gene"); markers.add_node("fibroblasts", kind="cell_type")
    markers.add_edge("VIM", "fibroblasts")
    states = nx.Graph()
    states.add_node("Vimentin", kind="gene"); states.add_node("EMT", kind="cell_state")
    states.add_edge("Vimentin", "EMT")
    G = construct_unified_graph({"markers": markers, "cell_state": states})
    assert "Vimentin" not in G
    assert set(G.neighbors("VIM")) == {"fibroblasts", "EMT"}


def test_supplied_marker_sources_merge_without_case_variants():
    plugins = {
        name: nx.read_graphml(ROOT / "graphs" / "individual" / name / f"{name}.graphml")
        for name in ("markers", "cell_state")
    }
    G = construct_unified_graph(plugins)
    genes = [str(n) for n, a in G.nodes(data=True) if a.get("kind") == "gene"]
    upper = [g.upper() for g in genes]
    assert len(upper) == len(set(upper)), sorted({g for g in genes if upper.count(g.upper()) > 1})
    assert G.degree("VIM") > 0 and "Vimentin" not in G
