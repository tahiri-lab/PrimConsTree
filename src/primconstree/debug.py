import networkx as nx
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches


def id_to_clade(u, taxa):
    if u == 0:
        return "∅"
    s = bin(u)[2:].zfill(len(taxa))
    return "{" + ",".join(taxa[i] for i, b in enumerate(s) if b == "1") + "}"


def draw_graph(g, taxa=None):
    # pos = nx.spring_layout(g, seed=42)
    pos = nx.shell_layout(g)

    nx.draw_networkx_nodes(
        g,
        pos,
        nodelist=[node for node in g.nodes if g.nodes[node].get("is_leaf", False)],
        node_color="tab:blue",
        node_shape="s",
    )
    nx.draw_networkx_nodes(
        g,
        pos,
        nodelist=[node for node in g.nodes if not g.nodes[node].get("is_leaf", False)],
        node_color="tab:orange",
        node_shape="o",
    )
    nx.draw_networkx_edges(g, pos, width=3, alpha=0.5)

    if taxa:
        node_labels = {}
        for u, data in g.nodes(data=True):
            if data.get("is_leaf", False):
                node_labels[u] = id_to_clade(u, taxa)
            else:
                node_labels[u] = f"f:{data['node_freq']} - {','.join(id_to_clade(u, taxa))}"
    else:
        node_labels = {u: data.get("node_freq", "") for u, data in g.nodes(data=True)}
    nx.draw_networkx_labels(g, pos, labels=node_labels)

    edge_labels = {}
    for (u, v), data in g.edges.items():
        if taxa:
            edge_labels[(u, v)] = f"f:{data['edge_freq']}"
        else:
            edge_labels[(u, v)] = f"{data['edge_freq']}"
    nx.draw_networkx_edge_labels(g, pos, edge_labels=edge_labels)

    leaf = mpatches.Patch(color="tab:blue", label="leaf")
    internal = mpatches.Patch(color="tab:orange", label="internal")
    plt.legend(handles=[leaf, internal])
    plt.show()


def draw_tree(t, name=""):
    t.show(name=name)
