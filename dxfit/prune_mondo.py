import networkx as nx
import os
import pandas as pd
import pickle
from tqdm import tqdm


def identify_hub_nodes(graph, degree_threshold=100, verbose=False):
    """
    Identify hub nodes whose degree exceeds the threshold.
    These are overly broad disease category nodes that create
    shortcut paths between many specific diseases.

    :param graph: nx.Graph, the pruned graph to analyze.
    :param degree_threshold: int, nodes with degree >= this are hubs.
    :param verbose: bool, if True print the identified hubs.
    :return: list of node IDs identified as hubs.
    """
    hub_nodes = [
        node for node, deg in graph.degree()
        if deg >= degree_threshold
    ]
    if verbose:
        for node in sorted(hub_nodes, key=lambda n: graph.degree(n), reverse=True):
            name = graph.nodes[node].get('name', 'unknown')
            print(f"  Hub: {node} (degree={graph.degree(node)}) - {name}")
    return hub_nodes


def prune_mondo(mondo):
    # root term in MONDO for human disease
    root_term = 'MONDO:0700096'

    edge_types = [
        'is_a',
    ]

    # keep only human disease terms
    # Find all descendants of the root term
    descendants = nx.ancestors(mondo, root_term)
    # Add the root term to the set of descendants to include it in the subgraph
    descendants.add(root_term)
    # Create a subgraph with only the descendants of the root term
    mondo = mondo.subgraph(descendants).copy()

    # Remove edges that are not in edge_types
    all_edges_data = []
    for edge in tqdm(mondo.edges(data=True)):
        data = mondo.get_edge_data(edge[0], edge[1])
        all_edges_data.append({
            'n1': edge[0],
            'n2': edge[1],
            'node': (edge[0], edge[1]),
            'data': data,
        })

    edge_df = pd.DataFrame(all_edges_data)
    edge_df['features'] = edge_df.data.apply(lambda d: list(d.keys()))
    edge_df['is_winner'] = edge_df.features.apply(lambda lst: bool(set(lst).intersection(edge_types)))
    edges_to_remove = edge_df[~edge_df.is_winner].node
    mondo.remove_edges_from(edges_to_remove)

    # Function to remove edges within 2 degrees of a specific node
    def remove_edges_within_2_degrees(graph, node):
        # Get nodes within 2 degrees of the specific node
        nodes_within_2_degrees = set(nx.single_source_shortest_path_length(graph, node, cutoff=2).keys())

        # Get all edges connected to these nodes
        edges_to_remove = [edge for edge in graph.edges if edge[0] in nodes_within_2_degrees or edge[1] in nodes_within_2_degrees]

        # Remove the edges
        graph.remove_edges_from(edges_to_remove)


    graph = mondo.copy()

    # convert to undirected
    undirected_mondo = graph.to_undirected()

    # remove edges within 2 degrees of root term (keep the nodes)
    remove_edges_within_2_degrees(undirected_mondo, root_term)

    # remove high-degree hub nodes (broad category nodes that create
    # shortcut paths between many specific diseases)
    vague_diseases = identify_hub_nodes(undirected_mondo, degree_threshold=100, verbose=True)
    print(f'Removing {len(set(vague_diseases))} vague Mondos')
    undirected_mondo.remove_nodes_from(vague_diseases)

    # write the undirected, pruned Mondo to a freeze files
    with open(os.path.expanduser("~/.DxFit/data/pruned_mondo_undirected_graph.pkl"), "wb") as f:
        pickle.dump(undirected_mondo, f)
