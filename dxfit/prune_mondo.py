import networkx as nx
import obonet
import os
import pandas as pd
import pickle
from tqdm import tqdm

def prune_mondo():
    # root term in MONDO for human disease
    root_term = 'MONDO:0700096'

    # vague diseases to exclude (>2 nodes away from root term of human_disease)
    vague_diseases = [
        'MONDO:0000426',  # autosomal dominant disease
        'MONDO:0006025',  # autosomal recessive disease
        'MONDO:0000425',  # X-linked disease
        'MONDO:0020605',  # X-linked recessive disease
        'MONDO:0020604',  # X-linked dominant disease
        'MONDO:0002254',  ## syndromic disease,
        'MONDO:0003847',  ## hereditary disease
        'MONDO:0044970',  ## mitochondrial disease
        'MONDO:0020683',  ## acute disease
        'MONDO:0005046',  ## immune system disorder
        'MONDO:0700007',  ## idiopathic disease
    ]

    edge_types = [
        'is_a',
    ]

    # Read the mondo ontology
    url = 'http://purl.obolibrary.org/obo/mondo.obo'
    mondo = obonet.read_obo(url)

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

    # once vague terms are removed, remove up to 2 edges down from human_disease root
    # Function to remove edges within 2 degrees of a specific node
    def remove_edges_within_2_degrees(graph, node):
        # Get nodes within 2 degrees of the specific node
        nodes_within_2_degrees = set(nx.single_source_shortest_path_length(graph, node, cutoff=2).keys())

        # Get all edges connected to these nodes
        edges_to_remove = [edge for edge in graph.edges if edge[0] in nodes_within_2_degrees or edge[1] in nodes_within_2_degrees]

        # Remove the edges
        graph.remove_edges_from(edges_to_remove)

    # Example usage
    # Assuming 'mondo' is your graph and 'root_term' is the specific node
    # remove vague terms from human disease graph
    graph = mondo.copy()
    graph.remove_nodes_from(vague_diseases)
    remove_edges_within_2_degrees(graph, root_term)

    # convert to undirected
    undirected_mondo = graph.to_undirected()

    # write the undirected, pruned Mondo to a freeze files
    with open(os.path.expanduser("~/.DxFit/data/pruned_mondo_undirected_graph.pkl"), "wb") as f:
        pickle.dump(undirected_mondo, f)
