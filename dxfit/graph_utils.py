import networkx as nx


def get_mondo_name(mondo_id, g):
    """
    Get the name of a MONDO ID from the graph.

    :param mondo_id: str, Mondo ID.
    :param g: nx.Graph, Graph object.
    :return: str, Mondo name.
    """
    if mondo_id in g:
        try:
            return g.nodes[mondo_id]['name']
        except KeyError:
            return
    return


def find_nodes_within_n_degrees(node_list, g, max_degree=1):
    """
    Finds all unique nodes within `max_degree` hops of the given list of nodes in the graph.

    :param graph: networkx.Graph, The graph object (unweighted or weighted).
    :param node_list: list, List of nodes to start from.
    :param max_degree: int, Maximum degree (number of hops) to consider.
    :return: set, A set of all unique nodes within `max_degree` degrees of `node_list`.
    """
    nodes_within_n_degrees = set()  # Set to store all unique nodes

    for node in node_list:
        # Use short path length to calculate nodes within N degrees for a single node
        if node in g.nodes:
            nodes_within_n_degrees.update([
                neighbor for neighbor, distance in nx.single_source_shortest_path_length(g, source=node).items()
                if distance <= max_degree
            ])

    return set(nodes_within_n_degrees)


def get_closest_mondo_id(row, disease_curie_sets, g, suffix=""):
    """
    Finds the closest MONDO match for a given row using graph proximity.

    :param row: pd.Series, Row from a dataframe.
    :param disease_curie_sets: pd.DataFrame, Mondo disorder sets with proximity info.
    :param g: networkx.Graph, The graph object (unweighted or weighted).
    :param suffix: str, Optional suffix for column names.
    :return: tuple, Matching MONDO IDs, distance, and names.
    """
    exact_matches = row.monarch_mondo.intersection(row[f'disease_curie{suffix}'])
    if len(exact_matches) > 0:
        return exact_matches, 0, set([get_mondo_name(x, g) for x in exact_matches])

    disease_curie_1_degree = \
    disease_curie_sets[f'off_by_1{suffix}'][disease_curie_sets.gene_disease_key == row.gene_disease_key].values[0]
    one_degree_matches = row.monarch_mondo.intersection(disease_curie_1_degree)
    if len(one_degree_matches) > 0:
        return one_degree_matches, 1, set([get_mondo_name(x, g) for x in one_degree_matches])

    disease_curie_2_degree = \
    disease_curie_sets[f'off_by_2{suffix}'][disease_curie_sets.gene_disease_key == row.gene_disease_key].values[0]
    two_degree_matches = row.monarch_mondo.intersection(disease_curie_2_degree)
    if len(two_degree_matches) > 0:
        return two_degree_matches, 2, set([get_mondo_name(x, g) for x in two_degree_matches])

    return None, None, None