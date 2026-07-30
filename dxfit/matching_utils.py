import numpy as np
from tqdm import tqdm
from itertools import product

from .graph_utils import *
from .config import logger

# instantiate
tqdm.pandas(desc="Processing rows")


def get_mondo_match(row, subscript=""):
    """
    Classifies Mondo match based on distance.

    :param row: pd.Series, Input row.
    :param subscript: str, Optional suffix for column names.
    :return: str, Match category.
    """
    if row[f'closest_mondo_dist{subscript}'] == 0:
        return 'Exact Dx Match'
    if row[f'closest_mondo_dist{subscript}'] == 1:
        return 'Near Dx Match (1 away)'
    if row[f'closest_mondo_dist{subscript}'] == 2:
        return 'Near Dx Match (2 away)'
    return "No Dx Match"


def get_mondo_match_to_icd(input_df, mondo_grouped):
    """
    Maps MONDO IDs to ICD codes in the input dataframe.

    :param input_df: pd.DataFrame, Input data.
    :param mondo_grouped: pd.DataFrame, Mondo-ICD mapping.
    :return input_df: pd.DataFrame, Updated input data with Mondo matches.

    """
    # Initialize monarch_mondo column
    input_df['monarch_mondo'] = [set() for _ in range(len(input_df))]

    # Vectorized string conversion (do once)
    dx_cd_str = input_df.DX_CD.astype(str)

    # For each pattern, do a single vectorized check across all rows
    for i, row in tqdm(mondo_grouped.iterrows(), total=len(mondo_grouped), desc="Matching Mondo IDs to ICD codes"):
        has_match = dx_cd_str.str.contains(row.expanded_icd, na=False, regex=True)
        if has_match.any():
            # Only update rows that match
            input_df.loc[has_match, 'monarch_mondo'] = input_df.loc[has_match, 'monarch_mondo'].apply(
                lambda s: s.union({row.mondo_id})
            )

    input_df['monarch_mondo_count'] = input_df['monarch_mondo'].apply(len)
    return input_df


def fast_lookup_pairs(disease_list, dx_list, pairs_dict):
    """
    Retrieves scores for all disease-diagnosis pairs.

    :param disease_list: list, Disease terms.
    :param dx_list: list, Diagnosis terms.
    :param pairs_dict: dict, Dictionary of Disease-Diagnosis pairs and scores.
    :return: list, List of (pair, score) tuples.
    """
    if dx_list is np.nan:
        return []
    return [
        (pair, pairs_dict.get(pair, None))
        for pair in product(disease_list, dx_list)
    ]


def get_max_score_pairs(disease_list, dx_list, **kwargs):
    """
    Finds the highest scoring disease-diagnosis pairs.

    :param disease_list: list, Disease terms.
    :param dx_list: list, Diagnosis terms.
    :param kwargs: Contains `pairs_dict` as a keyword argument.
    :return: tuple, Best disease list, diagnosis list, and score.
    """
    # Get all results
    all_pairs = fast_lookup_pairs(disease_list, dx_list, **kwargs)

    if not all_pairs:
        return None, None, None  # Return None if no pairs exist

    # Get the maximum score
    scores = [score for _, score in all_pairs if score is not None]
    if not bool(scores):
        return None, None, None
    max_score = max(scores)
    if not max_score:
        return None, None, None

    # Filter all_pairs with the maximum score
    max_pairs = [
        pair
        for pair, score in all_pairs
        if score == max_score
    ]

    # No max score case
    if not max_pairs:
        return None, None, None

    # Extract only the second items (dx_nm) from the max_pairs
    dx_nm_list = [pair[1] for pair in max_pairs]
    disease_list = [pair[0] for pair in max_pairs]

    return disease_list, dx_nm_list, max_score


def get_gene_name_match(row, dx_nm_col='DX_NM'):
    """
    Checks if gene symbol matches any diagnosis term.

    :param row: pd.Series, Input row.
    :param dx_nm_col: str, Optional column name for diagnosis terms.
    :return: tuple, Match status (boolean) and matching term (str).
    """
    if row[dx_nm_col] is np.nan:
        return False, None
    gene = row.gene_symbol.upper()
    for dx in row[dx_nm_col]:
        if not isinstance(dx, str):
            continue
        dx_upper = dx.upper()
        dx_word_list = dx_upper.replace('-', ' ').split(' ')
        if any([gene == word for word in dx_word_list]):
            return True, dx
    return False, None


def get_dx_match(row, suffix="", min_jaccard_sim_score=0.8, min_semantic_sim_score=0.8, common_terms=[]):
    """
    Determines the best diagnosis match type for a row.

    :param row: pd.Series, Input row.
    :param suffix: str, Optional suffix for column names.
    :param min_jaccard_sim_score: float, Minimum similarity threshold for Jaccard matches.
    :param min_semantic_sim_score: float, Minimum similarity threshold for semantic similarity matches, i.e., word embeddings
    :param common_terms: list, Optional list of common phenotypes to exclude from linguistic matching.
    :return: str, Match category.
    """
    if row[f'dx_gene_match{suffix}']:
        return 'Gene Dx Match'
    if f'note_gene_match{suffix}' in row.keys():
        if row[f'note_gene_match{suffix}']:
            return 'Gene Note Match'
    if row[f'dx_match{suffix}'] in ['Exact Dx Match']:
        return row[f'dx_match{suffix}']
    if not len(common_terms) > 0 or not any(any(term in title.lower() for term in common_terms) for title in row[f'disease_title{suffix}']):  ## if not worrying about common phenotypes or disease does not have common phenotypes
        if row[f'jaccard_score{suffix}'] >= min_jaccard_sim_score:
            return 'Jaccard Similarity'
        if row[f'similarity_score{suffix}'] >= min_semantic_sim_score:
            return 'Similar Word Embedding'
    if row[f'dx_match{suffix}'] not in ['No Dx Match']:
        return row[f'dx_match{suffix}']

    return 'No DxFit'


def get_dxfit(data, g, mondo, similarity_score_lookup, jaccard_score_lookup, common_terms=[], **kwargs):
    """
    Computes DxFit prioritization for each row in the dataset.

    :param data: pd.DataFrame, Input data.
    :param g: networkx.Graph, Pruned, undirected Mondo graph (for DxFit matching).
    :param mondo: networkx.Graph, Full Mondo graph (for looking up Mondo names).
    :param similarity_score_lookup: dict, Similarity scores with disease-dx tuples as keys.
    :param jaccard_score_lookup: dict, Jaccard scores with disease-dx tuples as keys.
    :param common_terms: list, Optional list of common phenotypes to exclude from linguistic matching.
    :return data: pd.DataFrame, Updated input data with DxFit matches.
    """
    data['gene_disease_key'] = data.gene_symbol + '_' + data.disease_curie.astype(str)
    curie_sets = data.drop_duplicates('gene_disease_key')[['gene_disease_key', 'disease_curie']]
    curie_sets['off_by_1'] = curie_sets.disease_curie.progress_apply(lambda x: find_nodes_within_n_degrees(x, g,1))
    curie_sets['off_by_2'] = curie_sets.disease_curie.progress_apply(lambda x: find_nodes_within_n_degrees(x, g,2))

    (
        data['closest_mondo_id'],
        data['closest_mondo_dist'],
        data['closest_mondo_name']
    ) = zip(*data.progress_apply(lambda row: get_closest_mondo_id(row, curie_sets, mondo), axis=1))

    data['dx_match'] = data.progress_apply(get_mondo_match, axis=1)

    logger.info('Done getting Mondo-to-ICD matches')

    (
        data['similarity_disease_best_match'],
        data['similarity_dx_best_match'],
        data['similarity_score']
    ) = zip(*data.progress_apply(
        lambda row: get_max_score_pairs(row.disease_title, row.DX_NM, pairs_dict=similarity_score_lookup),
        axis=1))
    logger.info('Done getting semantic similarity matches')

    (
        data['jaccard_disease_best_match'],
        data['jaccard_dx_best_match'],
        data['jaccard_score']
    ) = zip(*data.progress_apply(
        lambda row: get_max_score_pairs(row.disease_title, row.DX_NM, pairs_dict=jaccard_score_lookup), axis=1))
    logger.info('Done getting jaccard matches')

    data['dx_gene_match'], data['dx_gene_match_name'] = zip(*data.progress_apply(get_gene_name_match, axis=1))
    # if notes exist, check for gene name matches
    if 'note_text' in data.columns:
        data['note_gene_match'], data['note_gene_match_name'] = zip(*data.progress_apply(get_gene_name_match, dx_nm_col='note_text', axis=1))
    logger.info('Done getting gene name matches')

    data['DxFit'] = data.progress_apply(lambda row: get_dx_match(row, suffix='', common_terms=common_terms, **kwargs), axis=1)
    logger.info('Done getting DxFit prioritization')

    return data