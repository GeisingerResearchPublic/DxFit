import pandas as pd
from plotnine import *
from tqdm import tqdm
import networkx as nx
import numpy as np
from itertools import product
import spacy
import ast
import os

from .config import logger

# instantiate
tqdm.pandas(desc="Processing rows")


def combine_disorder_icd(disorder_file, icd_file, notes_file=None):
    """ read in disorder_file and icd_file, clean set fields, match on individual ID """
    disorders = pd.read_table(disorder_file)
    icds = pd.read_table(icd_file)
    df = disorders.merge(icds, on='individual_id', how='inner')
    set_cols = ['DX_CD', 'DX_NM', 'disease_curie', 'disease_title']
    for col in set_cols:
        df[col] = df[col].apply(ast.literal_eval)

    if notes_file:
        notes = pd.read_table(notes_file)
        df = df.merge(notes, on='individual_id', how='left')

    logger.info(f"Number of individuals with disorders and ICD: {len(df)}")

    return df


def setup_nlp(nlp_model, custom_stopwords_file):
    nlp = spacy.load(nlp_model)

    with open(os.path.expanduser(custom_stopwords_file), 'r') as file:
        custom_stopwords = file.readlines()

    all_stopwords = nlp.Defaults.stop_words
    logger.info(f'Number of default stopwords: {len(all_stopwords)}')

    for word in custom_stopwords:
        nlp.Defaults.stop_words.add(word)
        nlp.vocab[word].is_stop = True  # Mark it as a stop word in the vocabulary

    all_stopwords = nlp.Defaults.stop_words
    logger.info(f'Number with added custom stopwords: {len(all_stopwords)}')

    return nlp


def preprocess_similarity_scoring(dat, nlp, discard_terms):
    from itertools import product

    uniq_mondo_dx_pairs = dat[['DX_NM', 'disease_title']].explode('DX_NM').explode(['disease_title']).drop_duplicates()

    # get uniq strings
    uniq_dx = uniq_mondo_dx_pairs[['DX_NM']].drop_duplicates()
    uniq_disease = uniq_mondo_dx_pairs[['disease_title']].drop_duplicates()
    logger.info('Done getting uniq terms')

    # clean the strings
    uniq_dx['DX_NM_clean'] = uniq_dx.DX_NM.progress_apply(process_string, discard_terms=discard_terms, nlp=nlp)
    uniq_disease['disease_title_clean'] = uniq_disease.disease_title.progress_apply(process_string,
                                                                                    discard_terms=discard_terms,
                                                                                    nlp=nlp)
    uniq_dx.dropna(inplace=True)
    uniq_disease.dropna(inplace=True)
    logger.info('Done cleaning strings')

    # convert to tokens
    uniq_dx['dx_nlp'] = list(nlp.pipe(uniq_dx.DX_NM_clean.tolist()))
    uniq_disease['disease_nlp'] = list(nlp.pipe(uniq_disease.disease_title_clean.to_list()))
    logger.info('Done tokenizing')

    # get ngrams for jaccard
    uniq_dx['dx_ngrams'] = [ngram_wrapper(x) for x in uniq_dx.dx_nlp.to_list()]
    uniq_disease['disease_ngrams'] = [ngram_wrapper(x) for x in uniq_disease.disease_nlp.to_list()]
    logger.info('Done splitting into ngrams')

    # create lookup maps
    dx_nlp_dict = dict(zip(uniq_dx.DX_NM, uniq_dx.dx_nlp))
    disease_nlp_dict = dict(zip(uniq_disease.disease_title, uniq_disease.disease_nlp))
    dx_ngrams_dict = dict(zip(uniq_dx.DX_NM, uniq_dx.dx_ngrams))
    disease_ngrams_dict = dict(zip(uniq_disease.disease_title, uniq_disease.disease_ngrams))
    logger.info('Done making maps')

    return uniq_mondo_dx_pairs, dx_nlp_dict, disease_nlp_dict, dx_ngrams_dict, disease_ngrams_dict


def get_mondo_match(row, subscript=""):
    if row[f'closest_mondo_dist{subscript}'] == 0:
        return 'Exact Dx Match'
    if row[f'closest_mondo_dist{subscript}'] == 1:
        return 'Near Dx Match (1 away)'
    if row[f'closest_mondo_dist{subscript}'] == 2:
        return 'Near Dx Match (2 away)'
    return "No Dx Match"


def get_mondo_name(mondo_id, g):
    if mondo_id in g:
        try:
            return g.nodes[mondo_id]['name']
        except KeyError:
            return
    return


def find_nodes_within_n_degrees(node_list, g, max_degree=1):
    """
    Finds all unique nodes within `max_degree` hops of the given list of nodes in the graph.

    Parameters:
    - graph (networkx.Graph): The graph object (unweighted or weighted).
    - node_list (list): List of nodes to start from.
    - max_degree (int): Maximum degree (number of hops) to consider.

    Returns:
    - set: A set of all unique nodes within `max_degree` degrees of `node_list`.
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


def get_mondo_match_to_icd(input_df, mondo_grouped):
    input_df['monarch_mondo'] = [set() for _ in range(len(input_df))]
    for i, row in tqdm(mondo_grouped.iterrows()):
        has_match = input_df.DX_CD.astype(str).str.contains(row.expanded_icd, na=False)
        input_df.loc[has_match, 'monarch_mondo'] = input_df.loc[has_match, 'monarch_mondo'].apply(lambda s: s.union({row.mondo_id}))
    input_df['monarch_mondo_count'] = input_df['monarch_mondo'].apply(len)
    return input_df


def process_string(s, discard_terms, nlp):
    # Handle non-string inputs
    if not isinstance(s, str):
        return ""

    # remove diagnoses containing discard terms
    if any([term in s.lower() for term in discard_terms]):
        return
    new_s = ' '.join(token.text for token in nlp(s.lower()) if
                     not (token.is_punct or token.is_stop or token.is_digit or token.is_space))
    return new_s


def jaccard_similarity(list1, list2, ref_term=False):
    """
    Compute the Jaccard similarity between two lists.

    The Jaccard similarity is a measure of the similarity between two sets, defined as
    the size of the intersection divided by the size of the union of the sets. This function
    can also compute the similarity with respect to the reference term (`list1`) if specified.

    :param list1: The first list of items to compare.
    :param list2: The second list of items to compare.
    :param ref_term: bool, optional (default=False)
        If True, the similarity is calculated as the size of the intersection divided by
        the size of `list1` (the reference term). If False, the Jaccard index (intersection
        over union) is returned.
    :return: float
        The Jaccard similarity or the similarity relative to the reference term, depending
        on the value of `ref_term`.
    """
    intersection = len(list(set(list1).intersection(list2)))
    union = (len(set(list1)) + len(set(list2))) - intersection
    if not ref_term:
        try:
            return float(intersection) / union
        except ZeroDivisionError:
            return
    else:
        try:
            return float(intersection) / len(set(list1))
        except ZeroDivisionError:
            return


def generate_ngrams(s, n=3):
    s = s.strip()
    # Convert the string into a sequence of characters
    chars = list(s)
    # Use a list comprehension to generate n-grams
    ngrams = [''.join(chars[i:i + n]) for i in range(len(chars) - n + 1)]
    return ngrams


def ngram_wrapper(s, **kwargs):
    result = []
    for token in s:
        result.extend(generate_ngrams(str(token), **kwargs))
    return result


def run_similarity_scoring(data, dx_nlp_dict, disease_nlp_dict, dx_ngrams_dict, disease_ngrams_dict):
    data['dx_nlp'] = data['DX_NM'].progress_map(lambda x: dx_nlp_dict.get(x, None))
    data['disease_nlp'] = data['disease_title'].progress_map(lambda x: disease_nlp_dict.get(x, None))
    data['dx_ngrams'] = data['DX_NM'].progress_map(lambda x: dx_ngrams_dict.get(x, None))
    data['disease_ngrams'] = data['disease_title'].progress_map(lambda x: disease_ngrams_dict.get(x, None))

    # Calculate similarity scores between pairs
    dx_nlp = data.dx_nlp.to_list()
    disease_nlp = data.disease_nlp.to_list()
    similarity_scores = [
        doc1.similarity(doc2) if doc1 is not None and doc2 is not None else None
        for doc1, doc2 in tqdm(zip(dx_nlp, disease_nlp), total=len(dx_nlp))
    ]

    # Calculate jaccard scores between pairs
    dx_ngrams = data.dx_ngrams.to_list()
    disease_ngrams = data.disease_ngrams.to_list()
    jaccard_scores = [
        jaccard_similarity(doc1, doc2) if doc1 is not None and doc2 is not None else None
        for doc1, doc2 in tqdm(zip(disease_ngrams, dx_ngrams), total=len(dx_nlp))
    ]

    data['similarity_score'] = similarity_scores
    data['jaccard_score'] = jaccard_scores

    return data


def fast_lookup_pairs(disease_list, dx_list, pairs_dict):
    if dx_list is np.nan:
        return []
    return [
        (pair, pairs_dict.get(pair, None))
        for pair in product(disease_list, dx_list)
    ]


def get_max_score_pairs(disease_list, dx_list, **kwargs):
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


def get_dx_match(row, suffix="", min_sim_score=0.8, common_terms=[]):
    if row[f'dx_gene_match{suffix}']:
        return 'Gene Dx Match'
    if f'note_gene_match{suffix}' in row.keys():
        if row[f'note_gene_match{suffix}']:
            return 'Gene Note Match'
    if row[f'dx_match{suffix}'] in ['Exact Dx Match']:
        return row[f'dx_match{suffix}']
    if not len(common_terms) > 0 or not any(any(term in title.lower() for term in common_terms) for title in row[f'disease_title{suffix}']):  ## if not worrying about common phenotypes or disease does not have common phenotypes
        if row[f'jaccard_score{suffix}'] >= min_sim_score:
            return 'Jaccard Similarity'
        if row[f'similarity_score{suffix}'] > min_sim_score:
            return 'Similar Word Embedding'
    if row[f'dx_match{suffix}'] not in ['No Dx Match']:
        return row[f'dx_match{suffix}']

    return 'No DxFit'


def get_dxfit(data, g, mondo, similarity_score_lookup, jaccard_score_lookup, common_terms=[]):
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
        data['note_text'] = data.note_text.apply(lambda s: {s})
        data['note_gene_match'], data['note_gene_match_name'] = zip(*data.progress_apply(get_gene_name_match, dx_nm_col='note_text', axis=1))

    logger.info('Done getting gene name matches')

    data['DxFit'] = data.progress_apply(get_dx_match, suffix='', common_terms=common_terms, axis=1)
    logger.info('Done getting DxFit prioritization')

    return data


def get_dxfit_stacked_bar(
        data,
        col='dx_match_embedding_jaccard_gene_common_removed',
        remove_categories=['No Dx Match'],
        title='DxFit',
        file_name='queried_dxfit',
        height=6,
):
    if 'is_t12' not in data.columns:
        data['is_t12'] = True

    dx_match_df = pd.DataFrame(data.groupby(['is_t12'])[col].value_counts(normalize=True)).rename(
        columns={col: 'fraction'}).reset_index()
    dx_match_df['is_t12_cat'] = dx_match_df.is_t12
    dx_match_df['is_t12_cat'] = pd.Categorical(
        dx_match_df.is_t12_cat)  # , categories=['Molecular\nPositive', 'Random\nControl'], ordered=True)
    dx_match_df = dx_match_df.loc[~dx_match_df[col].isin(remove_categories)].copy()
    dx_match_df['confidence_dx_match_type'] = dx_match_df[col].isin(confident_dx_match_types)

    order = [
        'Gene Dx Match',
        'Exact Dx Match',
        'Jaccard Similarity',
        'Similar Word Embedding',
        'Near Dx Match (1 away)',
        'Near Dx Match (2 away)',
        'No Dx Match',
    ]
    order = [item for item in order if item not in remove_categories]
    order.reverse()

    dx_match_df[col] = pd.Categorical(dx_match_df[col], categories=order, ordered=True)
    df_total = dx_match_df[(~dx_match_df[col].isin(remove_categories)) & (~dx_match_df[col].isna()) & (
        dx_match_df.confidence_dx_match_type)].groupby(
        'is_t12_cat').proportion.sum().reset_index()  ## counts without low confidence match types
    df_total2 = dx_match_df[(~dx_match_df[col].isin(remove_categories)) & (~dx_match_df[col].isna())].groupby(
        'is_t12_cat').proportion.sum().reset_index()  ## counts with low confidence match types
    df_total = pd.concat([df_total, df_total2])
    multiplier = dx_match_df.is_t12_cat.nunique()
    df_total['confidence_dx_match_type'] = [True] * multiplier + [False] * multiplier
    df_total['pretty_label'] = df_total.proportion.apply(lambda s: f'{round(100 * s, 1)}%')
    df_total[col] = 'Near Dx Match (2 away)'

    color_dict = {
        True: colors[0],
        False: colors[1],
    }

    alpha_dict = {
        'Gene Dx Match': 0.6,
        'Exact Dx Match': 0.75,
        'Jaccard Similarity': 0.88,
        'Similar Word Embedding': 1,
        'Near Dx Match (1 away)': 0.75,
        'Near Dx Match (2 away)': 1,
    }

    alpha_for_legend = list(alpha_dict.values())
    alpha_for_legend.reverse()

    plot = (
            ggplot(dx_match_df, aes(x='is_t12_cat', y='proportion', fill='confidence_dx_match_type', alpha=col))
            + geom_bar(stat='identity', show_legend={"fill": False, "alpha": True})
            + geom_text(df_total, aes(label='pretty_label', x='is_t12_cat', y='proportion'), nudge_y=0.005,
                        show_legend=False, size=14)
            + scale_fill_manual(color_dict)
            + scale_alpha_manual(alpha_dict)
            + theme_classic(base_size=16)
            + theme(
        plot_title=element_text(hjust=0.5, face="bold"),
        legend_title=element_blank(),
        text=element_text(size=16),
        axis_text_x=element_text(angle=30, hjust=1),
        figure_size=(8, 6)
    )
            + xlab("")
            + ylab('Percentage of Cohort')
            + ggtitle(title)
            + guides(
        fill=None,
        alpha=guide_legend(
            title="",  # Custom legend title
            override_aes={
                "fill": [colors[1]] * 2 + [colors[0]] * 4,
                "alpha": alpha_for_legend,
                "label": None,
            }  # Custom legend colors
        )
    )
    )

    plot.show()
    plot.save(f"{base_dir}/plots/dx_match_{file_name}.png", width=6.4, height=height, dpi=300)  # Save as PNG file

    return dx_match_df
