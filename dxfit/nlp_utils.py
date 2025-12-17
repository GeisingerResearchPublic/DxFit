import os
import spacy
from tqdm import tqdm

from .config import logger

# instantiate
tqdm.pandas(desc="Processing rows")

def setup_nlp(nlp_model, custom_stopwords_file):
    """
    Loads a spaCy NLP model and adds custom stopwords.

    :param nlp_model: str, Name of the spaCy model to load.
    :param custom_stopwords_file: str, Path to file containing custom stopwords.
    :return nlp: spacy.Language, NLP model with updated stopwords.
    """
    nlp = spacy.load(nlp_model)

    with open(os.path.expanduser(custom_stopwords_file), 'r') as file:
        custom_stopwords = [line.strip() for line in file.readlines()]

    all_stopwords = nlp.Defaults.stop_words
    logger.info(f'Number of default stopwords: {len(all_stopwords)}')

    for word in custom_stopwords:
        nlp.Defaults.stop_words.add(word)
        nlp.vocab[word].is_stop = True  # Mark it as a stop word in the vocabulary

    all_stopwords = nlp.Defaults.stop_words
    logger.info(f'Number with added custom stopwords: {len(all_stopwords)}')

    return nlp


def process_string(s, discard_terms, nlp):
    """
    Cleans and tokenizes a string using spaCy, removing unwanted terms and characters.

    :param s: str, Input string to process.
    :param discard_terms: list, List of terms to discard from the string.
    :param nlp: spacy.Language, spaCy NLP model to use for tokenization.
    :return new_s: str, Cleaned and tokenized string.
    """
    # Handle non-string inputs
    if not isinstance(s, str):
        return ""

    # remove diagnoses containing discard terms
    if any([term in s.lower() for term in discard_terms]):
        return
    new_s = ' '.join(token.text for token in nlp(s.lower()) if
                     not (token.is_punct or token.is_stop or token.is_digit or token.is_space))
    return new_s


def generate_ngrams(s, n=3):
    """
    Generates n-grams from a given string.

    :param s: str, Input string.
    :param n: int, Size of n-grams to generate.
    :return ngrams: list, List of n-grams generated from the input string.
    """
    s = s.strip()
    # Convert the string into a sequence of characters
    chars = list(s)
    # Use a list comprehension to generate n-grams
    ngrams = [''.join(chars[i:i + n]) for i in range(len(chars) - n + 1)]
    return ngrams


def ngram_wrapper(s, **kwargs):
    """
    Applies n-gram generation to each token in a sequence.

    :param s: list, Sequence of tokens.
    :param kwargs: Additional keyword arguments for n-gram generation.
    :return result: list, Flattened list of n-grams.
    """
    result = []
    for token in s:
        result.extend(generate_ngrams(str(token), **kwargs))
    return result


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


def run_similarity_scoring(data, dx_nlp_dict, disease_nlp_dict, dx_ngrams_dict, disease_ngrams_dict):
    """
    Computes NLP and Jaccard similarity scores between diagnosis and disease terms.

    :param data: pd.DataFrame, Input data.
    :param dx_nlp_dict: dict, NLP tokens for diagnoses with `DX_NM` as keys.
    :param disease_nlp_dict: dict, NLP tokens for diseases with `disease_title` as keys.
    :param dx_ngrams_dict: dict, N-grams for diagnoses with `DX_NM` as keys.
    :param disease_ngrams_dict: dict, N-grams for diseases with `disease_title` as keys.
    :return data: pd.DataFrame, Input data with additional columns for NLP and Jaccard similarity scores.
    """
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


def preprocess_similarity_scoring(dat, nlp, discard_terms):
    """
    Prepares data for similarity scoring by cleaning and tokenizing terms.

    :param dat: pd.DataFrame, Input data.
    :param nlp: spacy.Language, NLP model.
    :param discard_terms: list, Terms to exclude.
    :return uniq_mondo_dx_pairs: pd.DataFrame, unique pairs of `DX_NM` and `disease_title`
    :return dx_nlp_dict: dict, NLP tokens for diagnoses with `DX_NM` as keys.
    :return disease_nlp_dict: dict,  NLP tokens for diseases with `disease_title` as keys.
    return dx_ngrams_dict: dict, N-grams for diagnoses with `DX_NM` as keys.
    return disease_ngrams_dict: dict, N-grams for diseases with `disease_title` as keys.
    """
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

