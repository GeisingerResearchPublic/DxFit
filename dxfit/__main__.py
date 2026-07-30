import argparse
import os.path
import pickle


from .utils import *
from .config import cfg, mondo, logger
from .create_icd_to_mondo_map import *

def main(main_args):
    """Rum DxFit"""
    pruned_mondo_file =  main_args.pruned_mondo_file
    disorder_file =  main_args.disorder_file
    icd_file =  main_args.icd_file
    notes_file =  main_args.notes_file
    icd_mondo_map_file =  main_args.icd_mondo_map_file
    custom_stopwords_file = main_args.custom_stopwords_file
    discard_terms_file = main_args.discard_terms_file
    common_terms_file = main_args.common_terms_file
    output_file = main_args.output_file
    plot_output_file = main_args.plot_output_file
    nlp_model = main_args.nlp_model
    semantic_score_threshold = float(main_args.semantic_score_threshold)
    jaccard_score_threshold = float(main_args.jaccard_score_threshold)
    update_icd_to_mondo_map = main_args.update_icd_to_mondo_map
    do_create_control_cohort = main_args.create_control_cohort
    use_mondo_synonyms = main_args.use_mondo_synonyms

    # combine disorders with ICD for an individual
    df = combine_disorder_icd(disorder_file, icd_file, notes_file, do_create_control_cohort)

    # read in icd_mondo_map and make lookup dictionary
    if icd_mondo_map_file is not None and 'disease_curie' in df.columns:
        # if icd-to-mondo map file does not exist, create one from the mondo just created/loaded
        if update_icd_to_mondo_map or (
                ('disease_title' not in df.columns or use_mondo_synonyms)
                and not os.path.isfile(os.path.expanduser('~/.DxFit/data/mondo_api_cache.pkl'))
        ):
            logger.info("Creating an ICD-to-Mondo map. This may take a while.")
            run_all_icd_to_mondo_mappings(mondo, outfile=icd_mondo_map_file)

        mondo_icd_df = pd.read_table(icd_mondo_map_file)
        mondo_grouped = mondo_icd_df.dropna(subset=['expanded_icd']).groupby('mondo_id').expanded_icd.apply(lambda x: '|'.join(list(set(x)))).reset_index()

        # if disease names are not provided or if user wants to use mondo synonyms, then read in Monarch API output
        if 'disease_title' not in df.columns or use_mondo_synonyms:
            mondo_dat = pd.read_pickle('~/.DxFit/data/mondo_api_cache.pkl')

            if 'disease_title' not in df.columns:
                # if the user does not provide disorder names, then we will look them up by Mondo ID
                mondo_name_lookup = dict(zip(mondo_dat['mondo_id'], mondo_dat['disorder_name']))
                df["disease_title"] = df["disease_curie"].apply(
                    lambda mondo_ids: {mondo_name_lookup[mondo_id] for mondo_id in mondo_ids if mondo_id in mondo_name_lookup}
                )

            if use_mondo_synonyms:
                logger.info(f"Using Mondo synonyms for linguistic similarity matching.")
                # combine synonyms with dx_nm column
                synonym_lookup = dict(zip(mondo_dat.dropna(subset=['synonyms'])["mondo_id"], mondo_dat.dropna(subset=['synonyms'])["synonyms"]))
                df["disease_title"] = df.apply(add_synonyms, lookup_dict=synonym_lookup, axis=1)

    else:
        logger.info("Omitting ICD-to-Mondo mapping from DxFit.")
        # if the user omits the Mondo-to-ICD map file or the "disease_curie" column in the disorder_file, then Mondo mapping will be skipped
        mondo_grouped = pd.DataFrame(columns=["mondo_id", "expanded_icd"])
        df['disease_curie'] = [{}]*len(df)

    # Load the undirected pruned Mondo graph object
    with open(os.path.expanduser(pruned_mondo_file), "rb") as f:  ## PRUNED VERSION
        graph = pickle.load(f)

    # Convert to undirected if necessary
    if graph.is_directed():
        graph = graph.to_undirected()

    # Merge Mondo matches to ICDs by Individual ID
    df = get_mondo_match_to_icd(df, mondo_grouped)

    # set up nlp model
    nlp = setup_nlp(nlp_model, custom_stopwords_file)

    # read discard terms
    with open(os.path.expanduser(discard_terms_file), 'r') as file:
        discard_terms = [line.strip() for line in file.readlines()]

    uniq_mondo_dx_pairs, dx_nlp_dict, disease_nlp_dict, dx_ngrams_dict, disease_ngrams_dict = preprocess_similarity_scoring(df, nlp, discard_terms)
    logger.info('Done preprocessing')

    # run similarity scoring
    uniq_mondo_dx_pairs = run_similarity_scoring(uniq_mondo_dx_pairs, dx_nlp_dict, disease_nlp_dict, dx_ngrams_dict, disease_ngrams_dict)
    logger.info('Done calculating pairwise similarity scores')

    # create lookup dict
    similarity_score_lookup = dict(
        zip(
            zip(uniq_mondo_dx_pairs['disease_title'], uniq_mondo_dx_pairs['DX_NM']),
            uniq_mondo_dx_pairs['similarity_score']
        )
    )

    # create lookup dict
    jaccard_score_lookup = dict(
        zip(
            zip(uniq_mondo_dx_pairs['disease_title'], uniq_mondo_dx_pairs['DX_NM']),
            uniq_mondo_dx_pairs['jaccard_score']
        )
    )

    # read in terms to ignore due to common linguistic matches
    if common_terms_file is not None:
        with open(os.path.expanduser(common_terms_file), 'r') as file:
            common_terms = [line.strip() for line in file]
    else:
        common_terms = []

    df = get_dxfit(
        df,
        graph,
        mondo,
        similarity_score_lookup,
        jaccard_score_lookup,
        common_terms,
        min_semantic_sim_score=semantic_score_threshold,
        min_jaccard_sim_score=jaccard_score_threshold,
    )
    logger.info(df.DxFit.value_counts())

    df.drop(['monarch_mondo', 'monarch_mondo_count', 'gene_disease_key', 'dx_match'], axis=1).to_csv(output_file, sep='\t', index=False)

    if plot_output_file is not None:
        dx_match_df = get_dxfit_stacked_bar(
            data=df,
            match_col='DxFit',
            remove_categories=['No DxFit'],
            title='DxFit',
            file_name=plot_output_file,
            height=6
        )

    logger.info(f'Done writing output to {output_file}')



if __name__ == "__main__":
    # Initialize parser
    parser = argparse.ArgumentParser()

    # Adding optional argument
    # input and output files
    parser.add_argument("-p", "--pruned_mondo_file", help="Full path to .pkl input file name for directed pruned mondo graph",
                        default=cfg['FILES']['PRUNED_MONDO_FILE'], type=str)
    parser.add_argument("-d", "--disorder_file", help="Full path to .tsv input file name for disorder file",
                        default=cfg['FILES']['INDV_DISORDER_FILE'], type=str)
    parser.add_argument("-i", "--icd_file", help="Full path to .tsv input file name for ICD file. Optional: include column named 'cohort' to indicate whether individual is case or control.",
                        default=cfg['FILES']['INDV_ICD_FILE'], type=str)
    parser.add_argument("-f", "--notes_file", help="Full path to .tsv input file name for clinical notes",
                        default=cfg['FILES'].get('INDV_NOTES_FILE', None), type=str)
    parser.add_argument("-m", "--icd_mondo_map_file", help="Full path to .txt input file name ICD to Mondo map",
                        default=cfg['FILES'].get('ICD_MONDO_MAP_FILE', None), type=str)
    parser.add_argument("-s", "--custom_stopwords_file", help="Full path to .txt input file name for list of custom stopwords to remove from ICD descriptions",
                        default=cfg['FILES']['CUSTOM_STOPWORDS_FILE'], type=str)
    parser.add_argument("-t", "--discard_terms_file", help="Full path to .txt input file name for list of discard terms to remove ICD descriptions",
                        default=cfg['FILES']['DISCARD_TERMS_FILE'], type=str)
    parser.add_argument("-c", "--common_terms_file", help="Full path to .txt input file name for list of common terms to ignore during linguistic matching",
                        default=cfg['FILES'].get('COMMON_TERMS_FILE', None), type=str)
    parser.add_argument("-o", "--output_file", help="Full path to .txt output file name",
                        default=cfg['FILES']['OUTPUT_FILE'], type=str)
    parser.add_argument("--plot_output_file", help="Full path to .txt output file name",
                        default=cfg['FILES'].get('PLOT_OUTPUT_FILE', None), type=str)

    # other parameters
    parser.add_argument("-n", "--nlp_model", help="name of NLP model to use, must be loaded in environment first",
                        default=cfg['PARAMETERS']['NLP_MODEL'], type=str)
    parser.add_argument("--semantic_score_threshold", help="Word embedding similarity score threshold to find significant matches. Default is 0.8.",
                        default=cfg['PARAMETERS'].get('SEMANTIC_SCORE_THRESHOLD', 0.8), type=str)
    parser.add_argument("--jaccard_score_threshold", help="Jaccard similarity score threshold to find significant matches. Default is 0.8.",
                        default=cfg['PARAMETERS'].get('JACCARD_SCORE_THRESHOLD', 0.8), type=str)
    parser.add_argument(
        '--update_icd_to_mondo_map',
        action='store_true',  # Makes it a flag which defaults to False
        default=cfg.getboolean('PARAMETERS', 'UPDATE_ICD_TO_MONDO_MAPPINGS', fallback=False),  # Default comes from config.ini
        help="Update ICD-to-Mondo mappings from Monarch API (takes a few hours, default from config.ini)"
    )
    parser.add_argument(
        '--create_control_cohort',
        action='store_true',  # Makes it a flag which defaults to False
        default=cfg.getboolean('PARAMETERS', 'CREATE_CONTROL_COHORT', fallback=False),  # Default comes from config.ini
        help="Flag to create a random control cohort by scrambling individuals' assigned disorders (default `False` if not provided)"
    )
    parser.add_argument(
        '--use_mondo_synonyms',
        action='store_true',  # Makes it a flag which defaults to False
        default=cfg.getboolean('PARAMETERS', 'USE_MONDO_SYNONYMS', fallback=False),  # Default comes from config.ini
        help="Flag for whether to perform linguistic similarity matching on Mondo disorder synonyms provided by Monarch API (default `False` if not provided)"
    )

    # Read arguments from command line
    args = parser.parse_args()

    if args.notes_file == "None":
        args.notes_file = None
    if args.common_terms_file == "None":
        args.common_terms_file = None

    main(args)
