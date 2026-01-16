from venv import create

import pandas as pd
from plotnine import *
import ast

from .nlp_utils import *
from .matching_utils import *

# instantiate
tqdm.pandas(desc="Processing rows")


def create_control_cohort(disorders, icds):
    disorders['individual_id'] = icds.individual_id.sample(len(disorders), replace=True, random_state=112).reset_index(drop=True)
    random_df = disorders.merge(icds, on='individual_id', how='inner')
    random_df['cohort'] = 'random_controls'
    return random_df.drop_duplicates(subset=['individual_id'])


def combine_disorder_icd(disorder_file, icd_file, notes_file=None, do_create_control_cohort=False):
    """
    Reads disorder and ICD files, parses set-like fields, and merges the files on individual ID.

    :param disorder_file: str, Path to the disorder file.
    :param icd_file: str, Path to the ICD file.
    :param notes_file: str, Optional, path to the ICD file.
    :return:df: pd.DataFrame: Merged dataframe with parsed fields.
    """
    logger.info(f"Using disorder file: {disorder_file}")
    logger.info(f"Using ICD file: {icd_file}")

    # read in disorder file and check for duplicate IDs
    disorders = pd.read_table(disorder_file)
    has_duplicates = disorders["individual_id"].duplicated().any()
    if has_duplicates:
        logger.warning("Duplicate disorder records found based on 'individual_id' column")

    # read in ICD file and check for duplicate IDs
    icds = pd.read_table(icd_file)
    has_duplicates = icds["individual_id"].duplicated().any()
    if has_duplicates:
        logger.warning("Duplicate ICD records found based on 'individual_id' column")

    df = disorders.merge(icds, on='individual_id', how='inner')
    if do_create_control_cohort:
        logger.info("Creating random controls.")
        control_df = create_control_cohort(disorders, icds)
        df['cohort'] = 'cases'
        df = pd.concat([df, control_df])

    set_cols = ['DX_CD', 'DX_NM', 'disease_curie', 'disease_title']
    set_cols = [x for x in set_cols if x in df.columns]
    for col in set_cols:
        df[col] = df[col].astype(str).apply(_safe_literal_eval)

    if notes_file:
        logger.info(f"Using notes file: {notes_file}")
        notes = pd.read_table(notes_file)
        # combine note_text across individual ID
        grouped_notes = notes.groupby('individual_id')['note_text'].apply(set).reset_index()
        df = df.merge(grouped_notes, on='individual_id', how='left')

    logger.info(f"Number of individuals with disorders and ICD: {df.individual_id.nunique()}")

    return df


def _safe_literal_eval(val):
    if pd.isna(val) or val == 'None' or val == 'nan':
        return {}

    return ast.literal_eval(val)



def add_synonyms(row, lookup_dict):
    """
    Add Mondo disease name synonyms to DX_NM set.

    :param row: input row
    :return: DX_NM combined with synonyms
    """
    # Retrieve existing DX_NM set
    dx_nm_set = row["disease_title"]

    # Find synonyms for all disease_curie Mondo IDs
    synonyms = set()
    for mondo_id in row["disease_curie"]:
        if mondo_id in lookup_dict:
            synonyms.update(lookup_dict.get(mondo_id, set()))  # Add synonyms to the set

    # Combine existing DX_NM set with the synonyms
    return dx_nm_set.union(synonyms)


def get_dxfit_stacked_bar(
        data,
        match_col='DxFit',
        remove_categories=['No DxFit'],
        title='DxFit',
        file_name='DxFit.png',
        height=6,
):
    """
    Creates a stacked bar plot of DxFit prioritization for each cohort.

    :param data: pd.DataFrame, Input data.
    :param match_col: str, Column to visualize.
    :param remove_categories: list, Categories to exclude from the plot.
    :param title: str, Plot title.
    :param file_name: str, Output file name.
    :param height: int, Plot height.
    :return dx_match_df: pd.DataFrame: Data used for plotting.
    """

    colors = [
        '#798E87',
        '#C27D38',
    ]

    confident_dx_match_types = [
        'Gene Dx Match',
        'Gene Note Match',
        'Exact Dx Match',
        'Jaccard Similarity',
        'Similar Word Embedding',
    ]

    if not 'cohort' in data.columns:
        data['cohort'] = 'cases'

    order = [
        'Gene Dx Match',
        'Gene Note Match',
        'Exact Dx Match',
        'Jaccard Similarity',
        'Similar Word Embedding',
        'Near Dx Match (1 away)',
        'Near Dx Match (2 away)',
        'No DxFit',
    ]

    if 'note_gene_match' not in data.columns:
        order = [x for x in order if x != 'Gene Note Match']

    data[match_col] = pd.Categorical(data[match_col], categories=order, ordered=True)

    dx_match_df = pd.DataFrame(data.groupby(['cohort'], observed=False)[match_col].value_counts(normalize=True)).rename(
        columns={match_col: 'fraction'}).reset_index()
    dx_match_df['cohort_cat'] = dx_match_df['cohort']
    dx_match_df['cohort_cat'] = pd.Categorical(dx_match_df.cohort_cat, ordered=True)
    dx_match_df = dx_match_df.loc[~dx_match_df[match_col].isin(remove_categories)].copy()
    dx_match_df['confidence_dx_match_type'] = dx_match_df[match_col].isin(confident_dx_match_types)
    order = [item for item in order if item in dx_match_df[match_col].unique()]
    order.reverse()

    dx_match_df[match_col] = pd.Categorical(dx_match_df[match_col], categories=order, ordered=True)
    df_total = dx_match_df[
        (~dx_match_df[match_col].isin(remove_categories))
        & (~dx_match_df[match_col].isna())
        & (dx_match_df.confidence_dx_match_type)
    ].groupby('cohort_cat', observed=True).proportion.sum().reset_index()  ## counts without low confidence match types

    df_total2 = dx_match_df[
        (~dx_match_df[match_col].isin(remove_categories))
        & (~dx_match_df[match_col].isna())
    ].groupby('cohort_cat', observed=True).proportion.sum().reset_index()  ## counts with low confidence match types

    df_total = pd.concat([df_total, df_total2])
    multiplier = dx_match_df.cohort_cat.nunique()
    df_total['confidence_dx_match_type'] = [True] * multiplier + [False] * multiplier
    df_total['pretty_label'] = df_total.proportion.apply(lambda s: f'{round(100 * s, 1)}%')
    df_total[match_col] = order[0]

    color_dict = {
        True: colors[0],
        False: colors[1],
    }

    alpha_dict = {
        'Gene Dx Match': 0.6,
        'Gene Note Match': 0.68,
        'Exact Dx Match': 0.75,
        'Jaccard Similarity': 0.88,
        'Similar Word Embedding': 1,
        'Near Dx Match (1 away)': 0.75,
        'Near Dx Match (2 away)': 1,
    }
    # Create a copy of the original dictionary's keys
    alpha_dict = {key: value for key, value in alpha_dict.items() if key in order}

    alpha_for_legend = list(alpha_dict.values())
    alpha_for_legend.reverse()

    plot = (
        ggplot(dx_match_df, aes(x='cohort_cat', y='proportion', fill='confidence_dx_match_type', alpha=match_col))
        + geom_bar(stat='identity', show_legend={"fill": False, "alpha": True})
        + geom_text(df_total, aes(label='pretty_label', x='cohort_cat', y='proportion'), nudge_y=0.005,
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
        + ylab('Fraction of Cohort')
        + ggtitle(title)
        + guides(
            fill=None,
            alpha=guide_legend(
                title="",  # Custom legend title
                override_aes={
                    "fill": [colors[1]] * (~dx_match_df[dx_match_df.cohort==dx_match_df.cohort.values[0]].confidence_dx_match_type).sum() + [colors[0]] * dx_match_df[dx_match_df.cohort==dx_match_df.cohort.values[0]].confidence_dx_match_type.sum(),
                    "alpha": alpha_for_legend,
                    "label": None,
                }  # Custom legend colors
            )
        )
    )

    plot.show()
    plot.save(os.path.expanduser(file_name), width=6.4, height=height, dpi=300)  # Save as PNG file

    return dx_match_df
