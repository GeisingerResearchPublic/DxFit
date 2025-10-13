import pandas as pd
from plotnine import *
import ast

from .nlp_utils import *
from .matching_utils import *

# instantiate
tqdm.pandas(desc="Processing rows")


def combine_disorder_icd(disorder_file, icd_file):
    """
    Reads disorder and ICD files, parses set-like fields, and merges the files on individual ID.

    :param disorder_file: str, Path to the disorder file.
    :param icd_file: str, Path to the ICD file.
    :return:df: pd.DataFrame: Merged dataframe with parsed fields.
    """
    disorders = pd.read_table(disorder_file)
    icds = pd.read_table(icd_file)
    df = disorders.merge(icds, on='individual_id', how='inner')
    set_cols = ['DX_CD', 'DX_NM', 'disease_curie', 'disease_title']
    for col in set_cols:
        df[col] = df[col].apply(ast.literal_eval)

    logger.info(f"Number of individuals with disorders and ICD: {len(df)}")

    return df


def get_dxfit_stacked_bar(
        data,
        col='DxFit',
        remove_categories=['No Dx Match'],
        title='DxFit',
        file_name='queried_dxfit',
        height=6,
):
    """
    Creates a stacked bar plot of DxFit prioritization for each cohort.
    NOTE: CURRENTLY NOT IMPLEMENTED

    :param data: pd.DataFrame, Input data.
    :param col: str, Column to visualize.
    :param remove_categories: list, Categories to exclude from the plot.
    :param title: str, Plot title.
    :param file_name: str, Output file name.
    :param height: int, Plot height.
    :return dx_match_df: pd.DataFrame: Data used for plotting.
    """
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
