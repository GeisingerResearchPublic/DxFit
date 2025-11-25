# CALL MONDO API FOR ICD MAPPINGS

import requests
import pandas as pd
from tqdm import tqdm
import json, os, re
import networkx as nx
from pathlib import Path

# instantiate
tqdm.pandas()

def get_icd_for_mondo(mondo_id, cache_file, cache, counter):
    """
    Get ICD mappings for a given Mondo ID.

    :param mondo_id: str, Mondo ID to query.
    :param cache_file: str, Path to cache file.
    :param cache: dict, Cache dictionary.
    :param counter: int, Counter for when to cache to file.
    :return:
    """
    if counter % 1000 == 0:
        with open(cache_file, "w") as json_file:
            json.dump(cache, json_file, indent=4)

    mondo_num = mondo_id.split(':')[1]
    if mondo_id in cache:
        return cache[mondo_id]

    url = f'https://api.monarchinitiative.org/v3/api/entity/MONDO%3A{mondo_num}?format=json'
    r = requests.get(url)
    json_data = r.json()
    if 'xref' not in json_data:
        cache[mondo_id] = None
        return

    # Get Mondo to ICD mappings
    map_list = json_data['xref']
    if not bool(map_list):
        cache[mondo_id] = None
        return

    icd_list = [x for x in map_list if 'ICD' in x]
    if not bool(icd_list):
        cache[mondo_id] = None
        return

    # get names and synonyms
    disease_dict = {
        'mondo_id': mondo_id,
        'icd_map': icd_list,
        'disorder_name': json_data['name'],
        'synonyms': json_data['synonym']
    }
    cache[mondo_id] = disease_dict

    return disease_dict


def get_icd_for_mondo_wrapper(mondo_id_list):
    """
    Wrapper function to call get_icd_for_mondo for each Mondo ID in a list.

    :param mondo_id_list: list, List of Mondo IDs.
    :return: pandas.DataFrame, DataFrame containing ICD mappings for each Mondo ID.
    """
    # File path to the JSON file
    cache_file = '~/.DxFit/data/mondo_icd_api_cache_tmp.json'
    cache_file = os.path.expanduser(cache_file)
    if Path(cache_file).exists():
        # Read the JSON file into a Python dictionary
        with open(cache_file, "r") as json_file:
            cache = json.load(json_file)
    else:
        cache = {}

    counter = 0
    results_list=[]
    for mondo_id in tqdm(mondo_id_list, desc="Calling Monarch API for each Mondo ID:"):
        counter += 1
        result = get_icd_for_mondo(mondo_id, cache_file, cache, counter)
        if result is not None:
            results_list.append(result)

    mondo_icd = pd.DataFrame(results_list)

    # write to file
    mondo_icd.to_pickle('~/.DxFit/data/mondo_api_cache.pkl')

    # process ICD codes
    mondo_icd_long = mondo_icd.explode('icd_map')
    mondo_icd_long[['icd_type', 'icd_code']] = mondo_icd_long['icd_map'].str.split(":", expand=True)
    mondo_icd_long.head()

    # if we made it this far, we can delete the tmp cache file
    if os.path.exists(cache_file) and os.path.isfile(cache_file):
        os.remove(cache_file)

    return mondo_icd_long


def split_ranges(input_string):
    """
    Split a given ICD string into ranges.
    Example: M10-M15 -> [M10, M11, M12, M13, M14, M15]

    :param input_string: str, ICD string to split.
    :return: list, List of ICD ranges.
    """
    if '-' not in input_string:
        return

    str1,str2 = input_string.split('-')
    if '.' in str1 and '.' in str2:
        prefix1 = str1.split('.')[0]
        prefix2 = str2.split('.')[0]
        start = str1.split('.')[1]
        end = str2.split('.')[1]
        if prefix1 == prefix2:
            # handle leading zeroes
            if start[0] == '0' and end[0] == '0':
                return [f"{prefix1}.0{i}*" for i in range(int(start), int(end) + 1)]
            elif start[0] =='0':
                mylist = [f'{prefix1}.0{i}*' for i in range(int(start), 9 + 1)]
                mylist.extend([f'{prefix1}.{i}*' for i in range(1, int(end) + 1)])
                return mylist
            else:
                return [f"{prefix1}.{i}*" for i in range(int(start), int(end) + 1)]

    # expand prefixes
    # prefixes are single letters
    if str1.isalpha() and str2.isalpha() and len(str1) == 1 and len(str2) == 1:
        return [f'{chr(i)}.*' for i in range(ord(str1), ord(str2) + 1)]
    elif '.' in str2 and '.' not in str1:
        prefix1 = str1
        prefix2 = str2.split('.')[0]
        end = str2.split('.')[1]
        if end == '99':
            if prefix1.isnumeric() and prefix2.isnumeric():
                # handle leading zeroes
                num_leading_zeroes = len(prefix1) - len(prefix1.lstrip('0'))
                if num_leading_zeroes > 0:
                    return [f"{i:0{num_leading_zeroes + 1}d}.*" for i in range(int(prefix1), int(prefix2) + 1)]
                else:
                    return [f'{i}.*' for i in range(int(prefix1), int(prefix2) + 1)]
    # prefixes are numeric
    elif str1.isnumeric() and str2.isnumeric():
        return [f'{i}.*' for i in range(int(str1), int(str2) + 1)]
    # prefixes are mix
    else:
        prefix1 = str1[0]
        prefix2 = str2[0]
        start = re.search(r"\d+", str1).group()
        end = re.search(r"\d+", str2).group()
        if prefix1 == prefix2:
             # handle leading zeroes
            if start[0] == '0' and end[0] == '0':
                return [f'{prefix1}0{i}.*' for i in range(int(start), int(end) + 1)]
            elif start[0] =='0':
                mylist = [f'{prefix1}0{i}.*' for i in range(int(start), 9 + 1)]
                mylist.extend([f'{prefix1}{i}.*' for i in range(1, int(end) + 1)])
                return mylist
            else:
                return [f'{prefix1}{i}.*' for i in range(int(start), int(end) + 1)]
        elif prefix1.isalpha() and prefix2.isalpha():
            mylist = [f'{prefix1}{i}.*' for i in range(int(start), 9 + 1)]
            mylist.extend([f'{chr(i + 1)}.*' for i in range(ord(prefix1), ord(prefix2))])
            return mylist
    return []


# Process ICD strings function
def process_icd_strings(input_string):
    """
    Process ICD strings to expand ranges and match patterns.

    :param input_string: str, ICD string to process.
    :return: list, List of expanded ICD strings.
    """
    if not isinstance(input_string, str):  # Ensure the input is a string
        return []  # Return an empty list for invalid input

    # Match ranges like M10-M15 and expand them
    if '-' in input_string:
        return split_ranges(input_string)

    # Case: string with a dot and number afterward (e.g., M63.3, 307.45)
    elif re.match(r"^[A-Za-z]*\d+\.\d+$", input_string):
        return [f'{input_string}*']  # Simply return the string wrapped in a list

    # Case: string without a dot and number afterward (e.g., M61, 307)
    elif re.match(r"^[A-Za-z]*\d+$", input_string):
        return [f"{input_string}.*"]  # Simply return the string wrapped in a list

    # Default: If no pattern matches, return an empty list
    return []


def create_mapping_file(mondo_icd_df, mondo, outfile):
    """
    Create a mapping file from ICD mappings and Mondo nodes.

    :param mondo_icd_df: pandas.DataFrame, DataFrame containing ICD mappings and Mondo nodes.
    :param mondo: nx.Graph, Mondo graph.
    :param outfile: str, Path to output file.
    :return: None
    """
    mondo_icd_df['expanded_icd'] = mondo_icd_df.icd_code.progress_apply(process_icd_strings)
    mondo_icd_df = mondo_icd_df.explode('expanded_icd')
    mondo_icd_df = mondo_icd_df.dropna(subset=['expanded_icd'])
    mondo_icd_df['expanded_icd'] = mondo_icd_df.expanded_icd.str.replace('.', '\.', regex=False)
    mondo_icd_df['mondo_disease_name'] = mondo_icd_df.mondo_id.progress_apply(lambda x: mondo.nodes[x]['name'] if x in mondo.nodes else None)
    mondo_icd_df.to_csv(outfile, sep='\t', index=False)


def run_all_icd_to_mondo_mappings(mondo, outfile):
    """
    Call Monarch API to get ICD mappings for all Mondo nodes and create a mapping file.

    :param mondo: nx.Graph, Mondo graph.
    :param outfile: str, Path to output file.
    :return: None
    """
    # limit to descendents of root term for human disease
    root_term = 'MONDO:0700096'
    descendants = nx.ancestors(mondo, root_term)
    descendants.add(root_term)
    # Create a subgraph with only the descendants of the root term
    mondo_human_disorders = mondo.subgraph(descendants).copy()

    mondo_icd_df = get_icd_for_mondo_wrapper(list(mondo_human_disorders.nodes.keys())[:300])
    create_mapping_file(mondo_icd_df, mondo, outfile)