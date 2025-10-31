import configparser
import logging
import os, sys
import obonet
import requests

from . import __project__, __version__

# create logger
logger = logging.getLogger(__project__)
logger.setLevel(logging.INFO)

# create console handler
ch = logging.StreamHandler()
ch.setLevel(logging.INFO)

# create formatter and add it to the handler
formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')
ch.setFormatter(formatter)

# add the handler to the logger
logger.addHandler(ch)

# log project and version
logger.info(f'{__project__} {__version__}')

# create config directory if it doesn't exist
config_directory = os.path.join(os.path.expanduser('~'), f'.{__project__}')
data_dir = os.path.join(config_directory, 'data')
if not os.path.exists(config_directory):
    os.makedirs(data_dir)

# create config file if it doesn't exist
config_file = os.path.join(config_directory, f'config.ini')
if not os.path.isfile(config_file):
    # logger.error(f'Writing configuration file to: {config_file}.')
    ROOT_DIR = os.path.dirname(os.path.abspath(__file__))
    os.popen(f'cp {ROOT_DIR}/sample_config/config.ini {config_file}')
    os.popen(f'cp {ROOT_DIR}/tests/data/custom_stopwords.txt {data_dir}')
    os.popen(f'cp {ROOT_DIR}/tests/data/discard_terms.txt {data_dir}')
    os.popen(f'cp {ROOT_DIR}/tests/data/common_terms.txt {data_dir}')
    os.popen(f'cp {ROOT_DIR}/tests/data/2025-02-20_mondo_icd_mappings_from_api_expanded.txt {data_dir}')
    sys.exit(f'Re-run and make sure to update defaults in {config_file}')

# if mondo.obo does not exist in data directory, then load it
mondo_file = os.path.join(data_dir, 'mondo.obo')
if not os.path.isfile(mondo_file):
    # Step 1: URL of the OBO file
    url = 'http://purl.obolibrary.org/obo/mondo.obo'

    # Step 2: Fetch file content
    response = requests.get(url)

    # Step 3: Check if the response is successful
    if response.status_code == 200:
        # Step 4: Save content to mondo.obo
        with open(f'{data_dir}/mondo.obo', 'w', encoding='utf-8') as file:
            file.write(response.text)
        logger.info("The file 'mondo.obo' has been successfully written to the data directory.")
        mondo = obonet.read_obo(mondo_file)
    else:
        logger.info(f"Failed to fetch the file. HTTP Status Code: {response.status_code}")
else:
    mondo = obonet.read_obo(mondo_file)
    logger.info("The file 'mondo.obo' has been successfully read from the data directory.")

# create config
cfg = configparser.ConfigParser()
cfg.read(config_file)

# logger.info(f'Using configuration file: {config_file}')

