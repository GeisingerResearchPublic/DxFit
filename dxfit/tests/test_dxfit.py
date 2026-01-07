import os, sys, unittest
from unittest.mock import patch
import pandas as pd

from dxfit.utils import generate_ngrams, combine_disorder_icd, get_dx_match, get_gene_name_match, get_mondo_match_to_icd


class TestDxFit(unittest.TestCase):
    ROOT_DIR = os.path.dirname(os.path.abspath(__file__))
    TEST_DATA_DIR = os.path.join(ROOT_DIR, 'data')

    # read in test data
    test_icd_file = os.path.join(TEST_DATA_DIR, 'individual_icd.tsv')
    test_disorder_file = os.path.join(TEST_DATA_DIR, 'individual_genetic_disorder.tsv')
    test_common_terms_file = os.path.join(TEST_DATA_DIR, 'common_terms.txt')
    test_notes_file = os.path.join(TEST_DATA_DIR, 'individual_notes.tsv')

    # read in terms to ignore due to common linguistic matches
    with open(os.path.expanduser(test_common_terms_file), 'r') as file:
        common_terms = [line.strip() for line in file]

    def test_combine_data(self):
        result = combine_disorder_icd(TestDxFit.test_disorder_file, TestDxFit.test_icd_file)
        self.assertTrue(result.shape[1] == 6)
        self.assertTrue(all([c in result.columns for c in ['individual_id', 'disease_curie', 'disease_title', 'gene_symbol', 'DX_CD', 'DX_NM']]))
        self.assertTrue(result.individual_id.nunique() == 100)


    @patch('dxfit.utils.logger.warning')  # Replace 'my_module' with the name of your module
    def test_duplicate_logging(self, mock_warning):
        # Create a mock disorder file with duplicates
        disorder_data = {
            "individual_id": [1, 2, 3, 2],  # Duplicate `2`
            "disease_curie": ["{}"] * 4,
            'disease_title': ["{}"] * 4,
            'gene': ['gene1', 'gene2', 'gene3', 'gene4'],
        }
        disorders = pd.DataFrame(disorder_data)

        icd_data = {
            "individual_id": [1, 2, 3, 4],
            "DX_NM": ["{}"] * 4,
            "DX_CD": ["{}"] * 4,
        }
        icds = pd.DataFrame(icd_data)


        # Define a side effect for mocking `pandas.read_table`
        def mock_read_table(file_path, *args, **kwargs):
            if file_path == "dummy_disorder_file":
                return disorders
            elif file_path == "dummy_icd_file":
                return icds
            else:
                raise ValueError("Unexpected file path!")

        # Mock `pandas.read_table` to return the appropriate DataFrame
        with patch('pandas.read_table', side_effect=mock_read_table):
            # Call the target function
            combine_disorder_icd("dummy_disorder_file", "dummy_icd_file")

            # Assert that logger.warning was called with the correct message
            mock_warning.assert_called_once_with(
                "Duplicate disorder records found based on 'individual_id' column"
            )


    def test_generate_ngrams(self):
        s = "abcdefghij"
        result = generate_ngrams(s, 2)
        self.assertEqual(result, ['ab', 'bc', 'cd', 'de', 'ef', 'fg', 'gh', 'hi', 'ij'])


    def test_remove_common_linguistic_matches(self):
        test_data = [
            {
                'dx_gene_match': None,
                'dx_match': 'No Dx Match',
                'disease_title': {'chronic fever', 'neurofibromatosis'},
                'jaccard_score': 1,
                'similarity_score': 0,
                'common_terms': TestDxFit.common_terms,
                'test_name': 'No Dx Fit due to common linguistic match for jaccard',
                'expected_match': 'No DxFit',
            },
            {
                'dx_gene_match': None,
                'dx_match': 'No Dx Match',
                'disease_title': {'chronic fever', 'neurofibromatosis'},
                'jaccard_score': 1,
                'similarity_score': 0,
                'common_terms': ['abcdefg'],
                'test_name': 'Jaccard match since no removal of common terms',
                'expected_match': 'Jaccard Similarity',
            },
            {
                'dx_gene_match': None,
                'dx_match': 'Exact Dx Match',
                'disease_title': {'chronic fever', 'neurofibromatosis'},
                'jaccard_score': 1,
                'similarity_score': 0,
                'common_terms': ['abcdefg'],
                'test_name': 'Exact Dx Match since it is prioritized over Jaccard',
                'expected_match': 'Exact Dx Match',
            },
        ]

        for subtest in test_data:
            with self.subTest(msg=subtest['test_name']):
                row = pd.Series(subtest)
                common_terms = subtest['common_terms']
                expected_match = subtest['expected_match']
                result = get_dx_match(row, common_terms=common_terms)
                self.assertEqual(result, expected_match)


    def test_note_text_gene_match(self):
        positive_indices = [28, 92, 98, 95, 84]
        data = combine_disorder_icd(TestDxFit.test_disorder_file, TestDxFit.test_icd_file, TestDxFit.test_notes_file)
        data['note_gene_match'], data['note_gene_match_name'] = zip(
            *data.progress_apply(get_gene_name_match,
            dx_nm_col='note_text', axis=1)
        )

        # Assert True for positive indices
        for idx in positive_indices:
            self.assertTrue(data['note_gene_match'].loc[idx], f"Expected True for index {idx}")

        # Assert False for all other indices
        all_indices = set(data.index)
        negative_indices = all_indices - set(positive_indices)
        for idx in negative_indices:
            self.assertFalse(data['note_gene_match'].loc[idx], f"Expected False for index {idx}")


    def test_similarity_score_threshold(self):
        test_data = {
            'dx_gene_match': None,
            'dx_match': 'No Dx Match',
            'disease_title': {'chronic fever', 'neurofibromatosis'},
            'jaccard_score': 0.8,
            'similarity_score': 0.9,
        }

        test_list = [
            {
                'similarity_score': 0.7,
                'expected_match': 'Jaccard Similarity',
                'test_name': 'Jaccard score is greater than threshold'
            },
            {
                'similarity_score': 0.8,
                'expected_match': 'Jaccard Similarity',
                'test_name': 'Jaccard score is equal to threshold'
            },
            {
                'similarity_score': 0.9,
                'expected_match': 'Similar Word Embedding',
                'test_name': 'Jaccard score does not meet threshold, but word embedding score does'
            },
            {
                'similarity_score': 0.91,
                'expected_match': 'No DxFit',
                'test_name': 'No DxFit since threshold is higher than either Jaccard or word embedding score'
            }
        ]

        for subtest in test_list:
            with self.subTest(msg=subtest['test_name']):
                row = pd.Series(test_data)
                expected_match = subtest['expected_match']
                result = get_dx_match(
                    row,
                    min_semantic_sim_score=subtest['similarity_score'],
                    min_jaccard_sim_score=subtest['similarity_score'],
                    common_terms=[],
                )
                self.assertEqual(result, expected_match)


    def test_no_mondo_matching(self):
        df = combine_disorder_icd(TestDxFit.test_disorder_file, TestDxFit.test_icd_file)
        df = get_mondo_match_to_icd(df, mondo_grouped=pd.DataFrame(columns=["mondo_id", "expanded_icd"]))
        self.assertTrue(df.monarch_mondo_count.sum() == 0)


    def test_nan_dx_nm(self):
        # Create a mock disorder file with duplicates
        disorder_data = {
            "individual_id": [1, 2, 3, 4, 5],  # Duplicate `2`
            "disease_curie": ["{}"] * 5,
            'disease_title': ["{}"] * 5,
            'gene': ['gene1', 'gene2', 'gene3', 'gene4', 'gene5'],
        }
        disorders = pd.DataFrame(disorder_data)

        icd_data = {
            "individual_id": [1, 2, 3, 4, 5],
            "DX_NM": ["{'diabetes', 'heart disease'}", "{'banana'}", "nan", "{'nan', 'banana'}", None],
            "DX_CD": ["{}"] * 5,
            "expected_results": [{'diabetes', 'heart disease'}, {'banana'}, {}, {'nan', 'banana'}, {}]
        }
        icds = pd.DataFrame(icd_data)

        # Define a side effect for mocking `pandas.read_table`
        def mock_read_table(file_path, *args, **kwargs):
            if file_path == "dummy_disorder_file":
                return disorders
            elif file_path == "dummy_icd_file":
                return icds
            else:
                raise ValueError("Unexpected file path!")


        # Mock `pandas.read_table` to return the appropriate DataFrame
        with patch('pandas.read_table', side_effect=mock_read_table):
            # Call the target function
            result = combine_disorder_icd("dummy_disorder_file", "dummy_icd_file")

            self.assertTrue((result.DX_NM == result.expected_results).all())


if __name__ == '__main__':
    unittest.main()
