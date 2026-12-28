import os.path
import shutil
import unittest

import tests.base_test
import tests.output_parser as output_parser
import tests.test_config
import tests.util


class Test(tests.base_test.BaseTest):
    """
    Check the p-values from the unpaired statistical model.

    Every event is listed twice: once as given and once with the two sample
    groups swapped. The likelihood ratio test is symmetric, so both rows need
    the same p-value. The expected values are from rMATS 4.4.0 on x86_64.
    """
    def setUp(self):
        super().setUp()

        self._test_base_dir = tests.test_config.TEST_BASE_DIR
        self._test_dir = os.path.join(self._test_base_dir, 'stat_p_values')
        self._generated_input_dir = os.path.join(self._test_dir,
                                                 'generated_input')
        self._out_dir = os.path.join(self._test_dir, 'out')
        self._tmp_dir = os.path.join(self._test_dir, 'tmp')

        tests.util.recreate_dirs([
            self._generated_input_dir, self._out_dir, self._tmp_dir,
            self._command_output_dir()
        ])

        self._inc_form_len = 198
        self._skip_form_len = 99
        # (IJC_SAMPLE_1, SJC_SAMPLE_1, IJC_SAMPLE_2, SJC_SAMPLE_2, PValue)
        self._events = [
            ('6,8,18', '7,2,3', '86,107,96', '26,43,46', 0.879227),
            ('49,36,31', '94,54,10', '96,70,42', '93,61,46', 0.810650),
            ('26,34', '0,6', '100,108,97,138', '3,7,15,20', 0.599698),
            ('40,35,50', '20,25,15', '20,25,30', '40,35,30', 0.000132),
        ]
        self._rows = list()
        for inc_1, skip_1, inc_2, skip_2, p_value in self._events:
            self._rows.append((inc_1, skip_1, inc_2, skip_2, p_value))
            self._rows.append((inc_2, skip_2, inc_1, skip_1, p_value))

        from_gtf_path = os.path.join(self._generated_input_dir,
                                     'fromGTF.SE.txt')
        jc_raw_input_path = os.path.join(self._generated_input_dir,
                                         'JC.raw.input.SE.txt')
        self._create_from_gtf(from_gtf_path)
        self._create_jc_input(jc_raw_input_path)
        shutil.copy(from_gtf_path, self._out_dir)
        shutil.copy(jc_raw_input_path, self._out_dir)

    def test(self):
        self._run_test()

    def _command_output_dir(self):
        return os.path.join(self._test_dir, 'command_output')

    def _rmats_arguments(self):
        return [
            '--od', self._out_dir, '--tmp', self._tmp_dir, '--task', 'stat'
        ]

    def _write_tsv_line(self, handle, columns):
        handle.write('{}\n'.format('\t'.join(columns)))

    def _create_from_gtf(self, gtf_path):
        headers = [
            'ID', 'GeneID', 'geneSymbol', 'chr', 'strand', 'exonStart_0base',
            'exonEnd', 'upstreamES', 'upstreamEE', 'downstreamES',
            'downstreamEE'
        ]
        with open(gtf_path, 'wt') as handle:
            self._write_tsv_line(handle, headers)
            for i in range(len(self._rows)):
                coords = [
                    str(coord + (i * 1000))
                    for coord in [300, 400, 100, 200, 500, 600]
                ]
                self._write_tsv_line(
                    handle,
                    [str(i), 'gene_id', 'gene_symbol', 'chr1', '+'] + coords)

    def _create_jc_input(self, jc_path):
        headers = [
            'ID', 'IJC_SAMPLE_1', 'SJC_SAMPLE_1', 'IJC_SAMPLE_2',
            'SJC_SAMPLE_2', 'IncFormLen', 'SkipFormLen'
        ]
        with open(jc_path, 'wt') as handle:
            self._write_tsv_line(handle, headers)
            for i, row in enumerate(self._rows):
                columns = [str(i)] + list(row[:4])
                columns.append(str(self._inc_form_len))
                columns.append(str(self._skip_form_len))
                self._write_tsv_line(handle, columns)

    def _check_results(self):
        self.assertEqual(self._rmats_return_code, 0)

        se_mats_jc_path = os.path.join(self._out_dir, 'SE.MATS.JC.txt')
        _, se_mats_jc_rows, error = output_parser.parse_mats_jc(
            se_mats_jc_path)
        self.assertFalse(error)
        self.assertEqual(len(se_mats_jc_rows), len(self._rows))
        for i, row in enumerate(se_mats_jc_rows):
            self.assertEqual(row['ID'], str(i))
            expected_p_value = self._rows[i][4]
            self.assertAlmostEqual(float(row['PValue']),
                                   expected_p_value,
                                   delta=1e-5)


if __name__ == '__main__':
    unittest.main(verbosity=2)
