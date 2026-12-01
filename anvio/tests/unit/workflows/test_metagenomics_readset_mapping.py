"""Unit tests for MetagenomicsWorkflow readset-to-group mapping."""

import os
import tempfile
import unittest

from anvio.artifacts.samples_txt import SamplesTxt
from anvio.workflows.metagenomics import MetagenomicsWorkflow


class MetagenomicsReadsetMappingTestCase(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.temp_dir.cleanup()

    def _touch(self, name):
        path = os.path.join(self.temp_dir.name, name)
        open(path, "w").close()
        return path

    def _make_workflow(self, samples_dict, references_mode=False, all_against_all=False):
        wf = MetagenomicsWorkflow.__new__(MetagenomicsWorkflow)
        wf.references_mode = references_mode
        wf.config = {"all_against_all": all_against_all}
        wf.get_param_value_from_config = (
            lambda key: wf.config.get(key if isinstance(key, str) else key[0], False)
        )
        wf.samples_txt = SamplesTxt.from_dict(samples_dict)
        wf.sample_names = wf.samples_txt.samples()
        wf.readsets = wf.samples_txt.get_readsets()
        if not references_mode:
            wf.expand_groups_by_read_type()
        return wf

    def test_references_mode_preserves_sr_and_lr_group_suffixes(self):
        wf = self._make_workflow(
            {
                "S1": {"group": "sample1_LR", "r1": [self._touch("s1_r1.fq")], "r2": [self._touch("s1_r2.fq")]},
                "S2": {"group": "sample1_LR", "r1": [self._touch("s2_r1.fq")], "r2": [self._touch("s2_r2.fq")]},
                "S3": {"group": "sample2_SR", "r1": [self._touch("s3_r1.fq")], "r2": [self._touch("s3_r2.fq")]},
                "S4": {"group": "sample1", "r1": [self._touch("s4_r1.fq")], "r2": [self._touch("s4_r2.fq")]},
            },
            references_mode=True,
        )

        self.assertEqual(wf.get_readsets_for_mapping_to_group("sample1_LR"), ["S1", "S2"])
        self.assertEqual(wf.get_readsets_for_mapping_to_group("sample2_SR"), ["S3"])
        self.assertEqual(wf.get_readsets_for_mapping_to_group("sample1"), ["S4"])

    def test_assembly_mode_maps_expanded_and_unsuffixed_groups(self):
        wf = self._make_workflow(
            {
                "L1": {"group": "cohort_LR", "lr": [self._touch("l1.fq")]},
                "L2": {"group": "cohort_LR", "lr": [self._touch("l2.fq")]},
                "R1": {"group": "cohort_SR", "r1": [self._touch("r1_1.fq")], "r2": [self._touch("r1_2.fq")]},
                "M1": {
                    "group": "mixed",
                    "r1": [self._touch("m1_1.fq")],
                    "r2": [self._touch("m1_2.fq")],
                    "lr": [self._touch("m1.fq")],
                },
                "H1": {
                    "group": "hybrid_LR",
                    "r1": [self._touch("h1_1.fq")],
                    "r2": [self._touch("h1_2.fq")],
                    "lr": [self._touch("h1.fq")],
                },
            },
            references_mode=False,
        )

        self.assertEqual(wf.get_readsets_for_mapping_to_group("cohort_LR"), ["L1", "L2"])
        self.assertEqual(wf.get_readsets_for_mapping_to_group("cohort_SR"), ["R1"])
        self.assertEqual(wf.get_readsets_for_mapping_to_group("mixed_SR"), ["M1_SR", "M1_LR"])
        self.assertEqual(wf.get_readsets_for_mapping_to_group("mixed_LR"), ["M1_SR", "M1_LR"])
        self.assertEqual(wf.get_readsets_for_mapping_to_group("hybrid_LR_SR"), ["H1_SR", "H1_LR"])
        self.assertEqual(wf.get_readsets_for_mapping_to_group("hybrid_LR_LR"), ["H1_SR", "H1_LR"])

    def test_all_against_all_returns_all_readsets(self):
        wf = self._make_workflow(
            {
                "S1": {"group": "sample1_LR", "r1": [self._touch("s1_r1.fq")], "r2": [self._touch("s1_r2.fq")]},
                "S2": {"group": "sample2_SR", "r1": [self._touch("s2_r1.fq")], "r2": [self._touch("s2_r2.fq")]},
            },
            references_mode=True,
            all_against_all=True,
        )

        self.assertEqual(wf.get_readsets_for_mapping_to_group("sample1_LR"), ["S1", "S2"])


if __name__ == "__main__":
    unittest.main()
