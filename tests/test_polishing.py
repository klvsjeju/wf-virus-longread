"""Check that de novo Medaka polishing is configured and wired as documented."""
import importlib.util
import json
from pathlib import Path
import re
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bin'))


class PolishingConfigurationTests(unittest.TestCase):
    def test_schema_option_is_de_novo_and_on_by_default(self):
        fields = json.loads((ROOT / 'nextflow_schema.json').read_text())['definitions']['advanced']['properties']
        option = fields['polish_assembly']
        self.assertEqual(option['type'], 'boolean')
        self.assertIs(option['default'], True)
        self.assertTrue(option['title'].startswith('[de novo]'))

    def test_config_default_and_medaka_container(self):
        config = (ROOT / 'nextflow.config').read_text()
        self.assertRegex(config, re.compile(r'^\s*polish_assembly\s*=\s*true\s*$', re.M))
        self.assertIn("medaka = 'ontresearch/medaka:sha", config)
        self.assertIn('withLabel: medaka { container = params.container ?: params.images.medaka }', config)

    def test_medaka_uses_standard_consensus_model_for_viruses(self):
        script = (ROOT / 'main.nf').read_text()
        process = script[script.index('process MEDAKA_POLISH'):script.index('process DE_NOVO_COVERAGE')]
        self.assertIn("label 'medaka'", process)
        self.assertIn("--model '${basecaller}:consensus'", process)
        self.assertNotIn('bacterial_methylation', script)
        # The polished file must not collide with the Flye draft when both are published.
        draft = script[script.index('process DE_NOVO_CONTIGS'):script.index('process MEDAKA_POLISH')]
        self.assertIn("params.polish_assembly && name.endsWith('.contigs.fasta') ? null : name", draft)

    def test_unknown_basecaller_stops_with_guidance(self):
        script = (ROOT / 'main.nf').read_text()
        self.assertIn('Advanced options > Manual basecalling model (--override_basecaller_cfg)', script)
        self.assertIn('Advanced options > [de novo] Polish assembly with Medaka (--polish_assembly false)', script)


@unittest.skipUnless(importlib.util.find_spec('ezcharts'), 'Requires the wf-common container')
class PolishingReportTests(unittest.TestCase):
    def render(self, settings):
        import report
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            contigs = root / 's.contigs.fasta'
            contigs.write_text('>contig_1\nACGT\n')
            meta = root / 'meta.json'
            meta.write_text('{"selected":"dna_r10.4.1_e8.2_400bps_sup@v5.0.0"}')
            sample = report.sample_summary('s', 'denovo', meta, contigs)
            report.aggregate([sample], dict({'workflow_version': '0.3.3',
                                             'reference_based_assembly': False,
                                             'software_versions': {'Medaka': '2.0.1'}}, **settings), root)
            return (root / 'wf-virus-longread-report.html').read_text()

    def test_report_describes_polishing_state(self):
        polished = self.render({'polish_assembly': True})
        self.assertIn('polished with Medaka', polished)
        self.assertIn('2.0.1', polished)
        unpolished = self.render({'polish_assembly': False})
        self.assertIn('Medaka polishing was switched off', unpolished)
        self.assertIn('Not used in this run', unpolished)


if __name__ == '__main__':
    unittest.main()
