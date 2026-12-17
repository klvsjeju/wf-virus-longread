"""Check report statistics against small, independently calculable inputs."""
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import report


class MetricsTests(unittest.TestCase):
    def test_strand_depth_and_denovo_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for suffix, depths in [('', [0,30,50]), ('.fwd', [0,10,20]), ('.rev', [0,20,30])]:
                (root / f's{suffix}.depth').write_text(''.join(
                    f'contig1\t{i+1}\t{depth}\n' for i, depth in enumerate(depths)))
            row = report.coverage_with_strands(root, 's')[0]
            self.assertEqual(row['plot'][2], {'position':3.0,'depth':50.0,'fwd':20.0,'rev':30.0})
            fasta=root/'s.fa'; fasta.write_text('>contig1\nACG\n')
            meta=root/'meta.json'; meta.write_text('{"selected":null}')
            sample=report.sample_summary('s','denovo',meta,fasta,coverage=root)
            self.assertEqual(sample['files']['Depth'],'s/coverage/s.depth')
            self.assertEqual(sample['files']['fwd depth'],'s/coverage/s.fwd.depth')

    def test_depth_zero_positions_contigs_and_bounded_plot(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'depth'
            path.write_text('ref\t1\t0\nref\t2\t30\nref\t3\t50\nother\t1\t100\n')
            rows = report.coverage_summary(path, 40, max_points=2)
            self.assertEqual(rows[0]['positions'], 3)
            self.assertAlmostEqual(rows[0]['mean_depth'], 80 / 3)
            self.assertAlmostEqual(rows[0]['covered_percent'], 200 / 3)
            self.assertAlmostEqual(rows[0]['at_50x_percent'], 100 / 3)
            self.assertEqual(rows[0]['below_mask'], 2)
            self.assertEqual(rows[0]['plot'], [{'position': 1.5, 'depth': 15.0}, {'position': 3.0, 'depth': 50.0}])
            self.assertEqual(rows[1]['reference'], 'other')
            self.assertEqual(rows[1]['mean_depth'], 100)

    def test_histogram_weighting_and_no_reads(self):
        stats = report.read_summary({'length': [[100, 101, 1], [200, 201, 3]]}, {})
        self.assertEqual(stats['read_count'], 4)
        self.assertEqual(stats['median_length'], 200)
        self.assertEqual(stats['total_bases'], 700)
        self.assertIsNone(report.read_summary({}, {})['median_length'])

    def test_input_and_retained_read_counts(self):
        with tempfile.TemporaryDirectory() as directory:
            stats = Path(directory)
            (stats / 'per-file-stats.tsv').write_text('n_seqs\tr_record_ok\tr_too_short\tmin_length\tmax_length\n1\t3\t2\t1201\t1201\n1\t1\t0\t1099\t1099\n0\t1\t1\t0\t99999\n')
            result = report.read_summary({'length': [[1000,1001,2]]}, {}, stats)
            self.assertEqual(result['input_read_count'], 5)
            self.assertEqual(result['read_count'], 2)
            self.assertEqual(result['excluded_short_reads'], 3)
            self.assertEqual(result['min_length'], 1099)
            self.assertEqual(result['max_length'], 1201)

    def test_total_input_bases_across_files_before_length_filter(self):
        with tempfile.TemporaryDirectory() as directory:
            stats = Path(directory)
            header = 'n_seqs\tn_bases\tr_record_ok\tr_too_short\n'
            retained = stats / 'per-file-stats.tsv'
            retained.write_text(header + '2\t2300\t2\t0\n1\t1400\t1\t0\n')
            self.assertEqual(report.read_summary({}, {}, stats)['input_total_bases'], 3700)
            retained.write_text(header + '2\t2300\t3\t1\n0\t0\t1\t1\n')
            self.assertIsNone(report.read_summary({}, {}, stats)['input_total_bases'])
            (stats / 'per-file-input-stats.tsv').write_text(header + '3\t2420\t3\t0\n1\t333\t1\t0\n')
            result = report.read_summary({}, {}, stats)
            self.assertEqual((result['input_total_bases'], result['input_read_count']), (2753, 4))

    def test_bcftools_stats_and_annotation_limits(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / 'variants.stats'
            path.write_text('# header\nSN\t0\tnumber of SNPs:\t3\nTSTV\t0\t2\t1\t2.0\nST\t0\tT>C\t2\nIDD\t0\t-2\t1\n')
            data = report.variant_summary(path)
            self.assertEqual(data['counts']['number of SNPs'], 3)
            self.assertEqual(data['ts_tv'], 2)
            self.assertEqual(data['substitutions'], {'T>C': 2})
            self.assertEqual(data['indels'], [{'length': -2, 'count': 1}])
            path.write_text('TSTV\t0\t0\t0\t0\n')
            self.assertIsNone(report.variant_summary(path)['ts_tv'])
            path = root / 'var.tsv'
            path.write_text('POS\tANN[*].IMPACT\tANN[*].EFFECT\n1\tHIGH;HIGH\tstop_gained\n2\tLOW\tsynonymous_variant\n')
            data = report.annotations_summary(path, limit=1)
            self.assertEqual(data['records'], 2)
            self.assertEqual(len(data['preview']), 1)
            complete = report.annotations_summary(path)
            self.assertEqual(len(complete['preview']), 2)
            self.assertIsNone(complete['preview_limit'])
            self.assertEqual(data['impacts'], {'HIGH': 1, 'LOW': 1})

    def test_complete_annotation_table_exceeds_previous_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'var.tsv'
            path.write_text('POS\tREF\tALT\n' + ''.join(f'{i}\tA\tC\n' for i in range(1, 602)))
            data = report.annotations_summary(path)
            self.assertEqual(len(data['preview']), 601)
            self.assertEqual(data['preview'][-1]['POS'], '601')

    @unittest.skipUnless(importlib.util.find_spec('ezcharts'), 'Requires the wf-common container')
    def test_base_yield_line_uses_report_red_after_rendering(self):
        import labs_report
        import pandas as pd
        from bokeh.models import Line
        from dominate import document
        from unittest.mock import patch
        rendered=[]
        original=labs_report.EZChart
        def capture(plot,*args,**kwargs):
            result=original(plot,*args,**kwargs)
            rendered.append(plot)
            return result
        lengths=pd.DataFrame({'start':[100,200],'end':[101,201],'count':[2,1]})
        qualities=pd.DataFrame({'start':[10,20],'end':[10.1,20.1],'count':[2,1]})
        with document(),patch.object(labs_report,'EZChart',side_effect=capture):
            labs_report.HistogramSummary._draw_summary_plots(None,lengths,qualities,300)
        glyphs=list(rendered[2]._fig.select({'type':Line}))
        self.assertTrue(glyphs)
        self.assertTrue(all(glyph.line_color==labs_report.CHART_PRIMARY for glyph in glyphs))

    @unittest.skipUnless(importlib.util.find_spec('ezcharts'), 'Requires the wf-common container')
    def test_variant_plots_axes_and_single_indel_range(self):
        from unittest.mock import patch

        from dominate import document
        import labs_report

        sample = {'variants': {'substitutions': {'C>T': 1, 'G>A': 3},
                              'indels': [{'length': -2, 'count': 1}]}}
        with document(), patch.object(labs_report, 'EZChart') as render:
            labs_report.variant_plots(sample)
        heatmap, histogram = [call.args[0] for call in render.call_args_list]
        self.assertEqual((heatmap.xAxis.name, heatmap.yAxis.name),
                         ('Alternative', 'Reference'))
        self.assertFalse(heatmap.visualMap[0].show)
        self.assertEqual(heatmap.series[0].itemStyle.borderWidth, 0.5)
        self.assertEqual(histogram._fig.yaxis.axis_label, 'Count')
        span = histogram._fig.x_range
        self.assertEqual((span.start, span.end), (-4.5, 0.5))

    @unittest.skipUnless(importlib.util.find_spec('ezcharts'), 'Requires the wf-common container')
    def test_labs_reference_render_and_all_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'varcalling').mkdir(); (root / 'alignment').mkdir(); (root / 'annot').mkdir()
            (root / 'varcalling/s_consensus.fa').write_text('>s\nACNN\n')
            (root / 'varcalling/variants.stats').write_text('SN\t0\tnumber of records:\t2\nTSTV\t0\t1\t1\t1\nST\t0\tA>G\t1\nST\t0\tC>A\t1\nIDD\t0\t-1\t1\nIDD\t0\t2\t1\n')
            (root / 'alignment/s.depth').write_text('ref\t1\t0\nref\t2\t50\n')
            (root / 'annot/var.tsv').write_text('POS\tANN[*].IMPACT\tANN[*].EFFECT\n2\tHIGH\tstop_gained\n')
            meta = root / 'meta.json'; meta.write_text('{"selected":"model<a>"}')
            stats = root / 'stats'; stats.mkdir()
            (stats / 'length.hist').write_text('100\t101\t2\n200\t201\t1\n')
            (stats / 'quality.hist').write_text('10\t10.1\t2\n40\t40.1\t1\n')
            sample = report.sample_summary('s', 'reference', meta, root, stats)
            report.aggregate([sample], {'run_annotation': True, 'workflow_version': '0.3.3', 'reference_based_assembly': True, 'software_versions': {'Clair3':'1.2.0', 'mini_align':'Unversioned alignment wrapper'}, 'containers': {'mapping':'private-image-marker'}}, root)
            text = (root / 'wf-virus-longread-report.html').read_text()
            for marker in ['Sample summary', 'Variant calling', 'Genome coverage', 'Variant annotations', 'Software versions', 'Workflow parameters', 'ezcharts']:
                self.assertTrue(marker in text, marker)
            headings = ['Variant counts', 'Transitions and transversions',
                        'Base substitution types and indel lengths']
            positions = [text.index(f'<b>{heading}</b>') for heading in headings]
            self.assertEqual(positions, sorted(positions))
            import re
            for section, columns in [
                (text[positions[0]:positions[1]], ['sample', 'records', 'SNPs', 'indels',
                 'MNPs', 'multiallelic SNP sites', 'multiallelic sites', 'no-ALTs', 'others']),
                (text[positions[1]:positions[2]], ['sample', 'ts', 'tv', 'ts/tv']),
            ]:
                headers = re.findall(r'<th(?: [^>]*)?>\s*([^<]+?)\s*</th>', section)
                self.assertEqual(headers, columns)
            self.assertIn('1.2.0', text)
            self.assertNotIn('private-image-marker', text)
            for removed in ('Basecalling and Clair3 models', 'Result files',
                            'Nextflow execution report', 'Unversioned alignment wrapper'):
                self.assertNotIn(removed, text)
            self.assertNotIn('Showing at most', text)
            self.assertNotIn('Annotated VCF records:', text)
            self.assertTrue('Custom wf-virus-longread workflow maintained by klvsjeju.' in text)
            self.assertIn('Circular bird logo', text)
            self.assertIn('https://github.com/klvsjeju/wf-virus-longread', text)
            self.assertIn('klvsjeju/wf-virus-longread', text)
            self.assertNotIn('epi2me-labs/wf-virus-longread', text)
            self.assertIn('data:image/png;base64,', text)
            self.assertIn('background-image: url("data:image/png;base64,', text)
            self.assertIn('Research only', text)
            self.assertFalse('workflow provided by Oxford Nanopore Technologies.' in text)
            self.assertTrue('Read summary' in text)
            self.assertFalse('Assembly summary statistics' in text)
            report.aggregate([sample], {'run_annotation': False, 'reference_based_assembly':True}, root)
            self.assertFalse('Variant annotations' in (root/'wf-virus-longread-report.html').read_text())
            report.aggregate([], {'missing_samples': [{'barcode':'barcode03', 'alias':'Missing_Patient'}]}, root)
            self.assertIn('Missing_Patient', (root / 'wf-virus-longread-report.html').read_text())
            self.assertEqual(json.loads((root / 'results.json').read_text())['samples'], [])
