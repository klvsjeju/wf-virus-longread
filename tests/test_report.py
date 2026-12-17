import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
HAS_EZCHARTS = importlib.util.find_spec('ezcharts') is not None

spec = importlib.util.spec_from_file_location('report', Path(__file__).resolve().parents[1] / 'bin/report.py')
report = importlib.util.module_from_spec(spec)
spec.loader.exec_module(report)

class ReportTests(unittest.TestCase):
    @unittest.skipUnless(HAS_EZCHARTS, 'HTML rendering is tested in the wf-common container')
    def test_denovo_and_html_escaping(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            fasta=p/'contigs.fa'; fasta.write_text('>a\nACGT\n>b\nAA\n')
            meta=p/'basecaller.json'; meta.write_text('{"selected": "model<a>"}')
            row=report.sample_summary('sample1','denovo',meta,fasta)
            self.assertEqual(row['assembly'], {'sequences':2,'total_bases':6,'longest':4})
            self.assertNotIn('Consensus FASTA',row['files'])
            report.aggregate([row],{'flye_opts':'--meta <test>', 'effective_min_read_length':1000},p)
            text=(p/'wf-virus-longread-report.html').read_text()
            self.assertTrue('model&lt;a&gt;' in text)
            self.assertTrue('--meta &lt;test&gt;' in text)
            self.assertTrue('Assembly summary statistics' in text)
            self.assertTrue('Genome coverage' in text)
            self.assertFalse('Read summary' in text)  # No histogram input in this fixture.
            self.assertFalse('Variant calling' in text)
            self.assertFalse('Variant annotations' in text)
            self.assertEqual(json.loads((p/'results.json').read_text())['samples'][0]['sample'],'sample1')
            row['reads']['histograms']={'length':[[1000,1001,1]], 'quality':[[40,40.1,1]]}
            report.aggregate([row],{'effective_min_read_length':1000},p)
            text=(p/'wf-virus-longread-report.html').read_text()
            self.assertTrue('Minimum read length for de novo assembly: 1000 bp.' in text)
            self.assertTrue('use only reads of at least this length.' in text)

    def test_reference_optional_mask(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d); (p/'varcalling').mkdir()
            (p/'varcalling/s_consensus.fa').write_text('>s\nACNN\n')
            meta=p/'metadata.json'; meta.write_text('{"selected":null}')
            self.assertNotIn('Mask BED',report.sample_summary('s','reference',meta,p)['files'])
            (p/'varcalling/low_coverage.bed').write_text('ref\t2\t4\n')
            row=report.sample_summary('s','reference',meta,p)
            self.assertEqual(row['files']['Variants'], 's/varcalling/s_norm.cons.vcf.gz')
            self.assertEqual(row['files']['Consensus FASTA'], 's/varcalling/s_consensus.fa')
            self.assertEqual(row['files']['QC report'], 's/qc/NanoPlot/s_NanoPlot-report.html')
            self.assertEqual(row['files']['Basecalling metadata'], 's/metadata/basecaller.json')
            self.assertEqual(row['files']['Alignment statistics (all reads)'], 's/alignment/s_flagstat_all.txt')
            self.assertEqual(row['files']['Alignment statistics (filtered)'], 's/alignment/s_flagstat.txt')
            self.assertEqual(row['variant_statistics_source'], 's_norm.vcf.gz')
            (p/'analysis_options.json').write_text(json.dumps({'mask':{'min_depth':12},'variant':{},'consensus':{}}))
            resolved=report.sample_summary('s','reference',meta,p)
            self.assertEqual(resolved['analysis_options']['mask']['min_depth'],12)
            self.assertEqual(resolved['files']['Analysis options'],'s/analysis_options.json')
            self.assertIn('Mask BED',row['files'])
            self.assertNotIn('Contigs FASTA',row['files'])


class FlagstatWiringTests(unittest.TestCase):
    def test_flagstat_before_and_after_alignment_filter(self):
        script = (Path(__file__).resolve().parents[1] / 'main.nf').read_text()
        align = script[script.index('process ALIGN_READS'):script.index('process BAM_COVERAGE')]
        # mini_align drops unmapped/secondary/supplementary records unless -A is given.
        self.assertIn("mini_align -i '${reads}' -r '${ref}' -p raw -t ${task.cpus} -m -A", align)
        unfiltered = align.index("samtools flagstat raw.bam > 'alignment/${sample}_flagstat_all.txt'")
        self.assertLess(unfiltered, align.index('samtools view -b -F 0x904'))
        self.assertIn("samtools flagstat 'alignment/${sample}_sorted.bam' > 'alignment/${sample}_flagstat.txt'", align)


SAMTOOLS_STATS = (
    '# This file was produced by samtools stats\n'
    'SN\traw total sequences:\t4\t# excluding supplementary and secondary reads\n'
    'SN\tis sorted:\t1\n'
    'SN\ttotal length:\t9000\t# ignores clipping\n'
    'SN\taverage length:\t2250\n'
    'SN\tmaximum length:\t4000\n'
    'SN\terror rate:\t1.234567e-02\t# mismatches / bases mapped (cigar)\n'
    'RL\t1000\t1\n'
    'RL\t2000\t2\n'
    'RL\t3000\t0\n'
    'RL\t4000\t1\n')


class AlignedReadSummaryTests(unittest.TestCase):
    def test_median_and_mean_from_read_lengths(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / 'stats.txt'
            for short_count, median, mean in [(1, 15.5, 15.5), (2, 10, 13.7)]:
                with self.subTest(short_count=short_count):
                    path.write_text(f'SN\traw total sequences:\t{short_count + 1}\n'
                                    f'SN\ttotal length:\t{10 * short_count + 21}\n'
                                    f'SN\taverage length:\t{round(mean)}\n'
                                    f'RL\t10\t{short_count}\nRL\t21\t1\n')
                    row = report.aligned_read_summary(path)
                    self.assertEqual(row['median_length'], median)
                    self.assertEqual(row['mean_length'], mean)

    def test_samtools_stats_lengths(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / 'stats.txt'
            path.write_text(SAMTOOLS_STATS)
            self.assertEqual(report.aligned_read_summary(path),
                             {'read_count': 4, 'min_length': 1000, 'max_length': 4000, 'median_length': 2000,
                              'mean_length': 2250.0, 'total_bases': 9000})
            self.assertIsNone(report.aligned_read_summary(Path(d) / 'missing.txt'))

    def test_empty_alignment(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / 'stats.txt'
            path.write_text('SN\traw total sequences:\t0\nSN\tmaximum length:\t0\n')
            row = report.aligned_read_summary(path)
            self.assertEqual(row['read_count'], 0)
            self.assertIsNone(row['max_length'])
            self.assertIsNone(row['median_length'])
            self.assertIsNone(row['mean_length'])

    def test_sample_summary_reads_both_modes(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            meta = p / 'meta.json'
            meta.write_text('{"selected":null}')
            (p / 'varcalling').mkdir()
            (p / 'varcalling/s_consensus.fa').write_text('>s\nACGT\n')
            (p / 'alignment').mkdir()
            (p / 'alignment/s_aligned_read_stats.txt').write_text(SAMTOOLS_STATS)
            row = report.sample_summary('s', 'reference', meta, p)
            self.assertEqual(row['aligned_reads']['max_length'], 4000)
            self.assertEqual(row['files']['Aligned read statistics'], 's/alignment/s_aligned_read_stats.txt')
            coverage = p / 'coverage'
            coverage.mkdir()
            (coverage / 's.depth').write_text('c\t1\t5\n')
            (coverage / 's_aligned_read_stats.txt').write_text(SAMTOOLS_STATS)
            row = report.sample_summary('s', 'denovo', meta, p / 'varcalling/s_consensus.fa', coverage=coverage)
            self.assertEqual(row['aligned_reads']['read_count'], 4)
            self.assertEqual(row['files']['Aligned read statistics'], 's/coverage/s_aligned_read_stats.txt')

    def test_stats_come_from_filtered_bams(self):
        script = (Path(__file__).resolve().parents[1] / 'main.nf').read_text()
        align = script[script.index('process ALIGN_READS'):script.index('process BAM_COVERAGE')]
        self.assertLess(align.index('samtools view -b -F 0x904'),
                        align.index("samtools stats 'alignment/${sample}_sorted.bam' > 'alignment/${sample}_aligned_read_stats.txt'"))
        denovo = script[script.index('process DE_NOVO_COVERAGE'):script.index('process SAMPLE_SUMMARY')]
        self.assertLess(denovo.index('samtools view -b -F 0x904'),
                        denovo.index("samtools stats reporting.bam > 'coverage/${sample}_aligned_read_stats.txt'"))


class DepthSummaryTests(unittest.TestCase):
    def test_one_row_per_sample_and_sequence(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            for suffix, depths in [('', [0, 30, 60]), ('.fwd', [0, 10, 20]), ('.rev', [0, 20, 40])]:
                (p / f's1{suffix}.depth').write_text(''.join(
                    f'ref\t{i + 1}\t{depth}\n' for i, depth in enumerate(depths)))
            (p / 's2.depth').write_text('contig_1\t1\t10\ncontig_1\t2\t20\ncontig_2\t1\t50\n')
            samples = [
                {'sample': 's2', 'mode': 'denovo', 'metadata': {}, 'coverage': report.coverage_with_strands(p, 's2')},
                {'sample': 's1', 'mode': 'reference', 'metadata': {'barcode': 'barcode01'},
                 'coverage': report.coverage_with_strands(p, 's1')},
                {'sample': 's3', 'mode': 'denovo', 'metadata': {}, 'coverage': []}]
            out = p / 'depth_summary.tsv'
            report.write_depth_summary(samples, out)
            lines = out.read_text().splitlines()
            self.assertEqual(lines[0].split('\t'), report.DEPTH_COLUMNS)
            self.assertEqual(lines[1:], [
                's2\t\tdenovo\tcontig_1\t2\t2\t15.00\t100.000\t0.000\t0.000',
                's2\t\tdenovo\tcontig_2\t1\t1\t50.00\t100.000\t100.000\t100.000',
                's1\tbarcode01\treference\tref\t3\t3\t30.00\t66.667\t66.667\t33.333'])

    def test_report_step_publishes_table(self):
        script = (Path(__file__).resolve().parents[1] / 'main.nf').read_text()
        process = script[script.index('process WORKFLOW_REPORT'):script.index('workflow {')]
        self.assertIn("path 'depth_summary.tsv'", process)
        self.assertIn("publishDir params.out_dir", process)
        self.assertIn("'depth_summary.tsv'", script[script.index('Sample name ${sample} conflicts') - 200:])
