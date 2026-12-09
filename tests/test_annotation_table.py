import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from annotation_table import protein_fields, write_table
from annotation_workbook import write_workbook


class AnnotationTableTests(unittest.TestCase):
    def test_export_pairs_effects_and_looks_up_repeat_by_contig_and_position(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            gff, vcf, tsv = (root / name for name in ('genes.gff', 'test.vcf', 'var.tsv'))
            gff.write_text('ref\t.\trepeat_region\t170\t177\t.\t-\t.\trpt_family=R1\n'
                           'other\t.\trepeat_region\t170\t180\t.\t+\t.\trpt_family=R2\n')
            a = 'C|synonymous_variant|LOW|ORF0|||||||p.Ala6='
            b = 'C|missense_variant|MODERATE|ORF1|||||||p.Gly7Val'
            vcf.write_text(f'ref\t177\t.\tG\tC\t10\tPASS\tANN={a},{b}\tGT:DP:AD:AF\t1:103:1,100:0.9903\n'
                           f'ref\t178\t.\tG\tC\t10\tPASS\tANN={a}\tAD:GT\t.,3:1\n')
            write_table(vcf, gff, 'barcode01', tsv)
            with tsv.open() as handle:
                rows = list(csv.reader(handle, delimiter='\t'))
            self.assertEqual(rows[0], ['Sample', 'POS', 'REF', 'ALT', 'Impact', 'Type',
                                      'Gene', 'Repeat region', 'Protein Location', 'REF AA',
                                      'ALT AA', 'GT', 'DP', 'AD', 'AF'])
            self.assertEqual(rows[1], ['barcode01', '177', 'G', 'C', 'LOW',
                                      'synonymous_variant', 'ORF0', 'R1', '6',
                                      'Ala', 'Ala', '1', '103', '1,100', '0.9903'])
            self.assertEqual(rows[2][4:11], ['MODERATE', 'missense_variant', 'ORF1',
                                           'R1', '7', 'Gly', 'Val'])
            self.assertEqual(rows[3][7], '')
            self.assertEqual(rows[3][11:], ['1', '.', '.,3', '.'])
            self.assertEqual(write_workbook(tsv, root / 'var.xlsx')['SNPs'], 3)

    def test_repeat_column_omitted_without_repeat_features(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            gff, vcf, tsv = (root / name for name in ('genes.gff', 'test.vcf', 'var.tsv'))
            gff.write_text('ref\t.\tgene\t1\t300\t.\t+\t.\tID=g1;Name=L\n')
            vcf.write_text('ref\t177\t.\tG\tC\t10\tPASS\t'
                           'ANN=C|missense_variant|MODERATE|L|||||||p.Gly7Val\tGT:DP\t1:40\n')
            for path in (gff, root / 'missing.gff'):
                with self.subTest(gff=path.name):
                    write_table(vcf, path, 's1', tsv)
                    with tsv.open() as handle:
                        rows = list(csv.reader(handle, delimiter='\t'))
                    self.assertNotIn('Repeat region', rows[0])
                    self.assertEqual(len(rows[0]), len(rows[1]))
                    self.assertEqual(rows[1][4:10], ['MODERATE', 'missense_variant', 'L', '7', 'Gly', 'Val'])
            self.assertEqual(write_workbook(tsv, root / 'var.xlsx')['SNPs'], 1)

    def test_repeat_labels_use_any_feature_name(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            gff, vcf, tsv = (root / name for name in ('genes.gff', 'test.vcf', 'var.tsv'))
            gff.write_text('##gff-version 3\n'
                           'ref\t.\tinverted_repeat\t1\t50\t.\t+\t.\tID=rep1;Name=TRL\n'
                           'ref\t.\ttandem_repeat\t40\t60\t.\t+\t.\tID=rep2;Note=CCA%20repeat\n'
                           'ref\t.\tlong_terminal_repeat\t45\t70\t.\t+\t.\tID=LTR5\n'
                           'ref\t.\trepeat_region\t48\t52\t.\t+\t.\t.\n'
                           'ref\t.\tgene\t1\t300\t.\t+\t.\tID=g1;Name=R9\n')
            vcf.write_text('ref\t50\t.\tA\tG\t10\tPASS\tANN=G|intergenic_region|MODIFIER|||||||||\tGT\t1\n'
                           'ref\t200\t.\tA\tG\t10\tPASS\tANN=G|intergenic_region|MODIFIER|||||||||\tGT\t1\n')
            write_table(vcf, gff, 's1', tsv)
            with tsv.open() as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual(rows[0]['Repeat region'],
                             'CCA repeat;LTR5;TRL;repeat_region:48-52')
            self.assertEqual(rows[1]['Repeat region'], '')

    def test_protein_notation(self):
        self.assertEqual(protein_fields('p.(Trp9Ter)'), ('9', 'Trp', 'Ter'))
        self.assertEqual(protein_fields('p.Gly9ValfsTer3'), ('', '', ''))
