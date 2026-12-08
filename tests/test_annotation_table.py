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
                                      'ORF', 'R region', 'Protein Location', 'REF AA',
                                      'ALT AA', 'GT', 'DP', 'AD', 'AF'])
            self.assertEqual(rows[1], ['barcode01', '177', 'G', 'C', 'LOW',
                                      'synonymous_variant', 'ORF0', 'R1', '6',
                                      'Ala', 'Ala', '1', '103', '1,100', '0.9903'])
            self.assertEqual(rows[2][4:11], ['MODERATE', 'missense_variant', 'ORF1',
                                           'R1', '7', 'Gly', 'Val'])
            self.assertEqual(rows[3][7], '')
            self.assertEqual(rows[3][11:], ['1', '.', '.,3', '.'])
            self.assertEqual(write_workbook(tsv, root / 'var.xlsx')['SNPs'], 3)

    def test_protein_notation(self):
        self.assertEqual(protein_fields('p.(Trp9Ter)'), ('9', 'Trp', 'Ter'))
        self.assertEqual(protein_fields('p.Gly9ValfsTer3'), ('', '', ''))
