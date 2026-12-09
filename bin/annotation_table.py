"""Export matched snpEff annotations and sample fields to the report TSV."""
import argparse
import csv
from pathlib import Path
import re
from urllib.parse import unquote

REPEAT_COLUMN = 'Repeat region'
COLUMNS = ('Sample', 'POS', 'REF', 'ALT', 'Impact', 'Type', 'Gene', REPEAT_COLUMN,
           'Protein Location', 'REF AA', 'ALT AA', 'GT', 'DP', 'AD', 'AF')
# Sequence Ontology repeat feature types recognised in the GFF3.
REPEAT_TYPES = {'repeat_region', 'tandem_repeat', 'inverted_repeat', 'direct_repeat',
                'terminal_inverted_repeat', 'long_terminal_repeat'}
# Attributes tried in order to label a repeat; coordinates are the fallback.
LABEL_KEYS = ('name', 'rpt_family', 'note', 'id')
AA = r'(?:[A-Z][a-z]{2}|\*)'
PROTEIN = re.compile(rf'({AA})([1-9]\d*)({AA}|=)')


def protein_fields(value):
    if not value.startswith('p.'):
        return '', '', ''
    change = value[2:]
    if change.startswith('(') and change.endswith(')'):
        change = change[1:-1]
    match = PROTEIN.fullmatch(change)
    if not match:
        return '', '', ''
    ref, position, alt = match.groups()
    return position, ref, ref if alt == '=' else alt


def repeat_label(feature_type, start, end, attributes):
    """Return the most descriptive label available for a repeat feature."""
    values = {}
    for key, _, value in (item.partition('=') for item in attributes.split(';')):
        value = unquote(value).strip()
        if value:
            values.setdefault(key.strip().lower(), value)
    for key in LABEL_KEYS:
        if key in values:
            return values[key]
    return f'{feature_type}:{start}-{end}'


def repeat_regions(path):
    """Map each sequence ID to its repeat features; empty when the GFF3 has none."""
    regions = {}
    if not path.is_file():
        return regions
    with path.open() as source:
        for line in source:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#'):
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9 or fields[2] not in REPEAT_TYPES:
                continue
            start, end = int(fields[3]), int(fields[4])
            regions.setdefault(fields[0], set()).add(
                (start, end, repeat_label(fields[2], start, end, fields[8])))
    return regions


def variant_span(pos, ref, alt):
    # Strip shared padding so a deletion is matched by its deleted bases.
    while ref and alt and ref[0] == alt[0]:
        pos += 1
        ref, alt = ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    # An insertion occurs between two bases. Use its left anchor coordinate.
    if not ref:
        return max(1, pos - 1), max(1, pos - 1)
    return pos, pos + len(ref) - 1


def write_table(vcf, gff, sample, output):
    repeats = repeat_regions(gff)
    # The repeat column is included only when the GFF3 defines repeat features.
    columns = COLUMNS if repeats else tuple(c for c in COLUMNS if c != REPEAT_COLUMN)
    with vcf.open() as source, output.open('w', newline='') as dest:
        writer = csv.writer(dest, delimiter='\t', lineterminator='\n')
        writer.writerow(columns)
        for line in source:
            if line.startswith('#'):
                continue
            chrom, pos, _, ref, alt, _, _, info, fmt, values = line.rstrip('\r\n').split('\t')
            data = dict(zip(fmt.split(':'), values.split(':')))
            start, end = variant_span(int(pos), ref, alt)
            region = ';'.join(sorted({name for lo, hi, name in repeats.get(chrom, ())
                                      if lo <= end and hi >= start}))
            annotations = next((entry[4:] for entry in info.split(';')
                                if entry.startswith('ANN=')), '')
            for annotation in annotations.split(','):
                fields = [unquote(field) for field in annotation.split('|')]
                fields.extend([''] * max(0, 11 - len(fields)))
                location, ref_aa, alt_aa = protein_fields(fields[10])
                row = [sample, pos, ref, alt, fields[2], fields[1],
                       fields[3], region, location, ref_aa, alt_aa,
                       data.get('GT', '.'), data.get('DP', '.'),
                       data.get('AD', '.'), data.get('AF', '.')]
                if not repeats:
                    del row[COLUMNS.index(REPEAT_COLUMN)]
                writer.writerow(row)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('vcf', type=Path)
    parser.add_argument('gff', type=Path)
    parser.add_argument('sample')
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    write_table(args.vcf, args.gff, args.sample, args.output)
