#!/usr/bin/env python3
"""Collect compact report data; render with the upstream EPI2ME Labs components."""
import argparse
import base64
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path


def fasta_stats(path):
    lengths = []
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            lengths.append(0)
        elif line.strip():
            if not lengths:
                raise ValueError(f'Invalid FASTA: {path}')
            lengths[-1] += len(line.strip())
    return {'sequences': len(lengths), 'total_bases': sum(lengths), 'longest': max(lengths, default=0)}


def read_histograms(stats):
    """Keep fastcat's pre-binned statistics instead of rereading input FASTQ."""
    histograms = {}
    if stats is not None:
        for kind in ('length', 'quality'):
            path = stats / (kind + '.hist')
            if path.exists():
                histograms[kind] = [[float(a), float(b), int(c)] for a, b, c in
                                    csv.reader(path.open(), delimiter='\t') if int(c) > 0]
    return histograms


def read_summary(histograms, metadata, stats=None):
    lengths = histograms.get('length', [])
    count = sum(row[2] for row in lengths)
    median = None
    if count:
        cumulative = 0
        for start, end, n in lengths:
            cumulative += n
            if cumulative >= count / 2:
                median = int(start)
                break
    result = {'read_count': count or metadata.get('records_scanned'),
            'input_total_bases': None,
            'min_length': None,
            'max_length': None,
            'median_length': median,
            'total_bases': int(sum(a * c for a, b, c in lengths)) if count else None,
            'histograms': histograms}
    if stats is not None and (stats / 'per-file-stats.tsv').exists():
        with (stats / 'per-file-stats.tsv').open() as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        result['input_read_count'] = sum(int(row.get('r_record_ok', row['n_seqs'])) for row in rows)
        result['excluded_short_reads'] = sum(int(row.get('r_too_short', 0)) for row in rows)
        input_rows = rows
        input_stats = stats / 'per-file-input-stats.tsv'
        if input_stats.exists():
            with input_stats.open() as handle:
                input_rows = list(csv.DictReader(handle, delimiter='\t'))
            result['input_read_count'] = sum(int(row['n_seqs']) for row in input_rows)
        elif result['excluded_short_reads']:
            input_rows = []  # Older runs have retained bases only.
        if input_rows and all((row.get('n_bases') or '').isdigit() for row in input_rows):
            result['input_total_bases'] = sum(int(row['n_bases']) for row in input_rows)
        for key, combine in [('min_length', min), ('max_length', max)]:
            values = [int(row[key]) for row in rows
                      if int(row['n_seqs']) > 0 and (row.get(key) or '').isdigit()]
            result[key] = combine(values, default=None)
    else:
        result['input_read_count'] = result['read_count']
        result['excluded_short_reads'] = 0
    return result


def coverage_summary(path, mask_depth, max_points=500):
    """Stream depth twice; keep every position in statistics and bounded plot bins."""
    if not path.exists():
        return []
    totals = {}
    with path.open() as handle:
        for line in handle:
            chrom, pos, depth = line.split()[:3]
            pos, depth = int(pos), int(depth)
            row = totals.setdefault(chrom, {'reference': chrom, 'length': 0, 'positions': 0,
                                          'depth_sum': 0, 'covered': 0, 'at_30x': 0,
                                          'at_50x': 0, 'below_mask': 0})
            row['length'] = max(row['length'], pos)
            row['positions'] += 1
            row['depth_sum'] += depth
            row['covered'] += depth > 0
            row['at_30x'] += depth >= 30
            row['at_50x'] += depth >= 50
            row['below_mask'] += depth < mask_depth
    bins = {chrom: defaultdict(lambda: [0, 0]) for chrom in totals}
    with path.open() as handle:
        for line in handle:
            chrom, pos, depth = line.split()[:3]
            width = max(1, (totals[chrom]['length'] + max_points - 1) // max_points)
            item = bins[chrom][(int(pos) - 1) // width]
            item[0] += int(depth)
            item[1] += 1
    for chrom, row in totals.items():
        n = row['positions']
        row['mean_depth'] = row.pop('depth_sum') / n
        for key in ('covered', 'at_30x', 'at_50x', 'below_mask'):
            row[key + '_percent'] = 100 * row[key] / n
        width = max(1, (row['length'] + max_points - 1) // max_points)
        row['plot'] = [{'position': (i * width + 1 + min((i + 1) * width, row['length'])) / 2,
                        'depth': total / count} for i, (total, count) in sorted(bins[chrom].items())]
    return list(totals.values())


def coverage_with_strands(directory, sample, mask_depth=0):
    rows = coverage_summary(directory / f'{sample}.depth', mask_depth)
    for strand in ('fwd', 'rev'):
        other = {row['reference']: row for row in
                 coverage_summary(directory / f'{sample}.{strand}.depth', mask_depth)}
        for row in rows:
            points = {p['position']: p['depth'] for p in other.get(row['reference'], {}).get('plot', [])}
            for point in row['plot']:
                if point['position'] in points:
                    point[strand] = points[point['position']]
    return rows


def variant_summary(path):
    if not path.exists():
        return None
    result = {'counts': {}, 'substitutions': {}, 'indels': [], 'ts': 0, 'tv': 0, 'ts_tv': None}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if fields[0] == 'SN':
                result['counts'][fields[2].rstrip(':')] = int(fields[3])
            elif fields[0] == 'TSTV':
                result.update(ts=int(fields[2]), tv=int(fields[3]),
                              ts_tv=float(fields[4]) if int(fields[3]) else None)
            elif fields[0] == 'ST':
                result['substitutions'][fields[2]] = int(fields[3])
            elif fields[0] == 'IDD':
                result['indels'].append({'length': int(fields[2]), 'count': int(fields[3])})
    return result


def annotations_summary(path, limit=None):
    if not path.exists():
        return None
    preview, impacts, effects, count = [], Counter(), Counter(), 0
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            count += 1
            if limit is None or len(preview) < limit:
                preview.append(row)
            for key, legacy, target in [('Impact', 'ANN[*].IMPACT', impacts),
                                        ('Type', 'ANN[*].EFFECT', effects)]:
                # Count each unique value once per annotated VCF record.
                target.update(set(row.get(key, row.get(legacy, '')).split(';')) - {'', '.'})
    return {'records': count, 'preview': preview, 'preview_limit': limit,
            'impacts': dict(impacts), 'effects': dict(effects)}


def aligned_read_summary(path):
    """Read lengths of the reads in a filtered BAM, from `samtools stats` SN and RL lines."""
    if path is None or not path.exists():
        return None
    numbers, lengths = {}, []
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if fields[0] == 'SN' and len(fields) >= 3:
                key = fields[1].rstrip(':')
                if key in ('raw total sequences', 'total length', 'maximum length'):
                    numbers[key] = int(fields[2])
            elif fields[0] == 'RL' and len(fields) >= 3 and int(fields[2]) > 0:
                lengths.append((int(fields[1]), int(fields[2])))
    count = numbers.get('raw total sequences', 0)
    total_bases = numbers.get('total length')
    median = None
    if lengths:
        total = sum(n for _, n in lengths)
        lower_rank = (total + 1) // 2
        upper_rank = total // 2 + 1
        cumulative = 0
        for length, n in sorted(lengths):
            if cumulative < lower_rank <= cumulative + n:
                lower_length = length
            cumulative += n
            if cumulative >= upper_rank:
                median = (lower_length + length) / 2
                break
    return {'read_count': count,
            'min_length': min(length for length, _ in lengths) if lengths else None,
            'max_length': numbers.get('maximum length') if count else None,
            'median_length': median,
            'mean_length': round(total_bases / count, 1) if count and total_bases is not None else None,
            'total_bases': total_bases or 0}


def sample_summary(sample, mode, metadata, analysis, stats=None, flye=None, mask_depth=0, coverage=None):
    prefix = sample
    links = {'QC report': f'{sample}/qc/NanoPlot/{sample}_NanoPlot-report.html',
             'Basecalling metadata': f'{sample}/metadata/basecaller.json'}
    extra = {}
    if mode == 'reference':
        options_path = analysis / 'analysis_options.json'
        if options_path.exists():
            extra['analysis_options'] = json.loads(options_path.read_text())
            mask_depth = extra['analysis_options']['mask']['min_depth']
            links['Analysis options'] = f'{prefix}/analysis_options.json'
        fasta = analysis / 'varcalling' / f'{sample}_consensus.fa'
        links.update({'Consensus FASTA': f'{prefix}/varcalling/{sample}_consensus.fa',
                      'Variants': f'{prefix}/varcalling/{sample}_norm.cons.vcf.gz',
                      'QUAL/DP-filtered normalized variants': f'{prefix}/varcalling/{sample}_norm.vcf.gz',
                      'Alignment BAM': f'{prefix}/alignment/{sample}_sorted.bam',
                      'Alignment statistics (all reads)': f'{prefix}/alignment/{sample}_flagstat_all.txt',
                      'Alignment statistics (filtered)': f'{prefix}/alignment/{sample}_flagstat.txt',
                      'Depth': f'{prefix}/alignment/{sample}.depth',
                      'Clair3 model selection': f'{prefix}/model_selection.json'})
        extra['coverage'] = coverage_with_strands(analysis / 'alignment', sample, mask_depth)
        extra['variants'] = variant_summary(analysis / 'varcalling/variants.stats')
        extra['variant_statistics_source'] = f'{sample}_norm.vcf.gz'
        extra['annotations'] = annotations_summary(analysis / 'annot/var.tsv')
        extra['aligned_reads'] = aligned_read_summary(analysis / 'alignment' / f'{sample}_aligned_read_stats.txt')
        if extra['aligned_reads'] is not None:
            links['Aligned read statistics'] = f'{prefix}/alignment/{sample}_aligned_read_stats.txt'
        provenance = analysis / 'annot/annotation_provenance.json'
        if provenance.exists():
            extra['annotation_database'] = json.loads(provenance.read_text())
            links['Annotation database provenance'] = f'{sample}/annot/annotation_provenance.json'
        if extra['annotations'] is not None:
            links['Annotations'] = f'{prefix}/annot/var.tsv'
            if (analysis / 'annot/var.xlsx').exists():
                links['Annotation workbook'] = f'{prefix}/annot/var.xlsx'
            links['Annotated VCF'] = f'{prefix}/annot/{sample}_annot.vcf'
        if (analysis / 'varcalling/variants.stats').exists():
            links['Variant statistics'] = f'{prefix}/varcalling/variants.stats'
        if (analysis / 'varcalling/low_coverage.bed').exists():
            links['Mask BED'] = f'{prefix}/varcalling/low_coverage.bed'
    else:
        fasta = analysis
        extra['coverage'] = coverage_with_strands(coverage, sample) if coverage and coverage.is_dir() else []
        if coverage and coverage.is_dir():
            links['Depth'] = f'{sample}/coverage/{sample}.depth'
            extra['aligned_reads'] = aligned_read_summary(coverage / f'{sample}_aligned_read_stats.txt')
            if extra['aligned_reads'] is not None:
                links['Aligned read statistics'] = f'{sample}/coverage/{sample}_aligned_read_stats.txt'
        links['Contigs FASTA'] = f'{prefix}/{sample}.contigs.fasta'
        links['Flye statistics'] = f'{prefix}/flye/assembly_info.txt'
        info = flye / 'assembly_info.txt' if flye and flye.is_dir() else None
        extra['contigs'] = list(csv.DictReader(info.open(), delimiter='\t')) if info and info.exists() else []
    if extra.get('coverage'):
        directory = 'alignment' if mode == 'reference' else 'coverage'
        for strand in ('fwd', 'rev'):
            if any(strand in p for row in extra['coverage'] for p in row['plot']):
                links[f'{strand} depth'] = f'{sample}/{directory}/{sample}.{strand}.depth'
    model_info = analysis / 'model_selection.json' if mode == 'reference' else None
    selection = json.loads(model_info.read_text()) if model_info and model_info.exists() else None
    basecaller = json.loads(metadata.read_text())
    return dict(extra, clair3_model=selection, sample=sample, mode=mode, basecaller=basecaller,
                assembly=fasta_stats(fasta), reads=read_summary(read_histograms(stats), basecaller, stats), files=links)


DEPTH_COLUMNS = ['sample', 'barcode', 'mode', 'sequence', 'length_bp', 'positions_assessed', 'mean_depth',
                 'covered_percent', 'at_30x_percent', 'at_50x_percent']


def write_depth_summary(samples, path):
    """One row per sample and sequence: the same depth statistics as the report's Genome coverage table."""
    with path.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(DEPTH_COLUMNS)
        for row in samples:
            barcode = row.get('metadata', {}).get('barcode') or ''
            for item in row.get('coverage') or []:
                writer.writerow([row['sample'], barcode, row['mode'], item['reference'], item['length'],
                                 item['positions'], f"{item['mean_depth']:.2f}", f"{item['covered_percent']:.3f}",
                                 f"{item['at_30x_percent']:.3f}", f"{item['at_50x_percent']:.3f}"])


def aggregate(summaries, settings, output):
    from labs_report import render
    samples = sorted(summaries, key=lambda x: x['sample'])
    for row in samples:
        row['metadata'] = settings.get('sample_metadata', {}).get(row['sample'], {})
    results = {'missing_samples': settings.get('missing_samples', []), 'workflow': 'wf-virus-longread',
               'settings': settings, 'samples': samples}
    (output / 'results.json').write_text(json.dumps(results, indent=2) + '\n')
    write_depth_summary(samples, output / 'depth_summary.tsv')
    render(samples, settings, output)


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest='command', required=True)
    s = sub.add_parser('sample')
    s.add_argument('sample'); s.add_argument('mode'); s.add_argument('metadata', type=Path); s.add_argument('analysis', type=Path)
    s.add_argument('--stats', type=Path); s.add_argument('--flye', type=Path)
    s.add_argument('--coverage', type=Path)
    s.add_argument('--mask-depth', type=int, default=0)
    a = sub.add_parser('aggregate')
    a.add_argument('--versions-dir', type=Path); a.add_argument('settings'); a.add_argument('summaries', nargs='*', type=Path)
    # argparse subparsers plus a trailing nargs='*' positional reject options
    # between settings and summaries on Python 3.10. Parse the leaf parser
    # directly to support both old cached commands and the canonical ordering.
    if len(sys.argv) > 1 and sys.argv[1] == 'aggregate':
        args = a.parse_intermixed_args(sys.argv[2:])
        args.command = 'aggregate'
    else:
        args = p.parse_args()
    if args.command == 'sample':
        row = sample_summary(args.sample, args.mode, args.metadata, args.analysis, args.stats, args.flye, args.mask_depth, args.coverage)
        Path('summary.json').write_text(json.dumps(row, indent=2))
    else:
        settings = json.loads(base64.b64decode(args.settings))
        versions = {}
        if args.versions_dir:
            for path in sorted(args.versions_dir.glob('*.versions.tsv')):
                with path.open() as handle:
                    for row in csv.DictReader(handle, delimiter='\t'):
                        versions.setdefault(row['Tool'], set()).add(row['Version'])
        settings['software_versions'] = {key: ' / '.join(sorted(values)) for key, values in versions.items()}
        aggregate([json.loads(p.read_text()) for p in args.summaries], settings, Path('.'))

if __name__ == '__main__':
    main()
