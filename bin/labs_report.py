"""EPI2ME Labs report layout, following wf-bacterial-genomes v2.0.2.

Uses the same upstream LabsReport, Tabs, DataTable, SeqSummary and EZChart
components and theme. Bacterial typing/AMR sections are replaced by viral
consensus, Clair3 and optional snpEff results.
"""
import csv
import importlib.metadata
import json
import html as escaping
import math
import tempfile
from pathlib import Path
from urllib.parse import quote

from dominate import tags as html
import ezcharts as ezc
from ezcharts.components import fastcat
from ezcharts.components.ezchart import EZChart
from ezcharts.components.reports import labs
from ezcharts.layout.snippets import Grid, Tabs
from ezcharts.layout.snippets.table import DataTable
import pandas as pd
from report_branding import apply_branding
from bokeh.models import Line, Range1d, Title


# Shared red theme for integrated report charts.
CHART_PRIMARY = '#B00020'
COVERAGE_PALETTE = {'total': CHART_PRIMARY, 'fwd': '#D86A7D', 'rev': '#680015'}
SUBSTITUTION_PALETTE = ['#FFF5F6', '#F4CCD3', '#E79AAA', '#D5647B', CHART_PRIMARY, '#720015']


class HistogramSummary(fastcat.SeqSummary):
    """Retain upstream QC plots, fixing histogram yield N50 for small samples."""

    def _draw_summary_plots(self, ldata, qdata, height):
        with Grid(columns=3):
            EZChart(fastcat.read_quality_plot(qdata, min_qual=min(4, math.floor(qdata['start'].min())),
                                              max_qual=max(30, math.ceil(qdata['end'].max())), color=CHART_PRIMARY),
                    'epi2melabs', height=height)
            EZChart(fastcat.read_length_plot(ldata, color=CHART_PRIMARY), 'epi2melabs', height=height)
            # Upstream base_yield_plot indexes past the final histogram bin when
            # the longest bin contributes >= half of the yield. Calculate the
            # weighted N50 directly rather than expanding histogram counts.
            data = ldata.sort_values('start').copy()
            yields = data['start'] * data['count']
            above = yields.iloc[::-1].cumsum().iloc[::-1]
            n50 = data.loc[above >= above.iloc[0] / 2, 'start'].iloc[-1]
            frame = pd.DataFrame({'Length': data['start'] / 1000, 'Yield': above / 1e9})
            plot = ezc.lineplot(data=frame, x='Length', y='Yield', marker=False, palette=[CHART_PRIMARY])
            # This ezcharts version ignores palette without hue; set all line
            # glyph states explicitly so the rendered chart cannot stay blue.
            for glyph in plot._fig.select({'type': Line}):
                glyph.line_color = CHART_PRIMARY
            plot._fig.xaxis.axis_label = 'Read length / kb'
            plot._fig.yaxis.axis_label = 'Yield above length / Gbases'
            plot._fig.add_layout(Title(text='Base yield above read length', text_font_size='1.5em'), 'above')
            plot._fig.add_layout(Title(text=f'Total yield: {int(above.iloc[0]):,} bp. N50: {int(n50):,} bp.',
                                      text_font_size='0.8em'), 'above')
            EZChart(plot, 'epi2melabs', height=height)


def table(rows):
    if rows:
        frame = pd.DataFrame(rows).fillna('-')
        # DataTable inserts raw HTML cells. Escape external values explicitly.
        frame = frame.applymap(lambda value: escaping.escape(value) if isinstance(value, str) else value)
        frame.columns = [escaping.escape(str(column)) for column in frame.columns]
        DataTable.from_pandas(frame, use_index=False)
    else:
        html.p('No data available.')


def per_sample(samples, draw):
    if not samples:
        html.p('No samples have analysis results.')
        return
    tabs = Tabs()
    with tabs.add_dropdown_menu():
        for sample in samples:
            with tabs.add_dropdown_tab(sample['sample']):
                draw(sample)


def variant_plots(sample):
    stats = sample.get('variants')
    if not stats:
        html.p('No variant statistics are available for this sample.')
        return
    bases = list('ACGT')
    counts = pd.DataFrame(0.0, index=bases, columns=bases).rename_axis(
        index='Reference', columns='Alternative')
    for change, count in stats['substitutions'].items():
        ref, alt = change.split('>')
        if ref in counts.index and alt in counts.columns:
            counts.loc[ref, alt] += count
    with Grid(columns=2):
        total = counts.to_numpy().sum()
        if total:
            plot = ezc.heatmap((counts * 100 / total).round(1).T, vmin=0, cmap=SUBSTITUTION_PALETTE)
            plot.title = dict(text='Substitution types (%)')
            plot.xAxis.axisLabel.rotate = 0
            for axis in (plot.xAxis, plot.yAxis):
                axis.nameLocation = 'center'
                axis.nameGap = 30
            plot.series[0].itemStyle.borderColor = 'black'
            plot.series[0].itemStyle.borderWidth = 0.5
            plot.series[0].label.formatter = '{@[2]} %'
            plot.visualMap[0].show = False
            EZChart(plot, 'epi2melabs')
        else:
            html.p('No substitutions were found for this sample.')
        if stats['indels']:
            frame = pd.DataFrame(stats['indels'])
            plot = ezc.histplot(data=frame['length'], x='length', discrete=True, weights=frame['count'], title='Insertion and deletion lengths', color=CHART_PRIMARY)
            plot._fig.xaxis.axis_label = 'Indel length / bases (deletions negative)'
            plot._fig.yaxis.axis_label = 'Count'
            left = frame['length'].min() - 0.5
            right = frame['length'].max() + 0.5
            if right - left < 5:
                midpoint = (left + right) / 2
                plot._fig.x_range = Range1d(midpoint - 2.5, midpoint + 2.5)
            EZChart(plot, 'epi2melabs')
        else:
            html.p('No indels were found for this sample.')


def coverage_plots(sample):
    rows = sample.get('coverage', [])
    if not rows:
        html.p('No coverage data are available for this sample. Check the input data and assembly quality.')
        return
    table([{'Reference': row['reference'], 'Reference span (bp)': row['length'],
            'Positions assessed': row['positions'], 'Mean depth': round(row['mean_depth'], 2),
            'Covered (%)': round(row['covered_percent'], 3),
            'Coverage at 30x (%)': round(row['at_30x_percent'], 3),
            'Coverage at 50x (%)': round(row['at_50x_percent'], 3)} for row in rows])
    for row in sorted(rows, key=lambda item: item['length'], reverse=True)[:20]:
        if row['plot']:
            data = [{'position': p['position'], 'depth': p[key], 'strand': label}
                    for p in row['plot'] for key, label in [('depth','total'),('fwd','fwd'),('rev','rev')] if key in p]
            plot = ezc.lineplot(data=pd.DataFrame(data), x='position', y='depth', hue='strand',
                                title=row['reference'], marker=False, palette=COVERAGE_PALETTE)
            plot._fig.xaxis.axis_label = 'Position along reference / bp'
            plot._fig.yaxis.axis_label = 'Mean sequencing depth'
            EZChart(plot, 'epi2melabs')


def assembly_table(sample):
    contigs = sample.get('contigs', [])
    names = {'#seq_name': 'Contig', 'length': 'Length (bp)', 'cov.': 'Coverage',
             'circ.': 'Circular', 'repeat': 'Repeat', 'mult.': 'Multiplicity'}
    if contigs:
        table([{label: row.get(key, '-') for key, label in names.items()} for row in contigs])
    else:
        html.p('No contig-level assembly data are available for this sample. Check the input data and assembly quality.')


def consensus_table(sample):
    assembly = sample['assembly']
    table([{'Consensus sequences': assembly['sequences'], 'Total length (bp)': assembly['total_bases'],
            'Longest sequence (bp)': assembly['longest']}])
    html.p('The consensus is built by applying the consensus variant set (<sample>_norm.cons.vcf.gz) to the reference. '
           'This set contains PASS variants that meet the consensus depth (DP), quality (QUAL) and allele frequency (AF) thresholds '
           'and have at least as many reads supporting the alternative allele as the reference allele (REF <= ALT allele depth). '
           'Additional consensus options can restrict it further. If masking is on, low-coverage positions are replaced with N. '
           'The Variant calling section describes a separate, less strict variant list.')
    if 'Mask BED' in sample['files']:
        html.a('Download the low-coverage mask (BED)', href=quote(sample['files']['Mask BED'], safe='/'))


def annotation_table(sample):
    data = sample.get('annotations')
    if data is None:
        html.p('No annotation results are available for this sample.')
        return
    table(data['preview'])


def render(samples, settings, output):
    """Use the reference workflow's report shell, navigation and chart styling."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        params_path = root / 'params.json'
        params_path.write_text(json.dumps({escaping.escape(str(key)): escaping.escape(str(value))
                                          for key, value in settings.items()
                                          if key not in {'containers', 'software_versions'}}, indent=2))
        versions_path = root / 'versions.csv'
        versions = [('wf-virus-longread', settings.get('workflow_version', 'unknown'))]
        detected = settings.get('software_versions', {})
        for tool in ('Nextflow', 'fastcat', 'bgzip', 'minimap2', 'samtools',
                     'bcftools', 'NanoPlot', 'Flye', 'Medaka', 'Clair3', 'bamCoverage', 'snpEff', 'Python', 'Java'):
            used = (tool not in {'Flye','Medaka','Clair3','bamCoverage','snpEff','Java'} or
                    (tool == 'Flye' and not settings.get('reference_based_assembly')) or
                    (tool == 'Medaka' and not settings.get('reference_based_assembly') and settings.get('polish_assembly')) or
                    (tool in {'Clair3','bamCoverage'} and settings.get('reference_based_assembly')) or
                    (tool in {'snpEff','Java'} and settings.get('run_annotation') and settings.get('reference_based_assembly')))
            version = settings.get('nextflow_version','Not recorded') if tool == 'Nextflow' else detected.get(tool, 'Not detected' if used else 'Not used in this run')
            versions.append((tool, version))
        for package in ('ezcharts', 'pandas', 'bokeh'):

            versions.append((package, importlib.metadata.version(package)))
        with versions_path.open('w') as handle:
            csv.writer(handle).writerows(versions)
        report = labs.LabsReport('Virus Long-read Summary Report', 'wf-virus-longread',
                                 str(params_path), str(versions_path),
                                 settings.get('workflow_version', 'unknown'))
        # Keep the Labs theme while identifying this as a custom workflow.
        subtitle = report.banner.children[0].children[1]
        subtitle.children.clear()
        subtitle.add('Custom wf-virus-longread workflow maintained by klvsjeju. '
                     'Report components by Oxford Nanopore Technologies.')
        with report.add_section('Sample summary', 'Samples'):
            html.p('Total base (bp) and Reads count all input bases and reads before length filtering. Read length statistics use only the reads that were kept. '
                   'In de novo runs, Consensus sequences is the number of assembled contigs.')
            table([{'Barcode': row.get('metadata', {}).get('barcode') or '-', 'Alias': row['sample'],
                    'Mode': row['mode'], 'Total base (bp)': row['reads'].get('input_total_bases'),
                    'Reads': row['reads'].get('input_read_count', row['reads']['read_count']),
                    'Min read length (bp)': row['reads'].get('min_length'),
                    'Max read length (bp)': row['reads'].get('max_length'),
                    'Median read length (bp)': row['reads']['median_length'],
                    'Consensus sequences': row['assembly']['sequences'],
                    'Assembly/Consensus length (bp)': row['assembly']['total_bases']}
                   for row in samples])
            missing = settings.get('missing_samples', [])
            if missing:
                html.h3('Missing input samples')
                table([{'Barcode': row['barcode'], 'Alias': row['alias'], 'Status': 'Missing input'}
                       for row in missing])
        if any(row['reads']['histograms'].get('length') and row['reads']['histograms'].get('quality') for row in samples):
            with report.add_section('Read summary', 'Reads'):
                html.p('Read quality, read length and base yield for each sample, calculated by fastcat. '
                       'Select a sample from the dropdown menu. Median read lengths are estimated from histogram bins.')
                if settings.get('effective_min_read_length', 0):
                    html.p(f"Minimum read length for de novo assembly: {settings['effective_min_read_length']} bp. "
                           'These plots, the NanoPlot QC report and the Flye assembly use only reads of at least this length.')
                histogram_dirs, names = [], []
                for index, sample in enumerate(samples):
                    hist = sample['reads']['histograms']
                    if not hist.get('length') or not hist.get('quality'):
                        continue
                    directory = root / str(index)
                    directory.mkdir()
                    for kind, rows in hist.items():
                        with (directory / (kind + '.hist')).open('w') as handle:
                            for start, end, count in rows:
                                if kind == 'length':
                                    start, end = int(start), int(end)
                                handle.write(f'{start}\t{end}\t{count}\n')
                    histogram_dirs.append(str(directory))
                    names.append(sample['sample'])
                if names:
                    HistogramSummary(seq_summary=tuple(histogram_dirs), sample_names=tuple(names),
                                     alignment_stats=False)
                else:
                    html.p('No read statistics are available. See each sample\'s NanoPlot QC report in EPI2ME.')
        aligned = [row for row in samples if row.get('aligned_reads')]
        if aligned:
            with report.add_section('Aligned read summary', 'Aligned'):
                html.p(f"Length statistics of the reads kept after alignment filtering, calculated by samtools stats: primary alignments "
                       f"with MAPQ of at least {settings.get('min_mapq', 20)}, aligned to the reference (reference-based mode) "
                       'or to the final contigs (de novo mode). Unmapped reads and reads with a lower MAPQ are not included. '
                       'Lengths are whole read lengths, including soft-clipped bases. Compare with the Sample summary, '
                       'which describes all reads before alignment.')
                table([{'Sample': row['sample'], 'Mode': row['mode'],
                        'Aligned reads': row['aligned_reads']['read_count'],
                        'Min read length (bp)': row['aligned_reads']['min_length'],
                        'Median read length (bp)': row['aligned_reads']['median_length'],
                        'Mean read length (bp)': row['aligned_reads']['mean_length'],
                        'Max read length (bp)': row['aligned_reads']['max_length'],
                        'Aligned read bases (bp)': row['aligned_reads']['total_bases']}
                       for row in aligned])
        denovo = [row for row in samples if row['mode'] == 'denovo']
        reference = [row for row in samples if row['mode'] == 'reference']
        if denovo:
            with report.add_section('Assembly summary statistics', 'Assembly'):
                if settings.get('polish_assembly'):
                    html.p('Contigs were assembled with Flye and polished with Medaka, using the Medaka model that matches each sample\'s basecalling model. '
                           'The table shows Flye statistics for the draft (unpolished) contigs, which are kept in flye/assembly.fasta.')
                else:
                    html.p('Contigs were assembled with Flye. Medaka polishing was switched off, so the contigs are unpolished. '
                           'The table shows Flye assembly statistics.')
                per_sample(denovo, assembly_table)
        if reference:
            with report.add_section('Variant calling', 'Variants'):
                html.p('Variant statistics from bcftools stats on the filtered variant list (<sample>_norm.vcf.gz). '
                       'This list keeps Clair3 variants that meet the variant depth (DP) and quality (QUAL) thresholds '
                       'and have at least as many reads supporting the alternative allele as the reference allele (REF <= ALT allele depth). '
                       'Both PASS and non-PASS variants are included. The consensus uses its own, separate filters. '
                       'Each reference-to-alternative substitution is counted separately.')
                counts_columns = ('records', 'SNPs', 'indels', 'MNPs',
                                  'multiallelic SNP sites', 'multiallelic sites',
                                  'no-ALTs', 'others')
                variant_rows = [row for row in reference if row.get('variants')]
                html.br()
                html.b('Variant counts')
                table([{'sample': row['sample'], **{
                    column: row['variants']['counts'].get(f'number of {column}', '-')
                    for column in counts_columns
                }} for row in variant_rows])
                html.br()
                html.b('Transitions and transversions')
                table([{'sample': row['sample'], 'ts': row['variants']['ts'],
                        'tv': row['variants']['tv'], 'ts/tv': row['variants']['ts_tv']}
                       for row in variant_rows])
                html.br()
                html.b('Base substitution types and indel lengths')
                html.br()
                per_sample(reference, variant_plots)
            with report.add_section('Consensus and masking', 'Consensus'):
                per_sample(reference, consensus_table)
            if settings.get('run_annotation'):
                with report.add_section('Variant annotations', 'snpEff'):
                    per_sample(reference, annotation_table)
        with report.add_section('Genome coverage', 'Depth'):
            html.p('Read depth after alignment filtering, measured against the reference (reference-based mode) '
                   'or the final contigs (de novo mode). Percentages are calculated over all assessed positions. '
                   'Plots show total, forward-strand and reverse-strand depth, averaged in up to 500 bins per sequence, '
                   'for the 20 longest sequences. The depth files contain the full per-position values.')
            per_sample(samples, coverage_plots)
        apply_branding(report)
        report.write(str(output / 'wf-virus-longread-report.html'))
