#!/usr/bin/env python3
"""
generate_report.py — Interactive HTML contamination report for nf-core/contaminantfinder.

Inputs (all may be lists of files, one per sample):
  --kraken2_reports  *.kraken2.report.txt
  --bracken_reports  *.bracken.txt          (optional)
  --blast_results    *.blast.txt            (optional)
  --fastp_jsons      *.fastp.json

Output:
  A single self-contained HTML file with embedded plotly.js charts and tables.
  No external Python packages are required — only the standard library.
"""

import argparse
import csv
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime

# ---------------------------------------------------------------------------
# CLI argument parsing
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--kraken2_reports', nargs='+', required=True,
                   help='Kraken2 report files (*.kraken2.report.txt)')
    p.add_argument('--bracken_reports', nargs='*', default=[],
                   help='Bracken output files (*.bracken.txt)')
    p.add_argument('--blast_results', nargs='*', default=[],
                   help='BLAST tabular output files (*.blast.txt)')
    p.add_argument('--fastp_jsons', nargs='+', required=True,
                   help='fastp JSON summary files (*.fastp.json)')
    p.add_argument('--output', default='contamination_report.html',
                   help='Output HTML file path')
    p.add_argument('--pipeline_version', default='1.0.0',
                   help='Pipeline version string for the report header')
    return p.parse_args()

# ---------------------------------------------------------------------------
# File parsers
# ---------------------------------------------------------------------------

def sample_name_from(filepath, suffixes):
    """Strip known suffixes from a filename to recover the sample name."""
    base = os.path.basename(filepath)
    for suf in suffixes:
        if base.endswith(suf):
            return base[: -len(suf)]
    return base


def parse_kraken2_report(filepath):
    """
    Parse a Kraken2 standard report.

    Columns: pct  n_covered  n_assigned  rank  taxid  name
    The name column is indented with 2 spaces per taxonomic level.
    """
    entries = []
    with open(filepath) as fh:
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 6:
                continue
            try:
                name_raw = parts[5]
                pct        = float(parts[0])
                n_covered  = int(parts[1])
                n_assigned = int(parts[2])
                rank       = parts[3].strip()
                taxid      = int(parts[4])
                name       = name_raw.strip()
                # Indentation level (2 spaces per rank step)
                indent     = len(name_raw) - len(name_raw.lstrip())
                level      = indent // 2
                entries.append(dict(pct=pct, n_covered=n_covered,
                                    n_assigned=n_assigned, rank=rank,
                                    taxid=taxid, name=name, level=level))
            except (ValueError, IndexError):
                continue
    return entries


def kingdom_distribution(entries):
    """
    Extract reads per high-level group from a parsed Kraken2 report.
    Returns a dict: group_name → read_count
    """
    dist = {}
    for e in entries:
        r, n, cnt = e['rank'], e['name'], e['n_covered']
        if r == 'U':
            dist['Unclassified'] = cnt
        elif r == 'D':
            # Standard NCBI domains: Bacteria, Archaea, Eukaryota, Viruses
            dist[n] = cnt
        elif r == 'K' and n in ('Fungi', 'Viridiplantae', 'Metazoa'):
            # Sub-kingdoms — useful for detailed eukaryote breakdown
            dist.setdefault(n, cnt)
    return dist


def parse_bracken(filepath):
    """
    Parse a Bracken abundance output file.

    Columns: name  taxid  taxonomy_lvl  kraken_assigned_reads
             added_reads  new_est_reads  fraction_total_reads
    """
    rows = []
    with open(filepath) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        for row in reader:
            try:
                rows.append(dict(
                    name       = row.get('name', '').strip(),
                    taxid      = int(row.get('taxid', 0)),
                    level      = row.get('taxonomy_lvl', '').strip(),
                    k_reads    = int(row.get('kraken_assigned_reads', 0)),
                    new_reads  = int(row.get('new_est_reads', 0)),
                    fraction   = float(row.get('fraction_total_reads', 0.0)),
                ))
            except (ValueError, KeyError):
                continue
    return sorted(rows, key=lambda x: -x['new_reads'])


BLAST_COLS = [
    'qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen',
    'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore',
    'staxids', 'sscinames', 'scomnames', 'sskingdoms',
]


def parse_blast(filepath):
    """Parse BLAST tabular output (-outfmt 6 with named fields)."""
    rows = []
    with open(filepath) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('qseqid'):
                continue
            parts = line.split('\t')
            if len(parts) == len(BLAST_COLS):
                rows.append(dict(zip(BLAST_COLS, parts)))
            elif len(parts) >= 12:
                # Standard fmt6 without extra taxonomy columns
                row = dict(zip(BLAST_COLS[:12], parts[:12]))
                row.setdefault('staxids', 'N/A')
                row.setdefault('sscinames', 'N/A')
                row.setdefault('scomnames', 'N/A')
                row.setdefault('sskingdoms', 'N/A')
                rows.append(row)
    return rows


def blast_organism_counts(blast_rows):
    """Count BLAST hits per scientific name."""
    c = Counter()
    for r in blast_rows:
        name = r.get('sscinames', 'N/A') or 'N/A'
        c[name] += 1
    return c.most_common(30)


def parse_fastp_json(filepath):
    """Parse a fastp JSON summary."""
    with open(filepath) as fh:
        data = json.load(fh)
    summary = data.get('summary', {})
    before  = summary.get('before_filtering', {})
    after   = summary.get('after_filtering', {})
    filtering = data.get('filtering_result', {})
    return dict(
        total_reads_before   = before.get('total_reads', 0),
        total_bases_before   = before.get('total_bases', 0),
        q20_rate_before      = before.get('q20_rate', 0.0),
        q30_rate_before      = before.get('q30_rate', 0.0),
        gc_before            = before.get('gc_content', 0.0),
        total_reads_after    = after.get('total_reads', 0),
        total_bases_after    = after.get('total_bases', 0),
        q20_rate_after       = after.get('q20_rate', 0.0),
        q30_rate_after       = after.get('q30_rate', 0.0),
        gc_after             = after.get('gc_content', 0.0),
        passed_filter        = filtering.get('passed_filter_reads', 0),
        low_quality_reads    = filtering.get('low_quality_reads', 0),
        too_short_reads      = filtering.get('too_short_reads', 0),
        adapter_trimmed      = data.get('adapter_cutting', {}).get('adapter_trimmed_reads', 0),
        duplication_rate     = data.get('duplication', {}).get('rate', 0.0),
    )

# ---------------------------------------------------------------------------
# Data aggregation helpers
# ---------------------------------------------------------------------------

def collect_data(args):
    """Parse all input files and return a structured dict keyed by sample name."""
    samples = {}

    # Kraken2
    for fp in args.kraken2_reports:
        s = sample_name_from(fp, ('.kraken2.report.txt',))
        entries = parse_kraken2_report(fp)
        samples.setdefault(s, {})['kraken2']  = entries
        samples[s]['kingdom_dist'] = kingdom_distribution(entries)
        # Total reads
        root = next((e for e in entries if e['rank'] == 'R'), None)
        unc  = next((e for e in entries if e['rank'] == 'U'), None)
        total = (root['n_covered'] if root else 0) + (unc['n_covered'] if unc else 0)
        classified = root['n_covered'] if root else 0
        unclassified = unc['n_covered'] if unc else 0
        samples[s]['total_reads']        = total
        samples[s]['classified_reads']   = classified
        samples[s]['unclassified_reads'] = unclassified

    # Bracken
    for fp in (args.bracken_reports or []):
        s = sample_name_from(fp, ('.bracken.txt',))
        if s in samples:
            samples[s]['bracken'] = parse_bracken(fp)

    # BLAST
    for fp in (args.blast_results or []):
        s = sample_name_from(fp, ('.blast.txt',))
        if s in samples:
            blast_rows = parse_blast(fp)
            samples[s]['blast'] = blast_rows
            samples[s]['blast_organism_counts'] = blast_organism_counts(blast_rows)

    # fastp
    for fp in (args.fastp_jsons or []):
        s = sample_name_from(fp, ('.fastp.json',))
        if s in samples:
            samples[s]['fastp'] = parse_fastp_json(fp)

    return samples

# ---------------------------------------------------------------------------
# Color palette
# ---------------------------------------------------------------------------

DOMAIN_COLORS = {
    'Bacteria':      '#E63946',
    'Archaea':       '#F4A261',
    'Eukaryota':     '#2A9D8F',
    'Viruses':       '#A8DADC',
    'Fungi':         '#457B9D',
    'Viridiplantae': '#6CBF8E',
    'Metazoa':       '#9B7EDE',
    'Unclassified':  '#ADB5BD',
    'Other':         '#CED4DA',
}

PALETTE = [
    '#E63946','#F4A261','#2A9D8F','#457B9D','#A8DADC',
    '#6CBF8E','#9B7EDE','#F7C59F','#264653','#E9C46A',
    '#023E8A','#48CAE4','#90E0EF','#F72585','#7209B7',
    '#B5838D','#6D6875','#E5989B','#FFCDB2','#FFB4A2',
]

def color_for(name, i=0):
    return DOMAIN_COLORS.get(name, PALETTE[i % len(PALETTE)])

# ---------------------------------------------------------------------------
# Chart builders (return JSON-serialisable dicts for plotly)
# ---------------------------------------------------------------------------

def make_classification_bar(samples):
    """Grouped bar: classified vs unclassified reads per sample."""
    names = list(samples.keys())
    classified   = [samples[s].get('classified_reads', 0)   for s in names]
    unclassified = [samples[s].get('unclassified_reads', 0) for s in names]

    data = [
        dict(type='bar', name='Classified',   x=names, y=classified,
             marker=dict(color='#2A9D8F')),
        dict(type='bar', name='Unclassified', x=names, y=unclassified,
             marker=dict(color='#ADB5BD')),
    ]
    layout = dict(
        barmode='stack',
        title='Read classification overview',
        xaxis=dict(title='Sample'),
        yaxis=dict(title='Read count'),
        legend=dict(orientation='h', yanchor='bottom', y=1.02, xanchor='right', x=1),
        plot_bgcolor='#FAFAFA',
        paper_bgcolor='white',
    )
    return dict(data=data, layout=layout)


def make_kingdom_pie(sample_name, kingdom_dist):
    """Donut chart of kingdom/domain distribution for one sample."""
    labels = list(kingdom_dist.keys())
    values = list(kingdom_dist.values())
    colors = [color_for(l, i) for i, l in enumerate(labels)]
    data = [dict(
        type='pie',
        labels=labels,
        values=values,
        hole=0.45,
        marker=dict(colors=colors),
        textinfo='label+percent',
        hovertemplate='<b>%{label}</b><br>Reads: %{value:,}<br>%{percent}<extra></extra>',
    )]
    layout = dict(
        title=f'{sample_name} — Taxonomic kingdom distribution',
        showlegend=True,
        legend=dict(orientation='h'),
        paper_bgcolor='white',
    )
    return dict(data=data, layout=layout)


def make_top_organisms_bar(sample_name, bracken_rows, top_n=25):
    """Horizontal bar chart of top N organisms from Bracken."""
    top = bracken_rows[:top_n]
    names  = [r['name'] for r in reversed(top)]
    reads  = [r['new_reads'] for r in reversed(top)]
    colors = [PALETTE[i % len(PALETTE)] for i in range(len(names))]
    data = [dict(
        type='bar',
        orientation='h',
        x=reads,
        y=names,
        marker=dict(color=colors),
        hovertemplate='<b>%{y}</b><br>Reads: %{x:,}<extra></extra>',
    )]
    layout = dict(
        title=f'{sample_name} — Top {top_n} organisms (Bracken)',
        xaxis=dict(title='Estimated read count'),
        yaxis=dict(automargin=True),
        margin=dict(l=300),
        plot_bgcolor='#FAFAFA',
        paper_bgcolor='white',
        height=max(400, 30 * len(names)),
    )
    return dict(data=data, layout=layout)


def make_heatmap(samples):
    """
    Cross-sample heatmap: rows = samples, columns = top organisms (by max abundance).
    Only built when >1 sample has Bracken results.
    """
    bracken_samples = {s: d['bracken'] for s, d in samples.items() if 'bracken' in d}
    if len(bracken_samples) < 2:
        return None

    # Collect all organisms and their max read count across samples
    org_max = defaultdict(int)
    for rows in bracken_samples.values():
        for r in rows:
            org_max[r['name']] = max(org_max[r['name']], r['new_reads'])

    # Top 40 organisms
    top_orgs = [k for k, _ in sorted(org_max.items(), key=lambda x: -x[1])[:40]]
    sample_names = list(bracken_samples.keys())

    # Build matrix
    matrix = []
    for s in sample_names:
        lookup = {r['name']: r['new_reads'] for r in bracken_samples[s]}
        matrix.append([math.log10(lookup.get(o, 0) + 1) for o in top_orgs])

    data = [dict(
        type='heatmap',
        z=matrix,
        x=top_orgs,
        y=sample_names,
        colorscale='Viridis',
        hoverongaps=False,
        hovertemplate='Sample: %{y}<br>Organism: %{x}<br>log10(reads+1): %{z:.2f}<extra></extra>',
        colorbar=dict(title='log₁₀(reads+1)'),
    )]
    layout = dict(
        title='Cross-sample organism abundance heatmap (log₁₀ scale)',
        xaxis=dict(tickangle=-45, automargin=True),
        yaxis=dict(automargin=True),
        margin=dict(b=200),
        height=max(400, 60 * len(sample_names)),
        paper_bgcolor='white',
    )
    return dict(data=data, layout=layout)


def make_blast_kingdom_pie(sample_name, blast_rows):
    """Pie chart of BLAST kingdom distribution."""
    kingdom_counts = Counter()
    for r in blast_rows:
        k = r.get('sskingdoms', 'N/A') or 'N/A'
        # BLAST can return multiple kingdoms separated by ';'
        for kk in k.split(';'):
            kk = kk.strip()
            if kk and kk != 'N/A':
                kingdom_counts[kk] += 1
    if not kingdom_counts:
        return None

    labels = list(kingdom_counts.keys())
    values = list(kingdom_counts.values())
    colors = [color_for(l, i) for i, l in enumerate(labels)]
    data = [dict(
        type='pie', labels=labels, values=values, hole=0.4,
        marker=dict(colors=colors),
        textinfo='label+percent',
    )]
    layout = dict(
        title=f'{sample_name} — BLAST hits by kingdom',
        showlegend=True,
        paper_bgcolor='white',
    )
    return dict(data=data, layout=layout)


def make_fastp_summary_chart(samples):
    """Bar chart: Q30 rate before/after for all samples."""
    names = [s for s, d in samples.items() if 'fastp' in d]
    if not names:
        return None
    q30_before = [samples[s]['fastp']['q30_rate_before'] * 100 for s in names]
    q30_after  = [samples[s]['fastp']['q30_rate_after']  * 100 for s in names]
    data = [
        dict(type='bar', name='Before trimming', x=names, y=q30_before,
             marker=dict(color='#457B9D')),
        dict(type='bar', name='After trimming',  x=names, y=q30_after,
             marker=dict(color='#2A9D8F')),
    ]
    layout = dict(
        barmode='group',
        title='Q30 rate before and after trimming',
        xaxis=dict(title='Sample'),
        yaxis=dict(title='Q30 rate (%)', range=[0, 105]),
        plot_bgcolor='#FAFAFA',
        paper_bgcolor='white',
    )
    return dict(data=data, layout=layout)

# ---------------------------------------------------------------------------
# HTML template
# ---------------------------------------------------------------------------

def fmt_num(n):
    """Format integer with thousands separators."""
    try:
        return f'{int(n):,}'
    except (ValueError, TypeError):
        return str(n)


def pct(a, b):
    """Return a/b as a percentage string, or 'N/A' if b==0."""
    if b == 0:
        return 'N/A'
    return f'{100 * a / b:.1f}%'


def render_fastp_table(samples):
    rows_html = ''
    for s, d in samples.items():
        f = d.get('fastp')
        if not f:
            continue
        rows_html += f"""
        <tr>
            <td><strong>{s}</strong></td>
            <td>{fmt_num(f['total_reads_before'])}</td>
            <td>{fmt_num(f['total_reads_after'])}</td>
            <td>{pct(f['total_reads_after'], f['total_reads_before'])}</td>
            <td>{pct(f['adapter_trimmed'], f['total_reads_before'])}</td>
            <td>{f['q30_rate_before']*100:.1f}%</td>
            <td>{f['q30_rate_after']*100:.1f}%</td>
            <td>{f['gc_before']*100:.1f}%</td>
            <td>{f['duplication_rate']*100:.1f}%</td>
        </tr>"""
    return rows_html


def render_kraken2_summary_table(samples):
    rows_html = ''
    for s, d in samples.items():
        total  = d.get('total_reads', 0)
        cls    = d.get('classified_reads', 0)
        uncls  = d.get('unclassified_reads', 0)
        rows_html += f"""
        <tr>
            <td><strong>{s}</strong></td>
            <td>{fmt_num(total)}</td>
            <td>{fmt_num(cls)}</td>
            <td>{pct(cls, total)}</td>
            <td>{fmt_num(uncls)}</td>
            <td>{pct(uncls, total)}</td>
        </tr>"""
    return rows_html


def render_blast_tables(samples):
    html = ''
    for s, d in samples.items():
        blast_rows = d.get('blast', [])
        if not blast_rows:
            continue
        html += f'<h5 class="mt-4">{s}</h5>'
        html += '''
        <div class="table-responsive">
        <table class="table table-sm table-striped table-hover blast-table">
        <thead class="table-dark">
            <tr>
                <th>Query ID</th>
                <th>Subject</th>
                <th>%ID</th>
                <th>Length</th>
                <th>E-value</th>
                <th>Bitscore</th>
                <th>Sci. name</th>
                <th>Common name</th>
                <th>Kingdom</th>
            </tr>
        </thead>
        <tbody>'''
        for r in blast_rows[:500]:  # cap at 500 rows per sample in the HTML
            html += f"""
            <tr>
                <td class="text-truncate" style="max-width:120px" title="{r['qseqid']}">{r['qseqid']}</td>
                <td class="text-truncate" style="max-width:120px" title="{r['sseqid']}">{r['sseqid']}</td>
                <td>{r['pident']}</td>
                <td>{r['length']}</td>
                <td>{r['evalue']}</td>
                <td>{r['bitscore']}</td>
                <td><em>{r.get('sscinames','N/A')}</em></td>
                <td>{r.get('scomnames','N/A')}</td>
                <td><span class="badge bg-secondary">{r.get('sskingdoms','N/A')}</span></td>
            </tr>"""
        html += '</tbody></table></div>'
    return html or '<p class="text-muted">No BLAST results available.</p>'


def render_top_bracken_table(samples):
    html = ''
    for s, d in samples.items():
        bracken_rows = d.get('bracken', [])
        if not bracken_rows:
            continue
        total = d.get('total_reads', 1) or 1
        html += f'<h5 class="mt-4">{s}</h5>'
        html += '''
        <div class="table-responsive">
        <table class="table table-sm table-striped table-hover">
        <thead class="table-dark">
            <tr>
                <th>Organism</th>
                <th>Tax ID</th>
                <th>Kraken reads</th>
                <th>Bracken reads</th>
                <th>% of total</th>
            </tr>
        </thead>
        <tbody>'''
        for r in bracken_rows[:100]:
            html += f"""
            <tr>
                <td><em>{r['name']}</em></td>
                <td><a href="https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={r['taxid']}"
                       target="_blank">{r['taxid']}</a></td>
                <td>{fmt_num(r['k_reads'])}</td>
                <td>{fmt_num(r['new_reads'])}</td>
                <td>{r['fraction']*100:.3f}%</td>
            </tr>"""
        html += '</tbody></table></div>'
    return html or '<p class="text-muted">Bracken was not run or produced no results.</p>'


def embed_chart(div_id, chart_dict):
    """Return HTML + JS to render one plotly chart. Returns '' if chart_dict is None/empty."""
    if not chart_dict:
        return ''
    data_json   = json.dumps(chart_dict['data'])
    layout_json = json.dumps(chart_dict['layout'])
    return f'''
    <div id="{div_id}" style="width:100%;min-height:400px;"></div>
    <script>
      Plotly.newPlot('{div_id}', {data_json}, {layout_json},
                     {{responsive: true, displaylogo: false}});
    </script>'''


def build_html(samples, pipeline_version, args):
    now = datetime.now().strftime('%Y-%m-%d %H:%M')

    # ----- pre-compute chart objects (reused inline in the HTML template) -----
    cl_chart    = make_classification_bar(samples)
    q30_chart   = make_fastp_summary_chart(samples)
    hm          = make_heatmap(samples)
    has_bracken = any('bracken' in d for d in samples.values())
    has_blast   = any('blast' in d and d['blast'] for d in samples.values())

    # ----- build summary cards -----
    n_samples = len(samples)
    total_reads_all = sum(d.get('total_reads', 0) for d in samples.values())
    avg_classified  = (
        sum(d.get('classified_reads', 0) for d in samples.values()) / n_samples
        if n_samples else 0
    )
    avg_pct_cls = pct(avg_classified, total_reads_all / n_samples if n_samples else 1)

    # Gather top contaminating organism across all samples
    top_org = 'N/A'
    top_org_reads = 0
    for d in samples.values():
        for r in d.get('bracken', []):
            if r['new_reads'] > top_org_reads:
                top_org_reads = r['new_reads']
                top_org = r['name']

    cards_html = f'''
    <div class="row g-3 mb-4">
      <div class="col-sm-6 col-lg-3">
        <div class="card text-white bg-primary h-100">
          <div class="card-body">
            <div class="card-title fs-6 fw-semibold">Samples</div>
            <div class="display-6">{n_samples}</div>
          </div>
        </div>
      </div>
      <div class="col-sm-6 col-lg-3">
        <div class="card text-white bg-success h-100">
          <div class="card-body">
            <div class="card-title fs-6 fw-semibold">Total reads (all samples)</div>
            <div class="display-6">{fmt_num(total_reads_all)}</div>
          </div>
        </div>
      </div>
      <div class="col-sm-6 col-lg-3">
        <div class="card text-white bg-warning h-100">
          <div class="card-body">
            <div class="card-title fs-6 fw-semibold">Avg classified reads</div>
            <div class="display-6">{avg_pct_cls}</div>
          </div>
        </div>
      </div>
      <div class="col-sm-6 col-lg-3">
        <div class="card text-white bg-danger h-100">
          <div class="card-body">
            <div class="card-title fs-6 fw-semibold">Top contaminant</div>
            <div class="fs-6 fst-italic mt-2">{top_org}</div>
            <small>{fmt_num(top_org_reads)} reads</small>
          </div>
        </div>
      </div>
    </div>'''

    # ----- sidebar nav -----
    sidebar_items = [
        ('Overview',           '#summary'),
        ('Quality Control',    '#qc'),
        ('Classification',     '#classif'),
        ('Top Organisms',      '#top-orgs'),
        ('BLAST Results',      '#blast'),
        ('Methods',            '#methods'),
    ]
    sidebar_html = '\n'.join(
        f'<li class="nav-item"><a class="nav-link text-white py-1" href="{href}">{label}</a></li>'
        for label, href in sidebar_items
    )

    # ----- Kraken2 report table (top entries per sample) -----
    def kraken2_table_for(s, entries):
        top_entries = [e for e in entries if e['rank'] in ('D','K','P','C','O','F','G','S') and e['n_covered'] > 0]
        top_entries = sorted(top_entries, key=lambda x: -x['n_covered'])[:50]
        rows = ''
        for e in top_entries:
            rows += f'''<tr>
                <td>{e["pct"]:.2f}%</td>
                <td>{fmt_num(e["n_covered"])}</td>
                <td>{fmt_num(e["n_assigned"])}</td>
                <td><span class="badge bg-secondary">{e["rank"]}</span></td>
                <td>{e["taxid"]}</td>
                <td><em>{'&nbsp;' * e["level"] * 2}{e["name"]}</em></td>
            </tr>'''
        return f'''
        <h5 class="mt-3">{s}</h5>
        <div class="table-responsive">
        <table class="table table-sm table-striped table-hover">
        <thead class="table-dark"><tr>
            <th>% Reads</th><th>Clade reads</th><th>Taxon reads</th>
            <th>Rank</th><th>Tax ID</th><th>Name</th>
        </tr></thead>
        <tbody>{rows}</tbody>
        </table></div>'''

    k2_tables = ''.join(
        kraken2_table_for(s, d.get('kraken2', []))
        for s, d in samples.items()
    )

    # ----- assemble final HTML -----
    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>ContaminantFinder Report — {now}</title>
  <!-- Bootstrap 5 -->
  <link rel="stylesheet"
        href="https://cdn.jsdelivr.net/npm/bootstrap@5.3.2/dist/css/bootstrap.min.css"
        integrity="sha384-T3c6CoIi6uLrA9TneNEoa7RxnatzjcDSCmG1MXxSR1GAsXEV/Dwwykc2MPK8M2HN"
        crossorigin="anonymous">
  <!-- DataTables -->
  <link rel="stylesheet"
        href="https://cdn.datatables.net/1.13.7/css/dataTables.bootstrap5.min.css">
  <!-- Plotly.js -->
  <script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
  <style>
    body {{ font-family: "Segoe UI", system-ui, sans-serif; background:#F8F9FA; }}
    #sidebar {{
      position: sticky; top: 0; height: 100vh; overflow-y: auto;
      background: #212529; padding-top: 1rem;
    }}
    #sidebar .brand {{ padding: 0.5rem 1rem; font-size:1rem; font-weight:700;
                       color:#A8DADC; border-bottom:1px solid #444; margin-bottom:0.5rem; }}
    #content {{ padding: 2rem; }}
    section {{ margin-bottom: 3rem; }}
    h3.section-title {{
      border-left: 5px solid #2A9D8F; padding-left: 0.75rem;
      color: #212529; margin-bottom: 1.5rem;
    }}
    .table em {{ color: #457B9D; }}
    .blast-table td {{ font-size: 0.82rem; }}
    footer {{ background:#212529; color:#ADB5BD; padding:1.5rem; margin-top:3rem; }}
    .version-badge {{ background:#2A9D8F; color:#fff; border-radius:4px;
                      padding:2px 8px; font-size:0.75rem; }}
  </style>
</head>
<body>
<div class="container-fluid">
  <div class="row">

    <!-- Sidebar -->
    <nav id="sidebar" class="col-md-2 d-none d-md-block">
      <div class="brand">ContaminantFinder</div>
      <ul class="nav flex-column">
        {sidebar_html}
      </ul>
      <div class="px-3 mt-4" style="font-size:0.7rem;color:#6c757d;">
        <div>Generated: {now}</div>
        <div>Pipeline: <span class="version-badge">{pipeline_version}</span></div>
      </div>
    </nav>

    <!-- Main content -->
    <main id="content" class="col-md-10">

      <!-- HEADER -->
      <div class="d-flex justify-content-between align-items-center mb-4">
        <div>
          <h1 class="mb-0">Contamination Screening Report</h1>
          <small class="text-muted">nf-core/contaminantfinder &nbsp;|&nbsp; {now}</small>
        </div>
      </div>

      <!-- SUMMARY CARDS -->
      <section id="summary">
        <h3 class="section-title">Summary</h3>
        {cards_html}
      </section>

      <!-- QUALITY CONTROL -->
      <section id="qc">
        <h3 class="section-title">Quality Control (fastp)</h3>
        <div class="table-responsive mb-4">
        <table class="table table-sm table-striped table-hover" id="fastp-table">
          <thead class="table-dark">
            <tr>
              <th>Sample</th>
              <th>Raw reads</th>
              <th>Trimmed reads</th>
              <th>Surviving %</th>
              <th>Adapter trimmed %</th>
              <th>Q30 (before)</th>
              <th>Q30 (after)</th>
              <th>GC % (before)</th>
              <th>Duplication %</th>
            </tr>
          </thead>
          <tbody>
            {render_fastp_table(samples)}
          </tbody>
        </table>
        </div>
        {embed_chart('chart_q30', q30_chart) if q30_chart else ''}
      </section>

      <!-- CLASSIFICATION -->
      <section id="classif">
        <h3 class="section-title">Taxonomic Classification (Kraken2)</h3>

        <!-- Read count summary table -->
        <div class="table-responsive mb-4">
        <table class="table table-sm table-striped table-hover">
          <thead class="table-dark">
            <tr>
              <th>Sample</th>
              <th>Total reads</th>
              <th>Classified</th>
              <th>Classified %</th>
              <th>Unclassified</th>
              <th>Unclassified %</th>
            </tr>
          </thead>
          <tbody>
            {render_kraken2_summary_table(samples)}
          </tbody>
        </table>
        </div>

        {embed_chart('chart_classif', cl_chart)}

        <!-- Kingdom donut charts -->
        <h4 id="kingdom-dist" class="mt-4">Kingdom distribution</h4>
        <div class="row">
{''.join(f"""          <div class="{'col-lg-6' if len(samples) > 1 else 'col-12'}">
            {embed_chart(f"chart_pie_{i}", make_kingdom_pie(s, d.get('kingdom_dist', {})))}
          </div>""" for i, (s, d) in enumerate(samples.items()) if d.get('kingdom_dist'))}
        </div>

        <!-- Detailed Kraken2 tables -->
        <h4 class="mt-4">Detailed Kraken2 report</h4>
        {k2_tables}
      </section>

      <!-- TOP ORGANISMS -->
      <section id="top-orgs">
        <h3 class="section-title">Top Organisms — Bracken Abundance Estimates</h3>
        {''.join(
            embed_chart(f"chart_bracken_{i}", make_top_organisms_bar(s, d["bracken"]))
            for i, (s, d) in enumerate(samples.items()) if "bracken" in d
         ) if has_bracken else '<p class="text-muted">Bracken step was skipped or produced no results.</p>'}

        {(embed_chart('chart_heatmap', hm) if hm else '')}

        <!-- Bracken abundance tables -->
        <h4 class="mt-4">Bracken abundance tables</h4>
        {render_top_bracken_table(samples)}
      </section>

      <!-- BLAST RESULTS -->
      <section id="blast">
        <h3 class="section-title">BLAST Results (Unclassified Reads)</h3>
        {'<div class="row">' +
         ''.join(
            f"""<div class="{'col-lg-6' if len(samples)>1 else 'col-12'}">
            {embed_chart(f"chart_bpie_{i}", make_blast_kingdom_pie(s, d.get('blast',[]))) or ''}
            </div>"""
            for i, (s, d) in enumerate(samples.items()) if d.get('blast')
         ) + '</div>'
         if has_blast else ''}
        {render_blast_tables(samples)}
      </section>

      <!-- METHODS -->
      <section id="methods">
        <h3 class="section-title">Methods</h3>
        <div class="card">
          <div class="card-body">
            <h5>Pipeline overview</h5>
            <p>Contamination screening was performed using the
            <strong>nf-core/contaminantfinder</strong> pipeline (v{pipeline_version}).
            Raw paired-end FASTQ files were quality-controlled and adapter-trimmed with
            <strong>fastp</strong>, and quality assessed with <strong>FastQC</strong>.
            Trimmed reads were classified with <strong>Kraken2</strong> against a
            comprehensive database containing bacterial, archaeal, viral, fungal, plant and
            human reference sequences.
            Abundance at species level was re-estimated with <strong>Bracken</strong>.
            A random subsample of reads that remained unclassified by Kraken2 were aligned
            against the NCBI NT database using <strong>blastn</strong> to identify organisms
            not represented in the Kraken2 database.
            Results were aggregated into this interactive HTML report.</p>
            <h5>Tools and versions</h5>
            <ul>
              <li>FastQC (raw + trimmed QC)</li>
              <li>fastp (adapter trimming, quality filtering)</li>
              <li>Kraken2 (k-mer-based taxonomic classification)</li>
              <li>Bracken (Bayesian species-level abundance re-estimation)</li>
              <li>seqtk (FASTQ subsampling)</li>
              <li>BLAST+ / blastn (nucleotide alignment against NT)</li>
              <li>MultiQC (QC report aggregation)</li>
            </ul>
            <h5>Kraken2 database</h5>
            <p>The recommended database for comprehensive contamination screening is the
            <strong>PlusPFP</strong> database (PlusPFP = standard + protozoa + fungi + plant),
            available from the
            <a href="https://benlangmead.github.io/aws-indexes/k2" target="_blank">
            Langmead lab index page</a> (build date: October 2025,
            <code>k2_pluspfp_20251015</code>, ~159 GB archive).
            A smaller option for initial testing is
            <code>k2_standard_08_GB_20251015</code> (~5.5 GB archive, 8 GB index cap).
            All pre-built databases already include Bracken datasets for read lengths
            50, 75, 100, 150, 200, 250, and 300 bp.</p>
          </div>
        </div>
      </section>

    </main>
  </div><!-- /.row -->
</div><!-- /.container-fluid -->

<footer>
  <div class="container-fluid">
    <small>
      Generated by <strong>nf-core/contaminantfinder</strong> v{pipeline_version}
      on {now}.
      Charts powered by
      <a href="https://plotly.com/javascript/" class="text-info">Plotly.js</a>.
    </small>
  </div>
</footer>

<!-- Bootstrap JS -->
<script src="https://cdn.jsdelivr.net/npm/bootstrap@5.3.2/dist/js/bootstrap.bundle.min.js"
        integrity="sha384-C6RzsynM9kWDrMNeT87bh95OGNyZPhcTNXj1NW7RuBCsyN/o0jlpcV8Qyq46cDfL"
        crossorigin="anonymous"></script>
<!-- jQuery + DataTables -->
<script src="https://code.jquery.com/jquery-3.7.0.min.js"></script>
<script src="https://cdn.datatables.net/1.13.7/js/jquery.dataTables.min.js"></script>
<script src="https://cdn.datatables.net/1.13.7/js/dataTables.bootstrap5.min.js"></script>
<script>
  $(document).ready(function () {{
    $('table.blast-table').DataTable({{
      pageLength: 25,
      order: [[11, 'desc']],  // sort by bitscore desc
      columnDefs: [{{targets: [0,1,6,7,8], className: 'dt-nowrap'}}]
    }});
    $('#fastp-table').DataTable({{ pageLength: 25 }});
    // Smooth scroll
    document.querySelectorAll('#sidebar a[href^="#"]').forEach(a => {{
      a.addEventListener('click', e => {{
        e.preventDefault();
        document.querySelector(a.getAttribute('href'))
          .scrollIntoView({{ behavior: 'smooth' }});
      }});
    }});
  }});
</script>
</body>
</html>'''
    return html

# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    args    = parse_args()
    samples = collect_data(args)

    if not samples:
        sys.exit('ERROR: No samples could be parsed from the provided input files.')

    html = build_html(samples, args.pipeline_version, args)

    with open(args.output, 'w') as fh:
        fh.write(html)

    print(f'Report written to: {args.output}', file=sys.stderr)
    print(f'  Samples: {", ".join(samples.keys())}', file=sys.stderr)


if __name__ == '__main__':
    main()
