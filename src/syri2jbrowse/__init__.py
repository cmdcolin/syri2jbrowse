"""SyRI's structural annotations as a JBrowse 2 config.

Takes what plotsr takes, a genomes file and one annotation per neighbouring
pair, and writes beside a config.json:

- syri.paf, every region as a PAF record between PanSN-named sequences, its
  type in the tag syri:Z: and that type's color in color:Z:
- syri_regions.bed, the regions of every pair whose reference is the first
  genome, placed on that genome, a `query` column naming the other one
- <name>.chrom.sizes per genome
"""

import argparse
import gzip
import json
import os
import re
import sys
from urllib.parse import quote

__version__ = '0.2.0'

# plotsr's config keys, the colors its sample config/base.cfg sets and an
# opacity of our own. plotsr draws an inverted translocation or duplication as
# the plain one, and so does this.
DEFAULT_CFG = {
    'syncol': '#CCCCCC',
    'invcol': '#FFA500',
    'tracol': '#9ACD32',
    'dupcol': '#00BBFF',
    'alpha': '0.9',
}
COLOR = re.compile('#[0-9a-fA-F]{6}|#[0-9a-fA-F]{3}|[a-zA-Z]+')
COLOR_KEY = {
    'SYN': 'syncol',
    'INV': 'invcol',
    'TRANS': 'tracol',
    'INVTR': 'tracol',
    'DUP': 'dupcol',
    'INVDP': 'dupcol',
}
TYPES = list(COLOR_KEY)
# plotsr's BEDPE input names a translocation TRA
TYPE_ALIASES = {'TRA': 'TRANS'}

SYRI_COLUMNS = (0, 1, 2, 5, 6, 7, 10)
BEDPE_COLUMNS = (0, 1, 2, 3, 4, 5, 6)

BED_COLUMNS = [
    'chrom',
    'chromStart',
    'chromEnd',
    'name',
    'score',
    'strand',
    'thickStart',
    'thickEnd',
    'itemRgb',
    'query',
]


def read_cfg(path):
    cfg = dict(DEFAULT_CFG)
    if path:
        with open(path) as fh:
            for line in fh:
                words = line.split()
                if words and not line.startswith('##'):
                    key, _, value = words[0].partition(':')
                    if key in cfg and value:
                        if key == 'alpha' or COLOR.fullmatch(value):
                            cfg[key] = value
                        else:
                            print(f'{path}: {value} is no color, so {key} stays {cfg[key]}', file=sys.stderr)
    try:
        alpha = float(cfg['alpha'])
    except ValueError:
        alpha = -1
    if not 0 <= alpha <= 1:
        sys.exit(f'{path}: alpha is an opacity from 0 to 1, not {cfg["alpha"]}')
    return {**cfg, 'alpha': alpha}


def parse_tags(text):
    return dict(t.split(':', 1) for t in text.split(';') if ':' in t)


def read_genomes(path):
    base = os.path.dirname(os.path.abspath(path))
    genomes = []
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith('#'):
                fields = line.rstrip('\n').split('\t')
                if len(fields) < 2:
                    sys.exit(f'{path}: each genome line is <file>\\t<name>[\\t<tags>]: {line.strip()}')
                file, name = fields[0], fields[1]
                tags = parse_tags(fields[2]) if len(fields) > 2 else {}
                resolved = file if os.path.exists(file) else os.path.join(base, file)
                genomes.append({'name': name, 'file': resolved, 'ft': tags.get('ft', 'fa')})
    names = [g['name'] for g in genomes]
    if len(set(names)) != len(names):
        sys.exit(f'{path}: genome names repeat')
    bad = [n for n in names if '#' in n or '/' in n]
    if bad:
        sys.exit(f'{path}: a genome name cannot hold "#", which PanSN sequence names split on, or "/": {bad[0]}')
    return genomes


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def fasta_lengths(path):
    lengths = {}
    name = None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith('>'):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def table_lengths(path):
    with open_text(path) as fh:
        rows = [line.split() for line in fh]
    try:
        return {row[0]: int(row[1]) for row in rows if row}
    except (IndexError, ValueError):
        sys.exit(f'{path}: each line is a chromosome and its length')


def chrom_lengths(genome):
    path = genome['file']
    return (
        table_lengths(path)
        if genome['ft'] == 'cl'
        else table_lengths(path + '.fai')
        if os.path.exists(path + '.fai')
        else fasta_lengths(path)
    )


def half_open(start, end, offset):
    low, high = sorted((int(start), int(end)))
    return low - offset, high


def parse_region(path, line):
    f = line.split()
    if len(f) >= 11:
        columns, offset, top_level = SYRI_COLUMNS, 1, f[9] == '-'
    elif len(f) >= 7:
        columns, offset, top_level = BEDPE_COLUMNS, 0, True
    else:
        sys.exit(f'{path}: neither a syri.out row nor a BEDPE row: {line.strip()}')
    rchrom, rstart, rend, qchrom, qstart, qend, kind = (f[i] for i in columns)
    kind = TYPE_ALIASES.get(kind, kind)
    return (
        {
            'type': kind,
            'ref': (rchrom, *half_open(rstart, rend, offset)),
            'qry': (qchrom, *half_open(qstart, qend, offset)),
            'strand': '-' if kind.startswith('INV') else '+',
        }
        if top_level and kind in COLOR_KEY
        else None
    )


def read_regions(path):
    """The top-level structural regions of a syri.out, or of plotsr's BEDPE
    (achr astart aend bchr bstart bend type), as half-open intervals."""
    with open_text(path) as fh:
        regions = [parse_region(path, line) for line in fh if line.strip() and not line.startswith('#')]
    return [r for r in regions if r]


def check_chromosomes(reference, query, found, lengths):
    for r in found:
        for genome, (chrom, _, end) in ((reference, r['ref']), (query, r['qry'])):
            if chrom not in lengths[genome]:
                sys.exit(f"{chrom} is in the SyRI output for {reference} and {query} but not in {genome}'s sequences")
            if end > lengths[genome][chrom]:
                sys.exit(f"{reference} and {query}'s SyRI output runs to {end} on {genome}'s {chrom}, which is {lengths[genome][chrom]} long")


def paf_line(r, reference, query, lengths, colors):
    rchrom, rstart, rend = r['ref']
    qchrom, qstart, qend = r['qry']
    spans = (rend - rstart, qend - qstart)
    return (
        f'{query}#1#{qchrom}\t{lengths[query][qchrom]}\t{qstart}\t{qend}\t{r["strand"]}'
        f'\t{reference}#1#{rchrom}\t{lengths[reference][rchrom]}\t{rstart}\t{rend}'
        f'\t{min(spans)}\t{max(spans)}\t60'
        f'\tsyri:Z:{r["type"]}\tcolor:Z:{colors[r["type"]]}\n'
    )


def item_rgb(color):
    digits = color[1:] if len(color) == 7 else ''.join(d * 2 for d in color[1:])
    return ','.join(str(int(digits[i : i + 2], 16)) for i in (0, 2, 4)) if color.startswith('#') else '0'


def bed_line(r, query, colors):
    chrom, start, end = r['ref']
    return f'{chrom}\t{start}\t{end}\t{r["type"]}\t0\t{r["strand"]}\t{start}\t{end}\t{item_rgb(colors[r["type"]])}\t{query}\n'


def config(names, colors, opacity, lanes, has_regions, min_size):
    reference = names[0]
    syri_color = {'field': 'syri', 'scale': {'domain': TYPES}}
    synteny_track = {
        'type': 'SyntenyTrack',
        'trackId': 'syri',
        'name': 'SyRI regions',
        'assemblyNames': names,
        'adapter': {
            'type': 'PAFAdapter',
            'uri': 'syri.paf',
            'attributeColumns': ['syri', 'color'],
            **({'assemblyNameToPanSN': {n: n for n in names}} if len(names) < 3 else {}),
        },
    }
    if lanes:
        synteny_track['displays'] = [
            {
                'type': 'MultiWaySyntenyDisplay',
                'rows': {'sort': names[1:]},
                'ribbons': {'encoding': {'color': syri_color, 'opacity': 0.7}},
            }
        ]
    tracks = [synteny_track]
    if has_regions:
        tracks.append(
            {
                'type': 'FeatureTrack',
                'trackId': f'syri_regions_on_{reference}',
                'name': f'SyRI regions on {reference}, by genome',
                'assemblyNames': [reference],
                'adapter': {
                    'type': 'BedAdapter',
                    'uri': 'syri_regions.bed',
                    'columnNames': BED_COLUMNS,
                    'disableGeneHeuristic': True,
                },
                'displays': [
                    {
                        'type': 'LinearMultiRowFeatureDisplay',
                        'rows': {'field': 'query', 'sort': names[1:]},
                        'encoding': {
                            'color': {
                                'field': 'name',
                                'scale': {'domain': TYPES, 'range': [colors[t].lower() for t in TYPES]},
                                'legend': {'title': 'syri'},
                            }
                        },
                    }
                ],
            }
        )
    view = {
        'type': 'LinearSyntenyView',
        'views': [{'assembly': n} for n in names],
        'tracks': ['syri'],
        'encoding': {'color': syri_color, 'opacity': opacity},
        **({'filter': [{'field': 'length', 'gte': min_size}]} if min_size > 0 else {}),
        'mark': {'interpolate': 'bump'},
        'render': {'antialias': False},
        'collapseEmptyRows': True,
        'levelHeights': [150] * (len(names) - 1),
    }
    return {
        '$schema': 'https://jbrowse.org/jb2/schema/v5/config.json',
        'assemblies': [
            {
                'name': n,
                'sequence': {
                    'type': 'ReferenceSequenceTrack',
                    'trackId': f'{n}-ReferenceSequenceTrack',
                    'adapter': {'type': 'ChromSizesAdapter', 'uri': quote(f'{n}.chrom.sizes')},
                },
            }
            for n in names
        ],
        'tracks': tracks,
        'defaultSession': {'name': 'SyRI regions', 'views': [view]},
    }


def parse_args(argv):
    parser = argparse.ArgumentParser(
        prog='syri2jbrowse',
        description=(
            "Write a JBrowse 2 config showing SyRI's syntenic, inverted, translocated and "
            'duplicated regions between genomes. Takes the inputs plotsr takes.'
        ),
    )
    parser.add_argument(
        '--sr',
        action='append',
        default=[],
        metavar='FILE',
        help='syri.out (or plotsr BEDPE) of one neighbouring pair: the first --sr compares genomes 1 and 2, the next 2 and 3, as plotsr reads them',
    )
    parser.add_argument(
        '--pair',
        action='append',
        default=[],
        nargs=3,
        metavar=('REF', 'QRY', 'FILE'),
        help="any other pair, named by genome: give one for each genome against the first, and JBrowse draws every genome as lanes in the first one's coordinates",
    )
    parser.add_argument('--genomes', required=True, help="plotsr's genomes file: <file>\\t<name>[\\t<tags>], ft:cl marking a chromosome-length file")
    parser.add_argument('--cfg', help="plotsr's config file, read for syncol, invcol, tracol, dupcol and alpha")
    parser.add_argument('-s', '--min-size', type=int, default=10000, help='the stacked view hides regions shorter than this, syntenic ones too, which plotsr -s keeps (default 10000; 0 shows all)')
    parser.add_argument('-o', '--out', default='syri_jbrowse', help='output directory (default syri_jbrowse)')
    parser.add_argument('--version', action='version', version=__version__)
    return parser.parse_args(argv)


def read_pairs(args, names):
    if len(args.sr) != len(names) - 1 and args.sr:
        sys.exit(f'{len(names)} genomes take {len(names) - 1} --sr files, one per neighbouring pair; got {len(args.sr)}')
    for pair in args.pair:
        for n in pair[:2]:
            if n not in names:
                sys.exit(f'--pair names {n}, which {args.genomes} does not list')
    pairs = [(names[i], names[i + 1], path) for i, path in enumerate(args.sr)] + [tuple(p) for p in args.pair]
    if not pairs:
        sys.exit('give at least one --sr or --pair')
    seen = set()
    for ref, qry, _ in pairs:
        if ref == qry:
            sys.exit(f'{ref} is paired with itself')
        if frozenset((ref, qry)) in seen:
            sys.exit(f'{ref} and {qry} are given twice')
        seen.add(frozenset((ref, qry)))
    return pairs


def main(argv=None):
    args = parse_args(argv)
    genomes = read_genomes(args.genomes)
    names = [g['name'] for g in genomes]
    reference = names[0]
    pairs = read_pairs(args, names)
    cfg = read_cfg(args.cfg)
    colors = {t: cfg[COLOR_KEY[t]] for t in TYPES}
    lengths = {g['name']: chrom_lengths(g) for g in genomes}
    runs = [(ref, qry, read_regions(path)) for ref, qry, path in pairs]
    for ref, qry, found in runs:
        check_chromosomes(ref, qry, found, lengths)

    os.makedirs(args.out, exist_ok=True)
    for name, table in lengths.items():
        with open(os.path.join(args.out, f'{name}.chrom.sizes'), 'w') as fh:
            fh.writelines(f'{chrom}\t{size}\n' for chrom, size in table.items())
    with open(os.path.join(args.out, 'syri.paf'), 'w') as fh:
        for ref, qry, found in runs:
            fh.writelines(paf_line(r, ref, qry, lengths, colors) for r in found)
            print(f'{ref} vs {qry}: {len(found)} regions', file=sys.stderr)
    on_reference = sorted(
        ((r, qry) for ref, qry, found in runs if ref == reference for r in found),
        key=lambda item: item[0]['ref'],
    )
    if on_reference:
        with open(os.path.join(args.out, 'syri_regions.bed'), 'w') as fh:
            fh.write('#' + '\t'.join(BED_COLUMNS) + '\n')
            fh.writelines(bed_line(r, qry, colors) for r, qry in on_reference)

    lanes = {qry for ref, qry, _ in runs if ref == reference} >= set(names[1:])
    with open(os.path.join(args.out, 'config.json'), 'w') as fh:
        json.dump(config(names, colors, cfg['alpha'], lanes, bool(on_reference), args.min_size), fh, indent=2)
        fh.write('\n')
    print(f'wrote {os.path.join(args.out, "config.json")}', file=sys.stderr)
