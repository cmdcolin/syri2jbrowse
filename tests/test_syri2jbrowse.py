import gzip
import json
import os
import tempfile
import unittest

from syri2jbrowse import main

# Two rows SyRI writes per region: the parent (column 10 '-') and an
# alignment under it, which is skipped, as is a NOTAL row's '-' coordinates.
# Coordinates are 1-based, inclusive; an inverted alignment's query runs end
# to start.
A_B = """\
Chr1\t1\t1000\t-\t-\tChr1\t1\t1000\tSYN1\t-\tSYN\t-
Chr1\t1\t1000\t-\t-\tChr1\t1\t1000\tSYNAL1\tSYN1\tSYNAL\t-
Chr1\t1001\t3000\t-\t-\tChr1\t1001\t3000\tINV1\t-\tINV\t-
Chr1\t1001\t3000\t-\t-\tChr1\t3000\t1001\tINVAL1\tINV1\tINVAL\t-
Chr1\t3001\t3001\tA\tT\tChr1\t3001\t3001\tSNP1\tINV1\tSNP\t-
-\t-\t-\t-\t-\tChr1\t4001\t5000\tNOTAL1\t-\tNOTAL\t-
"""
# plotsr's BEDPE, whose starts are 0-based, and which spells a translocation TRA
B_C = 'Chr1\t1\t1000\tChr2\t11\t1010\tTRA\n'
A_C = 'Chr1\t1\t4000\tChr1\t1\t4000\tSYN\n'


class Syri2JbrowseTest(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        d = self.dir.name
        files = {
            'A.chrlen': 'Chr1 5000\n',
            'B.chrlen': 'Chr1\t5000\n',
            'C.chrlen': 'Chr1\t5000\nChr2\t2000\n',
            'genomes.txt': '#file\tname\ttags\nA.chrlen\tA\tft:cl\nB.chrlen\tB\tft:cl;lw:1.5\nC.chrlen\tC\tft:cl\n',
            'A_Bsyri.out': A_B,
            'B_C.bedpe': B_C,
            'A_C.bedpe': A_C,
            'base.cfg': '## COLOURS\nsyncol:#DEDEDE          ## grey\ninvcol:#FFA500\nsynlwd:0\nalpha:0.5\n',
        }
        for name, text in files.items():
            self.write(name, text)
        self.out = os.path.join(d, 'out')

    def tearDown(self):
        self.dir.cleanup()

    def write(self, name, text):
        with open(self.path(name), 'w') as fh:
            fh.write(text)

    def path(self, name):
        return os.path.join(self.dir.name, name)

    def run_tool(self, *extra):
        main(
            [
                '--genomes', self.path('genomes.txt'),
                '--sr', self.path('A_Bsyri.out'),
                '--sr', self.path('B_C.bedpe'),
                '-o', self.out,
                *extra,
            ]
        )
        with open(os.path.join(self.out, 'config.json')) as fh:
            return json.load(fh)

    def paf(self):
        with open(os.path.join(self.out, 'syri.paf')) as fh:
            return [line.rstrip('\n').split('\t') for line in fh]

    def bed(self):
        with open(os.path.join(self.out, 'syri_regions.bed')) as fh:
            return [line.split('\t') for line in fh.read().splitlines()[1:]]

    def test_regions_become_half_open_paf_records(self):
        self.run_tool()
        rows = self.paf()
        self.assertEqual(
            [r[:9] + r[12:13] for r in rows],
            [
                ['B#1#Chr1', '5000', '0', '1000', '+', 'A#1#Chr1', '5000', '0', '1000', 'syri:Z:SYN'],
                ['B#1#Chr1', '5000', '1000', '3000', '-', 'A#1#Chr1', '5000', '1000', '3000', 'syri:Z:INV'],
                ['C#1#Chr2', '2000', '11', '1010', '+', 'B#1#Chr1', '5000', '1', '1000', 'syri:Z:TRANS'],
            ],
        )
        self.assertEqual(rows[1][13], 'color:Z:#FFA500')

    def test_two_genomes_read_by_their_pansn_names(self):
        self.write('genomes.txt', 'A.chrlen\tA\tft:cl\nB.chrlen\tB\tft:cl\n')
        main(['--genomes', self.path('genomes.txt'), '--sr', self.path('A_Bsyri.out'), '-o', self.out])
        with open(os.path.join(self.out, 'config.json')) as fh:
            adapter = json.load(fh)['tracks'][0]['adapter']
        self.assertEqual(adapter['type'], 'PAFAdapter')
        self.assertEqual(adapter['assemblyNameToPanSN'], {'A': 'A', 'B': 'B'})

    def test_three_genomes_read_by_name_without_a_mapping(self):
        adapter = self.run_tool()['tracks'][0]['adapter']
        self.assertEqual(adapter['type'], 'PAFAdapter')
        self.assertNotIn('assemblyNameToPanSN', adapter)

    def test_a_plotsr_config_recolors(self):
        view = self.run_tool('--cfg', self.path('base.cfg'))['defaultSession']['views'][0]
        self.assertEqual(self.paf()[0][13], 'color:Z:#DEDEDE')
        self.assertEqual(view['encoding']['opacity'], 0.5)

    def test_a_color_plotsr_rejects_keeps_the_default(self):
        self.write('bad.cfg', 'syncol:#GGGGGG\ninvcol:#F80\n')
        self.run_tool('--cfg', self.path('bad.cfg'), '--pair', 'A', 'C', self.path('A_C.bedpe'))
        self.assertEqual([r[8] for r in self.bed()], ['204,204,204', '204,204,204', '255,136,0'])

    def test_alpha_is_an_opacity(self):
        self.write('nan.cfg', 'alpha:nan\n')
        with self.assertRaises(SystemExit):
            self.run_tool('--cfg', self.path('nan.cfg'))

    def test_a_named_color_leaves_the_bed_row_uncolored(self):
        self.write('named.cfg', 'syncol:grey\n')
        self.run_tool('--cfg', self.path('named.cfg'), '--pair', 'A', 'C', self.path('A_C.bedpe'))
        self.assertEqual(self.paf()[0][13], 'color:Z:grey')
        self.assertEqual(self.bed()[0][8], '0')

    def test_lanes_need_every_genome_against_the_first(self):
        config = self.run_tool()
        self.assertNotIn('displays', config['tracks'][0])
        config = self.run_tool('--pair', 'A', 'C', self.path('A_C.bedpe'))
        self.assertEqual(config['tracks'][0]['displays'][0]['rows'], {'sort': ['B', 'C']})

    def test_reference_rows_name_their_genome(self):
        config = self.run_tool('--pair', 'A', 'C', self.path('A_C.bedpe'))
        self.assertEqual([(r[1], r[3], r[9]) for r in self.bed()], [('0', 'SYN', 'B'), ('1', 'SYN', 'C'), ('1000', 'INV', 'B')])
        color = config['tracks'][1]['displays'][0]['encoding']['color']
        self.assertEqual(color['scale']['domain'], ['SYN', 'INV', 'TRANS', 'INVTR', 'DUP', 'INVDP'])
        self.assertEqual(color['scale']['range'][2], color['scale']['range'][3])

    def test_the_stack_hides_short_regions_as_plotsr_does(self):
        view = self.run_tool()['defaultSession']['views'][0]
        self.assertEqual(view['filter'], [{'field': 'length', 'gte': 10000}])
        view = self.run_tool('-s', '0')['defaultSession']['views'][0]
        self.assertNotIn('filter', view)

    def test_one_sr_per_neighbouring_pair(self):
        with self.assertRaises(SystemExit):
            main(['--genomes', self.path('genomes.txt'), '--sr', self.path('A_Bsyri.out'), '-o', self.out])

    def test_a_pair_is_given_once(self):
        for pair in (['B', 'A'], ['A', 'A']):
            with self.assertRaises(SystemExit):
                self.run_tool('--pair', *pair, self.path('A_C.bedpe'))

    def test_nothing_is_written_when_a_region_is_off_its_genome(self):
        for row in ('Chr9\t1\t1000\tChr2\t11\t1010\tTRA\n', 'Chr1\t1\t1000\tChr2\t11\t2010\tTRA\n'):
            self.write('B_C.bedpe', row)
            with self.assertRaises(SystemExit):
                self.run_tool()
            self.assertFalse(os.path.exists(self.out))

    def test_a_fasta_is_measured_without_its_index(self):
        with gzip.open(self.path('A.fa.gz'), 'wt') as fh:
            fh.write('>Chr1 first\n' + 'ACGT' * 1000 + '\n' + 'A' * 1000 + '\n')
        self.write('genomes.txt', 'A.fa.gz\tA\nB.chrlen\tB\tft:cl\nC.chrlen\tC\tft:cl\n')
        self.run_tool()
        with open(os.path.join(self.out, 'A.chrom.sizes')) as fh:
            self.assertEqual(fh.read(), 'Chr1\t5000\n')


if __name__ == '__main__':
    unittest.main()
