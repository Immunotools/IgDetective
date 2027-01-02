"""Runs IgDetective on a small genome cut from the annotated human IG/TR loci (NCBI NG_ records).
Usage, from the main folder: python -m unittest discover tests"""
import gzip, os, shutil, subprocess, sys, tempfile, unittest
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'tests', 'data')
os.chdir(ROOT)
sys.path[:0] = [ROOT, os.path.join(ROOT, 'py')]
import run_iterative_igdetective as igdetective
import j_genes
import shared_genes
import clean_finished_runs
import v_protein_search
import locus_boundaries_refiner
import extract_aligned_genes as gene_finding

LOCI = ['IGH', 'IGK', 'IGL', 'TRA', 'TRB', 'TRG', 'TRD']

def run(folder, name, change = str):
    fasta, out = os.path.join(folder, name + '.fa'), os.path.join(folder, name)
    with gzip.open(os.path.join(DATA, 'mini_genome.fa.gz'), 'rt') as h, open(fasta, 'w') as o:
        o.writelines(l if l[0] == '>' else change(l) for l in h)
    igdetective.main(fasta, out, os.path.join(DATA, 'refs'), keep_files = True)
    df = pd.concat([pd.read_csv(os.path.join(out, 'combined_genes_' + l + '.txt'), sep = '\t', dtype = {'Contig' : str}) for l in LOCI])
    return df.reset_index(drop = True)

def count_found(genes, truth, locus, gene_type):
    found = genes.loc[(genes.Locus == locus) & (genes.GeneType == gene_type)]
    t = truth.loc[(truth.locus == locus) & (truth.type == gene_type) & (truth.functional == 1)]
    n = 0
    for g in t.itertuples():
        ends = found.Pos + found.Sequence.str.len()
        same = found.Contig == g.contig.replace('|', '_')
        n += bool((same & (ends.clip(upper = g.end) - found.Pos.clip(lower = g.start) > 5)).any())
    return n

class MiniGenome(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.genes = run(cls.tmp.name, 'upper')
        cls.truth = pd.read_csv(os.path.join(DATA, 'mini_genes.tsv'), sep = '\t')
        with gzip.open(os.path.join(DATA, 'mini_genome.fa.gz'), 'rt') as h:
            cls.genome = {r.id.replace('|', '_') : str(r.seq) for r in SeqIO.parse(h, 'fasta')}

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_positions_are_0_based_gene_starts(self):
        for g in self.genes.itertuples():
            seq = self.genome[g.Contig][g.Pos : g.Pos + len(g.Sequence)]
            self.assertEqual(seq if g.Strand == '+' else str(Seq(seq).reverse_complement()), g.Sequence, (g.Locus, g.GeneType, g.Pos))

    def test_soft_masked_genome_gives_the_same_genes(self):
        pd.testing.assert_frame_equal(self.genes, run(self.tmp.name, 'lower', str.lower))

    def test_finish(self):
        # a D gene without a sequence, as earlier versions could write, and a run that stopped before the last steps
        out = os.path.join(self.tmp.name, 'upper')
        files = [os.path.join(out, 'combined_genes_' + l + '.txt') for l in LOCI] + [os.path.join(out, 'refined_ig_loci', 'summary.csv')]
        before = [open(f).read() for f in files]
        d_file = os.path.join(out, 'denovo_search', 'predicted_genes_TRB', 'genes_D.tsv')
        d_genes = pd.read_csv(d_file, sep = '\t')
        empty = d_genes.iloc[ : 1].copy()
        empty['gene sequence'] = ''
        pd.concat([d_genes, empty]).to_csv(d_file, sep = '\t', index = False)
        for f in files:
            os.remove(f)
        # an unfinished run is not cleaned
        clean_finished_runs.main([out], True)
        self.assertTrue(os.path.exists(d_file))
        igdetective.FinishRun(os.path.join(self.tmp.name, 'upper.fa'), out, keep_files = True)
        self.assertEqual([open(f).read() for f in files], before)
        # only the intermediate files are removed, and only if this is asked for
        list_files = lambda : {os.path.relpath(os.path.join(d, f), out) for d, _, names in os.walk(out) for f in names}
        all_files = list_files()
        clean_finished_runs.main([out], False)
        self.assertEqual(list_files(), all_files)
        clean_finished_runs.main([out], True)
        self.assertEqual(list_files(), {f for f in all_files if f.split(os.sep)[0] not in ['initial_alignments', 'iterative_search', 'denovo_search']})
        self.assertNotEqual(list_files(), all_files)
        # nothing happens to a run that is finished and cleaned
        igdetective.FinishRun(os.path.join(self.tmp.name, 'upper.fa'), out)
        self.assertEqual([open(f).read() for f in files], before)

    def test_genes_found(self):
        least = {('IGH', 'J') : 6, ('IGK', 'J') : 5, ('IGL', 'J') : 7, ('TRA', 'J') : 57, ('TRB', 'J') : 13, ('TRG', 'J') : 5, ('TRB', 'D') : 1}
        for (locus, gene_type), n in least.items():
            self.assertGreaterEqual(count_found(self.genes, self.truth, locus, gene_type), n, (locus, gene_type))

    def test_j_genes_match_annotated_ones(self):
        for g in self.genes.loc[(self.genes.GeneType == 'J') & (self.genes.Locus != 'TRG')].itertuples():
            t = self.truth.loc[(self.truth.locus == g.Locus) & (self.truth.type == 'J') & (self.truth.start < g.Pos + len(g.Sequence)) & (self.truth.end > g.Pos)]
            self.assertEqual(len(t), 1, (g.Locus, g.Pos))

class CattleIGHJ(unittest.TestCase):
    # two clusters of six genes in KT723008; IMGT lists IGHJ1-4, 1-6 and 2-4 as functional
    def test_genes(self):
        model = j_genes.LoadModels()['IGH']
        found = dict()
        for r in SeqIO.parse(os.path.join(DATA, 'cattle_ighj.fa'), 'fasta'):
            shift = int(r.id.split('_')[1])
            for g in j_genes.FindJGenes(r.seq, model):
                found[g['start'] + shift] = g['productive']
        self.assertEqual(found, {320133 : False, 320663 : False, 320976 : True, 321888 : True,      # 1-1, 1-3, 1-4, 1-6
                                 508947 : False, 509475 : False, 509755 : True, 510668 : False})    # 2-1, 2-3, 2-4, 2-6

class DGenes(unittest.TestCase):
    # the ultralong D gene of cattle IGH (154 bp) with its neighbour, and a human D gene within a longer one that uses the same RSS
    def test_long_and_nested_genes(self):
        with tempfile.TemporaryDirectory() as d:
            subprocess.run([sys.executable, 'py/IGDetective.py', '-i', os.path.join(DATA, 'd_genes.fa'), '-o', d, '-l', 'IGH', '-g', 'd',
                            '--ref_dir', os.path.join(DATA, 'refs')], check = True, stdout = subprocess.DEVNULL)
            found = pd.read_csv(os.path.join(d, 'genes_D.tsv'), sep = '\t')
        rows = [['D', g[0], g[1], g[2], g[3]] for g in found[['reference contig', 'start of gene', 'strand', 'gene sequence']].itertuples(index = False)]
        rows += [['J', c, 5000, '+', 'ACGT'] for c in set(found['reference contig'])]
        # the last step gives each gene once, on the strand of the J genes, and keeps nested genes
        genes = shared_genes.OrientDGenes(pd.DataFrame(rows, columns = ['GeneType', 'Contig', 'Pos', 'Strand', 'Sequence']))
        genes = genes.loc[genes['GeneType'] == 'D']
        self.assertEqual(set(genes['Strand']), {'+'})
        self.assertEqual(sorted(zip(genes['Contig'], genes['Pos'], genes['Sequence'].str.len())),
                         [('cattle_CM212439.1', 131, 154), ('cattle_CM212439.1', 695, 58), ('human_IGH', 120, 14), ('human_IGH', 120, 160), ('human_IGH', 249, 31)])

class SharedGenes(unittest.TestCase):
    def test_human_trdv_genes(self):
        # annotated human V genes: only TRDV genes belong to TRD, TRAV/DV genes to TRA
        genes = {r.id.split('_')[1] : str(r.seq) for r in SeqIO.parse(os.path.join(DATA, 'tra_trd_v_genes.fa'), 'fasta')}
        classifier = shared_genes.VGeneClassifier()
        self.assertEqual({g for g in genes if classifier.IsTRD(genes[g])}, {g for g in genes if g.upper().startswith('TRDV')})

    def test_tables(self):
        genes = {r.id.split('_')[1] : str(r.seq) for r in SeqIO.parse(os.path.join(DATA, 'tra_trd_v_genes.fa'), 'fasta')}
        table = lambda rows : pd.DataFrame(rows, columns = ['GeneType', 'Contig', 'Pos', 'Strand', 'Sequence'])
        shared = [('V', 'c', 1000, '+', genes['TRAV21']), ('V', 'c', 5000, '+', genes['TRDV1'])]
        tra, trd = shared_genes.SplitTRAandTRD(table(shared + [('V', 'c', 9000, '+', genes['TRAV38-1'])]), table(shared + [('V', 'd', 1000, '+', genes['TRDV2'])]))
        self.assertEqual(list(tra.Pos), [1000, 9000])
        self.assertEqual(list(trd.Contig + trd.Pos.astype(str)), ['c5000', 'd1000'])
        d_genes = table([('D', 'c', 100, '+', 'ACGTACGTAC'), ('D', 'c', 100, '-', 'GTACGTACGT'), ('D', 'c', 300, '+', 'ACGTACGTAC'), ('J', 'c', 900, '-', 'ACGT')])
        d_genes = shared_genes.OrientDGenes(d_genes)
        self.assertEqual(list(zip(d_genes.Pos, d_genes.Strand, d_genes.Sequence)), [(100, '-', 'GTACGTACGT'), (300, '-', 'GTACGTACGT'), (900, '-', 'ACGT')])

@unittest.skipIf(shutil.which('diamond') is None, 'diamond is not installed')
class ProteinSearch(unittest.TestCase):
    def test_annotated_genes(self):
        # human loci against the reference genes of tests/data/refs
        truth = pd.read_csv(os.path.join(DATA, 'mini_genes.tsv'), sep = '\t')
        with gzip.open(os.path.join(DATA, 'mini_genome.fa.gz'), 'rt') as h:
            genome = {r.id : str(r.seq) for r in SeqIO.parse(h, 'fasta')}
        for locus in ['IGH', 'IGK', 'TRA', 'TRB']:
            t = truth.loc[(truth.locus == locus) & (truth.type == 'V')]
            contigs = sorted(set(t.contig))
            refs = [os.path.join(DATA, 'refs', f) for f in sorted(os.listdir(os.path.join(DATA, 'refs'))) if f.split('.')[0] in [locus + 'V'] + (['TRDV'] if locus == 'TRA' else [])]
            with tempfile.TemporaryDirectory() as d:
                found = v_protein_search.FindVGenes([genome[c].lower() for c in contigs], refs, d)
            for c, genes in zip(contigs, found):
                same = lambda a, g : min(a.end, g['start'] + len(g['sequence'])) - max(a.start, g['start']) > 150
                functional = [a for a in t.itertuples() if a.contig == c and a.functional == 1]
                self.assertGreaterEqual(sum(any(same(a, g) for g in genes) for a in functional), {'IGK' : 2}.get(locus, 1), locus)
                for g in genes:
                    seq = genome[c][g['start'] : g['start'] + len(g['sequence'])]
                    self.assertEqual(seq if g['strand'] == '+' else str(Seq(seq).reverse_complement()), g['sequence'])

    def test_added_genes(self):
        genes = {r.id.split('_')[1] : str(r.seq) for r in SeqIO.parse(os.path.join(DATA, 'tra_trd_v_genes.fa'), 'fasta')}
        columns = ['GeneType', 'Contig', 'Pos', 'Strand', 'Sequence', 'Productive', 'Locus']
        tables = {l : pd.DataFrame([], columns = columns) for l in LOCI}
        tables['TRA'] = pd.DataFrame([['V', 'c', 1000, '+', genes['TRAV21'], True, 'TRA']], columns = columns)
        new = pd.DataFrame([['V', 'c', 1003, '+', genes['TRAV21'][3 : ], True, 'TRA', 200], ['V', 'c', 5000, '+', genes['TRDV1'], True, 'TRA', 200],
                            ['V', 'c', 9000, '+', genes['TRAV2'], True, 'TRA', 200], ['V', 'c', 9000, '+', genes['TRAV2'], True, 'TRB', 50]], columns = columns + ['Score'])
        tables = shared_genes.AddProteinGenes(tables, new)
        self.assertEqual({l : list(t.Pos) for l, t in tables.items() if len(t) != 0}, {'TRA' : [1000, 9000], 'TRD' : [5000]})

class VGenePlaces(unittest.TestCase):
    def test_hit_upstream_of_the_gene(self):
        # hits up to 400 bp upstream of a gene must not cut off its end
        group = gene_finding.GroupPositions([1000, 1250, 1400, 1401, 5000], 400)
        self.assertEqual(group, [[1000, 1400], [1401, 1401], [5000, 5000]])

class LocusPieces(unittest.TestCase):
    def test_far_j_genes(self):
        ranges = lambda genes : locus_boundaries_refiner.ComputeRanges([p for p, t in genes], [t for p, t in genes])
        v = [(1000000, 'V'), (1100000, 'V'), (1200000, 'V')]
        self.assertEqual(ranges(v + [(1700000, 'J'), (1700500, 'J')]), [(0, 4)])
        self.assertEqual(ranges([(400000, 'J'), (400500, 'J')] + v), [(0, 4)])
        self.assertEqual(ranges([(400000, 'J')] + v), [(1, 3)])   # a single J gene
        self.assertEqual(ranges(v + [(2300000, 'J'), (2300500, 'J')]), [(0, 2), (3, 4)])
        self.assertEqual(ranges(v + [(1700000, 'V'), (1700500, 'J')]), [(0, 2), (3, 4)])
        self.assertEqual(ranges(v + [(1700000, 'D'), (1800000, 'J'), (1800500, 'J')]), [(0, 5)])
        self.assertEqual(ranges(v + [(1700000, 'D')]), [(0, 2)])

class ReferenceGenes(unittest.TestCase):
    # V genes with a piece of a repeat give calls on the other copies of the repeat
    def test_no_alu(self):
        alu = 'GGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGGCGGGCGGATCACGAGGTCAGGAGATCGAGACCATCCTG'
        kmers = {alu[i : i + 16] for i in range(len(alu) - 15)}
        ref_dir = os.path.join('datafiles', 'mammal_reference_genes')
        for f in os.listdir(ref_dir):
            for r in SeqIO.parse(os.path.join(ref_dir, f), 'fasta'):
                for seq in [str(r.seq).upper(), str(r.seq.upper().reverse_complement())]:
                    self.assertFalse(any(seq[i : i + 16] in kmers for i in range(len(seq) - 15)), r.id)

class ContigNames(unittest.TestCase):
    def test_similar_names(self):
        with tempfile.TemporaryDirectory() as d:
            for f in ['IGH_SUPER_24.fasta', 'IGH,TRA_SUPER_2.fasta', 'SUPER_2_IGHV.fasta', 'SUPER_2_IG.fasta']:
                open(os.path.join(d, f), 'w').close()
            for contig, f in [('SUPER_2', 'IGH,TRA_SUPER_2.fasta'), ('SUPER_24', 'IGH_SUPER_24.fasta')]:
                self.assertEqual(os.path.basename(igdetective.GetFastaID(d, contig, 'IGH')), f)

if __name__ == '__main__':
    unittest.main()
