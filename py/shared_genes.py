"""Combines the gene tables of the loci and removes genes that are listed twice: V genes found with both TRA and TRD references, and D genes found on both strands."""
import os

import pandas as pd
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from Bio.Seq import Seq

# human and mouse V proteins of NG_001332.3 and NG_007044.1, called by gene names
PROTEINS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'datafiles', 'tra_trd_v_proteins.fa')
MIN_OVERLAP = 100

def Overlap(gene1, gene2):
    return min(gene1.Pos + len(gene1.Sequence), gene2.Pos + len(gene2.Sequence)) - max(gene1.Pos, gene2.Pos)

class VGeneClassifier:
    def __init__(self, filename = PROTEINS):
        self.proteins = [(r.id.split('_')[1].upper().startswith('TRDV'), str(r.seq)) for r in SeqIO.parse(filename, 'fasta')]
        self.aligner = Align.PairwiseAligner()
        self.aligner.mode = 'local'
        self.aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
        self.aligner.open_gap_score = -11
        self.aligner.extend_gap_score = -1

    # TRAV/DV genes count as TRA
    def IsTRD(self, seq):
        frames = [str(Seq(seq[i : len(seq) - (len(seq) - i) % 3]).translate()) for i in range(3)]
        best = {True : 0, False : 0}
        for is_trd, protein in self.proteins:
            best[is_trd] = max([best[is_trd]] + [self.aligner.score(f, protein) for f in frames if f != ''])
        return best[True] > best[False]

# V genes in both tables stay only in the table of the locus whose human or mouse gene is the closest; the other genes are kept
def SplitTRAandTRD(tra_df, trd_df):
    classifier = VGeneClassifier()
    drop_tra, drop_trd = set(), set()
    tra_genes = {contig : list(df.itertuples()) for contig, df in tra_df.loc[tra_df['GeneType'] == 'V'].groupby('Contig')}
    for trd_gene in trd_df.loc[trd_df['GeneType'] == 'V'].itertuples():
        shared = [g for g in tra_genes.get(trd_gene.Contig, []) if Overlap(g, trd_gene) >= MIN_OVERLAP]
        if len(shared) == 0:
            continue
        if classifier.IsTRD(trd_gene.Sequence):
            drop_tra.update(g.Index for g in shared)
        else:
            drop_trd.add(trd_gene.Index)
    return tra_df.drop(index = sorted(drop_tra)), trd_df.drop(index = sorted(drop_trd))

# the RSSs of a D gene look alike on both strands, so D genes are given on the strand of the closest J (or V) gene, each once;
# only D genes at exactly the same place are the same gene, nested and overlapping ones are all kept
def OrientDGenes(df):
    df = df.copy()
    drop, kept = set(), []
    for gene in df.loc[df['GeneType'] == 'D'].itertuples():
        for gene_type in ['J', 'V']:
            others = df.loc[(df['GeneType'] == gene_type) & (df['Contig'] == gene.Contig)]
            if len(others) != 0:
                strand = others.loc[(others['Pos'] - gene.Pos).abs().idxmin(), 'Strand']
                if strand != gene.Strand:
                    df.loc[gene.Index, 'Strand'] = strand
                    df.loc[gene.Index, 'Sequence'] = str(Seq(gene.Sequence).reverse_complement())
                break
        place = (gene.Contig, gene.Pos, len(gene.Sequence))
        if place in kept:
            drop.add(gene.Index)
        kept.append(place)
    return df.drop(index = sorted(drop))

# V genes of the protein search that overlap no V gene of any locus are added to the table of their locus
def AddProteinGenes(genes, protein_genes):
    genes = dict(genes)
    known = dict()
    for df in genes.values():
        for g in df.loc[df['GeneType'] == 'V'].itertuples():
            known.setdefault(g.Contig, []).append(g)
    classifier, new_rows = VGeneClassifier(), dict()
    for g in protein_genes.sort_values('Score', ascending = False, kind = 'stable').itertuples():
        if any(Overlap(g, k) > 0 for k in known.get(g.Contig, [])):
            continue
        known.setdefault(g.Contig, []).append(g)
        locus = 'TRD' if g.Locus == 'TRA' and classifier.IsTRD(g.Sequence) else g.Locus
        new_rows.setdefault(locus, []).append([g.GeneType, g.Contig, g.Pos, g.Strand, g.Sequence, g.Productive, locus])
    for locus, rows in new_rows.items():
        print('# ' + locus + 'V genes added by the protein search: ' + str(len(rows)))
        rows = pd.DataFrame(rows, columns = ['GeneType', 'Contig', 'Pos', 'Strand', 'Sequence', 'Productive', 'Locus'])
        genes[locus] = pd.concat([genes[locus], rows]).sort_values(by = ['Contig', 'Pos'], ignore_index = True)
    return genes
