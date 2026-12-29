"""Removes V genes that are listed twice because they were found with both TRA and TRD references."""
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
