"""Picks the reference genes that share the most k-mers with a sequence, so that only those have to be aligned."""
import numpy as np

K = 7
MAX_GENES = 100

CODE = np.full(256, -1, np.int64)
for i, base in enumerate('ACGT'):
    CODE[ord(base)] = i
    CODE[ord(base.lower())] = i

def KmerSet(seq):
    codes = CODE[np.frombuffer(str(seq).encode(), np.uint8)]
    if len(codes) < K:
        return np.zeros(0, np.int64)
    windows = np.lib.stride_tricks.sliding_window_view(codes, K)
    windows = windows[(windows >= 0).all(axis = 1)]
    return np.unique(windows @ (4 ** np.arange(K)))

class SimilarGenes:
    def __init__(self, gene_seqs, max_genes = MAX_GENES):
        self.num_genes = len(gene_seqs)
        self.max_genes = max_genes
        if self.num_genes <= max_genes:
            return
        self.has_kmer = np.zeros((4 ** K, self.num_genes), bool)
        self.num_kmers = np.ones(self.num_genes)
        for i, seq in enumerate(gene_seqs):
            kmers = KmerSet(seq)
            self.has_kmer[kmers, i] = True
            self.num_kmers[i] = max(1, len(kmers))

    # indices of the most similar genes for each sequence, in the order of the reference file
    # the sequences compete with each other, e.g. the two strands of a fragment
    def Select(self, seqs):
        if self.num_genes <= self.max_genes:
            return [list(range(self.num_genes)) for seq in seqs]
        shares = np.concatenate([self.has_kmer[KmerSet(seq)].sum(axis = 0) / self.num_kmers for seq in seqs])
        best = np.sort(np.argsort(-shares, kind = 'stable')[ : self.max_genes])
        return [[int(i) - s * self.num_genes for i in best if i // self.num_genes == s] for s in range(len(seqs))]
