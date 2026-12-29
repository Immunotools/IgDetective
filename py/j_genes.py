"""Finds J genes with a scoring model instead of lists of valid RSS motifs.

A J gene is scored as one unit: nonamer, spacer, heptamer, the start of FR4 (from the F/W-G-X-G motif) and the splice
donor. Scores are log-odds in bits. The matrices in datafiles/j_gene_model.json (columns A, C, G, T, other) come from
human J genes and were refitted on other mammals; mouse was left out. Cutoff 24 was reached once in 1.9 Gb of reversed
sequence. J genes without F/W-G-X-G can be missed. TRD J genes are reported with the TRA ones.
The model was made for mammals.
"""
import json
import os
import re

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq

MODEL_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'datafiles', 'j_gene_model.json')
MIN_SCORE = 24.
MIN_RSS_SCORE = -1.         # any candidate
MIN_HEPTAMER_SCORE = -9.    # low, so that genes with a broken heptamer are found and reported as not productive
MIN_PRODUCTIVE_RSS = 6.01   # J genes called productive
FR4_LENGTHS = (31, 34, 37)  # from the F/W codon to the splice donor
MAX_FR4_OFFSET = 52         # from the heptamer to the F/W codon
LEFT, RIGHT = 45, 60        # bases needed before and after the start of a gene
NONE = -99.

CODE = np.full(256, 4, np.uint8)
for i, base in enumerate('ACGT'):
    CODE[ord(base)] = i

def LoadModels(filename = MODEL_FILE):
    with open(filename) as h:
        models = json.load(h)
    for m in models.values():
        for part in ['heptamer', 'nonamer', 'fr4', 'donor']:
            m[part] = np.array(m[part], np.float32)
    return models

# score of the matrix at each position of the sequence; the ends that it does not fit in get NONE
def MatrixScores(codes, matrix):
    scores = np.full(len(codes), NONE, np.float32)
    n = len(codes) - len(matrix) + 1
    if n > 0:
        scores[ : n] = sum(matrix[i][codes[i : i + n]] for i in range(len(matrix)))
    return scores

# values[i + offset] for each i, NONE beyond the ends
def Shift(values, offset):
    res = np.full(len(values), NONE, np.float32)
    if offset >= 0:
        res[ : max(0, len(values) - offset)] = values[offset : ]
    else:
        res[-offset : ] = values[ : offset]
    return res

def BestOf(options):
    best, index = options[0].copy(), np.zeros(len(options[0]), np.int16)
    for i in range(1, len(options)):
        better = options[i] > best
        best[better] = options[i][better]
        index[better] = i
    return best, index

# J genes on the given strand of the sequence as dictionaries; start is the first base after the heptamer
def FindOnStrand(seq, model):
    codes = CODE[np.frombuffer(seq.encode(), np.uint8)]
    n = len(codes)
    if n < LEFT + RIGHT:
        return []
    # FR4 and splice donor, by the position of the F/W codon
    donor = MatrixScores(codes, model['donor'])
    expected = model['fr4_length']
    donor_score, length_idx = BestOf([Shift(donor, l - 3) - (0. if expected in (None, l) else 3.) for l in FR4_LENGTHS])
    core = MatrixScores(codes, model['fr4']) + donor_score
    core[MatrixScores(codes, model['fr4'][ : 12]) < 1.5] = NONE
    core[max(0, n - 45) : ] = NONE
    # RSS, by the start of the gene
    heptamer = Shift(MatrixScores(codes, model['heptamer']), -7)
    nonamer = MatrixScores(codes, model['nonamer'])
    spacers = [model['spacer'], model['spacer'] - 1, model['spacer'] + 1]
    nonamer_score, spacer_idx = BestOf([Shift(nonamer, -7 - s - 9) - (0. if s == spacers[0] else 3.) for s in spacers])
    rss = heptamer + nonamer_score
    starts = np.arange(LEFT, n - RIGHT)
    starts = starts[(heptamer[starts] >= MIN_HEPTAMER_SCORE) & (rss[starts] >= MIN_RSS_SCORE)]
    if len(starts) == 0:
        return []
    core_score, offset_idx = BestOf([core[starts + d] - (1. if d < 3 else 0.) for d in range(2, MAX_FR4_OFFSET)])
    genes = []
    for i in np.flatnonzero(rss[starts] + core_score >= MIN_SCORE):
        start, offset = int(starts[i]), int(offset_idx[i]) + 2
        spacer = spacers[spacer_idx[start]]
        end = start + offset + FR4_LENGTHS[length_idx[start + offset]]
        gene = seq[start : end]
        protein = str(Seq(gene[offset % 3 : len(gene) - (len(gene) - offset) % 3]).translate())
        motif = str(Seq(gene[offset : offset + 12]).translate())
        productive = re.fullmatch('[FW]G.G', motif) is not None and '*' not in protein \
            and seq[end : end + 2] == 'GT' and bool(rss[start] >= MIN_PRODUCTIVE_RSS)
        genes.append({'start' : start, 'end' : end, 'heptamer' : seq[start - 7 : start], 'spacer' : spacer,
                      'nonamer' : seq[start - 16 - spacer : start - 7 - spacer], 'score' : float(rss[start] + core_score[i]),
                      'rss_score' : float(rss[start]), 'sequence' : gene, 'protein' : protein, 'productive' : productive})
    return genes

# 0-based positions on the + strand, end not included; the best of overlapping candidates is kept
def FindJGenes(seq, model):
    seq = str(seq).upper()
    candidates = [dict(g, strand = '+') for g in FindOnStrand(seq, model)]
    for g in FindOnStrand(str(Seq(seq).reverse_complement()), model):
        candidates.append(dict(g, strand = '-', start = len(seq) - g['end'], end = len(seq) - g['start']))
    genes = []
    for g in sorted(candidates, key = lambda g : -g['score']):
        if all(g['end'] <= k['start'] or g['start'] >= k['end'] for k in genes):
            genes.append(g)
    return sorted(genes, key = lambda g : g['start'])

# J genes of different loci look alike, so one gene can be found with the models of several loci.
# Genes at most max_gap apart form a cluster, and the locus with the highest total score keeps the shared genes.
# genes: list of dictionaries that also have 'locus' and 'contig'
def ResolveSharedGenes(genes, max_gap = 100000):
    genes = sorted(genes, key = lambda g : (g['contig'], g['start']))
    clusters = []
    for g in genes:
        if clusters and clusters[-1][-1]['contig'] == g['contig'] and g['start'] - max(k['end'] for k in clusters[-1]) <= max_gap:
            clusters[-1].append(g)
        else:
            clusters.append([g])
    kept = []
    for cluster in clusters:
        totals = dict()
        for g in cluster:
            totals[g['locus']] = totals.get(g['locus'], 0) + g['score']
        kept_here = []
        for locus in sorted(totals, key = lambda l : -totals[l]):
            kept_here += [g for g in cluster if g['locus'] == locus
                          and all(g['end'] <= k['start'] or g['start'] >= k['end'] for k in kept_here if k['locus'] != locus)]
        kept += kept_here
    return kept
