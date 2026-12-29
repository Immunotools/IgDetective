"""Finds V genes that are too different from the reference genes for minimap2, by comparing translated DNA with V proteins.

DIAMOND aligns the contig ranges of a locus to the proteins of its reference V genes. Each hit is extended to the full V
exon. A gene is reported if it covers at least 85% of the closest protein, has no stop codon or frameshift, has Cys23, Trp41 and
Cys104, and is followed by an RSS. The RSS matrices are in datafiles/v_rss_model.json.
"""
import collections
import json
import os
import re
import subprocess

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq

MODEL_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'datafiles', 'v_rss_model.json')
CHUNK, CHUNK_OVERLAP = 5000, 600
FLANK = 150
MIN_COVERAGE = 0.85
MIN_PROTEIN, MAX_PROTEIN = 85, 115
SPACERS = [(12, 0), (23, 0), (11, -3), (13, -3), (22, -3), (24, -3)]    # length and penalty in bits
MAX_RSS_SHIFT, SHIFT_PENALTY = 15, 0.15                                 # between the end of the protein hit and the heptamer
COLUMNS = ['qseqid', 'sseqid', 'pident', 'qstart', 'qend', 'sstart', 'slen', 'bitscore', 'cigar']

CODE = np.full(256, 4, np.uint8)
for i, base in enumerate('ACGT'):
    CODE[ord(base)] = i

def LoadModel(filename = MODEL_FILE):
    with open(filename) as h:
        model = json.load(h)
    odds = [np.vstack([np.log2(np.array(model[part]) / 0.25), np.full(len(model[part][0]), -2.)]) for part in ['heptamer', 'nonamer']]
    return odds[0], odds[1], model['threshold']

def Score(word, matrix):
    return matrix[CODE[np.frombuffer(word.encode(), np.uint8)], np.arange(len(word))].sum()

# the best RSS that starts near the given position as (start, spacer length, score), or None
def FindRSS(seq, gene_end, model):
    heptamer_odds, nonamer_odds, threshold = model
    best = None
    for start in range(max(0, gene_end - MAX_RSS_SHIFT), gene_end + MAX_RSS_SHIFT + 1):
        if start + 7 > len(seq):
            break
        heptamer_score = Score(seq[start : start + 7], heptamer_odds) - SHIFT_PENALTY * abs(start - gene_end)
        for spacer, penalty in SPACERS:
            nonamer = seq[start + 7 + spacer : start + 16 + spacer]
            if len(nonamer) < 9:
                continue
            score = heptamer_score + penalty + Score(nonamer, nonamer_odds)
            if score >= threshold and (best is None or score > best[2]):
                best = (start, spacer, score)
    return best

# proteins of the reference V genes without repeats, in the frame with the longest open part
def ReferenceProteins(gene_files):
    proteins = dict()
    for gene_file in gene_files:
        for r in SeqIO.parse(gene_file, 'fasta'):
            seq = str(r.seq).upper()
            frames = [str(Seq(seq[i : len(seq) - (len(seq) - i) % 3]).translate()) for i in range(3)]
            protein = max(frames, key = lambda p : max(len(part) for part in p.split('*')))
            if '*' not in protein and 'X' not in protein and len(protein) >= MIN_PROTEIN and 'C' in protein[-12 : ]:
                proteins[protein] = r.id
    return list(proteins)

def RunDiamond(seqs, proteins, output_dir):
    protein_file, query_file, hit_file = [os.path.join(output_dir, f) for f in ['proteins.fa', 'fragments.fa', 'hits.tsv']]
    with open(protein_file, 'w') as fh:
        fh.writelines('>' + str(i) + '\n' + p + '\n' for i, p in enumerate(proteins))
    with open(query_file, 'w') as fh:
        for i, seq in enumerate(seqs):
            for start in range(0, len(seq), CHUNK):
                fh.write('>' + str(i) + ':' + str(start) + '\n' + seq[start : start + CHUNK + CHUNK_OVERLAP] + '\n')
    database = os.path.join(output_dir, 'proteins')
    subprocess.run(['diamond', 'makedb', '--in', protein_file, '-d', database, '--quiet'], check = True)
    # -F and --range-culling: frameshifts are aligned through, and each part of a fragment keeps its own best hits
    # a fixed database size makes the e-values independent of the number of references
    subprocess.run(['diamond', 'blastx', '-q', query_file, '-d', database, '-o', hit_file, '-F', '15', '--range-culling', '-k', '5', '--max-hsps', '0',
                    '-e', '1e-4', '--dbsize', '20000', '--more-sensitive', '--masking', '0', '--quiet', '-f', '6'] + COLUMNS, check = True)
    hits = [[] for seq in seqs]
    for l in open(hit_file):
        hit = dict(zip(COLUMNS, l.rstrip('\n').split('\t')))
        seq_id, shift = [int(x) for x in hit['qseqid'].split(':')]
        ends = int(hit['qstart']), int(hit['qend'])
        # some DIAMOND versions give a wrong end on the protein together with -F, so it is counted from the alignment
        aligned = sum(int(n) for n in re.findall(r'(\d+)[MD=X]', hit['cigar']))
        hits[seq_id].append({'start' : min(ends) - 1 + shift, 'end' : max(ends) + shift, 'strand' : '+' if ends[0] < ends[1] else '-',
                             'protein' : int(hit['sseqid']), 'first' : int(hit['sstart']), 'last' : int(hit['sstart']) + aligned - 1, 'length' : int(hit['slen']),
                             'pi' : float(hit['pident']), 'score' : float(hit['bitscore']), 'frameshift' : '/' in hit['cigar'] or '\\' in hit['cigar']})
    for f in [protein_file, query_file, database + '.dmnd', hit_file]:
        os.remove(f)
    return hits

# the hits with the highest score at each place
def SelectHits(hits, max_overlap = 30, cell = 500):
    grid, selected = collections.defaultdict(list), []
    for h in sorted(hits, key = lambda x : (-x['score'], x['start'], x['protein'])):
        cells = range(h['start'] // cell, h['end'] // cell + 1)
        if any(min(h['end'], g['end']) - max(h['start'], g['start']) > max_overlap for c in cells for g in grid[c]):
            continue
        selected.append(h)
        for c in cells:
            grid[c].append(h)
    return selected

# the V gene of a hit as a dictionary, or None if it does not look functional
def ExtendHit(seq, hit, model):
    if hit['frameshift'] or (hit['last'] - hit['first'] + 1) < MIN_COVERAGE * hit['length']:
        return None
    before, after = 3 * (hit['first'] - 1), 3 * (hit['length'] - hit['last'])
    if hit['strand'] == '-':
        before, after = after, before
    left = max(0, hit['start'] - before - FLANK)
    right = min(len(seq), hit['end'] + after + FLANK)
    fragment, start, end = seq[left : right], hit['start'] - before - left, hit['end'] + after - left
    if hit['strand'] == '-':
        fragment, start, end = str(Seq(fragment).reverse_complement()), len(fragment) - end, len(fragment) - start
    if start < 0 or end > len(fragment):
        return None
    rss = FindRSS(fragment, end, model)
    if rss is None:
        return None
    gene = fragment[start : rss[0]]
    protein = str(Seq(gene[ : len(gene) // 3 * 3]).translate())
    if 'N' in gene or '*' in protein or not MIN_PROTEIN <= len(protein) <= MAX_PROTEIN:
        return None
    if protein.find('C', 15, 30) == -1 or protein.find('W', 30, 46) == -1 or 'C' not in protein[-14 : ]:
        return None
    pos = left + start if hit['strand'] == '+' else left + len(fragment) - rss[0]
    return {'start' : pos, 'strand' : hit['strand'], 'sequence' : gene, 'protein' : protein, 'pi' : hit['pi'], 'score' : hit['score'],
            'rss_score' : float(rss[2]), 'spacer' : rss[1]}

# V genes in each of the sequences
def FindVGenes(seqs, gene_files, output_dir, model = None):
    model = model or LoadModel()
    seqs = [str(seq).upper() for seq in seqs]
    genes = []
    for seq, hits in zip(seqs, RunDiamond(seqs, ReferenceProteins(gene_files), output_dir)):
        found = [ExtendHit(seq, h, model) for h in SelectHits(hits)]
        genes.append(sorted([g for g in found if g is not None], key = lambda g : g['start']))
    return genes
