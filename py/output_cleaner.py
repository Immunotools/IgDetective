"""Removes the intermediate files of finished IgDetective runs."""
import csv
import os
import shutil

LOCI = ['IGH', 'IGK', 'IGL', 'TRA', 'TRB', 'TRG', 'TRD']
INTERMEDIATE_DIRS = ['initial_alignments', 'iterative_search', 'denovo_search']

# why the output directory is not one of a finished run, or an empty string if it is
def FindProblem(output_dir):
    for locus in LOCI:
        if not os.path.isfile(os.path.join(output_dir, 'combined_genes_' + locus + '.txt')):
            return 'no combined_genes_' + locus + '.txt'
    summary = os.path.join(output_dir, 'refined_ig_loci', 'summary.csv')
    if not os.path.isfile(summary):
        return 'no refined_ig_loci/summary.csv'
    with open(summary) as fh:
        for r in csv.DictReader(fh):
            fasta = r['Locus'] + '_' + r['Contig'] + '_' + r['NumV'] + 'Vs.fasta'
            if not os.path.isfile(os.path.join(output_dir, 'refined_ig_loci', 'igloci_fasta', fasta)):
                return 'no ' + fasta
    # sequences of whole contigs are removed in the very end of a run
    contig_dir = os.path.join(output_dir, 'ig_contigs')
    if os.path.exists(os.path.join(output_dir, 'genome_index.mmi')) or \
            (os.path.isdir(contig_dir) and any(f.endswith('.fasta') for f in os.listdir(contig_dir))):
        return 'the run stopped before its end or is still going'
    return ''

def IntermediateDirs(output_dir):
    dirs = [os.path.join(output_dir, d) for d in INTERMEDIATE_DIRS]
    return [d for d in dirs if os.path.isdir(d) and not os.path.islink(d)]

def DirSize(path):
    return sum(os.lstat(os.path.join(d, f)).st_size for d, _, files in os.walk(path) for f in files)

def RemoveIntermediateFiles(output_dir):
    for d in IntermediateDirs(output_dir):
        shutil.rmtree(d)
