import os
import sys
import argparse
import subprocess
import shutil
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio import Align
import numpy as np

import matplotlib as mplt
mplt.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

sys.path.append('py')
import extract_aligned_genes as gene_finding_tools
import visualization_tools as visual_tools
import locus_boundaries_refiner as locus_refiner
import j_genes as j_gene_finder
import shared_genes
import v_protein_search
import output_cleaner

LOCI = ['IGH', 'IGK', 'IGL', 'TRA', 'TRB', 'TRG', 'TRD']

ref_gene_dir = 'datafiles/human_reference_genes'

# reference gene databases for each species class (None = not available yet)
class_ref_gene_dirs = {'mammal' : 'datafiles/mammal_reference_genes',
                       'bird' : 'datafiles/bird_reference_genes',
                       'reptile' : None,
                       'amphibian' : None,
                       'fish' : None,
                       'shark' : None}

def CheckPythonVersionFatal():
    if sys.version_info.major != 3:
        print('ERROR: Python 3 was not found. Please install Python 3 and rerun IgDetective')
        sys.exit(1)

def CheckMinimapFatal():
    if shutil.which('minimap2') is None:
        print("ERROR: minimap2 was not found. Please install minimap2 and rerun IgDetective")
        sys.exit(1)

def RunCommand(command_line):
    if subprocess.call(command_line, shell = True) != 0:
        print('ERROR: command failed: ' + command_line)
        sys.exit(1)

def PrepareOutputDir(output_dir):
    if os.path.exists(output_dir):
        print('WARN: output directory ' + output_dir + ' exists and will be overwritten!')
        shutil.rmtree(output_dir)
    os.mkdir(output_dir)

def GetRange(min_pos, max_pos, seq_len, max_len = 10000000):
    prefix_len = max_pos
    suffix_len = seq_len - min_pos
    gap = 1000000
    if prefix_len > max_len and suffix_len > max_len:
        return (max(min_pos - gap, 0), min(prefix_len + gap, seq_len))
    if prefix_len < suffix_len:
        return (0, min(prefix_len + gap, seq_len))
    return (max(min_pos - gap, 0), seq_len)

def BuildGenomeIndex(genome_fasta, index_fname):
    # the minimap2 index of the genome is built once and reused by all alignments (same default settings, identical alignments)
    print('Building minimap2 index of ' + genome_fasta + '...')
    RunCommand('minimap2 -d ' + index_fname + ' ' + genome_fasta + ' > /dev/null 2>&1')
    if not os.path.exists(index_fname):
        print('ERROR: minimap2 could not build the genome index ' + index_fname)
        sys.exit(1)

def AlignIgGenes(genome_fasta, ig_gene_fasta, sam_file, index_fname):
    RunCommand('minimap2 -a ' + index_fname + ' ' + ig_gene_fasta + ' -o ' + sam_file + ' > /dev/null 2>&1')

def AlignReferenceGenes(align_dir, genome_fasta, ig_gene_dir, output_dir, index_fname):
    ref_gene_dict = dict()
    for f in os.listdir(ig_gene_dir):
        gene_type = f.split('.')[0]
        if gene_type not in ref_gene_dict:
            ref_gene_dict[gene_type] = os.path.join(ig_gene_dir, f)
    for gene_type in ref_gene_dict:
        print('Aligning ' + gene_type + ' genes (' + ref_gene_dict[gene_type] + ')...')
        AlignIgGenes(genome_fasta, ref_gene_dict[gene_type], os.path.join(align_dir, gene_type + '.sam'), index_fname)

def IdentifyIGContigs(igcontig_dir, alignment_dir, output_dir, genome_fasta):
    match_log = igcontig_dir + '.out'
    RunCommand(sys.executable + ' py/analyze_matches.py ' + alignment_dir + ' ' + igcontig_dir + ' ' + genome_fasta + ' > ' + match_log)

def GetPositionRange(sorted_positions):
    if len(sorted_positions) == 1:
        return sorted_positions[0], sorted_positions[0]
    distances = [sorted_positions[i] - sorted_positions[i - 1] for i in range(1, len(sorted_positions))]
    median = np.median(distances)
    start_pos = sorted_positions[0]
    end_pos = sorted_positions[-1]
    if distances[0] / median > 100:
        start_pos = sorted_positions[1]
    if distances[-1] / median > 100:
        end_pos = sorted_positions[-2]
    return start_pos, end_pos

def GetFastaID(igcontig_dir, contig_id, locus):
    fasta_files = os.listdir(igcontig_dir)
    for f in fasta_files:
        # files with whole contigs are called <locus>[,<locus>...]_<contig>.fasta
        loci_str, _, contig_str = f.partition('_')
        if contig_str != contig_id + '.fasta' or locus not in loci_str.split(','):
            continue
        return os.path.join(igcontig_dir, f)
    return ''

def RunIgDetective(igcontig_dir, output_dir, ig_gene_dir, locus = 'IGH'):
    print('==== Running RSS-based IgDetective for ' + locus + '...')
    for gene_type in ['V', 'J']:
        if not os.path.exists(os.path.join(ig_gene_dir, locus + gene_type + '.fa')):
            print('No reference ' + locus + gene_type + ' genes in ' + ig_gene_dir + ', skipping RSS-based IgDetective for ' + locus)
            return
    txt = os.path.join(igcontig_dir, '__summary.txt')
    if not os.path.exists(txt):
        return
    df = pd.read_csv(txt, sep = '\t', dtype = {'ContigID' : str})
    igh_df = df.loc[df['Locus'] == locus]
    if len(igh_df) == 0:
        return
    fasta = os.path.join(output_dir, 'combined_contigs_' + locus + '.fasta')
    fh = open(fasta, 'w')
    contigs = sorted(set(igh_df['ContigID']))
    for c in contigs:
        c_df = igh_df.loc[igh_df['ContigID'] == c]
        contig_fasta = GetFastaID(igcontig_dir, c, locus) #os.path.join(igcontig_dir, locus + '_' + str(c) + '.fasta')
        if not os.path.exists(contig_fasta) or contig_fasta == '':
            print('WARN: ' + contig_fasta + ' does not exist')
            continue
        seq = ''
        seq_id = ''
        for r in SeqIO.parse(contig_fasta, 'fasta'):
            seq = str(r.seq)
            seq_id = r.id
        #min_pos = min(c_df['Position'])
        #max_pos = max(c_df['Position'])
        positions = sorted(c_df['Position'])
        min_pos, max_pos = GetPositionRange(positions)
        contig_range = GetRange(min_pos, max_pos, len(seq))
        print('Contig: ' + str(c) + ', contig range: ' + str(contig_range) + ', approx locus length: ' + str(contig_range[1] - contig_range[0]))
        fh.write('>' + seq_id + '|START:' + str(contig_range[0]) + '|END:' + str(contig_range[1]) + '\n')
        fh.write(seq[contig_range[0] : contig_range[1]] + '\n')
    fh.close()
    # running IgDetective
    igdetective_dir = os.path.join(output_dir, 'predicted_genes_' + locus)
    command_line = sys.executable + ' py/IGDetective.py -i ' + fasta + ' -o ' + igdetective_dir + ' -m 1 -g vd -l ' + locus + ' --ref_dir ' + ig_gene_dir
    print('Running: ' + command_line)
    RunCommand(command_line + ' > ' + os.path.join(output_dir, 'predicted_genes_' + locus + '.out'))

# J genes are searched in the same contig ranges as V and D genes, using the scoring model in py/j_genes.py
def FindJGenes(output_dir, loci):
    models = j_gene_finder.LoadModels()
    genes = []
    for locus in loci:
        fasta = os.path.join(output_dir, 'combined_contigs_' + locus + '.fasta')
        if locus not in models or not os.path.exists(fasta):
            continue
        for r in SeqIO.parse(fasta, 'fasta'):
            contig, start_str, end_str = r.id.rsplit('|', 2)
            range_start = int(start_str.split(':')[1])
            for g in j_gene_finder.FindJGenes(r.seq, models[locus]):
                genes.append(dict(g, locus = locus, contig = contig.rsplit('|GENES:', 1)[0], reference = r.id, range_start = range_start,
                                  start = g['start'] + range_start, end = g['end'] + range_start))
    genes = j_gene_finder.ResolveSharedGenes(genes)
    for locus in loci:
        locus_dir = os.path.join(output_dir, 'predicted_genes_' + locus)
        if locus not in models or not os.path.exists(locus_dir):
            continue
        df = {'reference contig' : [], 'strand' : [], 'heptamer' : [], 'spacer length' : [], 'nonamer' : [], 'start of gene' : [], 'end of gene' : [],
              'score' : [], 'RSS score' : [], 'productive' : [], 'gene sequence' : [], 'protein sequence' : []}
        for g in genes:
            if g['locus'] != locus:
                continue
            row = [g['reference'], g['strand'], g['heptamer'], g['spacer'], g['nonamer'], g['start'] - g['range_start'], g['end'] - g['range_start'] - 1,
                   round(g['score'], 1), round(g['rss_score'], 1), g['productive'], g['sequence'], g['protein']]
            for column, value in zip(df, row):
                df[column].append(value)
        df = pd.DataFrame(df)
        df.to_csv(os.path.join(locus_dir, 'genes_J.tsv'), sep = '\t', index = False)
        print('# ' + locus + 'J genes: ' + str(len(df)) + ', productive: ' + str(sum(df['productive'])))

# V genes too different from the references for minimap2 are searched on the protein level in the same contig ranges
# returns a table in the format of the combined genes, with the locus of each gene and the score of its protein hit
def FindVGenesByProtein(denovo_dir, output_dir, ig_gene_dir, loci):
    if shutil.which('diamond') is None:
        print('WARN: diamond was not found, V genes will not be searched by protein similarity. Divergent V genes can be missed')
        return None
    ref_genes = ReadGeneDir(ig_gene_dir)
    rows = []
    for locus in loci:
        fasta = os.path.join(denovo_dir, 'combined_contigs_' + locus + '.fasta')
        # TRD V genes lie in the TRA locus
        gene_files = [ref_genes[g] for g in [locus + 'V'] + (['TRDV'] if locus == 'TRA' else []) if g in ref_genes]
        if not os.path.exists(fasta) or len(gene_files) == 0:
            continue
        records = list(SeqIO.parse(fasta, 'fasta'))
        if len(records) == 0:
            continue
        for r, genes in zip(records, v_protein_search.FindVGenes([r.seq for r in records], gene_files, output_dir)):
            prefix, start_str, end_str = r.id.rsplit('|', 2)
            contig = prefix[len('CONTIG:') : ].rsplit('|GENES:', 1)[0].replace('|', '_')
            for g in genes:
                rows.append(['V', contig, g['start'] + int(start_str.split(':')[1]), g['strand'], g['sequence'], True, locus, g['score']])
    df = pd.DataFrame(rows, columns = ['GeneType', 'Contig', 'Pos', 'Strand', 'Sequence', 'Productive', 'Locus', 'Score'])
    df.to_csv(os.path.join(output_dir, 'genes_V.tsv'), sep = '\t', index = False)
    print('# V genes found by protein similarity: ' + str(len(df)))
    return df

def CombineIGGenes(genes_fasta, igdetective_tsv, output_fasta):
    nucl_seqs = set()
    if os.path.exists(genes_fasta):
        for r in SeqIO.parse(genes_fasta, 'fasta'):
            nucl_seqs.add(str(r.seq))
    if os.path.exists(igdetective_tsv):
        df = pd.read_csv(igdetective_tsv, sep = '\t', dtype = {'reference contig' : str})
        for i in range(len(df)):
            nucl_seqs.add(df['gene sequence'][i])
    reduced_seq_list = []
    nucl_seqs = sorted(nucl_seqs)   # the same order in each run
    for seq1 in nucl_seqs:
        is_substr = False
        for seq2 in nucl_seqs:
            if seq1 != seq2 and seq2.find(seq1) != -1:
                is_substr = True
                break
        if not is_substr:
            reduced_seq_list.append(seq1)
    fh = open(output_fasta, 'w')
    for seq_idx, seq in enumerate(reduced_seq_list):
        fh.write('>seq_' + str(seq_idx) + '\n' + seq + '\n')
    fh.close()

def AlignGenesIteratively(ref_gene_fasta, igdetective_tsv, genome_fasta, output_dir, gene_type, index_fname, num_iter = 5):
    # aligning reference genes
    iter0_dir = os.path.join(output_dir, gene_type + '_iter0')
    gene_finding_tools.main(genome_fasta, ref_gene_fasta, iter0_dir, index_fname)
    iter0_fasta = os.path.join(iter0_dir, 'genes.fasta')
    # combining genes
    combined_fasta = os.path.join(output_dir, gene_type + '_combined.fasta')
    CombineIGGenes(iter0_fasta, igdetective_tsv, combined_fasta)
    # iterative alignment
    prev_iter_seqs = [r for r in SeqIO.parse(combined_fasta, 'fasta')]
    if len(prev_iter_seqs) == 0:
        return
    print('# combined genes: ' + str(len(prev_iter_seqs)))
    prev_fasta = combined_fasta
    num_gene_dict = dict()
    for i in range(num_iter):
        print('== Iteration ' + str(i + 1) + '...')
        iter_dir = os.path.join(output_dir, gene_type + '_iter' + str(i + 1))
        gene_finding_tools.main(genome_fasta, prev_fasta, iter_dir, index_fname)
        curr_iter_fasta = os.path.join(iter_dir, 'genes.fasta')
        if not os.path.exists(curr_iter_fasta):
            print('gene file does not exist')
            break
        curr_iter_seqs = [r for r in SeqIO.parse(curr_iter_fasta, 'fasta')]
        num_gene_dict[iter_dir] = len(curr_iter_seqs)
        print('# current genes: ' + str(len(curr_iter_seqs)) + ', # previous genes: ' + str(len(prev_iter_seqs)))
        if len(prev_iter_seqs) >= len(curr_iter_seqs) and i != 0:
            print('no new genes were detected, stopping the iterative search')
            break
        prev_iter_seqs = curr_iter_seqs
        prev_fasta = curr_iter_fasta
    if len(num_gene_dict) == 0:
        return
    best_iter = sorted(num_gene_dict, key = lambda x : num_gene_dict[x], reverse = True)[0]
    os.system('cp -r ' + best_iter + ' ' + os.path.join(output_dir, gene_type + '_final'))

def ReadGeneDir(ig_gene_dir):
    files = os.listdir(ig_gene_dir)
    gene_dict = dict()
    for f in files:
        gene_type = f.split('.')[0]
        gene_dict[gene_type] = os.path.join(ig_gene_dir, f)
    return gene_dict

def CleanLargeContigs(ig_contig_dir):
    files = [f for f in os.listdir(ig_contig_dir) if f.find('fasta') != -1]
    for f in files:
        os.system('rm ' + os.path.join(ig_contig_dir, f))

def UpdateVGeneDF(df, summary_df):
    for i in range(len(df)):
        summary_df['GeneType'].append('V')
        summary_df['Contig'].append(str(df['Contig'][i]).replace('|', '_'))
        summary_df['Pos'].append(df['Pos'][i])
        summary_df['Strand'].append(df['Strand'][i])
        summary_df['Sequence'].append(df['Seq'][i])
        summary_df['Productive'].append(df['Productive'][i])
    return summary_df

def UpdateDJGeneDF(df, summary_df, gene_type):
    for i in range(len(df)):
        summary_df['GeneType'].append(gene_type)
        # reference contig is CONTIG:<contig>|GENES:<genes>|START:<pos>|END:<pos>; parse from the right since <contig> can contain ':' or '|'
        prefix, start_str, end_str = df['reference contig'][i].rsplit('|', 2)
        start_pos = int(start_str.split(':')[1])
        contig = prefix[len('CONTIG:') : ].rsplit('|GENES:', 1)[0]
        summary_df['Contig'].append(contig.replace('|', '_'))
        summary_df['Pos'].append(start_pos + df['start of gene'][i])
        summary_df['Strand'].append(df['strand'][i])
        summary_df['Sequence'].append(df['gene sequence'][i])
        summary_df['Productive'].append(df['productive'][i] if gene_type == 'J' else 'NA')
    return summary_df

def CollectLocusSummary(denovo_dir, iter_dir, locus):
    gene_dict = dict()
    gene_dict['V'] = os.path.join(os.path.join(iter_dir, locus + 'V_final'), 'genes.tsv')
    if locus in ['IGH', 'TRB', 'TRD']:
        gene_dict['D'] = os.path.join(denovo_dir, 'genes_D.tsv')
    gene_dict['J'] = os.path.join(denovo_dir, 'genes_J.tsv')
    gene_order = ['V', 'D', 'J']
    sum_df = {'GeneType' : [], 'Contig' : [], 'Pos' : [], 'Strand' : [], 'Sequence' : [], 'Productive' : []}
    for gene_type in gene_order:
        if gene_type not in gene_dict:
            continue
        if not os.path.exists(gene_dict[gene_type]):
            continue
        df = pd.read_csv(gene_dict[gene_type], sep = '\t', dtype = {'Contig' : str})
        if gene_type == 'D':
            # results of earlier versions can have D genes without a sequence
            df = df.loc[df['gene sequence'].notna()].reset_index(drop = True)
        if gene_type == 'V':
            sum_df = UpdateVGeneDF(df, sum_df)
        else:
            sum_df = UpdateDJGeneDF(df, sum_df, gene_type)
    sum_df = pd.DataFrame(sum_df)
    sum_df['Locus'] = locus
    return sum_df.sort_values(by=['Contig', 'Pos'], ignore_index = True)

def CombineLocusGenes(igdetect_dir, iter_dir, output_dir, loci, protein_genes = None):
    genes = {locus : CollectLocusSummary(os.path.join(igdetect_dir, 'predicted_genes_' + locus), iter_dir, locus) for locus in loci}
    genes['TRA'], genes['TRD'] = shared_genes.SplitTRAandTRD(genes['TRA'], genes['TRD'])
    if protein_genes is not None:
        genes = shared_genes.AddProteinGenes(genes, protein_genes)
    txt_files = []
    for locus in loci:
        txt_files.append(os.path.join(output_dir, 'combined_genes_' + locus + '.txt'))
        shared_genes.OrientDGenes(genes[locus]).to_csv(txt_files[-1], sep = '\t', index = False)
    return txt_files

def main(genome_fasta, output_dir, ig_gene_dir, keep_files = False):
    #### preparation
    CheckPythonVersionFatal()
    CheckMinimapFatal()
    PrepareOutputDir(output_dir)

    #### running IG gene alignments
    print('==== Aligning reference adaptive immune genes...')
    alignment_dir = os.path.join(output_dir, 'initial_alignments')
    os.mkdir(alignment_dir)
    index_fname = os.path.join(output_dir, 'genome_index.mmi')
    BuildGenomeIndex(genome_fasta, index_fname)
    AlignReferenceGenes(alignment_dir, genome_fasta, ig_gene_dir, output_dir, index_fname)
    
    #### identifying IG contigs
    print('==== Identifying contigs containing adaptive immune loci...')
    igcontig_dir = os.path.join(output_dir, 'ig_contigs')
    IdentifyIGContigs(igcontig_dir, alignment_dir, output_dir, genome_fasta)

    #### running IgDetective
    loci = LOCI
    igdetect_dir = os.path.join(output_dir, 'denovo_search')
    os.mkdir(igdetect_dir)
    for locus in loci:
        RunIgDetective(igcontig_dir, igdetect_dir, ig_gene_dir, locus)
    print('==== Searching for J genes...')
    FindJGenes(igdetect_dir, loci)

    #### aligning IG genes
    ig_genes = ReadGeneDir(ig_gene_dir)
    iter_dir = os.path.join(output_dir, 'iterative_search')
    os.mkdir(iter_dir)
    for locus in loci:
        for gene_type in ['V']:
            gene = locus + gene_type
            print('==== Iterative processing ' + gene + ' genes...')
            if gene not in ig_genes:
                continue
            ref_gene_fasta = ig_genes[gene]
            igdetective_tsv = os.path.join(os.path.join(igdetect_dir, 'predicted_genes_' + locus), 'genes_' + gene_type + '.tsv')
            AlignGenesIteratively(ref_gene_fasta, igdetective_tsv, genome_fasta, iter_dir, gene, index_fname)

    print('==== Searching for V genes by protein similarity...')
    protein_dir = os.path.join(output_dir, 'protein_search')
    os.mkdir(protein_dir)
    protein_genes = FindVGenesByProtein(igdetect_dir, protein_dir, ig_gene_dir, loci)

    #### the genome index is not needed anymore
    os.remove(index_fname)
    CombineResults(genome_fasta, output_dir, protein_genes, keep_files)

# the last steps, which need only the results of the searches
def CombineResults(genome_fasta, output_dir, protein_genes, keep_files = False):
    igcontig_dir, igdetect_dir, iter_dir = [os.path.join(output_dir, d) for d in ['ig_contigs', 'denovo_search', 'iterative_search']]
    loci = LOCI

    #### combine locus genes
    print('==== Combining genes for the same adaptive immune locus...')
    combined_txt_files = CombineLocusGenes(igdetect_dir, iter_dir, output_dir, loci, protein_genes)

    #### visualization
    print('==== Visualization IG/TR gene counts and positions...')
    visual_tools.OutputHeatmap(combined_txt_files, os.path.join(output_dir, 'summary.png'))
    plot_dir = os.path.join(output_dir, 'position_plots')
    os.mkdir(plot_dir)
    for locus, fname in zip(loci, combined_txt_files):
        visual_tools.OutputPositionsPerContig(fname, locus, plot_dir)

    #### IG locus refinement: clearing spurious matches, extracting sequences of IG loci
    print('==== Refinement of positions of IG/TR loci')
    locus_seq_dir = os.path.join(output_dir, 'refined_ig_loci')
    os.mkdir(locus_seq_dir)
    locus_refiner.main(genome_fasta, output_dir, locus_seq_dir)

    #### cleanup
    CleanLargeContigs(igcontig_dir)
    if not keep_files:
        output_cleaner.RemoveIntermediateFiles(output_dir)

    #### the end
    print('Thank you for using IgDetective!')

# finishes a run that stopped after all searches were done
def FinishRun(genome_fasta, output_dir, keep_files = False):
    needed_dirs = [os.path.join(output_dir, d) for d in ['denovo_search', 'iterative_search', 'protein_search']]
    if output_cleaner.FindProblem(output_dir) == '' and not all(os.path.isdir(d) for d in needed_dirs):
        print('The run in ' + output_dir + ' is already finished')
        return
    if not all(os.path.isdir(d) for d in needed_dirs) or os.path.exists(os.path.join(output_dir, 'genome_index.mmi')):
        print('ERROR: the searches in ' + output_dir + ' were not completed, please run IgDetective from the start')
        sys.exit(1)
    protein_tsv = os.path.join(output_dir, 'protein_search', 'genes_V.tsv')
    protein_genes = pd.read_csv(protein_tsv, sep = '\t', dtype = {'Contig' : str}) if os.path.exists(protein_tsv) else None
    for d in ['position_plots', 'refined_ig_loci']:
        shutil.rmtree(os.path.join(output_dir, d), ignore_errors = True)
    CombineResults(genome_fasta, output_dir, protein_genes, keep_files)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(usage = 'python run_iterative_igdetective.py genome.fasta output_dir [-c CLASS] [--finish] [--keep-files]')
    parser.add_argument('genome_fasta')
    parser.add_argument('output_dir')
    parser.add_argument('-c', '--class', dest = 'species_class', default = 'mammal', choices = list(class_ref_gene_dirs),
                        help = 'species class of the genome; selects the reference gene database (default: mammal)')
    parser.add_argument('--finish', action = 'store_true',
                        help = 'do only the last steps for an output directory of a run that stopped after all searches were done')
    parser.add_argument('--keep-files', action = 'store_true',
                        help = 'keep the intermediate files: initial_alignments, iterative_search, denovo_search')
    args = parser.parse_args()
    genome_fasta = args.genome_fasta
    output_dir = args.output_dir
    if args.finish:
        FinishRun(genome_fasta, output_dir, args.keep_files)
        sys.exit(0)
    ig_gene_dir = class_ref_gene_dirs[args.species_class]
    if ig_gene_dir is None:
        print('ERROR: reference gene database for class ' + args.species_class + ' is not available yet')
        sys.exit(1)
    main(genome_fasta, output_dir, ig_gene_dir, args.keep_files)
