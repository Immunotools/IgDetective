# IgDetective
a tool for annotation of variable (V), diversity (D), and joining (J) immunoglobulin genes in genomes.

## Installation
IgDetective works on Linux and MacOS. The easiest way to install everything it needs is conda (or mamba) with the [Bioconda](https://bioconda.github.io) channel:
```
git clone https://github.com/Immunotools/IgDetective.git
cd IgDetective
conda env create -f environment.yml
conda activate igdetective
```
This installs:
* Python with the packages of `requirements.txt`. **BioPython has to be 1.85**, newer versions changed the settings of its aligner.
* [Minimap2](https://anaconda.org/bioconda/minimap2).
* [DIAMOND](https://anaconda.org/bioconda/diamond) (optional, recommended). It is used to find V genes that are too different from the reference genes for minimap2. Without it, IgDetective prints a warning and skips this search.

## Usage
IGDetective takes a genome in FASTA format as an input and operates in three stages:
* Identifying contigs containing IG gene matches. This step is performed using minimap2 and usually takes several minutes. 
* Detecting putative gene candidates using RSS matches. 
* Refining genes candidates using the iterative mode. 

To run IGDetective, type in the main folder of IgDetective:
```
python run_iterative_igdetective.py genome.fasta output_dir [-c CLASS]
```
The optional flag `-c` / `--class` specifies the species class of the genome and selects the database of reference genes used to find new genes. Possible values: `mammal`, `bird`, `reptile`, `amphibian`, `fish`, `shark`. The default value is `mammal`. Currently, the `mammal` (`datafiles/mammal_reference_genes`) and `bird` (`datafiles/bird_reference_genes`) databases are available. The `bird` database contains only V genes, so for birds only V genes are reported. For example:
```
python run_iterative_igdetective.py genome.fasta output_dir -c mammal
```
If a run stopped after the message `Combining genes for the same adaptive immune locus`, its last steps can be repeated without the searches by adding `--finish` to the same command.

In the end of a successful run, IgDetective removes its intermediate files: `initial_alignments`, `iterative_search`, and `denovo_search`. Add `--keep-files` to keep them. A run that stops with an error keeps them too. To remove these files from runs of earlier versions, type:
```
python clean_finished_runs.py output_dir1 output_dir2 ...
```
This shows which runs are finished and how much space their files take. Add `--delete` to remove the files. Unfinished runs are skipped.

Please note that **IGDetective overwrites the output directory**, so make sure that it does not contain important files.

## Output format
### Gene files
IGDetective reports three txt files containing information about detected V, D, and J genes from three IG loci: IGH, IGK, and IGL:
* `output_dir/combined_genes_IGH.txt`
* `output_dir/combined_genes_IGK.txt`
* `output_dir/combined_genes_IGL.txt`

Each file represents a table describing detected genes using the following columns:
* Locus: IGH / IGK / IGL.
* GeneType: V / D / J.
* Contig: the ID of contig contaning the corresponding gene. 
* Pos: a 0-based position in the contig corresponding to the detected gene.
* Strand: + (direct) or - (reverse-complementary).
* Sequence: the nucleotide sequence of the gene. D genes are up to 200 bp long. They can be nested or overlap, because the same RSS can be used by different D genes; all of them are listed.
* Productive (for V and J genes only): True / False. V genes: whether the nucleotide sequence can be translated without stop codons. J genes: whether the gene also has an intact F/W-G-X-G motif, a GT splice donor, and a good RSS. TRD J genes are reported in the TRA file. V genes found with both TRA and TRD references are listed once: in the TRD file if a human or mouse TRDV gene is the closest named gene, otherwise in the TRA file. TRAV/DV genes are in the TRA file.

Examples of the txt files can be found in [examples/mDicBic1_igdetective](examples/mDicBic1_igdetective).

### Summary plot
The summary plot `output_dir/summary.png` illustrates counts of the detected genes across all IG loci and contigs. An example of the summary plot for the black rhinoceros genome ([mDicBic1](https://genomeark.github.io/genomeark-all/Diceros_bicornis.html), the maternal assembly) is shown below:
![summary](examples/mDicBic1_igdetective/summary.png)

### Position plots
The subdirectory `output_dir/position_plots` contains plots showing positions of IG genes found on the same contig. The position plot for the black rhinoceros IGH locus located on the contig `SUPER_24` is shown below:

![summary](examples/mDicBic1_igdetective/position_plots/IGH_SUPER_24.png)

Each bar represents an IG gene, colors distinguish genes of different types: 
* blue: V, dark blue / light blue = productive / non-productive V gene),
* orange: D,
* green: J.

In this example, the IGH locus is located on the reverse-complementary strand and has the J-D-V ordering of IG genes. Positions of IG genes are shown within a range from the leftmost IG gene to the rightmost IG gene.

## Development
We are actively working to make IGDetective better. Please report any bugs to GitHub. 

We also welcome your comments and suggestions on IGDetective. Please feel free to send it to Yana Safonova (yana@psu.edu).
