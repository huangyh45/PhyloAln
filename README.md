# PhyloAln
## PhyloAln: a convenient reference-based tool to align sequences and high-throughput reads for phylogeny and evolution in the omic era

![logo](https://github.com/huangyh45/PhyloAln/blob/main/logo.png)  

PhyloAln is a reference-based multiple sequence alignment (MSA) tool for phylogeny and evolution. PhyloAln can directly map not only the raw reads but also assembled or translated sequences into the reference alignments, which is suitable for different omic data and skips the complex preparation in the traditional method including data assembly, gene prediction, orthology assignment and multiple sequence alignment, with a relatively high accuracy in the aligned sites and the downstream phylogeny. It is also able to detect and remove foreign and cross contamination in the generated alignments, which is not considered in other reference-based methods, and thus improve the quality of the alignments for downstream analyses.

### Catalogue
- [Installation](#installation)
  - [1) Installation from source](#1-installation-from-source)
  - [2) Installation using Conda](#2-installation-using-conda)
- [Usage](#usage)
  - [Quick start](#quick-start)
  - [A practice using PhyloAln for phylogenomics](#a-practice-using-phyloaln-for-phylogenomics)
  - [A practice using PhyloAln with BUSCO datasets for phylogenomics](#a-practice-using-phyloaln-with-busco-datasets-for-phylogenomics)
  - [A practice using PhyloAln for gene family analysis](#a-practice-using-phyloaln-for-gene-family-analysis)
  - [Input](#input)
  - [Output](#output)
  - [Example commands for different data and common mode for easy use](#example-commands-for-different-data-and-common-mode-for-easy-use)
  - [Detailed parameters](#detailed-parameters)
  - [Limitations](#limitations)
- [Auxiliary scripts for PhyloAln and phylogenetic analyses](#auxiliary-scripts-for-phyloaln-and-phylogenetic-analyses)
  - [Script to translate sequences: transseq.py](#transseqpy)
  - [Script to back-translate sequences: revertransseq.py](#revertransseqpy)
  - [Script to align the sequences: alignseq.py](#alignseqpy)
  - [Script to concatenate the alignments: connect.py](#connectpy)
  - [Script to combine each result alignment of different PhyloAln runs: merge_seqs.py](#merge_seqspy)
  - [Script to select the sequences in the files in bulk: select_seqs.py](#select_seqspy)
  - [Script to trim the alignments based on unknown sites in bulk: trim_matrix.py](#trim_matrixpy)
  - [Script to root the phylogenetic tree: root_tree.py](#root_treepy)
  - [Script to prune the phylogenetic tree: prune_tree.py](#prune_treepy)
  - [Script to assist in checking the unaligned sequences in the reference alignments in bulk: check_aln.py](#check_alnpy)
  - [Script to test performance of PhyloAln: test_effect.py](#test_effectpy)
- [Citation](#citation)
- [Acknowledgments](#acknowledgments)
- [Questions & Answers](#questions--answers)
  - [How can I obtain the reference alignments and the final tree?](#how-can-i-obtain-the-reference-alignments-and-the-final-tree)
  - [Does selection of the outgroup influence detection of foreign contamination? How can I choose an appropriate outgroup?](#does-selection-of-the-outgroup-influence-detection-of-foreign-contamination-how-can-i-choose-an-appropriate-outgroup)
  - [The required memory is too large to run PhyloAln.](#the-required-memory-is-too-large-to-run-phyloaln)
  - [The positions of sites in the reference alignments are changed in the output alignments.](#the-positions-of-sites-in-the-reference-alignments-are-changed-in-the-output-alignments)
  - [How can I assemble the paired-end reads?](#how-can-i-assemble-the-paired-end-reads)
  - [Can PhyloAln generate the alignments of multiple-copy genes for gene family analyses?](#can-phyloaln-generate-the-alignments-of-multiple-copy-genes-for-gene-family-analyses)
  
### Installation

#### 1) Installation from source
##### Requirements
- python >=3.7.4 (https://www.python.org/downloads/)
- biopython >=1.77 (>=1.86 for applying Infernal search, https://biopython.org/wiki/Download)
- hmmer >=3.1 (http://hmmer.org/download.html)
- mafft >=7.467 (including linsi for alignseq.py and the installation test, https://mafft.cbrc.jp/alignment/software/source.html)
- ete3 >=3.1.2 (for root_tree.py, prune_tree.py and the installation test, http://etetoolkit.org/download/)
- mmseqs2 >=16.747c6 (optional for MMseqs2 search, https://github.com/soedinglab/mmseqs2)
- infernal >=1.1.5 (optional for Infernal search, experimental function, http://eddylab.org/infernal)

After installing the requirements, download the source of PhyloAln or clone the repository.
```
git clone https://github.com/huangyh45/PhyloAln.git
cd PhyloAln
```
On Linux or macOS, set execute permissions if necessary.
```
chmod +x PhyloAln lib/assemble.py scripts/*.py tests/run_test.py
```
From a fresh copy of the PhyloAln directory, add the programs to your PATH and test the installation.
```
export PATH="$PWD:$PWD/scripts:$PATH"
PhyloAln --version
python3 tests/run_test.py
```
The test prints "Successfully installed" when it passes. If it fails, check that the requirements are available in the current environment.

#### 2) Installation using Conda
To install PhyloAln from [Bioconda](https://bioconda.github.io/recipes/phyloaln/README.html) in a new Conda environment, run
```
conda create -n phyloaln -c conda-forge -c bioconda phyloaln
conda activate phyloaln
PhyloAln --version
```
For MMseqs2 searches, also install MMseqs2. For Infernal searches, install Infernal and Biopython >=1.86.

### Usage

#### Quick start
Map reads from one species to a DNA alignment using HMMER (the default).
```
PhyloAln -a reference.fa -s species -i reads_1.fq.gz reads_2.fq.gz -o output_directory
```

For multiple species, write one line per species in `config.tsv` without a header. Separate the species ID from the comma-separated absolute paths with a tab.
```
species1	/absolute/path/sequence_file1
species2	/absolute/path/sequence_file1,/absolute/path/sequence_file2
```
Use `-d` for a directory of reference alignments and `-x` for their common suffix.
```
PhyloAln -d reference_alignments_directory -c config.tsv -x .fa -o output_directory
```

#### A practice using PhyloAln for phylogenomics
The following practice is for phylogenomics using codon alignments of nuclear single-copy orthologous groups and 20 CPUs.
##### 1. obtain the reference orthologous sequences
You can download the reference sequences from the ortholog database (e.g., [OrthoDB](https://www.orthodb.org/), [OMA](https://omabrowser.org/oma/home/)), or perform *de novo* orthology assignment (e.g., by [OrthoFinder](https://github.com/davidemms/OrthoFinder)). The reference species are recommended to contain one or several outgroup for PhyloAln.
##### 2. codon alignment for each ortholog group
In this step, you can use our auxiliary script [alignseq.py](#alignseqpy).
```
mkdir aln
for file in orthogroup/*.fa; do
  name=$(basename "$file")
  scripts/alignseq.py -i "$file" -o "aln/$name" -a codon -n 20
done
```
##### 3. trim the alignments (optional)
You can use [trimAl](https://github.com/inab/trimal) to trim the codon alignments generated in the above step.
```
mkdir ref_aln
for file in aln/*.aa.fas; do
  name=$(basename "$file" .aa.fas)
  trimal -in "$file" -out "ref_aln/$name.fa" -automated1 -keepheader -backtrans "orthogroup/$name.fa"
done
```
To trim nucleotide alignments without considering codons, use the following commands and `-m dna` in step 5.
```
mkdir ref_aln
for file in aln/*.fa; do
  name=$(basename "$file")
  trimal -in "$file" -out "ref_aln/$name" -automated1 -keepheader
done
```
The reference alignments have been generated here. And you can directly obtain the existing alignments as reference instead of the above three steps, for example, from the published supplementary data.
##### 4. prepare the species and sequence file list
Write `config.tsv` as shown in the [quick start](#quick-start).
##### 5. run PhyloAln to map the sequences/reads into the reference alignments
If you skipped trimming, use `-d aln`.
```
PhyloAln -d ref_aln -c config.tsv -p 20 -m codon -u outgroup
```
The output alignments can be trimmed to remove the sites with too many unknown bases using our auxiliary script [trim_matrix.py](#trim_matrixpy), and trimmed to make other editing about gappy or conservative sites using the tool [trimAl](https://github.com/inab/trimal)
##### 6. concatenate the alignments into a supermatrix
This step can be done with our auxiliary script [connect.py](#connectpy).
For codon alignments use `-c 123`. For other nucleotide alignments omit this option.
```
scripts/connect.py -i PhyloAln_out/nt_out -f N -b all.block -n -c 123
```
For the translated protein alignments, use
```
scripts/connect.py -i PhyloAln_out/aa_out -f X -b all.block -n
```
##### 7. reconstruct the phylogenetic tree
You can build the tree by [IQ-TREE](http://www.iqtree.org/#download) like this:  
```
iqtree -s all.fas -p all.block -m MFP+MERGE -B 1000 -T AUTO --threads-max 20 --prefix species_tree
```
##### 8. root the tree
You can root the tree with the outgroup using our auxiliary script [root_tree.py](#root_treepy)
```
scripts/root_tree.py species_tree.treefile species_tree.rooted.tre outgroup  
```
Finally you obtain a species tree with NEWICK format here and you can then visualize it or use it in other downstream analyses.

#### A practice using PhyloAln with BUSCO datasets for phylogenomics
Use the protein HMMs in the BUSCO `hmms` directory to map nucleotide reads. These examples use 20 CPUs.

With `-j hmmer-hmm`, each model's `NAME` must match the filename after removing the suffix given by `-x`. For `insecta_odb10`, use `.hmm`.
```
PhyloAln -d /absolute/path/busco_downloads/lineages/insecta_odb10/hmms -x .hmm -c config.tsv -p 20 -j hmmer-hmm -y -e fast_prot2reads
```
Check the `NAME` line in an `insecta_odb12` HMM. For example, if `10723at50557.hmm` has `NAME 10723`, use `-x at50557.hmm`. Using `-x .hmm` here leaves `10723at50557` and can give empty alignments.
```
PhyloAln -d /absolute/path/busco_downloads/lineages/insecta_odb12/hmms -x at50557.hmm -c config.tsv -p 20 -j hmmer-hmm -y -e fast_prot2reads -o busco_odb12
```
For MMseqs2, keep `-x at50557.hmm` to get the same locus IDs. Here `-m prot -b` is equivalent to `-e fast_prot2reads`.
```
PhyloAln -d /absolute/path/busco_downloads/lineages/insecta_odb12/hmms -x at50557.hmm -c config.tsv -p 20 -j mmseqs-hmm -y -m prot -b -o busco_mmseqs
```
Trim missing or fragmented regions with [trim_matrix.py](#trim_matrixpy) or [trimAl](https://github.com/inab/trimal). Then follow steps 6–8 of the [phylogenomics practice](#a-practice-using-phyloaln-for-phylogenomics) using the output directory from your run.

#### A practice using PhyloAln for gene family analysis
The following practice is for gene family analysis or marker sequence polish using codon alignment of insect COX1 genes as reference, undirected COX1 marker sequences as targets, and 20 CPUs. The idea for this usage is provided by **Yi-Fei Sun**.  
The commands here will use the easy mode (different modes suitable for different data in different gene family analyses, see [Example commands for different data and common mode for easy use](#example-commands-for-different-data-and-common-mode-for-easy-use)).
##### 1. obtain the reference alignment
You can download or extract the COX1 reference sequences from the mitochondrial genomes in the NCBI RefSeq database or other places, and then conduct codon alignment.  
Our auxiliary script [alignseq.py](#alignseqpy) can be used to conduct the alignment.
```
scripts/alignseq.py -i COX1.fa -o COX1.aln.fa -a codon -g 5 -n 20
```
We recommend trimming the start and end regions.
##### 2. run PhyloAln to map the target sequences into the reference alignment
```
PhyloAln -a COX1.aln.fa -s anything -i targets.fa -e gene_codon2dna -g 5 -p 20  
```
One or several outgroups in the reference alignment can be set with '-u'.
##### 3. trim the result alignment
The output alignment is recommended to be trimmed to remove the sites with too many gaps and the sequences with short or actually no regions mapped to the reference using our auxiliary script [trim_matrix.py](#trim_matrixpy) like this:  
```
scripts/trim_matrix.py PhyloAln_out/nt_out trim_out - 0.5 0.6
```
##### 4. check the trimmed alignment
You can use our auxiliary script [check_aln.py](#check_alnpy) to assist in checking if the sequences are well aligned in the result alignments, like this:    
```
scripts/check_aln.py trim_out  
```
Based on the warnings output by check_aln.py, you should manually check the unaligned sequences and edit the alignments.
##### 5. reconstruct the phylogenetic tree
You can build the gene tree by [IQ-TREE](http://www.iqtree.org/#download) like this:  
```
iqtree -s trim_out/aln.fa -B 1000 -T AUTO --threads-max 20 --prefix gene_tree
```
##### 6. root the tree
You can root the tree with the midpoint outgroup (default) or your provided outgroup using our auxiliary script [root_tree.py](#root_treepy)
```
scripts/root_tree.py gene_tree.treefile gene_tree.rooted.tre
```
Finally you obtain a gene tree with NEWICK format here and you can then visualize it or use it in other downstream analyses.

#### Input
- Reference alignments (FASTA or Stockholm) or models (HMM or CM). We recommend trimmed alignments of conserved sites.
- Target sequences or reads in FASTA or FASTQ format, optionally compressed (`.gz`). For multiple species, see the [quick start](#quick-start).

#### Output
`nt_out` contains one FASTA alignment per locus, including direct protein alignments. The `prot`, `codon` and `dna_codon` modes also write translations to `aa_out`.

Use a new output directory for each analysis. To resume, repeat the same command, including `-j` and `-o` if set.

#### Example commands for different data and common mode for easy use
Replace `[options]` with your input and output arguments. Each `-e` preset overrides the options it sets. To change them, omit `-e` and edit the equivalent command below.

The examples use HMMER by default. With HMMER or Infernal, all `*2genome` presets override `-l` with `200`. MMseqs2 always searches whole targets, so omit `-l`.

Map the reads into the DNA alignments(-e dna2reads):
```
PhyloAln [options] -m dna
```
Map the reads into large numbers of DNA alignments(-e fast_dna2reads):
```
PhyloAln [options] -m dna -b
```
Map the transcript assembly/sequences into the DNA alignments(-e dna2trans):
```
PhyloAln [options] -m dna -b -r --merge_len 0
```
Map the genomic assembly/sequences with intron regions into the DNA alignments(-e dna2genome):
```
PhyloAln [options] -m dna -b -r -l 200 --merge_len 0
```
Map the reads into the protein alignments(-e prot2reads):
```
PhyloAln [options] -m prot
```
Map the reads into large numbers of protein alignments(-e fast_prot2reads):
```
PhyloAln [options] -m prot -b
```
Map the transcript assembly/sequences into the protein alignments(-e prot2trans):
```
PhyloAln [options] -m prot -b -r --merge_len 0
```
Map the genomic assembly/sequences with intron regions into the protein alignments(-e prot2genome):
```
PhyloAln [options] -m prot -b -r -l 200 --merge_len 0
```
Map the reads into the codon alignments(-e codon2reads):
```
PhyloAln [options] -m codon
```
Map the reads into large numbers of codon alignments(-e fast_codon2reads):
```
PhyloAln [options] -m codon -b
```
Map the transcript assembly/sequences into the codon alignments(-e codon2trans):
```
PhyloAln [options] -m codon -b -r --merge_len 0
```
Map the genomic assembly/sequences with intron regions into the codon alignments(-e codon2genome):
```
PhyloAln [options] -m codon -b -r -l 200 --merge_len 0
```
Map the directed RNA/cDNA sequences into the RNA/cDNA alignments(-e rna2rna):
```
PhyloAln [options] -m dna -n -b -r --merge_len 0
```
Map the protein sequences into the protein alignments(-e prot2prot):
```
PhyloAln [options] -m dna -n -b -r -w X --merge_len 0
```
Map the CDS sequences into the codon alignments(-e codon2codon):
```
PhyloAln [options] -m codon -n -b -r --merge_len 0 --codon
```
Map the DNA sequences into the DNA alignments for gene family analysis or polish the marker sequences(-e gene_dna2dna):
```
PhyloAln [options] -m dna -b -r -z all -k -w - --unknow_prot - --merge_len 0
```
Map the directed RNA/cDNA/protein sequences into the RNA/cDNA/protein alignments for gene family analysis or polish the marker sequences(-e gene_rna2rna or -e gene_prot2prot):
```
PhyloAln [options] -m dna -n -b -r -z all -k -w - --unknow_prot - --merge_len 0
```
Map the CDS sequences into the codon alignments for gene family analysis or polish the marker sequences(-e gene_codon2codon):
```
PhyloAln [options] -m codon -n -b -r -z all -k -w - --unknow_prot - --merge_len 0 --codon
```
Map the DNA sequences into the codon alignments for gene family analysis or polish the marker sequences(-e gene_codon2dna):
```
PhyloAln [options] -m codon -b -r -z all -k -w - --unknow_prot - --merge_len 0
```
Map the DNA sequences into the protein alignments for gene family analysis or polish the marker sequences(-e gene_prot2dna):
```
PhyloAln [options] -m prot -b -r -z all -k -w - --unknow_prot - --merge_len 0
```
Map the genome sequences into the DNA alignments for gene family analysis or polish the marker sequences(-e gene_dna2genome):
```
PhyloAln [options] -m dna -b -r -z all -k -w - --unknow_prot - --merge_len 0 -l 200 --intron_len 20000
```
Map the genome sequences into the codon alignments for gene family analysis or polish the marker sequences(-e gene_codon2genome):
```
PhyloAln [options] -m codon -b -r -z all -k -w - --unknow_prot - --merge_len 0 -l 200 --intron_len 20000
```
Map the genome sequences into the protein alignments for gene family analysis or polish the marker sequences(-e gene_prot2genome):
```
PhyloAln [options] -m prot -b -r -z all -k -w - --unknow_prot - --merge_len 0 -l 200 --intron_len 20000
```
Map the sequences/reads into the codon alignments using the non-standard genetic code (see https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi for detail), for example, the codon alignments of plastid protein-coding genes:
```
PhyloAln [options] -m codon -g 11
```
or
```
PhyloAln [options] -e codon2reads -g 11
```
Map the sequences/reads with STO files as references:
```
PhyloAln [options] -j hmmer-sto
```
Map nucleotide sequences/reads with protein HMM files as references (one model per file, with `NAME` matching the locus, `aln` for `-a`).
```
PhyloAln [options] -j hmmer-hmm -m prot -y
```
Map nucleotide sequences/reads with a protein HMM database (e.g., Pfam) as reference.
```
PhyloAln [options] -j hmmer-db -m prot -y
```
Map nucleotide targets to protein alignments with MMseqs2 (`-j mmseqs` for FASTA or `-j mmseqs-sto` for Stockholm). Use `-m codon` for codon FASTA alignments.
```
PhyloAln [options] -j mmseqs -m prot
```
For one or more protein HMMs per file, specify the directory suffix and use `-m prot` for nucleotide targets.
```
PhyloAln -d hmms -x .hmm -c config.tsv -j mmseqs-hmm -m prot -y
```
For `mmseqs-hmm`, PhyloAln runs `hmmemit` with `-N 64 -a --seed 42` by default and requires `--match-mode 0` with the consensus row.

For protein targets, use `-e prot2prot` or `-m dna` (the default). For translated MMseqs2 searches, `-n` and `--codon` override conflicting strand and frame options in `--mmseqs_esearch_parameters`.

Map sequences or reads with Infernal (experimental). Use `-j infernal-cm` for individual models, `-j infernal-db` for a CM database or `-j infernal-sto` for Stockholm alignments. Infernal searches both strands by default, even with `-n`. Target splitting is discouraged.
```
PhyloAln [options] -j infernal-cm -y
```
Align long reads at the nucleotide level and then translate the output. High indel rates can disrupt reading frames.
```
PhyloAln [options] -m dna_codon
```
Split a single long DNA alignment (`-a`) for mapping. For codon alignments, use a multiple of 3. Reference splitting is incompatible with `-z all`.
```
PhyloAln [options] --ref_split_len 1000
```

#### Detailed parameters
```
usage: PhyloAln [options] (-a FILE | -d DIR [-x SUFFIX]) (-s SPECIES -i FILE [FILE ...] | -c CONFIG)

PhyloAln v1.3

A program to directly generate multiple sequence alignments from FASTA/FASTQ files based on reference alignments for phylogenetic analyses.
Citation: Huang Y-H, Sun Y-F, Li H, Li H-S, Pang H. 2024. MBE. 41(7):msae150. https://doi.org/10.1093/molbev/msae150

options:
  -h, --help            show this help message and exit
  -a ALN, --aln ALN     single reference file (FASTA, Stockholm, HMM or CM)
  -d ALN_DIR, --aln_dir ALN_DIR
                        directory of reference files with a common suffix (use -x)
  -x ALN_SUFFIX, --aln_suffix ALN_SUFFIX
                        reference file suffix for -d (default: .fa)
  -s SPECIES, --species SPECIES
                        species ID for the input files supplied with -i
  -i INPUT [INPUT ...], --input INPUT [INPUT ...]
                        one or more FASTA/FASTQ files for a single species (-s). Files ending in .gz are supported
  -c CONFIG, --config CONFIG
                        headerless TSV with one row per species. Separate the species ID and comma-separated absolute
                        file paths with a tab
  -f {guess,fastq,fasta}, --file_format {guess,fastq,fasta}
                        input sequence format (default: guess)
  -o OUTPUT, --output OUTPUT
                        output directory (default: PhyloAln_out)
  -p CPU, --cpu CPU     CPU budget for parallel tasks (default: 8)
  --parallel PARALLEL   number of alignments to process in parallel, sharing the CPU budget (default and maximum: the
                        smaller of the alignment count and --cpu)
  -e {dna2reads,prot2reads,codon2reads,fast_dna2reads,fast_prot2reads,fast_codon2reads,dna2trans,prot2trans,codon2trans,dna2genome,prot2genome,codon2genome,rna2rna,prot2prot,codon2codon,gene_dna2dna,gene_rna2rna,gene_codon2codon,gene_codon2dna,gene_prot2prot,gene_prot2dna,gene_dna2genome,gene_codon2genome,gene_prot2genome}, --mode {dna2reads,prot2reads,codon2reads,fast_dna2reads,fast_prot2reads,fast_codon2reads,dna2trans,prot2trans,codon2trans,dna2genome,prot2genome,codon2genome,rna2rna,prot2prot,codon2codon,gene_dna2dna,gene_rna2rna,gene_codon2codon,gene_codon2dna,gene_prot2prot,gene_prot2dna,gene_dna2genome,gene_codon2genome,gene_prot2genome}
                        preset that overrides the options it sets (see README for examples)
  -m {dna,prot,codon,dna_codon}, --mol_type {dna,prot,codon,dna_codon}
                        dna for direct nucleotide or protein alignment (default), prot for nucleotide targets with
                        protein references, codon for translated codon FASTA, dna_codon to translate after alignment
  -g GENCODE, --gencode GENCODE
                        genetic code for translation (default: 1, standard code). See
                        https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
  --ref_split_len REF_SPLIT_LEN
                        segment length for a single FASTA reference (-a, hmmer or mmseqs)
  -l SPLIT_LEN, --split_len SPLIT_LEN
                        target window length (default: off, unavailable with MMseqs2)
  --split_slide SPLIT_SLIDE
                        step between target windows (default: half of -l)
  -j {mmseqs,mmseqs-sto,mmseqs-hmm,hmmer,hmmer-sto,hmmer-hmm,hmmer-db,infernal-sto,infernal-cm,infernal-db}, --search_mode {mmseqs,mmseqs-sto,mmseqs-hmm,hmmer,hmmer-sto,hmmer-hmm,hmmer-db,infernal-sto,infernal-cm,infernal-db}
                        search tool and reference format (default: hmmer for FASTA). Infernal is experimental
  -n, --no_reverse      skip reverse strands in HMMER and translated MMseqs2 searches
  --codon               translate only forward frame 1 for coding sequence targets. Implies -n
  --merge_len MERGE_LEN
                        merge identical target sequences up to this length before HMMER or Infernal searches (default:
                        250, 0 disables merging)
  --merge_storage MERGE_STORAGE
                        batch size for merging, in billions of sequence characters (default: 50.00). This setting does
                        not cap memory use
  --mmseqs_convertmsa_parameters MMSEQS_CONVERTMSA_PARAMETERS [MMSEQS_CONVERTMSA_PARAMETERS ...]
                        MMseqs2 convertmsa options (default: --identifier-field 0)
  --mmseqs_msa2profile_parameters MMSEQS_MSA2PROFILE_PARAMETERS [MMSEQS_MSA2PROFILE_PARAMETERS ...]
                        MMseqs2 msa2profile options (default for alignments: --match-mode 1)
  --mmseqs_esearch_parameters MMSEQS_ESEARCH_PARAMETERS [MMSEQS_ESEARCH_PARAMETERS ...]
                        MMseqs2 easy-search options (default: --min-length 12 --strand 2 -e 0.1)
  --hmmbuild_parameters HMMBUILD_PARAMETERS [HMMBUILD_PARAMETERS ...]
                        additional HMMER hmmbuild options for FASTA or Stockholm references (default: none)
  --hmmsearch_parameters HMMSEARCH_PARAMETERS [HMMSEARCH_PARAMETERS ...]
                        additional HMMER hmmsearch or hmmscan options (default: none)
  --hmmemit_parameters HMMEMIT_PARAMETERS [HMMEMIT_PARAMETERS ...]
                        hmmemit options (HMMER default: -N 15 -a)
  --cmbuild_parameters CMBUILD_PARAMETERS [CMBUILD_PARAMETERS ...]
                        Infernal cmbuild options for reference preparation (default: -F)
  --cmcalibrate_parameters CMCALIBRATE_PARAMETERS [CMCALIBRATE_PARAMETERS ...]
                        additional Infernal cmcalibrate options for reference preparation (default: none)
  --cmsearch_parameters CMSEARCH_PARAMETERS [CMSEARCH_PARAMETERS ...]
                        additional Infernal cmsearch or cmscan options (default: none)
  --cmemit_parameters CMEMIT_PARAMETERS [CMEMIT_PARAMETERS ...]
                        Infernal cmemit sampling options (default: -N 15 -a --dna)
  --emit_sample_num EMIT_SAMPLE_NUM
                        consensus samples per model for HMMER or Infernal (default: 10)
  --infernal_no_replace
                        retain U instead of converting it to T when reading Infernal search results
  --trim_pos TRIM_POS   maximum positions to trim at either end (default: 5, measured in amino acids for prot and
                        codon)
  --extend_pos EXTEND_POS
                        maximum positions to extend at an untrimmed end (default: 0, measured in amino acids for prot
                        and codon)
  --pos_freq POS_FREQ   minimum reference site frequency for trimming and extending ends (default: 0.20)
  -b, --no_assemble     disable overlap-based assembly
  --overlap_len OVERLAP_LEN
                        minimum overlap length for assembly (default: 30)
  --overlap_pident OVERLAP_PIDENT
                        minimum overlap percent identity for assembly (default: 98.00)
  -t, --no_out_filter   disable filtering of foreign or low-signal sequences by conservation score
  -u OUTGROUP [OUTGROUP ...], --outgroup OUTGROUP [OUTGROUP ...]
                        outgroup species for the conservation filter (default: all reference sequences)
  --ingroup INGROUP [INGROUP ...]
                        ingroup species for the conservation filter (default: references outside the outgroup, or all
                        if all are outgroups)
  -q SEP, --sep SEP     separator between species and gene IDs in alignment headers (default: .)
  --outgroup_weight OUTGROUP_WEIGHT
                        outgroup score weight for the conservation filter (default: 0.90, smaller values relax
                        filtering)
  --intron_len INTRON_LEN
                        maximum distance for joining target fragments across introns. Use with -b and -z all,
                        expression or length (default: off, 20000 for gene_*2genome presets)
  -r, --no_cross_species
                        disable cross-contamination filtering between species
  --cross_overlap_len CROSS_OVERLAP_LEN
                        minimum overlap length for cross-contamination detection (default: 30)
  --cross_overlap_pident CROSS_OVERLAP_PIDENT
                        minimum overlap percent identity for cross-contamination detection (default: 98.00)
  --min_exp MIN_EXP     minimum expression for cross-contamination detection (default: 0.20)
  --min_exp_fold MIN_EXP_FOLD
                        minimum expression fold change for cross-contamination detection (default: 5.00)
  -w UNKNOW_SYMBOL, --unknow_symbol UNKNOW_SYMBOL
                        single character for missing sites in nt_out (default: N)
  --unknow_prot UNKNOW_PROT
                        single character for missing translated amino acids in aa_out (default: X)
  -z {consensus,consensus_strict,all,expression,length}, --final_seq {consensus,consensus_strict,all,expression,length}
                        output per species (default: consensus). consensus selects the most common bases,
                        consensus_strict masks conflicts, all keeps all surviving sequences, expression selects the
                        highest read count and length selects the longest sequence
  -y, --no_ref          omit reference sequences from the output. Recommended for prebuilt HMM or CM models
  -k, --keep_seqid      keep original target IDs with -b and non-consensus output. Otherwise append source IDs to the
                        generated FASTA headers
  --info_max_seqs INFO_MAX_SEQS
                        limit on the number of target sequences per species for tracking sequence information
                        (default: 5000, ignored with -k)
  -v, --version         show program's version number and exit

Written by Yu-Hao Huang (2023-2026) huangyh45@giz.gd.cn
```

#### Limitations
- PhyloAln aligns conserved sites covered by the reference. It ignores unmapped sites and cannot perform *de novo* assembly.
- Prepare reference alignments and infer trees separately, as in the [phylogenomics practice](#a-practice-using-phyloaln-for-phylogenomics).
- Run time and memory depend on the number and size of the references and targets.

👀 **PhyloAln 2 is in the works** — faster, leaner, and an attempt to usher in a new era of reference-based alignment. *More to come…*

### Auxiliary scripts for PhyloAln and phylogenetic analyses

All scripts require Python >=3.7.4. For help, put `-h` or `--help` first.

#### transseq.py
Requires Biopython >=1.77.

```
scripts/transseq.py -h
Translate nucleotide sequences in a file to amino acid sequences.

Usage: scripts/transseq.py -i nt.fa -o aa.fa [options]
-i   input nucleotide FASTA file
-o   output amino acid FASTA file
-g   genetic code (default: 1, invertebrate mitochondrion: 5)
-t   symbol of termination (default: '*')
-c 0|1   translate an incomplete final codon into 'X' (default: 0)
-a 0|1   write six frames in order 0, 1, 2, -1, -2, -3 (default: 0, frame 0 only)
-n   number of workers (default: 1)
--ordered   write records in input order with multiple workers
-l   append to this log file (default: transseq.log, use '-' for stdout)
-h, --help   show this help message and exit

Example:
scripts/transseq.py -i nt.fa -o aa.fa -g 5 -t X -c 1 -a 1 -n 2 -l transseq.log

Written by Yu-Hao Huang (2017-2024) huangyh45@giz.gd.cn
```

#### revertransseq.py
Requires Biopython >=1.77.

```
scripts/revertransseq.py -h
Reverse-translate an aligned amino acid FASTA to aligned nucleotide sequences.

Usage: scripts/revertransseq.py -i nt.fa -b aligned-aa.fa -o aligned-nt.fa [options]
-i   nucleotide FASTA files or directories, separated by commas
-b   aligned amino acid FASTA to use as the blueprint
-o   output aligned nucleotide FASTA file
-g   genetic code (default: 1, invertebrate mitochondrion: 5)
-t   symbol of termination in the blueprint (default: '*')
-n   number of workers (default: 1)
--ordered   write records in blueprint order with multiple workers
-l   append to this log file (default: revertransseq.log, use '-' for stdout)
-h, --help   show this help message and exit

Example:
scripts/revertransseq.py -i nt1.fa,nt2.fa -b aligned-aa.fa -o aligned-nt.fa -g 5 -t X -n 2 -l revertransseq.log

Written by Yu-Hao Huang (2017-2024) huangyh45@giz.gd.cn
```

#### alignseq.py
Requires MAFFT >=7.467. The `translate` and `codon` modes also require Biopython >=1.77.

```
scripts/alignseq.py -h
Align sequences in a file with MAFFT.

Usage: scripts/alignseq.py -i input.fa -o output.fa [options]
-i   input sequences file
-o   output sequences file
-a   alignment type (direct/translate/codon/complement (experimental)/ncRNA (experimental), default: direct)
     translate aligns amino acid translations and codon also back-translates
     ncRNA requires MXSCARNA
-g   genetic code (default: 1, invertebrate mitochondrion: 5)
-t   symbol of termination (default: 'X')
-c 0|1   translate an incomplete final codon to 'X' in translate or codon (default: 0)
-m 0|1   delete intermediate amino acid files on success (default: 0)
-f   folder containing the MAFFT executables (default: use PATH)
-n   number of threads (default: 1)
-l   append to this log file (default: alignseq.log, use '-' for stdout)
-h, --help   show this help message and exit

Example:
scripts/alignseq.py -i input.fa -o output.fa -a codon -g 5 -m 1 -n 2

Written by Yu-Hao Huang (2017-2024) huangyh45@giz.gd.cn
```

#### connect.py
```
scripts/connect.py -h
Concatenate multiple alignments into a matrix.

Usage: scripts/connect.py -i inputdir [options]
-i   directory containing input FASTA alignments
-o   output concatenated FASTA alignment (default: all.fas)
-t   input format: phyloaln, orthograph or blastsearch (default: phyloaln)
-f   fill symbol for absent species (default: -)
-s   separator between species and sequence name in phyloaln IDs (default: .)
-x   input FASTA suffix (default: .fa)
-b   output partition file with the positions of each alignment (default: none)
-n   write the -b partition file in NEXUS format for IQ-TREE
-c   codon positions for -b (digits 1, 2, 3 only, default: whole loci)
-l   species file, one per line in output order
     (default: sort all species by name and save them to 'list')
-h, --help   show this help message and exit

Example:
scripts/connect.py -i inputdir -o all.fas -f N -b all.block -n -c 123

Written by Yu-Hao Huang (2018-2024) huangyh45@giz.gd.cn
```

#### merge_seqs.py
Merge the output alignments of different PhyloAln runs with the same reference alignments. Use a new output directory.
Usage:
```
scripts/merge_seqs.py output_dir PhyloAln_dir1 [PhyloAln_dir2 ...]
```

#### select_seqs.py
Select species or sequence IDs given as a comma-separated list. The suffix and separator default to `.fa` and `.`. To exclude the listed names, supply `yes` as the last argument.
Usage:
```
scripts/select_seqs.py input_dir names output_dir [suffix [separator [exclude]]]
```

#### trim_matrix.py
Trim columns and then rows by the number (≥1) or fraction (<1) of known sites. The defaults are `X` for unknown sites, `0.5` for columns, `0` for rows and `.fa` for the suffix.
Usage:
```
scripts/trim_matrix.py input_dir output_dir [unknown [columns [rows [suffix]]]]
```

#### root_tree.py
Requires ETE3 >=3.1.2.

Root a NEWICK tree at the midpoint by default, or supply one or more outgroup names separated by commas.
Usage:
```
scripts/root_tree.py input.nwk output.nwk [outgroup]
```

#### prune_tree.py
Requires ETE3 >=3.1.2.

Prune a NEWICK tree by giving a leaf name or a comma-separated list of leaves for each clade to remove.
Usage:
```
scripts/prune_tree.py input.nwk output.nwk clade1 [clade2 ...]
```

#### check_aln.py
Report sequences with low mean site frequency. Supply an output directory to save the remaining sequences. The defaults are `none`, `0.75`, `-`, `0.6` and `.fa`.
Usage:
```
scripts/check_aln.py input_dir [output_dir [frequency [gap [non_gap [suffix]]]]]
```

#### test_effect.py
Compare completeness and percent identity per alignment and in total. The defaults are `N`, `.` and `.fa`. To match columns, supply comma-separated names shared by both alignments.
Usage:
```
scripts/test_effect.py reference_dir:ref_name target_dir:target_name output_tsv [unknown [separator [suffix [names]]]]
```

### Citation
Huang Y-H, Sun Y-F, Li H, Li H-S, Pang H. 2024. PhyloAln: A Convenient Reference-Based Tool to Align Sequences and High-Throughput Reads for Phylogeny and Evolution in the Omic Era. Molecular Biology and Evolution 41(7):msae150. https://doi.org/10.1093/molbev/msae150

### Acknowledgments
We would like to thank these people for improvement of PhyloAln:  
- **Zong-Jin Jiang:** test of installation and suggestions of environment configuration
- **Yuan-Sen Liang:** test of installation
- **Xin-Hui Xia:** test of installation

### Questions & Answers
#### How can I obtain the reference alignments and the final tree?
Follow the [phylogenomics practice](#a-practice-using-phyloaln-for-phylogenomics) to collect orthologs, align them and build a tree. For other genes, you can obtain sequences from [NCBI](https://www.ncbi.nlm.nih.gov/) and adjust the alignment type and genetic code in `alignseq.py` and PhyloAln.
#### Does selection of the outgroup influence detection of foreign contamination? How can I choose an appropriate outgroup?
Outgroup choice had little effect for a fixed alignment in [our tests](https://doi.org/10.1093/molbev/msae150). When choosing references, prefer the sister group of the ingroup. A distant outgroup can make it harder to detect contaminants closely related to the ingroup.

Use `-u` for the closest outgroup or several outgroups and `--ingroup` to specify the ingroup. By default, all references serve as both groups. Lowering `--outgroup_weight` from its default of 0.9 relaxes the filter.
#### The required memory is too large to run PhyloAln.
For HMMER or Infernal searches, lower `--merge_storage` to merge redundant reads in smaller batches or disable merging with `--merge_len 0`, at the potential cost of spending more time. You can also reduce `--parallel`.
#### The positions of sites in the reference alignments are changed in the output alignments.
With HMMER, some gappy sites can be omitted or realigned. To retain more sites, try `--hmmbuild_parameters ' --symfrac' 0`. For MMseqs2 protein alignments, try `--mmseqs_msa2profile_parameters ' --match-mode' 0` to follow the non-gap columns of the first sequence. For all `*_parameters` arguments, quote each option name with a leading space and give its value separately.
#### How can I assemble the paired-end reads?
PhyloAln does not have the method to specifically assemble the paired-end reads. It only mapped all the sequences/reads into the alignments and build a consensus in the assemble and/or output steps. You can input both two paired-end read files for a single source/species (see `-i` and `-c` in [parameters](#detailed-parameters) for detail). Furthermore, if you focus on the effect of assembly using paired-end reads, you can first merge them by other tools (e.g., [fastp](https://github.com/OpenGene/fastp)) and then input the merged read files with or without unpaired read files into PhyloAln.
#### Can PhyloAln generate the alignments of multiple-copy genes for gene family analyses?
Actually, we have designed options of this possibility. You can try it like this:
```
PhyloAln -d reference_alignments_directory -c config.tsv -x .fa -o output_directory -p 20 -m codon -u outgroup -z all --overlap_len 30 --overlap_pident 98
```
`-z all` represents outputing all the assembled sequences instead of consensus of them. And you can adjust `--overlap_len` and `--overlap_pident` to find a best assembly for the genes.  
If the target sequences you provided contain those complete gene sequences instead of reads and genomic sequences with introns, you can see [A practice using PhyloAln for gene family analysis](#a-practice-using-phyloaln-for-gene-family-analysis) and [Example commands for different data and common mode for easy use](#example-commands-for-different-data-and-common-mode-for-easy-use), and find the modes gene_xxx2xxx to help you.
