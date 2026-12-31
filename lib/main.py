#!/usr/bin/env python3

import sys
import os
import argparse
from Bio import SeqIO
try:
	import aln as al
except ImportError:
	import lib.aln as al

def parameter(x):
	return str(x).strip()


def positive_int(value):
	value = int(value)
	if value < 1:
		raise argparse.ArgumentTypeError("must be a positive integer")
	return value


def prepared_mode(output, requested):
	"""Read the mode before applying presets or touching a resumed run."""
	marker = os.path.join(output, 'ok', 'prepare_ref.ok')
	if not os.path.isfile(marker):
		return None
	with open(marker) as handle:
		mode = handle.readline().strip()
	if mode:
		return mode
	# Earlier releases used an empty marker and wrote parameters.config only
	# after target preparation. Recover the backend even after an interruption.
	config = os.path.join(output, 'parameters.config')
	if os.path.isfile(config):
		with open(config) as handle:
			for line in handle:
				if line.startswith('search_mode:\t'):
					mode = line.split('\t', 1)[1].strip()
					if mode:
						return mode
	ref_dir = os.path.join(output, 'ref_hmm')
	families = []
	if os.path.isdir(ref_dir):
		files = set(os.listdir(ref_dir))
		if 'ref_profile.dbtype' in files or 'ref_profile' in files:
			families.append(('mmseqs', 'mmseqs-sto', 'mmseqs-hmm'))
		for suffix, index, scan, per_locus in (
				('.hmm', '.h3', 'hmmer-db', ('hmmer', 'hmmer-sto', 'hmmer-hmm')),
				('.cm', '.i1', 'infernal-db', ('infernal-sto', 'infernal-cm'))):
			model = 'ref' + suffix
			if any(model + index + end in files for end in 'mifp'):
				families.append((scan,))
			elif any(name.endswith(suffix) for name in files):
				# Native hmmemit produces a paired .hmm and .ref.fas even for
				# custom input suffixes. hmmbuild leaves a .sto instead.
				if suffix == '.hmm' and any(name[:-4] + '.ref.fas' in files for name in files if name.endswith('.hmm')):
					per_locus = ('hmmer-hmm',)
				families.append(per_locus)
				# A lone ref.hmm or ref.cm could also be a database missing its indexes.
				if model in files and not files.intersection(('ref.sto', 'ref.ref.fas')):
					families.append((scan,))
	if any(requested in modes for modes in families):
		return requested
	if len(families) == 1:
		return families[0][0]
	raise ValueError("ambiguous legacy reference files, supply the original -j mode or use a fresh -o")


def nucleotide_reference(args):
	# In PhyloAln "dna" also denotes direct protein-to-protein alignment.
	if args.mode:
		return args.mol_type == 'dna' and not args.mode.endswith('2prot')
	if args.mol_type != 'dna':
		return args.mol_type == 'dna_codon'
	paths = [args.aln] if args.aln else []
	if not paths and args.aln_dir:
		paths = (os.path.join(args.aln_dir, name) for name in os.listdir(args.aln_dir)
			if name.endswith(args.aln_suffix))
	# A short protein or a gappy first row can use only IUPAC base symbols.
	fmt = 'stockholm' if args.search_mode == 'mmseqs-sto' else 'fasta'
	bases = set()
	for path in paths:
		with open(path) as handle:
			for record in SeqIO.parse(handle, fmt):
				bases.update(str(record.seq).upper())
				if not bases.issubset('ACGTUNRYKMSWBDHV-.?'):
					return False
	return bool(bases)


def configure_search(args, parser):
	if args.search_mode.startswith('mmseqs') and args.split_len:
		native = args.search_mode.replace('mmseqs', 'hmmer')
		parser.error(f"MMseqs2 searches whole contigs. Omit -l or use -j {native} for target splitting.")
	if args.search_mode in ('mmseqs', 'mmseqs-sto'):
		native = 'hmmer-sto' if args.search_mode == 'mmseqs-sto' else 'hmmer'
		if nucleotide_reference(args):
			parser.error(f"PhyloAln's MMseqs2 search does not support nucleotide profiles. Use -j {native} for DNA/RNA alignments, -m codon for translated codon FASTA, or -e prot2prot for direct protein alignment.")
	if args.mode and args.mode.endswith('2genome') and not args.search_mode.startswith('mmseqs'):
		args.split_len = 200
	if args.search_mode == 'mmseqs-hmm':
		if args.hmmbuild_parameters:
			parser.error("--hmmbuild_parameters requires an alignment with -j hmmer. Omit it for existing models with -j mmseqs-hmm or -j hmmer-hmm.")
		if args.hmmsearch_parameters:
			parser.error("--hmmsearch_parameters requires native search. Use -j hmmer-hmm with a matching model NAME (aln for -a) and -m prot for translated targets.")
		if args.mol_type not in ('prot', 'dna') or (args.mode and 'prot2' not in args.mode):
			parser.error("mmseqs-hmm requires a protein template. Use -m prot or -e prot2prot, or -j hmmer-hmm -m dna for nucleotide models.")
		if not args.hmmemit_parameters:
			args.hmmemit_parameters = ['-N', '64']
		if '-a' not in args.hmmemit_parameters:
			args.hmmemit_parameters.append('-a')
		if '--seed' not in args.hmmemit_parameters:
			args.hmmemit_parameters.extend(['--seed', '42'])
		options = args.mmseqs_msa2profile_parameters or []
		if '--match-mode' not in options:
			options.extend(['--match-mode', '0'])
		elif any(options[i+1:i+2] != ['0'] for i, option in enumerate(options) if option == '--match-mode'):
			parser.error("mmseqs-hmm needs --match-mode 0 to retain HMM match columns")
		for i, option in enumerate(options):
			if option == '--skip-query' and (i+1 == len(options) or options[i+1] not in ('0', 'false', 'FALSE')):
				parser.error("mmseqs-hmm needs the consensus row to retain HMM match columns. Omit --skip-query.")
		args.mmseqs_msa2profile_parameters = options
	if args.hmmemit_parameters is None:
		args.hmmemit_parameters = ['-N', '15', '-a']
	if args.mmseqs_msa2profile_parameters is None:
		args.mmseqs_msa2profile_parameters = ['--match-mode', '1']


def main(args):
	# the arguments
	version = '1.3'
	parser = argparse.ArgumentParser(
		prog='PhyloAln',
		usage="%(prog)s [options] (-a FILE | -d DIR [-x SUFFIX]) (-s SPECIES -i FILE [FILE ...] | -c CONFIG)",
		description=f"PhyloAln v{version}\n\n"
		            "A program to directly generate multiple sequence alignments from FASTA/FASTQ files based on reference alignments for phylogenetic analyses.\n"
		            "Citation: Huang Y-H, Sun Y-F, Li H, Li H-S, Pang H. 2024. MBE. 41(7):msae150. https://doi.org/10.1093/molbev/msae150",
		epilog="Written by Yu-Hao Huang (2023-2026) huangyh45@giz.gd.cn",
		formatter_class=argparse.RawDescriptionHelpFormatter,
	)
	parser.add_argument('-a', '--aln', type=os.path.abspath, help="single reference file (FASTA, Stockholm, HMM or CM)")
	parser.add_argument('-d', '--aln_dir', type=os.path.abspath, help="directory of reference files with a common suffix (use -x)")
	parser.add_argument('-x', '--aln_suffix', default='.fa', help="reference file suffix for -d (default: %(default)s)")
	parser.add_argument('-s', '--species', help="species ID for the input files supplied with -i")
	parser.add_argument('-i', '--input', type=os.path.abspath, nargs='+', help="one or more FASTA/FASTQ files for a single species (-s). Files ending in .gz are supported")
	parser.add_argument('-c', '--config', type=os.path.abspath, help="headerless TSV with one row per species. Separate the species ID and comma-separated absolute file paths with a tab")
	parser.add_argument('-f', '--file_format', choices=['guess', 'fastq', 'fasta'], default='guess', help="input sequence format (default: %(default)s)")
	parser.add_argument('-o', '--output', default='PhyloAln_out', type=os.path.abspath, help="output directory (default: %(default)s)")
	parser.add_argument('-p', '--cpu', type=int, default=8, help="CPU budget for parallel tasks (default: %(default)d)")
	parser.add_argument('--parallel', type=int, help="number of alignments to process in parallel, sharing the CPU budget (default and maximum: the smaller of the alignment count and --cpu)")
	parser.add_argument('-e', '--mode', choices=['dna2reads', 'prot2reads', 'codon2reads', 'fast_dna2reads', 'fast_prot2reads', 'fast_codon2reads', 'dna2trans', 'prot2trans', 'codon2trans', 'dna2genome', 'prot2genome', 'codon2genome', 'rna2rna', 'prot2prot', 'codon2codon', 'gene_dna2dna', 'gene_rna2rna', 'gene_codon2codon', 'gene_codon2dna', 'gene_prot2prot', 'gene_prot2dna', 'gene_dna2genome', 'gene_codon2genome', 'gene_prot2genome'], help="preset that overrides the options it sets (see README for examples)")
	parser.add_argument('-m', '--mol_type', choices=['dna', 'prot', 'codon', 'dna_codon'], help="dna for direct nucleotide or protein alignment (default), prot for nucleotide targets with protein references, codon for translated codon FASTA, dna_codon to translate after alignment")
	parser.add_argument('-g', '--gencode', type=int, default=1, help="genetic code for translation (default: %(default)d, standard code). See https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi")
	parser.add_argument('--ref_split_len', type=positive_int, help="segment length for a single FASTA reference (-a, hmmer or mmseqs)")
	parser.add_argument('-l','--split_len', type=positive_int, help="target window length (default: off, unavailable with MMseqs2)")
	parser.add_argument('--split_slide', type=positive_int, help="step between target windows (default: half of -l)")
	parser.add_argument('-j', '--search_mode', choices=['mmseqs', 'mmseqs-sto', 'mmseqs-hmm', 'hmmer', 'hmmer-sto', 'hmmer-hmm', 'hmmer-db', 'infernal-sto', 'infernal-cm', 'infernal-db'], help="search tool and reference format (default: hmmer for FASTA). Infernal is experimental")
	parser.add_argument('-n', '--no_reverse', action='store_true', help="skip reverse strands in HMMER and translated MMseqs2 searches")
	parser.add_argument('--codon', action='store_true', help="translate only forward frame 1 for coding sequence targets. Implies -n")
	parser.add_argument('--merge_len', type=int, default=250, help="merge identical target sequences up to this length before HMMER or Infernal searches (default: %(default)d, 0 disables merging)")
	parser.add_argument('--merge_storage', type=float, default=50, help="batch size for merging, in billions of sequence characters (default: %(default).2f). This setting does not cap memory use")
	parser.add_argument('--mmseqs_convertmsa_parameters', type=parameter, nargs='+', default=['--identifier-field', '0'], help="MMseqs2 convertmsa options (default: --identifier-field 0)")
	parser.add_argument('--mmseqs_msa2profile_parameters', type=parameter, nargs='+', help="MMseqs2 msa2profile options (default for alignments: --match-mode 1)")
	parser.add_argument('--mmseqs_esearch_parameters', type=parameter, nargs='+', default=['--min-length', '12', '--strand', '2', '-e', '0.1'], help="MMseqs2 easy-search options (default: --min-length 12 --strand 2 -e 0.1)")
	parser.add_argument('--hmmbuild_parameters', type=parameter, nargs='+', default=[], help="additional HMMER hmmbuild options for FASTA or Stockholm references (default: none)")
	parser.add_argument('--hmmsearch_parameters', type=parameter, nargs='+', default=[], help="additional HMMER hmmsearch or hmmscan options (default: none)")
	parser.add_argument('--hmmemit_parameters', type=parameter, nargs='+', help="hmmemit options (HMMER default: -N 15 -a)")
	parser.add_argument('--cmbuild_parameters', type=parameter, nargs='+', default=['-F'], help="Infernal cmbuild options for reference preparation (default: -F)")
	parser.add_argument('--cmcalibrate_parameters', type=parameter, nargs='+', default=[], help="additional Infernal cmcalibrate options for reference preparation (default: none)")
	parser.add_argument('--cmsearch_parameters', type=parameter, nargs='+', default=[], help="additional Infernal cmsearch or cmscan options (default: none)")
	parser.add_argument('--cmemit_parameters', type=parameter, nargs='+', default=['-N', '15', '-a', '--dna'], help="Infernal cmemit sampling options (default: -N 15 -a --dna)")
	parser.add_argument('--emit_sample_num', type=int, default=10, help="consensus samples per model for HMMER or Infernal (default: %(default)d)")
	parser.add_argument('--infernal_no_replace', action='store_true', help="retain U instead of converting it to T when reading Infernal search results")
	parser.add_argument('--trim_pos', type=int, default=5, help="maximum positions to trim at either end (default: %(default)d, measured in amino acids for prot and codon)")
	parser.add_argument('--extend_pos', type=int, default=0, help="maximum positions to extend at an untrimmed end (default: %(default)d, measured in amino acids for prot and codon)")
	parser.add_argument('--pos_freq', type=float, default=0.2, help="minimum reference site frequency for trimming and extending ends (default: %(default).2f)")
	parser.add_argument('-b', '--no_assemble', action='store_true', help="disable overlap-based assembly")
	parser.add_argument('--overlap_len', type=int, default=30, help="minimum overlap length for assembly (default: %(default)d)")
	parser.add_argument('--overlap_pident', type=float, default=98, help="minimum overlap percent identity for assembly (default: %(default).2f)")
	parser.add_argument('-t', '--no_out_filter', action='store_true', help="disable filtering of foreign or low-signal sequences by conservation score")
	parser.add_argument('-u', '--outgroup', nargs='+', default=[], help="outgroup species for the conservation filter (default: all reference sequences)")
	parser.add_argument('--ingroup', nargs='+', default=[], help="ingroup species for the conservation filter (default: references outside the outgroup, or all if all are outgroups)")
	parser.add_argument('-q', '--sep', default='.', help="separator between species and gene IDs in alignment headers (default: %(default)s)")
	parser.add_argument('--outgroup_weight', type=float, default=0.9, help="outgroup score weight for the conservation filter (default: %(default).2f, smaller values relax filtering)")
	parser.add_argument('--intron_len', type=int, help="maximum distance for joining target fragments across introns. Use with -b and -z all, expression or length (default: off, 20000 for gene_*2genome presets)")
	parser.add_argument('-r', '--no_cross_species', action='store_true', help="disable cross-contamination filtering between species")
	parser.add_argument('--cross_overlap_len', type=int, default=30, help="minimum overlap length for cross-contamination detection (default: %(default)d)")
	parser.add_argument('--cross_overlap_pident', type=float, default=98, help="minimum overlap percent identity for cross-contamination detection (default: %(default).2f)")
	parser.add_argument('--min_exp', type=float, default=0.2, help="minimum expression for cross-contamination detection (default: %(default).2f)")
	parser.add_argument('--min_exp_fold', type=float, default=5, help="minimum expression fold change for cross-contamination detection (default: %(default).2f)")
	parser.add_argument('-w', '--unknow_symbol', default='N', help="single character for missing sites in nt_out (default: %(default)s)")
	parser.add_argument('--unknow_prot', default='X', help="single character for missing translated amino acids in aa_out (default: %(default)s)")
	parser.add_argument('-z', '--final_seq', choices=['consensus', 'consensus_strict', 'all', 'expression', 'length'], default='consensus', help="output per species (default: %(default)s). consensus selects the most common bases, consensus_strict masks conflicts, all keeps all surviving sequences, expression selects the highest read count and length selects the longest sequence")
	parser.add_argument('-y', '--no_ref', action='store_true', help="omit reference sequences from the output. Recommended for prebuilt HMM or CM models")
	parser.add_argument('-k', '--keep_seqid', action='store_true', help="keep original target IDs with -b and non-consensus output. Otherwise append source IDs to the generated FASTA headers")
	parser.add_argument('--info_max_seqs', type=int, default=5000, help="limit on the number of target sequences per species for tracking sequence information (default: %(default)d, ignored with -k)")
	parser.add_argument('-v', '--version', action='version', version=f"%(prog)s v{version}")
	args = parser.parse_args(args)
	hmm = (args.aln or args.aln_suffix).lower().endswith('.hmm')
	if args.search_mode == 'mmseqs' and hmm:
		args.search_mode = 'mmseqs-hmm'
	# An ambiguous legacy cache requires an explicit choice before defaulting to HMMER.
	try:
		prepared = prepared_mode(args.output, args.search_mode)
	except ValueError as error:
		parser.error(str(error))
	args.search_mode = args.search_mode or 'hmmer'
	if prepared and prepared != args.search_mode:
		parser.error(f"Output directory prepared with '{prepared}'. Repeat -j {prepared} to resume, or use a fresh -o for '{args.search_mode}'.")
	if args.search_mode == 'hmmer' and hmm:
		parser.error("For prebuilt HMMs use -j hmmer-hmm or -j hmmer-db, or -j mmseqs-hmm for protein models.")
	if args.mol_type is None:
		args.mol_type = 'dna'
		if args.search_mode == 'mmseqs-hmm' and args.mode is None:
			print("\nWarning: mmseqs-hmm with the default -m dna assumes protein targets. Use -m prot for nucleotide targets.")

	# automatically set the parameters when mode is set for easy use and check the search mode
	if args.mode is not None:
		if args.mode in ['rna2rna', 'prot2prot', 'codon2codon']:
			args.no_reverse = True
			args.no_assemble = True
			args.no_cross_species = True
			args.merge_len = 0
			if args.mode == 'codon2codon':
				args.mol_type = 'codon'
				args.codon = True
			else:
				args.mol_type = 'dna'
				if args.mode == 'prot2prot':
					args.unknow_symbol = 'X'
		elif args.mode.startswith('gene_'):
			args.no_assemble = True
			args.no_cross_species = True
			args.merge_len = 0
			args.final_seq = 'all'
			args.keep_seqid = True
			args.unknow_symbol = '-'
			args.unknow_prot = '-'
			if args.mode.endswith('2dna'):
				args.no_reverse = False
			elif args.mode.endswith('2genome'):
				args.no_reverse = False
				args.intron_len = 20000
			else:
				args.no_reverse = True
				if args.mode.endswith('2codon'):
					args.codon = True
			if args.mode in ['gene_prot2dna', 'gene_prot2genome']:
				args.mol_type = 'prot'
			elif args.mode.startswith('gene_codon2'):
				args.mol_type = 'codon'
			else:
				args.mol_type = 'dna'
			#if args.mode == 'gene_prot2prot':
			#	args.unknow_symbol = 'X'
		else:
			if 'dna2' in args.mode:
				args.mol_type = 'dna'
			elif 'prot2' in args.mode:
				args.mol_type = 'prot'
			elif 'codon2' in args.mode:
				args.mol_type = 'codon'
			if args.mode.endswith('reads') and not args.mode.startswith('fast_'):
				args.no_assemble = False
			else:
				args.no_assemble = True
			if args.mode.endswith('reads'):
				args.no_cross_species = False
			else:
				args.no_cross_species = True
				args.merge_len = 0
	configure_search(args, parser)
	if args.search_mode.startswith('infernal'):
		if args.no_reverse:
			print("\nWarning: Infernal will search both strands itself even if reverse strand search is disabled! If you want to only search the positive strand, please include this parameter in '--cmsearch_parameters': ' --toponly'!")
		else:
			print("\nWarning: reverse strand search is automatically disabled, because Infernal will search both strands itself!")
			args.no_reverse = True
		if args.split_len:
			print("\nWarning: target sequences are not recommended to be splitted before Infernal search, because Infernal is able to search the whole genome sequences and is always used to search targets without introns!")
	elif args.search_mode.startswith('mmseqs'):
		if args.codon or (args.no_reverse and not args.mol_type.startswith('dna')):
			# --strand alone has no effect on translated ORFs. Explicit PhyloAln
			# direction settings take precedence over MMseqs2 passthrough options.
			options = args.mmseqs_esearch_parameters
			forced = {'--strand': '1', '--reverse-frames': '0'}
			if args.codon:
				forced['--forward-frames'] = '1'
			for flag, value in forced.items():
				while flag in options:
					index = options.index(flag)
					del options[index:index+2]
				options.extend([flag, value])
		# MMseqs2 prepares the requested strands itself.
		args.no_reverse = True
	if args.search_mode in ['mmseqs-hmm', 'hmmer-hmm', 'hmmer-db', 'infernal-cm', 'infernal-db'] and not args.no_ref:
		print("\nWarning: reference sequence output is recommended to be disabled through '-y'/'--no_ref', because HMM/CM models have no specific reference sequences!")
	if args.search_mode not in ['hmmer', 'mmseqs'] and args.mol_type == 'codon':
		print(f"\nError: codon reference is not supported in the search mode '{args.search_mode}', please choice the search mode 'hmmer' or 'mmseqs' for codon reference instead!")
		sys.exit(1)

	# parse the alignment files
	alns = {}
	if args.ref_split_len:
		if args.aln_dir:
			print("\nError: split of the alignment is not supported for multiple alignments, please input a single alignment file through '-a' or '--aln'!")
			sys.exit(1)
		elif args.final_seq == 'all':
			print("\nError: split of the alignment is not supported to output all sequences, please choice other options to keep unqiue sequences instead!")
			sys.exit(1)
		elif args.search_mode not in ['hmmer', 'mmseqs']:
			print("\nError: split of the alignment is not supported for STO/HMM/CM files, please choice other search modes instead!")
			sys.exit(1)
		elif args.aln:
			alns = al.split_ref(args.aln, args.ref_split_len)
	elif args.aln:
		alns['aln'] = args.aln
	elif args.aln_dir:
		filenames = os.listdir(args.aln_dir)
		if args.search_mode == 'mmseqs-hmm':
			filenames.sort()
		for filename in filenames:
			if filename.endswith(args.aln_suffix):
				name = filename.replace(args.aln_suffix, '')
				if args.search_mode == 'mmseqs-hmm' and args.aln_suffix:
					name = filename[:-len(args.aln_suffix)]
				alns[name] = os.path.join(args.aln_dir, filename)
	if not alns:
		print("\nError: fail to find any alignment!")
		sys.exit(1)
	if args.search_mode == 'mmseqs-hmm':
		try:
			alns = al.mmseqs_hmm_loci(alns)
		except (OSError, ValueError) as error:
			parser.error(str(error))

	# parse the species data
	rawdata = {}
	if args.species and args.input:
		rawdata[args.species] = args.input
	elif args.config:
		for line in open(args.config):
			arr = line.rstrip().split("\t")
			rawdata[arr[0]] = arr[1].split(',')
	if not rawdata:
		print("\nError: fail to find any species data!")
		sys.exit(1)

	# check the unknow symbol, codon search, outgroup, and intron length to predict genes, as well as parse the parallel task number and length to split
	if len(args.unknow_symbol) > 1 or len(args.unknow_prot) > 1:
		print("\nError: the symbol representing unknown bases should be single character!")
		sys.exit(1)
	if args.codon and not args.no_reverse:
		print("\nWarning: reverse strand search is automatically disabled in codon search!")
		args.no_reverse = True
	if not args.outgroup and not args.no_out_filter:
		print("\nWarning: no outgroup was set, all the sequences in the alignments will be considered as outgroups with all sequences as ingroups in foreign sequence filter!")
	if args.intron_len and not (args.no_assemble and not args.final_seq.startswith('consensus')):
		print("\nWarning: prediction considering introns is not supported for sequences or reads required to be assembled or used to build a consensus, because it will cause difficult conditions and error, please disable prediction with introns (not set '--intron_len') or assembly step (set '-b'/'--no_assemble') and consensus step (set '-z'/'--final_seq' as 'all'/'expression'/'length')!")
	if args.parallel is None:
		args.parallel = min(len(alns), args.cpu)
	else:
		args.parallel = min(args.parallel, len(alns), args.cpu)
	if args.split_len is not None and args.split_slide is None:
		args.split_slide = max(1, args.split_len // 2)

	# create and enter the output directory, and output the splitted reference alignments
	if not os.path.isdir(args.output):
		os.makedirs(args.output)
	os.chdir(args.output)
	if not os.path.isdir('ok'):
		os.mkdir('ok')
	if args.ref_split_len:
		if not os.path.isdir('ref_split'):
			os.mkdir('ref_split')
		for aln, aln_seqstr in alns.items():
			outfile = open(os.path.join('ref_split', aln + '.fa'), 'w')
			outfile.write(aln_seqstr)
			outfile.close()
			alns[aln] = os.path.join('ref_split', aln + '.fa')

	# prepare the reference and target files
	al.prepare_ref(alns, args)
	if args.search_mode.startswith('mmseqs'):
		if not args.mol_type.startswith('dna') and args.gencode != 1:
			args.mmseqs_esearch_parameters.extend(['--translation-table', str(args.gencode)])
	else:
		al.prepare_target(rawdata, args)

	if args.search_mode.endswith('-db'):
		# map (by HMMER hmmscan / Infernal cmscan) and extract the target reads/sequences when searching HMMER or Infernal database
		al.map_reads(args)
		alns = al.extract_reads('map_reads.txt', 'extract_reads', args.search_mode, args.infernal_no_replace)
	elif args.search_mode.startswith('mmseqs'):
		# map by MMseqs2 and extract the target reads/sequences
		al.mmseqs2(alns, rawdata, args)
	elif not os.path.isdir('map'):
		os.mkdir('map')

	# map and extract the target reads/sequences (when not to search HMMER or Infernal database), assemble the sequences and remove the contamination of each alignments
	al.assemble_mp(alns, rawdata, args)

	# concatenate the output alignments if split the reference alignment
	if args.ref_split_len:
		al.concatenate('nt_out', alns, args.unknow_symbol, args.mol_type)
		if args.mol_type != 'dna':
			al.concatenate('aa_out', alns, args.unknow_prot, args.mol_type)

if __name__ == "__main__":
	main(sys.argv[1:])

