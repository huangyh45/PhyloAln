#!/usr/bin/env python3

import sys
import os
import re
import shutil
import tempfile
import unicodedata
from ast import literal_eval
from collections import Counter
from contextlib import ExitStack
from ctypes import c_float
import warnings
from Bio import SearchIO, AlignIO, SeqIO, BiopythonWarning
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from Bio.Seq import reverse_complement, translate
try:
	import library as lib
	import read_ids
except ImportError:
	import lib.library as lib
	from lib import read_ids

# split the reference alignments into short alignments
def split_ref(alnfile, split_len):
	print("\nSplitting the reference alignment into short alignments...")
	seqs = lib.read_fastx(alnfile, 'fasta')
	aln_len = len(list(seqs.values())[0])
	alns = {}
	i = 0
	while i * split_len < aln_len:
		alns['aln_' + str(i)] = ''
		end = i * split_len + split_len
		# for final alignments and avoid too short length < 30
		if end + 30 > aln_len:
			end = aln_len
		for seqid, seqstr in seqs.items():
			alns['aln_' + str(i)] += ">{}\n{}\n".format(seqid, seqstr[i*split_len:end])
		if end >= aln_len:
			break
		i += 1
	return alns

# translate the (gappy) sequences in a FASTA file
def trans_seq(filename, output, gencode=1, dna_codon_unknow=None):
	seqs = lib.read_fastx(filename, 'fasta')
	outfile = open(output, 'w')
	for seqid, seqstr in seqs.items():
		tran_str = ''
		i = 0
		while i < len(seqstr):
			if seqstr[i:i+3] == '---':
				tran_str += '-'
			elif dna_codon_unknow:
				try:
					tran_str += translate(seqstr[i:i+3], table=gencode)
				except:
					tran_str += dna_codon_unknow
			else:
				tran_str += translate(seqstr[i:i+3], table=gencode)
			i += 3
		outfile.write(">{}\n{}\n".format(seqid, tran_str))
	outfile.close()

# construct HMM/CM file by hmmbuild/cmbuild
def hmmbuild(alnfile, group_name, cpu=1, tool='hmmbuild', suffix='.hmm', moltype='dna', gencode=1, parameters=[], calibrate_parameters=[]):
	if tool == 'mmseqs':
		if moltype == 'codon':
			trans_seq(alnfile, os.path.join('ref_hmm', group_name + '.aa.fas'), gencode=gencode)
			return 0, group_name, os.path.join('ref_hmm', group_name + '.aa.fas')
		else:
			return 0, group_name, alnfile
	log = open(os.path.join('ref_hmm', group_name + '.log'), 'w')
	if moltype == 'codon':
		trans_seq(alnfile, os.path.join('ref_hmm', group_name + '.aa.fas'), gencode=gencode)
		cmd = [tool, '-O', os.path.join('ref_hmm', group_name + '.sto'), '-n', group_name]
		if tool == 'hmmbuild':
			cmd.extend(['--cpu', str(cpu)])
		cmd.extend(parameters)
		cmd.extend([os.path.join('ref_hmm', group_name + suffix), os.path.join('ref_hmm', group_name + '.aa.fas')])
	else:
		cmd = [tool, '-O', os.path.join('ref_hmm', group_name + '.sto'), '-n', group_name]
		if tool == 'hmmbuild':
			cmd.extend(['--cpu', str(cpu)])
		cmd.extend(parameters)
		cmd.extend([os.path.join('ref_hmm', group_name + suffix), alnfile])
	ifcomplish = lib.runcmd(cmd, log, stdout=False)
	if ifcomplish:
		if tool == 'cmbuild':
			cmd = ['cmcalibrate', '--cpu', str(cpu)]
			cmd.extend(calibrate_parameters)
			cmd.append(os.path.join('ref_hmm', group_name + '.cm'))
			ifcomplish = lib.runcmd(cmd, log, stdout=False)
		log.close()
		if ifcomplish:
			return 0, group_name
		else:
			return 1, group_name
	else:
		log.close()
		return 1, group_name

# emit alignment from HMM/CM file by hmmemit/cmemit
def hmmemit(alnfile, group_name, cpu=1, tool='hmmemit', suffix='.hmm', parameters=[], sample_num=10, fetch=None):
	log = open(os.path.join('ref_hmm', group_name + '.log'), 'w')
	model_file = os.path.join('ref_hmm', group_name + suffix)
	if fetch:
		# A model named 'ref' would overwrite the database during extraction.
		if os.path.isfile(model_file) and os.path.isfile(alnfile) and os.path.samefile(model_file, alnfile):
			model_file += '.fetched'
		cmd = [fetch, '-o', model_file, alnfile, group_name]
		ifcomplish = lib.runcmd(cmd, log, stdout=False)
		if not ifcomplish:
			log.close()
			return 1, group_name
	else:
		outfile = open(model_file, 'w')
		for line in open(alnfile):
			outfile.write(line)
		outfile.close()
	seqs = {}
	for i in range(sample_num):
		cmd = [tool, '-o', os.path.join('ref_hmm', group_name + '.sto')]
		cmd.extend(parameters)
		cmd.append(model_file)
		ifcomplish = lib.runcmd(cmd, log, stdout=False)
		if not ifcomplish:
			log.close()
			return 1, group_name
		seqs['sample' + str(i+1)] = ''
		alignment = AlignIO.read(os.path.join('ref_hmm', group_name + '.sto'), "stockholm")
		cons_pos = alignment._per_col_annotations['reference_annotation']
		for j in range(alignment.get_alignment_length()):
			if cons_pos[j] != '.':
				seq_comp = {}
				for seq in alignment:
					base = str(seq.seq)[j].upper().replace('.', '-').replace('~', '-')
					seq_comp.setdefault(base, 0)
					seq_comp[base] += 1
				seqs['sample' + str(i+1)] += max(seq_comp, key=seq_comp.get)
	outfile = open(os.path.join('ref_hmm', group_name + '.ref.fas'), 'w')
	for seqid, seqstr in seqs.items():
		outfile.write(f">{seqid}\n{seqstr}\n")
	outfile.close()
	os.remove(os.path.join('ref_hmm', group_name + '.sto'))
	log.close()
	return 0, group_name

def protein_hmms(path):
	"""Index complete text models by byte range so duplicate NAMEs remain distinct."""
	start = None
	with open(path, 'rb') as source:
		for line in source:
			if not line.strip():
				continue
			if start is None:
				if not line.startswith(b'HMMER'):
					raise ValueError(f"Expected a HMMER model in {path}")
				start = source.tell() - len(line)
				name = alphabet = None
			elif line.startswith(b'NAME'):
				name = line[4:].strip().decode()
			elif line.startswith(b'ALPH'):
				alphabet = line[4:].strip().lower()
			elif line.startswith(b'HMMER'):
				raise ValueError(f"Missing // between models in {path}")
			elif line.strip() == b'//':
				if not name or not alphabet:
					raise ValueError(f"Missing HMM NAME or ALPH in {path}")
				if alphabet != b'amino':
					raise ValueError(f"mmseqs-hmm requires protein models. Use -j hmmer-hmm -m dna for a nucleotide model: {path} ({name})")
				yield name, start, source.tell() - start
				start = None
	if start is not None:
		raise ValueError(f"Missing final // in {path}")


def mmseqs_hmm_loci(alns):
	def filename_key(name):
		name = unicodedata.normalize('NFD', name)
		return unicodedata.normalize('NFC', name.casefold())

	def generated_locus(base, suffix=''):
		# Leave room for the longest per-locus filename on 255-byte filesystems.
		limit = 255 - len('.assemble_info.tsv') - len(suffix)
		base = base[:limit]
		while len(os.fsencode(base)) > limit:
			base = base[:-1]
		return base + suffix

	# Reserve stems before naming models, even on case-sensitive filesystems.
	used = {filename_key(stem): None for stem in alns}
	loci = {}
	for stem, path in alns.items():
		models = list(protein_hmms(path))
		if not models:
			raise ValueError(f"No HMMER models in {path}")
		if len(models) == 1:
			key = filename_key(stem)
			if used[key] is not None:
				raise ValueError(f"Conflicting single-model loci '{used[key]}' and '{stem}'. Rename one input file.")
			used[key] = stem
			loci[stem] = (path, 0, None)
			continue
		for name, start, size in models:
			base = stem + '_' + re.sub(r'[^a-zA-Z0-9_.-]', '_', name)
			locus = generated_locus(base)
			i = 1
			while filename_key(locus) in used:
				i += 1
				locus = generated_locus(base, f'_{i}')
			used[filename_key(locus)] = locus
			loci[locus] = (path, start, size)
	return loci


def mmseqs_hmm(model, group_name, cpu, parameters):
	"""Project sampled sequences onto the match states of one HMMER protein model."""
	path, start, size = model
	prefix = os.path.join('ref_hmm', group_name)
	with open(prefix + '.log', 'w') as log, tempfile.TemporaryDirectory(dir='ref_hmm') as tmp:
		alnfile = path
		if size is not None:
			# Sample each model separately with the same seed as a standalone file.
			alnfile = os.path.join(tmp, 'model.hmm')
			log.write(f"Model from {path} at byte {start}\n")
			with open(path, 'rb') as source, open(alnfile, 'wb') as output:
				source.seek(start)
				output.write(source.read(size))
		anchor = os.path.join(tmp, 'consensus.fa')
		samples = os.path.join(tmp, 'samples.sto')
		for cmd in (['hmmemit', '-o', anchor, '-c', alnfile],
				['hmmemit', '-o', samples, *parameters, alnfile]):
			if not lib.runcmd(cmd, log, stdout=False):
				raise ValueError(f"Failed to emit {path}, see {prefix}.log")
		consensus = str(SeqIO.read(anchor, 'fasta').seq).upper()
		alignment = AlignIO.read(samples, 'stockholm')
		rf = alignment.column_annotations['reference_annotation']
		match = [i for i, mark in enumerate(rf) if mark != '.']
		if len(match) != len(consensus) or '-' in consensus:
			raise ValueError(f"Invalid HMM match columns for {path}")
		# An ungapped first sequence anchors every match state in --match-mode 0.
		with open(prefix + '.ref.fas', 'w') as output:
			output.write(f">consensus\n{consensus}\n")
			for num, record in enumerate(alignment, 1):
				seq = str(record.seq).upper()
				projected = ''.join(seq[i] for i in match)
				output.write(f">sample{num}\n{projected}\n")
	return 0, group_name, prefix + '.ref.fas'


def write_mmseqs_alignments(results, args):
	# convertmsa uses the first sequence identifier for alignments without a GF ID.
	# Keep original names in the reference FASTA, even for repeated species IDs.
	aln_format = 'stockholm' if args.search_mode == 'mmseqs-sto' else 'fasta'
	used = set()
	with open('first2alnid.tsv', 'w') as ids, open(os.path.join('ref_hmm', 'ref.sto'), 'w') as sto:
		for num, (_, group_name, path) in enumerate(results, 1):
			alignment = AlignIO.read(path, aln_format)
			if args.mol_type != 'codon' and args.search_mode != 'mmseqs-hmm':
				AlignIO.write([alignment], os.path.join('ref_hmm', group_name + '.ref.fas'), 'fasta')
			first = alignment[0]
			if first.id in used or args.search_mode == 'mmseqs-hmm':
				reserved = {record.id for record in alignment}
				first.id = f'PhyloAln_{num}'
				while first.id in reserved or first.id in used:
					first.id += '_'
				first.annotations.pop('start', None)
				first.annotations.pop('end', None)
			used.add(first.id)
			ids.write(f"{first.id}\t{group_name}\n")
			AlignIO.write([alignment], sto, 'stockholm')


# prepare the reference files
def prepare_ref(alns, args):
	np = min(args.parallel, len(alns), args.cpu)
	ncpu = int(args.cpu / np)

	print("\nPreparing the reference alignments...")
	if os.path.isfile(os.path.join('ok', 'prepare_ref.ok')):
		print("\nUsing the existing reference files in directory 'ref_hmm'")
	else:
		if not os.path.isdir('ref_hmm'):
			os.mkdir('ref_hmm')
		if not args.search_mode.endswith('-db'):
			args_list = []
			if args.search_mode == 'hmmer-hmm':
				kwds = {'tool': 'hmmemit', 'suffix': '.hmm', 'parameters': args.hmmemit_parameters, 'sample_num': args.emit_sample_num}
				print("\nEmitting alignments from HMMs...")
			elif args.search_mode == 'infernal-cm':
				kwds = {'tool': 'cmemit', 'suffix': '.cm', 'parameters': args.cmemit_parameters, 'sample_num': args.emit_sample_num}
				print("\nEmitting alignments from CMs...")
			elif args.search_mode.startswith('hmmer'):
				kwds = {'tool': 'hmmbuild', 'suffix': '.hmm', 'moltype': args.mol_type, 'gencode': args.gencode, 'parameters': args.hmmbuild_parameters}
				print("\nBuilding HMMs for mapping...")
			elif args.search_mode.startswith('infernal'):
				kwds = {'tool': 'cmbuild', 'suffix': '.cm', 'moltype': args.mol_type, 'gencode': args.gencode, 'parameters': args.cmbuild_parameters, 'calibrate_parameters': args.cmcalibrate_parameters}
				print("\nBuilding CMs for mapping...")
				lib.check_programs(['cmcalibrate'])
			elif args.search_mode.startswith('mmseqs'):
				if args.search_mode == 'mmseqs-hmm':
					lib.check_programs(['mmseqs'])
					kwds = {'tool': 'hmmemit'}
				else:
					kwds = {'tool': 'mmseqs', 'moltype': args.mol_type, 'gencode': args.gencode}
				print("\nBuilding profile for mapping...")
			lib.check_programs([kwds['tool']])
			usedcpu = ncpu * np
			for group_name, alnfile in alns.items():
				if usedcpu < args.cpu:
					args_list.append((alnfile, group_name, ncpu+1))
					usedcpu += 1
				else:
					args_list.append((alnfile, group_name, ncpu))
			if args.search_mode == 'mmseqs-hmm':
				try:
					iferrors = lib.run_mp(mmseqs_hmm, args_list, np, kwds={'parameters': args.hmmemit_parameters})
				except ValueError as error:
					sys.exit(f"Error: {error}")
			elif kwds['tool'].endswith('build') or kwds['tool'] == 'mmseqs':
				iferrors = lib.run_mp(hmmbuild, args_list, np, kwds=kwds)
			else:
				iferrors = lib.run_mp(hmmemit, args_list, np, kwds=kwds)
			if args.search_mode.startswith('mmseqs'):
				write_mmseqs_alignments(iferrors, args)
				log = open(os.path.join('ref_hmm', 'mmseqs_ref.log'), 'w')
				cmd = ['mmseqs', 'convertmsa', os.path.join('ref_hmm', 'ref.sto'), os.path.join('ref_hmm', 'ref_msadb')]
				cmd.extend(args.mmseqs_convertmsa_parameters)
				lib.runcmd(cmd, log, error=True)
				cmd = ['mmseqs', 'msa2profile', os.path.join('ref_hmm', 'ref_msadb'), os.path.join('ref_hmm', 'ref_profile'), '--threads', str(args.cpu)]
				cmd.extend(args.mmseqs_msa2profile_parameters)
				lib.runcmd(cmd, log, error=True)
				log.close()
			else:
				errors = []
				for iferror in iferrors:
					if iferror[0] == 1:
						errors.append(iferror[1])
				if errors:
					print("\nError in {} commands: {}".format(kwds['tool'], ', '.join(errors)))
					sys.exit(1)
		else:
			if args.search_mode == 'hmmer-db':
				hmmsuffix = '.hmm'
			else:
				hmmsuffix = '.cm'
			outfile = open(os.path.join('ref_hmm', 'ref' + hmmsuffix), 'w')
			for group_name, alnfile in alns.items():
				for line in open(alnfile):
					outfile.write(line)
			outfile.close()
			if args.search_mode == 'hmmer-db':
				lib.check_programs(['hmmpress'])
				log = open(os.path.join('ref_hmm', 'hmmpress.log'), 'w')
				cmd = ['hmmpress', '-f', os.path.join('ref_hmm', 'ref.hmm')]
			else:
				lib.check_programs(['cmpress'])
				log = open(os.path.join('ref_hmm', 'cmpress.log'), 'w')
				cmd = ['cmpress', '-F', os.path.join('ref_hmm', 'ref.cm')]
			lib.runcmd(cmd, log, error=True)
			log.close()
		read_ids.publish_marker(os.path.join('ok', 'prepare_ref.ok'), args.search_mode + '\n')

# convert a raw FASTA file to a reversed and/or translated FASTA file
def raw2target(raw, target, moltype='dna', gencode=1, no_reverse=False, codon=False, rank_start=0, rank_width=0):
	with ExitStack() as files:
		large = os.path.getsize(raw) > read_ids.SHARD_PARSER_LIMIT
		opener = read_ids.raw_opener(raw, large)
		# The legacy SeqIO index split raw records on LF bytes. Small shards
		# were opened in universal-newline mode by read_fastx.
		infile = files.enter_context(opener(raw, 'rt', newline='\n' if large else None))
		outfile = files.enter_context(open(target, 'w'))
		if rank_width:
			ranks = files.enter_context(open(read_ids.RANKS, 'rb'))
			ranks.seek(rank_start * read_ids.RANK.size)
		if not moltype.startswith('dna'):
			files.enter_context(warnings.catch_warnings())
			warnings.simplefilter('ignore', BiopythonWarning)
		# Large shards historically used the SeqIO FASTA parser, which also
		# normalizes embedded whitespace. Keep that parser without its SQLite index.
		if large:
			records = ((record.id, str(record.seq)) for record in SeqIO.parse(infile, 'fasta'))
		else:
			records = read_ids.fasta_records(infile)
		# A compact rank table already proves uniqueness. Legacy inputs and direct
		# callers need the original per-shard duplicate behavior on each size path.
		if not rank_width:
			repeated = read_ids.repeated_headers(raw, large, target, opener)
			if repeated:
				records = read_ids.last_sequences(records, repeated, infile, target)
		for seqid, seqstr0 in records:
			if rank_width:
				rank, tail = read_ids.RANK.unpack(ranks.read(read_ids.RANK.size))
				suffix = seqid.encode()[-tail:].decode() if tail else ''
				seqid = f"r{rank:0{rank_width}x}{suffix}"
			if moltype.startswith('dna'):
				outfile.write(">{}\n{}\n".format(seqid, seqstr0))
				if not no_reverse:
					outfile.write(">{}_rev\n{}\n".format(seqid, reverse_complement(seqstr0)))
			else:
				for j in [1,2,3]:
					seqstr = seqstr0[(j-1):]
					outfile.write(">{}_pos{}\n{}\n".format(seqid, j, translate(seqstr, table=gencode)))
					if codon:
						break
				if not no_reverse:
					seqstr0 = reverse_complement(seqstr0)
					for j in [1,2,3]:
						seqstr = seqstr0[(j-1):]
						outfile.write(">{}_rev_pos{}\n{}\n".format(seqid, j, translate(seqstr, table=gencode)))


class MergeBatch:
	"""Keep singleton names directly and pack duplicate groups in output order."""
	def __init__(self, storage, output):
		self.limit = storage * 1000000000
		self.output = output
		self.groups = {}
		self.size = 0

	def duplicate(self, sequence, name):
		group = self.groups.get(sequence)
		if group is None:
			return False
		if isinstance(group, str):
			group = self.groups[sequence] = bytearray(group, 'utf-8')
		group.append(32)
		group.extend(name.encode())
		return True

	def add(self, sequence, name):
		# Only a new eligible representative triggers the original strict size check.
		if self.size > self.limit:
			self.flush()
		self.groups[sequence] = name
		self.size += len(sequence)

	def flush(self):
		read_ids.write_groups(self.output, (g for g in self.groups.values() if isinstance(g, bytearray)))
		self.groups.clear()
		self.size = 0


# if there are more than 1000 raw target files, merge them into 100 files and enlarge size of each file
def check_file_num(i, each_size):
	if i < 1000:
		return i, each_size
	for i in range(100, 1000):
		outfile = open('all.raw.fasta.' + str(i % 100), 'a')
		for line in open('all.raw.fasta.' + str(i)):
			outfile.write(line)
		outfile.close()
		os.remove('all.raw.fasta.' + str(i))
	return 100, 10 * each_size

def check_legacy_counts(rawdata, file_format):
	# Guess from the first byte only. Legacy FASTQ counts are unaffected.
	if file_format == 'fastq':
		return
	for fastxs in rawdata.values():
		for path in fastxs:
			if file_format == 'guess':
				opener = read_ids.raw_opener(path, False)
				try:
					with opener(path, 'rb') as source:
						if source.read(1) != b'>':
							continue
				except OSError as error:
					sys.exit(f"Error: cannot verify legacy counts ({error}). Restore the inputs or use a fresh -o.")
			sys.exit("Error: legacy FASTA counts in total_counts.tsv may be incomplete. Use a fresh -o to rerun this analysis.")


# prepare the target FASTA file: convert the raw FASTQ/FASTA files to (translated) FASTA file
def prepare_target(rawdata, args):
	raw_fasta = 'all.raw.fasta'
	target_fasta = 'all.target.fasta'
	marker = os.path.join('ok', 'prepare_target.ok')
	stream_fasta = args.merge_len == 0 and not args.split_len
	# The final record used to count only if some sequence remained buffered.
	# Streaming or a step longer than the window can leave the buffer empty.
	check_counts = stream_fasta or (args.split_len and args.split_slide > args.split_len)
	if os.path.isfile(marker):
		if check_counts and not os.path.getsize(marker):
			check_legacy_counts(rawdata, args.file_format)
		print("\nUsing the existing target FASTA file")
	else:
		print("\nPreparing the target FASTA file...")
		total_counts = {}
		each_size = 10000000
		data_size = 0
		i = 0
		outfile = open(raw_fasta + '.' + str(i), 'w')
		mergefile = open('merged_redundance.txt', 'wb')
		to_merge = MergeBatch(args.merge_storage, mergefile)
		# Additional HMMER output files must retain the original target names.
		compact = (args.search_mode in ('hmmer', 'hmmer-sto', 'hmmer-hmm') and
			not read_ids.name_sensitive(args.hmmsearch_parameters))
		for sp, fastxs in rawdata.items():
			total_counts[sp] = 0
			for j in range(len(fastxs)):
				fastx_iter, file_format = lib.read_fastx(fastxs[j], args.file_format, return_iter=True)
				compact = compact and file_format == 'fastq'
				seqid = None
				seqstr = None
				line_num = 0
				split_start = 0
				for line in fastx_iter:
					line = line.rstrip()
					if file_format == 'fastq' and line.startswith('@') and line_num % 4 == 0:
						seqid = line.replace('@', '', 1).replace(' ', '_')
					elif file_format == 'fasta' and line.startswith('>'):
						if seqid:
							if seqstr:
								if args.split_len:
									tagid = f"{seqid}_PhAlTag_{sp}_fastx{j+1}_split_{split_start+1}_{split_start+len(seqstr)}"
								else:
									tagid = f"{seqid}_PhAlTag_{sp}_fastx{j+1}"
								# merge the redundant reads/sequences not longer than args.merge_len
								if len(seqstr) > args.merge_len or not to_merge.duplicate(seqstr, tagid):
									outfile.write(f">{tagid}\n{seqstr}\n")
									data_size += len(seqstr)
									# output the sequences to a new file if this file has data >= 10Mb
									if data_size >= each_size:
										outfile.close()
										data_size = 0
										i += 1
										i, each_size = check_file_num(i, each_size)
										outfile = open(raw_fasta + '.' + str(i), 'w')
									if len(seqstr) <= args.merge_len:
										# output the information of merged redundance to avoid too much memory according to args.merge_storage
										to_merge.add(seqstr, tagid)
							split_start = 0
						seqid = line.lstrip('>').split()[0]
						total_counts[sp] += 1
						seqstr = ''
						# directly output the sequences when not split and merge the sequences to speed up the file reading
						if stream_fasta:
							if data_size >= each_size:
								outfile.close()
								data_size = 0
								i += 1
								i, each_size = check_file_num(i, each_size)
								outfile = open(raw_fasta + '.' + str(i), 'w')
							outfile.write(f">{seqid}_PhAlTag_{sp}_fastx{j+1}\n")
					elif seqid:
						if file_format == 'fastq':
							seqstr = line
							if args.split_len:
								split_start = 0
								while len(seqstr) > args.split_len:
									seqfrag = seqstr[0:args.split_len]
									tagid = f"{seqid}_PhAlTag_{sp}_fastx{j+1}_split_{split_start+1}_{split_start+args.split_len}"
									if len(seqfrag) > args.merge_len or not to_merge.duplicate(seqfrag, tagid):
										outfile.write(f">{tagid}\n{seqfrag}\n")
										data_size += args.split_len
										if data_size >= each_size:
											outfile.close()
											data_size = 0
											i += 1
											i, each_size = check_file_num(i, each_size)
											outfile = open(raw_fasta + '.' + str(i), 'w')
										if args.split_len <= args.merge_len:
											to_merge.add(seqfrag, tagid)
									split_start += args.split_slide
									seqstr = seqstr[args.split_slide:]
								tagid = f"{seqid}_PhAlTag_{sp}_fastx{j+1}_split_{split_start+1}_{split_start+len(seqstr)}"
							else:
								tagid = f"{seqid}_PhAlTag_{sp}_fastx{j+1}"
							if len(seqstr) > args.merge_len or not to_merge.duplicate(seqstr, tagid):
								outfile.write(f">{tagid}\n{seqstr}\n")
								data_size += len(seqstr)
								if data_size >= each_size:
									outfile.close()
									data_size = 0
									i += 1
									i, each_size = check_file_num(i, each_size)
									outfile = open(raw_fasta + '.' + str(i), 'w')
								if len(seqstr) <= args.merge_len:
									to_merge.add(seqstr, tagid)
							total_counts[sp] += 1
							seqid = None
						# directly output the sequences when not split and merge the sequences to spped up the file reading
						elif stream_fasta:
							outfile.write(line + "\n")
							data_size += len(line)
						else:
							seqstr += line
							if args.split_len:
								while len(seqstr) > args.split_len:
									seqfrag = seqstr[0:args.split_len]
									tagid = f"{seqid}_PhAlTag_{sp}_fastx{j+1}_split_{split_start+1}_{split_start+args.split_len}"
									if len(seqfrag) > args.merge_len or not to_merge.duplicate(seqfrag, tagid):
										outfile.write(f">{tagid}\n{seqfrag}\n")
										data_size += args.split_len
										if data_size >= each_size:
											outfile.close()
											data_size = 0
											i += 1
											i, each_size = check_file_num(i, each_size)
											outfile = open(raw_fasta + '.' + str(i), 'w')
										if args.split_len <= args.merge_len:
											to_merge.add(seqfrag, tagid)
									split_start += args.split_slide
									seqstr = seqstr[args.split_slide:]
					line_num += 1
				fastx_iter.close()
				if file_format == 'fasta' and seqstr:
					if args.split_len:
						tagid = f"{seqid}_PhAlTag_{sp}_fastx{j+1}_split_{split_start+1}_{split_start+len(seqstr)}"
					else:
						tagid = f"{seqid}_PhAlTag_{sp}_fastx{j+1}"
					if len(seqstr) > args.merge_len or not to_merge.duplicate(seqstr, tagid):
						outfile.write(f">{tagid}\n{seqstr}\n")
						data_size += len(seqstr)
						if data_size >= each_size:
							outfile.close()
							data_size = 0
							i += 1
							i, each_size = check_file_num(i, each_size)
							outfile = open(raw_fasta + '.' + str(i), 'w')
						if len(seqstr) <= args.merge_len:
							to_merge.add(seqstr, tagid)
		outfile.close()
		# delete the final output file if it is empty
		if os.path.getsize(raw_fasta + '.' + str(i)) == 0:
			os.remove(raw_fasta + '.' + str(i))
			i = i - 1
		outfile = open('total_counts.tsv', 'w')
		for sp, count in total_counts.items():
			outfile.write(f"{sp}\t{count}\n")
		outfile.close()
		to_merge.flush()
		if mergefile.tell():
			mergefile.write(read_ids.GROUP_END)
		mergefile.close()
		del total_counts
		del to_merge

		print(f"Packed the sequences from totally {len(rawdata)} species into {i+1} parts and preparing in multiprocess...")
		args_list = []
		shards = [raw_fasta + '.' + str(j) for j in range(i + 1)]
		if compact:
			shard_starts, width = read_ids.build_index(shards)
		else:
			width = 0
		for j, shard in enumerate(shards):
			args_list.append((shard, target_fasta + '.' + str(j), args.mol_type, args.gencode,
				args.no_reverse, args.codon, shard_starts[j] if width else 0, width))
		lib.run_mp(raw2target, args_list, args.cpu)
		for prefix in (raw_fasta, target_fasta):
			if shards:
				os.replace(prefix + '.0', prefix)
			with open(prefix, 'ab' if shards else 'wb') as output:
				for j in range(1, len(shards)):
					part = prefix + '.' + str(j)
					with open(part, 'rb') as infile:
						shutil.copyfileobj(infile, output)
					os.remove(part)
		# A pre-upgrade interruption can leave the legacy index for a consumed shard.
		for shard in shards:
			try:
				os.remove(shard + '.idx')
			except FileNotFoundError:
				pass
		# A retry with different report options can bypass the interrupted sort.
		unused_scopes = (['shard:' + os.path.abspath(target_fasta + '.' + str(j)) for j in range(len(shards))]
			if width else ['compact-index'])
		for scope in unused_scopes:
			with read_ids.sort_scratch('.', scope, reclaim_only=True):
				pass
		if os.path.exists(read_ids.RANKS):
			os.remove(read_ids.RANKS)
		if not width and os.path.exists(read_ids.OFFSETS):
			os.remove(read_ids.OFFSETS)
		count_marker = 'fasta-counts-v1\n' if check_counts else ''
		read_ids.publish_marker(marker, read_ids.FORMAT if width else count_marker)


# map the reads to the HMMs/CMs of alignments
def map_reads(args):
	if os.path.isfile(os.path.join('ok', "map_reads.ok")):
		print("\nUsing the existing search result file")
	else:
		print("\nMapping the reads to reference alignments...")
		log = open('map_reads.log', 'w')
		if args.search_mode.startswith('hmmer'):
			lib.check_programs(['hmmscan'])
			cmd = ['hmmscan', '-o', 'map_reads.txt', '--tblout', 'map_reads.tbl', '--cpu', str(args.cpu)]
			cmd.extend(args.hmmsearch_parameters)
			cmd.extend([os.path.join('ref_hmm', 'ref.hmm'), 'all.target.fasta'])
		elif args.search_mode.startswith('infernal'):
			lib.check_programs(['cmscan'])
			cmd = ['cmscan', '-o', 'map_reads.txt', '--tblout', 'map_reads.tbl', '--cpu', str(args.cpu)]
			cmd.extend(args.cmsearch_parameters)
			cmd.extend([os.path.join('ref_hmm', 'ref.cm'), 'all.target.fasta'])
		lib.runcmd(cmd, log, error=True)
		log.close()
		os.remove('all.target.fasta')
		open(os.path.join('ok', "map_reads.ok"), 'w').close()

# extract the target reads from the raw data
def extract_reads(hmmresult, step_name, search_mode='hmmer', infernal_no_replace=False, log=None, original_ids=False):
	rep = {}
	if os.path.isfile(os.path.join('ok', step_name + ".ok")):
		if log:
			log.write("\nUsing the existing extracted read files\n")
		else:
			print("\nUsing the existing extracted read files")
		if search_mode.endswith('-db'):
			for file in os.listdir('map'):
				if file.endswith('.hit_info.tsv'):
					rep[file.split('.hit_info.tsv')[0]] = 1
	else:
		if search_mode.endswith('-db'):
			print("\nExtracting the target reads...")
			if os.path.isdir('map'):
				shutil.rmtree('map')
			os.mkdir('map')
		else:
			open(os.path.join('map', step_name.split('extract_reads_')[-1] + '.targets.fas'), 'w').close()
			open(os.path.join('map', step_name.split('extract_reads_')[-1] + '.hit_info.tsv'), 'w').close()
			if log:
				log.write("\nExtracting the target reads...\n")
		last_query = 'nothing'
		outfile = None
		compact = read_ids.compact_targets() and not original_ids
		if compact or original_ids:
			seqs = read_ids.RawReads()
		else:
			seqs = lib.read_fastx('all.raw.fasta', 'fasta_db', return_iter=True)
		if compact:
			# Keep the native report names interpretable after raw FASTA cleanup.
			prefix = os.path.splitext(hmmresult)[0]
			with open(prefix + '.tbl') as scores, open(prefix + '.read_ids.tsv', 'w') as idmap:
				for line in scores:
					if not line.startswith('#') and line.strip():
						target = line.split(None, 1)[0]
						token = read_ids.target_base(target)
						name = seqs.name(token)
						idmap.write(f"{target}\t{name}{target[len(token):]}\n")
		if search_mode.startswith('hmmer'):
			search_format = 'hmmer3-text'
		elif search_mode.startswith('infernal'):
			search_format = 'infernal-text'
		for qresult in SearchIO.parse(hmmresult, search_format):
			for hit in qresult:
				for HSP in hit:
					for HSPfrag in HSP:
						if search_mode.endswith('-db'):
							query_id = HSPfrag.hit_id
							hit_id = HSPfrag.query_id
							query_start = HSPfrag.hit_start
							query_end = HSPfrag.hit_end
							hit_start = HSPfrag.query_start
							hit_end = HSPfrag.query_end
							query_seq = str(HSPfrag.hit.seq).upper().replace('.', '-')
							hit_seq = str(HSPfrag.query.seq).upper().replace('.', '-')
						else:
							query_id = HSPfrag.query_id
							hit_id = HSPfrag.hit_id
							query_start = HSPfrag.query_start
							query_end = HSPfrag.query_end
							hit_start = HSPfrag.hit_start
							hit_end = HSPfrag.hit_end
							query_seq = str(HSPfrag.query.seq).upper().replace('.', '-')
							hit_seq = str(HSPfrag.hit.seq).upper().replace('.', '-')
						if query_id != last_query:
							if outfile:
								outfile.close()
								fasfile.close()
							outfile = open(os.path.join('map', query_id + '.hit_info.tsv'), 'a')
							fasfile = open(os.path.join('map', query_id + '.targets.fas'), 'a')
							rep.setdefault(query_id, {})
							last_query = query_id
						strand = '+'
						start_pos = None
						if search_mode.startswith('hmmer'):
							query_start += 1
							hit_start += 1
							if hit_id.endswith('_pos1') or hit_id.endswith('_pos2') or hit_id.endswith('_pos3'):
								start_pos = int(hit_id[-1]) - 1
								hit_id = hit_id[:-5]
							if hit_id.endswith('_rev'):
								hit_id = hit_id[:-4]
								strand = 'rev'
						elif search_mode.startswith('infernal'):
							if HSPfrag.hit_strand == -1:
								strand = '-'
						if search_mode.startswith('infernal') and not infernal_no_replace:
							query_seq = query_seq.replace('U', 'T')
							hit_seq = hit_seq.replace('U', 'T')
						if compact:
							hit_id = seqs.name(hit_id)
						outfile.write(f"{query_id}\t{hit_id}\t{query_start}\t{query_end}\t{hit_start}\t{hit_end}\t{strand}\t{start_pos}\t{query_seq}\t{hit_seq}\n")
						if rep[query_id].get(hit_id) is None:
							if original_ids:
								seqs.find_name(hit_id.encode())
							if compact or original_ids:
								sequence = seqs.sequence()
							else:
								sequence = str(seqs[hit_id].seq)
							fasfile.write(f">{hit_id}\n{sequence}\n")
							rep[query_id][hit_id] = 1
		if outfile:
			outfile.close()
			fasfile.close()
		seqs.close()
		if search_mode.endswith('-db'):
			os.remove('all.raw.fasta')
			os.remove('all.raw.fasta.idx')
		open(os.path.join('ok', step_name + '.ok'), 'w').close()
	return rep

def store_fasta_hits(source, rep, tag):
	"""Stream matched records once per input. Keep global coordinates for trimming and extension."""
	offsets = dict.fromkeys(seqid for hits in rep.values() for seqid in hits)
	count = 0
	seqid = None
	with open(lib.MMSEQS_TARGETS, 'ab') as targets:
		# Bound memory even for unwrapped chromosomes.
		chunk_size = 1024 * 1024
		for line in iter(lambda: source.readline(chunk_size), ''):
			if line.startswith('>'):
				count += 1
				seqid = line[1:].split()[0]
				# Discard continuation chunks of long descriptions as part of the header.
				while line and not line.endswith('\n'):
					line = source.readline(chunk_size)
				if seqid not in offsets:
					seqid = None
				elif offsets[seqid] is not None:
					raise ValueError(f'Duplicate FASTA identifier: {seqid}')
				else:
					offsets[seqid] = [targets.tell(), 0]
			elif seqid is not None:
				bases = line.encode('ascii').translate(None, b' \t\r\n').upper()
				targets.write(bases)
				offsets[seqid][1] += len(bases)
	for alnid, hits in rep.items():
		if hits:
			with open(os.path.join('map', alnid + '.targets.tsv'), 'a') as index:
				for seqid in hits:
					if offsets[seqid] is None:
						raise ValueError(f'MMseqs2 query {seqid} missing from {source.name}')
					offset, length = offsets[seqid]
					index.write(f"{seqid}{tag}\t{offset}\t{length}\n")
	return count


MMSEQS_OUTPUT_FIELDS = 'query,target,qstart,qend,tstart,tend,qaln,taln'


def mmseqs_frame_policy(options):
	policy = 'mmseqs-frames-v1'
	for flag in ('--forward-frames', '--reverse-frames'):
		frames = '1,2,3'
		if options.count(flag) > 1:
			raise ValueError(f"duplicate MMseqs2 option {flag}")
		if flag in options:
			index = options.index(flag) + 1
			if index == len(options):
				raise ValueError(f"missing value for {flag}")
			frames = options[index]
		policy += ' ' + frames
	return policy


def legacy_mmseqs_frames(path):
	# Older runs saved actual arguments in parameters.config after extraction,
	# and the easy-search command in each input log even before that stage.
	# Neither no_reverse nor --strand describes the translated frames.
	try:
		with open(path) as source:
			if path == 'parameters.config':
				for line in source:
					if line.startswith('mmseqs_esearch_parameters:\t'):
						options = literal_eval(line.split('\t', 1)[1])
						if isinstance(options, list) and all(isinstance(item, str) for item in options):
							return mmseqs_frame_policy(options)
						break
			else:
				command = source.readline()
				# Only the generated suffix reliably separates user filenames
				# (which may contain spaces and option names) from the options.
				_, separator, options = command.rpartition(f' tmp --format-output {MMSEQS_OUTPUT_FIELDS} --threads ')
				if command.startswith('mmseqs easy-search ') and separator:
					return mmseqs_frame_policy(options.split())
	except (FileNotFoundError, SyntaxError, ValueError):
		pass
	return None


def check_mmseqs_frames(rawdata, args, extraction_marker):
	"""Check every completed search before resuming any file or reusing extraction."""
	translated = not args.mol_type.startswith('dna')
	try:
		policy = mmseqs_frame_policy(args.mmseqs_esearch_parameters) if translated else 'mmseqs-direct-v1'
	except ValueError as error:
		sys.exit(f"Error: {error}")
	markers = [extraction_marker]
	for sp, fastxs in rawdata.items():
		markers.extend(os.path.join('ok', f'map_reads_{sp}_fastx{i+1}.ok') for i in range(len(fastxs)))
	legacy = []
	for marker in markers:
		if os.path.isfile(marker):
			with open(marker) as handle:
				saved = handle.readline().strip()
			if saved and saved != policy:
				sys.exit(f"Error: cannot verify matching MMseqs2 translation frames for '{marker}'. Use a fresh -o.")
			if not saved:
				legacy.append(marker)
	if translated and legacy:
		config = legacy_mmseqs_frames('parameters.config')
		if config and config != policy:
			sys.exit(f"Error: MMseqs2 frames in parameters.config conflict with the request for '{legacy[0]}'. Use a fresh -o.")
		# An empty extraction marker can cover files whose search markers are gone.
		for marker in markers[1:] if extraction_marker in legacy else legacy:
			log = os.path.splitext(os.path.basename(marker))[0] + '.log'
			recorded = legacy_mmseqs_frames(log) or config
			# Without historical evidence only ordinary unrestricted reuse is safe.
			if (recorded or mmseqs_frame_policy([])) != policy:
				sys.exit(f"Error: cannot verify matching MMseqs2 translation frames for '{marker}'. Use a fresh -o.")
	return policy + '\n'


# run MMseqs2 easy-search to map the reads
def mmseqs2(alns, rawdata, args):
	extraction_marker = os.path.join('ok', 'extract_reads.ok')
	frame_policy = check_mmseqs_frames(rawdata, args, extraction_marker)
	# Older profiles could share the first sequence ID. Neither the cached
	# searches nor their extracted hits can resolve a collision after the fact.
	first2alnid = {}
	loci = set()
	try:
		with open('first2alnid.tsv') as mapping:
			for line in mapping:
				profile, locus = line.rstrip('\n').split('\t')
				if not profile.strip() or not locus.strip() or locus in loci:
					raise ValueError
				loci.add(locus)
				previous = first2alnid.setdefault(profile, locus)
				if previous != locus:
					sys.exit(f"Error: ambiguous MMseqs2 ID '{profile}' in first2alnid.tsv maps to both '{previous}' and '{locus}'. Use a fresh -o to rebuild profiles and searches.")
		if loci != alns.keys():
			raise ValueError
		if args.search_mode == 'mmseqs-hmm':
			for num, locus in enumerate(alns, 1):
				if first2alnid.get(f'PhyloAln_{num}') != locus:
					raise ValueError
	except (FileNotFoundError, ValueError):
		sys.exit("Error: missing or invalid first2alnid.tsv. Use a fresh -o to rebuild MMseqs2 profiles and searches.")
	if os.path.isfile(extraction_marker):
		print("\nUsing the existing extracted read files")
		return 0
	for sp, fastxs in rawdata.items():
		for i in range(len(fastxs)):
			if os.path.isfile(os.path.join('ok', f"map_reads_{sp}_fastx{i+1}.ok")):
				print(f"\nUsing the existing MMseqs2 result file of target file {i+1} of {sp}")
			else:
				print(f"\nMapping the sequences from target file {i+1} of {sp}...")
				lib.check_programs(['mmseqs'])
				log = open(f"map_reads_{sp}_fastx{i+1}.log", 'w')
				cmd = ['mmseqs', 'easy-search', fastxs[i], os.path.join('ref_hmm', 'ref_profile'), f"map_reads_{sp}_fastx{i+1}.mmseqs.tsv", 'tmp', '--format-output', MMSEQS_OUTPUT_FIELDS, '--threads', str(args.cpu)]
				cmd.extend(args.mmseqs_esearch_parameters)
				lib.runcmd(cmd, log, error=True)
				log.close()
				read_ids.publish_marker(os.path.join('ok', f"map_reads_{sp}_fastx{i+1}.ok"), frame_policy)
	print("\nExtracting the target reads...")
	if os.path.isdir('map'):
		shutil.rmtree('map')
	os.mkdir('map')
	if os.path.exists('temp.idx'):
		os.remove('temp.idx')
	if args.mol_type.startswith('dna'):
		frame = 'None'
	else:
		frame = 0
	total_counts = {}
	for sp, fastxs in rawdata.items():
		total_counts[sp] = 0
		for i in range(len(fastxs)):
			rep = {}
			for alnid in alns.keys():
				rep[alnid] = {}
			for line in open(f"map_reads_{sp}_fastx{i+1}.mmseqs.tsv"):
				arr = line.rstrip("\n").split("\t")
				alnid = first2alnid[arr[1]]
				outfile = open(os.path.join('map', alnid + '.hit_info.tsv'), 'a')
				outfile.write(f"{alnid}\t{arr[0]}_PhAlTag_{sp}_fastx{i+1}\t{arr[4]}\t{arr[5]}\t{arr[2]}\t{arr[3]}\tdirect\t{frame}\t{arr[7]}\t{arr[6]}\n")
				outfile.close()
				rep[alnid][arr[0]] = 1
			source, file_format = lib.read_fastx(fastxs[i], args.file_format, return_iter=True)
			with source:
				if file_format == 'fasta':
					total_counts[sp] += store_fasta_hits(source, rep, f"_PhAlTag_{sp}_fastx{i+1}")
					continue
				if fastxs[i].endswith('.gz'):
					# MMseqs2 uses the first token of a FASTQ header, like SeqIO.index_db.
					seqs = dict.fromkeys(seqid for hits in rep.values() for seqid in hits)
					for title, sequence, quality in FastqGeneralIterator(source):
						total_counts[sp] += 1
						seqid = title.split()[0]
						if seqid in seqs:
							if seqs[seqid] is not None:
								raise ValueError(f'Duplicate FASTQ identifier: {seqid}')
							seqs[seqid] = sequence
			if fastxs[i].endswith('.gz'):
				for alnid, repinfo in rep.items():
					with open(os.path.join('map', alnid + '.targets.fas'), 'a') as fasfile:
						for seqid in repinfo:
							if seqs[seqid] is None:
								raise ValueError(f'MMseqs2 query {seqid} missing from {fastxs[i]}')
							fasfile.write(f">{seqid}_PhAlTag_{sp}_fastx{i+1}\n{seqs[seqid]}\n")
				del seqs
			else:
				seqs = lib.read_fastx(fastxs[i], file_format + '_db', return_iter=True, temp_idx=True)
				for alnid, repinfo in rep.items():
					fasfile = open(os.path.join('map', alnid + '.targets.fas'), 'a')
					for seqid in repinfo.keys():
						fasfile.write(f">{seqid}_PhAlTag_{sp}_fastx{i+1}\n{str(seqs[seqid].seq)}\n")
					fasfile.close()
				total_counts[sp] += len(seqs)
				seqs.close()
				os.remove('temp.idx')
	for alnid in alns.keys():
		if not os.path.exists(os.path.join('map', alnid + '.hit_info.tsv')):
			open(os.path.join('map', alnid + '.targets.fas'), 'w').close()
			open(os.path.join('map', alnid + '.hit_info.tsv'), 'w').close()
	outfile = open('total_counts.tsv', 'w')
	for sp, count in total_counts.items():
		outfile.write(f"{sp}\t{count}\n")
	outfile.close()
	open('merged_redundance.txt', 'w').close()
	read_ids.publish_marker(extraction_marker, frame_policy)


def mmseqs_match_columns(ref_aln, parameters):
	"""Reproduce msa2profile's match states for the original AA and codon rows."""
	rows = list(ref_aln.values())
	if '--skip-query' in parameters:
		skip = parameters.index('--skip-query') + 1
		if skip == len(parameters) or parameters[skip] not in ('0', 'false', 'FALSE'):
			rows = rows[1:]
	if '--match-mode' not in parameters or parameters[parameters.index('--match-mode') + 1] == '0':
		return [i for i, base in enumerate(rows[0]) if base != '-']
	ratio = 0.5
	if '--match-ratio' in parameters:
		ratio = c_float(float(parameters[parameters.index('--match-ratio') + 1])).value

	if all('-' not in row for row in rows):
		return list(range(len(rows[0])))

	# MMseqs2 mode 1 uses length-adjusted Henikoff weights. Match its
	# initial weight, length offset and single precision at the gap cutoff.
	aliases = str.maketrans('BZJ', 'DEL')
	rows = [row.translate(aliases) for row in rows]
	lengths = [len(row) - row.count('-') + 30 for row in rows]
	weights = [c_float(1e-6).value] * len(rows)
	for column in zip(*rows):
		counts = Counter(base for base in column if base in 'ACDEFGHIKLMNPQRSTVWY')
		for i, base in enumerate(column):
			if base in counts:
				contribution = 1 / (len(counts) * counts[base] * lengths[i])
				weight = c_float(contribution).value
				weights[i] = c_float(weights[i] + weight).value

	# Terminal gaps do not contribute to either sum. In particular, retain
	# uncovered terminal columns so that downstream hit coordinates stay valid.
	starts = [len(row) - len(row.lstrip('-')) for row in rows]
	ends = [len(row.rstrip('-')) for row in rows]
	match = []
	for pos, column in enumerate(zip(*rows)):
		gaps = residues = 0.0
		for i, base in enumerate(column):
			if base != '-':
				residues = c_float(residues + weights[i]).value
			elif starts[i] <= pos < ends[i]:
				gaps = c_float(gaps + weights[i]).value
		covered = c_float(gaps + residues).value
		if not covered or c_float(gaps / covered).value <= ratio:
			match.append(pos)
	return match


# map the reads to the HMM/CM (when not database) or emit an alignments from HMM/CM database, assemble the sequences and remove the contamination of an alignment
def assemble(group_name, cpu, codon_aln=None, outdir='.', tool='assemble.py', gencode=1, dna_codon_unknow=None, hmmtool='hmmsearch', parameters=[], sample_num=10, infernal_no_replace=False, search_target='all.target.fasta'):
	log = open(os.path.join('map', group_name + '.assemble.log'), 'w')
	if hmmtool.endswith('search'):
		if hmmtool.startswith('hmm'):
			search_mode = 'hmmer'
			search_suffix = '.hmm'
		else:
			search_mode = 'infernal-sto'
			search_suffix = '.cm'
		marker = os.path.join('ok', f"{hmmtool}_{group_name}.ok")
		if os.path.isfile(marker):
			with open(marker) as completed:
				original_ids = completed.readline().strip() == read_ids.ORIGINAL_TARGET
			log.write(f"\nUsing the existing search result file of {group_name}\n")
		else:
			log.write(f"\nMapping the reads to reference alignment of {group_name}...\n")
			mlog = open(os.path.join('map', f"{group_name}.{hmmtool}.log"), 'w')
			cmd = [hmmtool, '-o', os.path.join('map', f"{group_name}.{hmmtool}.txt"), '--tblout', os.path.join('map', f"{group_name}.{hmmtool}.tbl"), '--cpu', str(cpu)]
			cmd.extend(parameters)
			cmd.extend([os.path.join('ref_hmm', group_name + search_suffix), search_target])
			ifcomplish = lib.runcmd(cmd, mlog, stdout=False)
			mlog.close()
			if not ifcomplish:
				log.write(f"\nError in {hmmtool} command, please check '{os.path.join('map', group_name + '.' + hmmtool + '.log')}'!\n")
				log.close()
				return 1, group_name
			original_ids = search_target == read_ids.ORIGINAL_TARGET
			read_ids.publish_marker(marker, search_target + '\n' if original_ids else '')
		extract_reads(os.path.join('map', f"{group_name}.{hmmtool}.txt"), 'extract_reads_' + group_name, search_mode, infernal_no_replace, log, original_ids)
	elif hmmtool.endswith('emit'):
		if os.path.isfile(os.path.join('ok', f"{hmmtool}_{group_name}.ok")):
			log.write(f"\nUsing the existing emitted reference alignment of {group_name} from HMM/CM database\n")
		else:
			log.write(f"\nEmitting reference alignments of {group_name} from HMM/CM database...\n")
			if hmmtool.startswith('hmm'):
				suffix = 'hmm'
			else:
				suffix = 'cm'
			database = os.path.join('ref_hmm', 'ref.' + suffix)
			iferror, nothing = hmmemit(database, group_name, cpu, hmmtool, '.' + suffix, parameters, sample_num, fetch=suffix+'fetch')
			if iferror:
				log.write(f"\nError in {hmmtool} command, please check '{os.path.join('ref_hmm', group_name + '.log')}'!\n")
				log.close()
				return 1, group_name
			open(os.path.join('ok', f"{hmmtool}_{group_name}.ok"), 'w').close()
	if hmmtool == 'mmseqs':
		if codon_aln:
			codon_aln = lib.read_fastx(codon_aln, 'fasta')
			ref_file = os.path.join('ref_hmm', group_name + '.aa.fas')
		else:
			ref_file = os.path.join('ref_hmm', group_name + '.ref.fas')
			if not os.path.isfile(ref_file):
				# Codon references still supply the translated profile for -y.
				ref_file = os.path.join('ref_hmm', group_name + '.aa.fas')
		try:
			ref_aln = lib.read_fastx(ref_file, 'fasta')
			new_ref = {}
			codon_ref = {}
			for seqid in ref_aln.keys():
				ref_aln[seqid] = ref_aln[seqid].upper().replace('.', '-').replace('~', '-')
			columns = mmseqs_match_columns(ref_aln, parameters)
			for seqid, row in ref_aln.items():
				new_ref[seqid] = ''.join(row[i] for i in columns)
				if codon_aln:
					codon_ref[seqid] = ''.join(codon_aln[seqid][3*i:3*i+3] for i in columns)
			outfile = open(os.path.join('map', group_name + '.ref.fas'), 'w')
			for seqid, seqstr in new_ref.items():
				outfile.write(f">{seqid}\n{seqstr}\n")
			outfile.close()
			if codon_aln:
				outfile = open(os.path.join('map', group_name + '.codon.ref.fas'), 'w')
				for seqid, seqstr in codon_ref.items():
					outfile.write(f">{seqid}\n{seqstr.upper()}\n")
				outfile.close()
		except:
			log.write(f"\nError: fail to convert '{ref_file}' into '{os.path.join('map', group_name + '.ref.fas')}'!\n")
			log.close()
			return 1, group_name
	elif os.path.exists(os.path.join('ref_hmm', group_name + '.ref.fas')):
		outfile = open(os.path.join('map', group_name + '.ref.fas'), 'w')
		for line in open(os.path.join('ref_hmm', group_name + '.ref.fas')):
			outfile.write(line)
		outfile.close()
	else:
		try:
			codon_ref = {}
			if codon_aln:
				codon_aln0 = lib.read_fastx(codon_aln, 'fasta')
				# remove the sites of all gaps
				codon_aln = {}
				for seqid in codon_aln0.keys():
					codon_aln[seqid] = ''
				for i in range(len(list(codon_aln0.values())[0])):
					ifallgaps = True
					for seqstr in codon_aln0.values():
						if seqstr[i] != '-':
							ifallgaps = False
					if not ifallgaps:
						for seqid, seqstr in codon_aln0.items():
							codon_aln[seqid] += seqstr[i]
			alignment = AlignIO.read(os.path.join('ref_hmm', group_name + '.sto'), "stockholm")
			cons_pos = alignment._per_col_annotations['reference_annotation']
			outfile = open(os.path.join('map', group_name + '.ref.fas'), 'w')
			for seq in alignment:
				seqstr0 = str(seq.seq)
				seqstr = ''
				codon_ref[seq.id] = ''
				for i in range(len(seqstr0)):
					if cons_pos[i] != '.':
						seqstr += seqstr0[i]
						if codon_aln:
							codon_ref[seq.id] += codon_aln[seq.id][(3*i):(3*i+3)]
				seqstr = seqstr.upper().replace('.', '-').replace('~', '-')
				if hmmtool.startswith('cm') and not infernal_no_replace:
					seqstr = seqstr.replace('U', 'T')
				outfile.write(f">{seq.id}\n{seqstr}\n")
			outfile.close()
			if codon_aln:
				outfile = open(os.path.join('map', group_name + '.codon.ref.fas'), 'w')
				for seqid, seqstr in codon_ref.items():
					outfile.write(f">{seqid}\n{seqstr.upper()}\n")
				outfile.close()
		except:
			log.write(f"\nError: fail to convert '{os.path.join('ref_hmm', group_name + '.sto')}' into '{os.path.join('map', group_name + '.ref.fas')}'!\n")
			log.close()
			return 1, group_name
	cmd = [tool, group_name, outdir, str(cpu)]
	ifcomplish = lib.runcmd(cmd, log, stdout=False)
	if ifcomplish:
		if dna_codon_unknow:
			try:
				trans_seq(os.path.join('nt_out', group_name + '.fa'), os.path.join('aa_out', group_name + '.fa'), gencode, dna_codon_unknow)
			except:
				log.write(f"\nError: fail to translate '{os.path.join('nt_out', group_name + '.fa')}' into '{os.path.join('aa_out', group_name + '.fa')}'!\n")
				log.close()
				return 1, group_name
		log.close()
		return 0, group_name
	else:
		log.close()
		return 1, group_name

# map the reads to the HMMs/CMs of alignments (when not database) or emit reference alignments from HMM/CM database, assemble the sequences and remove the contamination of each alignment in multiprocess
def assemble_mp(alns, rawdata, args):
	outfile = open('parameters.config', 'w')
	for args_key, args_value in vars(args).items():
		outfile.write(f"{args_key}:\t{args_value}\n")
	outfile.write("species:\t['" + ', '.join(rawdata.keys()) + "']\n")
	outfile.close()
	if not os.path.isdir('stat_info'):
		os.mkdir('stat_info')
	if not os.path.isdir('nt_out'):
		os.mkdir('nt_out')
	if args.mol_type != 'dna' and not os.path.isdir('aa_out'):
		os.mkdir('aa_out')

	if args.search_mode.endswith('-db'):
		print("\nGenerating the reference-based alignments through assembling, removing foreign sequences and cross contamination, and printing the new alignments...")
	else:
		print("\nGenerating the reference-based alignments through searching, assembling, removing foreign sequences and cross contamination, and printing the new alignments...")
	np = args.parallel
	ncpu = int(args.cpu / np)
	args_list = []
	kwds = {'outdir': args.output, 'tool': lib.check_assemble()}
	if args.mol_type == 'dna_codon':
		kwds['gencode'] = args.gencode
		kwds['dna_codon_unknow'] = args.unknow_prot
	usedcpu = ncpu * np
	if args.search_mode.endswith('-db'):
		getsize_dir = 'map'
		getsize_suffix = '.hit_info.tsv'
	else:
		getsize_dir = 'ref_hmm'
		if os.path.exists(os.path.join('ref_hmm', list(alns.keys())[0] + '.ref.fas')):
			getsize_suffix = '.ref.fas'
		elif os.path.exists(os.path.join('ref_hmm', list(alns.keys())[0] + '.sto')):
			getsize_suffix = '.sto'
		else:
			getsize_suffix = '.aa.fas'
	for group_name, alnfile in sorted(alns.items(), key=lambda x : os.path.getsize(os.path.join(getsize_dir, x[0] + getsize_suffix)), reverse=True):
		if usedcpu < args.cpu:
			if args.mol_type == 'codon' and not args.no_ref:
				args_list.append((group_name, ncpu+1, alnfile))
			else:
				args_list.append((group_name, ncpu+1))
			usedcpu += 1
		else:
			if args.mol_type == 'codon' and not args.no_ref:
				args_list.append((group_name, ncpu, alnfile))
			else:
				args_list.append((group_name, ncpu))
	if args.search_mode.startswith('mmseqs'):
		kwds['hmmtool'] = 'mmseqs'
		kwds['parameters'] = args.mmseqs_msa2profile_parameters
	elif args.search_mode.endswith('-db'):
		if args.search_mode.startswith('hmmer'):
			kwds['hmmtool'] = 'hmmemit'
			kwds['parameters'] = args.hmmemit_parameters
			kwds['sample_num'] = args.emit_sample_num
			lib.check_programs(['hmmfetch'])
		else:
			kwds['hmmtool'] = 'cmemit'
			kwds['parameters'] = args.cmemit_parameters
			kwds['sample_num'] = args.emit_sample_num
			lib.check_programs(['cmfetch'])
	else:
		if os.path.exists('all.raw.fasta') and not read_ids.compact_targets():
			# build the index of Bio.SeqIO index_db
			lib.read_fastx('all.raw.fasta', 'fasta_db', return_iter=True).close()
		if args.search_mode.startswith('hmmer'):
			kwds['hmmtool'] = 'hmmsearch'
			kwds['parameters'] = args.hmmsearch_parameters
			if (read_ids.name_sensitive(args.hmmsearch_parameters) and read_ids.compact_targets() and
					any(not os.path.isfile(os.path.join('ok', f"hmmsearch_{name}.ok")) for name in alns)):
				read_ids.write_original_target()
				kwds['search_target'] = read_ids.ORIGINAL_TARGET
				# HMMER otherwise derives its SSI path from the expanded target filename.
				parameters = args.hmmsearch_parameters
				if read_ids.has_long_option(parameters, '--restrictdb_stkey') and not read_ids.has_long_option(parameters, '--ssifile'):
					kwds['parameters'] = parameters + ['--ssifile', 'all.target.fasta.ssi']
		else:
			kwds['hmmtool'] = 'cmsearch'
			kwds['parameters'] = args.cmsearch_parameters
			kwds['infernal_no_replace'] = args.infernal_no_replace
	lib.check_programs([kwds['hmmtool']])
	iferrors = lib.run_mp(assemble, args_list, np, kwds=kwds)
	errors = []
	for iferror in iferrors:
		if iferror[0] == 1:
			errors.append(iferror[1])
	if errors:
		print("\nError in assemble: {}\nplease check map/alignment_name.assemble.log!".format(', '.join(errors)))
		sys.exit(1)
	if not args.search_mode.startswith('mmseqs') and not args.search_mode.endswith('-db'):
		files = ['all.target.fasta', 'all.raw.fasta']
		if read_ids.compact_targets():
			files.extend([read_ids.ORIGINAL_TARGET, read_ids.ORIGINAL_TARGET + '.tmp', read_ids.OFFSETS])
		else:
			files.append('all.raw.fasta.idx')
		for path in files:
			try:
				os.remove(path)
			except FileNotFoundError:
				pass


# concatenate the short alignments if split the reference alignements
def concatenate(dirname, alns, fill='-', mol_type='dna'):
	seqs = {}
	total_len = 0
	for aln in alns.keys():
		aln_seqs = lib.read_fastx(os.path.join(dirname, aln + '.fa'), 'fasta')
		if not aln_seqs:
			# With no output rows, use the match columns retained during mapping.
			with open(os.path.join('map', aln + '.ref.fas')) as ref:
				aln_len = len(next(SeqIO.parse(ref, 'fasta')).seq)
			if dirname == 'nt_out' and mol_type in ('prot', 'codon'):
				aln_len *= 3
			elif dirname == 'aa_out' and mol_type == 'dna_codon':
				aln_len //= 3  # trans_seq drops a partial codon in each fragment.
		for seqid, seqstr in aln_seqs.items():
			if seqid.endswith('.' + aln + '.1'):
				seqid = seqid.replace('.' + aln + '.1', '')
			if seqs.get(seqid) is None:
				seqs[seqid] = fill * total_len + seqstr
			else:
				seqs[seqid] += seqstr
			aln_len = len(seqstr)
		for seqid in seqs.keys():
			if aln_seqs.get(seqid) is None and aln_seqs.get(seqid + '.' + aln + '.1') is None:
				seqs[seqid] += fill * aln_len
		total_len += aln_len
	outfile = open(os.path.join(dirname, 'aln.concatenated.fa'), 'w')
	for seqid, seqstr in seqs.items():
		outfile.write(">{}\n{}\n".format(seqid, seqstr))
	outfile.close()
