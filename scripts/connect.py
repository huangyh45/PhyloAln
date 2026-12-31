#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import glob
import os
import re
import shlex
import sys
from contextlib import ExitStack
from functools import lru_cache
from getopt import GetoptError, getopt


HELP = """Concatenate multiple alignments into a matrix.

Usage: {program} -i inputdir [options]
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
{program} -i inputdir -o all.fas -f N -b all.block -n -c 123

Written by Yu-Hao Huang (2018-2024) huangyh45@giz.gd.cn
"""

# Perl's default byte-mode classes in BLASTSearch locus expressions.
POSIX_CLASSES = {
	b'alnum': b'A-Za-z0-9',
	b'alpha': b'A-Za-z',
	b'ascii': rb'\x00-\x7f',
	b'blank': rb'\t ',
	b'cntrl': rb'\x00-\x1f\x7f',
	b'digit': b'0-9',
	b'graph': rb'\x21-\x7e',
	b'lower': b'a-z',
	b'print': rb'\x20-\x7e',
	b'punct': rb'\x21-\x2f\x3a-\x40\x5b-\x60\x7b-\x7e',
	b'space': rb'\s',
	b'upper': b'A-Z',
	b'word': b'A-Za-z0-9_',
	b'xdigit': b'0-9A-Fa-f',
}
REGEX_TOKEN = re.compile(rb'\\[\s\S]|\(\?#[^)]*\)|\[\^?\]?(?:\\[\s\S]|\[:\^?[a-z]+:\]|[^\\\]])*\]')
REGEX_CONTEXT_TOKEN = re.compile(rb'(' + REGEX_TOKEN.pattern + rb')|\(\?([aiLmsux]*)(?:-([imsx]+))?:|[()#]')
POSIX_CLASS_OR_ESCAPE = re.compile(rb'\\[\s\S]|(-?)\[:(\^?)([a-z]+):\](-?)')
LEADING_REGEX_MODE = re.compile(rb'\(\?(?=[imsx-])([imsx]*)(?:-([imsx]+))?\)')
REGEX_FLAGS = {ord('i'): re.IGNORECASE, ord('m'): re.MULTILINE, ord('s'): re.DOTALL, ord('x'): re.VERBOSE}


def filename_order(filename):
	# Perl's glob compares case-folded filename bytes as signed values.
	return tuple(byte - 256 if byte >= 128 else byte for byte in filename.lower()), filename


def expand_braces(pattern):
	opening = pattern.find('{')
	if opening < 0 or pattern == '{}':
		yield pattern
		return
	depth = 1
	start = opening + 1
	alternatives = []
	# Braces and commas inside a bracket expression are part of that expression.
	for token in re.compile(r'\[[^]]*\]|[{},]').finditer(pattern, start):
		if token[0] == '{':
			depth += 1
		elif token[0] == '}':
			depth -= 1
		if depth == 0 or (depth == 1 and token[0] == ','):
			alternatives.append(pattern[start:token.start()])
			start = token.end()
		if depth == 0:
			for alternative in alternatives:
				yield from expand_braces(pattern[:opening] + alternative + pattern[start:])
			return
	# An unmatched opening brace in Perl's glob leaves just the prefix.
	yield pattern[:opening]


def glob_patterns(pattern):
	# A path cannot contain a NUL byte. Use it to mark escapes before shlex unquotes them.
	protected = re.sub(r'\\([\\{},])', lambda match: f'\0{ord(match[1]):03d}', pattern)
	for word in shlex.split(protected):
		for expanded in expand_braces(word):
			yield re.sub(r'\0([0-9]{3})', lambda match: chr(int(match[1])), expanded)


def alignment_files(indir, suffix):
	# shlex takes text. Latin-1 round-trips the raw path bytes around word splitting.
	for word in glob_patterns((indir + b'/*' + suffix).decode('latin-1')):
		pattern = os.path.expanduser(word.encode('latin-1'))
		filenames = glob.glob(pattern) if glob.has_magic(pattern) else [pattern]
		slash_runs = re.findall(rb'/+', pattern) if b'//' in pattern else ()
		for filename in sorted(filenames, key=filename_order):
			if slash_runs:
				# Python's glob may collapse slashes, which changes the legacy gene label.
				slashes = iter(slash_runs)
				filename = re.sub(rb'/+', lambda _: next(slashes), filename)
			yield filename


def read_fasta(filename):
	seqid = None
	sequence = []
	try:
		fasta = open(filename, 'rb')
	except IsADirectoryError:
		# BioPerl yields no records when the glob matches a directory.
		return
	with fasta:
		for line in fasta:
			if line.startswith(b'>'):
				if seqid is not None:
					yield seqid, b''.join(sequence)
				header = re.match(rb'\s*(\S+)', line[1:])
				seqid = header[1] if header else b''
				sequence = []
			elif seqid is not None:
				sequence.append(re.sub(rb'[ \t\n\r>]', b'', line))
			elif line.strip():
				raise ValueError(f"The sequence in {os.fsdecode(filename)} does not appear to be FASTA format")
		if seqid is not None:
			yield seqid, b''.join(sequence)


def gene_name(filename, suffix):
	# The Perl script removes the first matching run of word/dot directories and suffix.
	gene = re.sub(rb'(?:[\w.]+/)+', b'', filename, count=1)
	return gene.replace(suffix, b'', 1)


def partition_labels(filenames, suffix, nexus):
	labels = []
	for filename in filenames:
		label = os.path.basename(filename)
		if suffix and label != suffix and label.endswith(suffix):
			label = label[:-len(suffix)]
		labels.append(label)

	# Reserve all filename-derived labels before numbering repeated labels.
	reserved = {label.lower() if nexus else label for label in labels}
	next_number = {}
	for index, label in enumerate(labels):
		key = label.lower() if nexus else label
		number = next_number.get(key)
		if number is None:
			next_number[key] = 2
			continue
		while True:
			candidate_key = b'%s_%d' % (key, number)
			if candidate_key not in reserved:
				break
			number += 1
		labels[index] = b'%s_%d' % (label, number)
		reserved.add(candidate_key)
		next_number[key] = number + 1
	return labels


def translate_regex_token(match):
	expression = match[0]
	if expression.startswith(b'(?#'):
		# Perl closes the comment at the first ), even after a backslash.
		return b'(?#)'
	if expression.startswith(b'\\'):
		# Python 3.7 uses \Z for Perl's strict end-of-string anchor \z.
		return rb'\Z' if expression == rb'\z' else expression
	negated = expression.startswith(b'[^')
	contents = expression[2:-1] if negated else expression[1:-1]
	alternatives = []

	def expand_class(token):
		before, negate_class, name, after = token.groups()
		if name is None:
			# Perl treats \z inside a character class as the literal letter z.
			return b'z' if token[0] == rb'\z' else token[0]
		members = POSIX_CLASSES.get(name)
		if members is None:
			raise ValueError(f"Unknown POSIX character class {name.decode('ascii')}")
		if negate_class:
			alternatives.append(b'[^' + members + b']')
			members = b''
		# Perl treats a hyphen adjoining a POSIX class as a literal.
		return re.escape(before) + members + re.escape(after)

	contents = POSIX_CLASS_OR_ESCAPE.sub(expand_class, contents)
	if not alternatives:
		return (b'[^' if negated else b'[') + contents + b']'
	# Separate negated classes so regex flags apply before taking the complement.
	if contents.startswith(b'^'):
		contents = b'\\' + contents
	if contents:
		alternatives.append(b'[' + contents + b']')
	union = b'|'.join(alternatives)
	if negated:
		return rb'(?:(?!' + union + rb')[\s\S])'
	return b'(?:' + union + b')'


def translate_regex_with_verbose_comments(gene, verbose):
	parts = []
	verbose_modes = [verbose]
	end = 0
	while True:
		token = REGEX_CONTEXT_TOKEN.search(gene, end)
		if token is None:
			parts.append(gene[end:])
			return b''.join(parts)
		parts.append(gene[end:token.start()])
		expression = token[0]
		end = token.end()
		if token[1] is not None:
			expression = translate_regex_token(token)
		elif expression == b'#' and verbose_modes[-1]:
			# Skip through Perl's comment text before identifying escapes and classes.
			newline = gene.find(b'\n', end)
			end = len(gene) if newline < 0 else newline
			expression = b''
		elif expression == b')' and len(verbose_modes) > 1:
			verbose_modes.pop()
		elif expression.startswith(b'('):
			enabled, disabled = token[2] or b'', token[3] or b''
			verbose_modes.append(b'x' not in disabled and (b'x' in enabled or verbose_modes[-1]))
		parts.append(expression)


@lru_cache()
def blastsearch_gene_pattern(gene):
	flags = 0
	while gene.startswith(b'(?'):
		mode = LEADING_REGEX_MODE.match(gene)
		if mode is None or mode[1].count(b'x') > 1:
			break
		for option in mode[1]:
			flags |= REGEX_FLAGS[option]
		for option in mode[2] or b'':
			flags &= ~REGEX_FLAGS[option]
		gene = gene[mode.end():]
	if rb'\z' in gene or b'[:' in gene:
		if b'#' in gene:
			gene = translate_regex_with_verbose_comments(gene, bool(flags & re.VERBOSE))
		else:
			gene = REGEX_TOKEN.sub(translate_regex_token, gene)
	# Applying leading modes as compile flags preserves the underscore and alternation precedence.
	return re.compile(b'_' + gene, flags)


def parse_id(seqid, gene, filename, file_format, separator):
	if file_format == 'phyloaln':
		match = separator.search(seqid)
		if match:
			seqid = match[1]
	elif file_format == 'blastsearch':
		seqid = re.sub(rb'\|\S+', b'', seqid, count=1)
		seqid = blastsearch_gene_pattern(gene).sub(b'', seqid, count=1)
	elif file_format == 'orthograph':
		match = re.match(rb'(\w+)\|(\w+)\|', seqid)
		if not match:
			seqid = seqid.decode('utf-8', errors='surrogateescape')
			raise ValueError(f"Invalid format of {seqid} in {os.fsdecode(filename)}!")
		gene, seqid = match.groups()
	return gene, seqid


def make_list(indir, suffix, file_format, separator):
	taxa = set()
	if file_format in ('phyloaln', 'blastsearch', 'orthograph'):
		for filename in alignment_files(indir, suffix):
			gene = gene_name(filename, suffix)
			for seqid, _ in read_fasta(filename):
				_, taxon = parse_id(seqid, gene, filename, file_format, separator)
				taxa.add(taxon)
	with open('list', 'wb') as taxon_list:
		for taxon in sorted(taxa):
			taxon_list.write(taxon + b'\n')
	return 'list'


def format_partition_label(label, nexus):
	if not nexus:
		return label
	if not re.fullmatch(rb'[A-Za-z0-9_.-]+', label):
		label = b"'" + label.replace(b"'", b"''") + b"'"
	return b'charset ' + label


def write_partition(partitions, label, start, end, codon_positions, nexus):
	if codon_positions:
		for position in codon_positions:
			codon_start = start + position - ord('1')
			if codon_start <= end:
				codon_label = format_partition_label(b'%s_codon%c' % (label, position), nexus)
				partitions.write(b'%s\t=\t%d-%d\\3;\n' % (codon_label, codon_start, end))
	else:
		label = format_partition_label(label, nexus)
		partitions.write(b'%s\t=\t%d-%d;\n' % (label, start, end))


def option_value(options, flag, default=None):
	value = options.get(flag)
	return default if value in (None, '', '0') else value


def main(args):
	parsed_options, _ = getopt(args, 'i:o:l:t:b:f:s:x:c:nh', ['help'])
	for flag, value in parsed_options:
		if flag == '-c' and any(position not in '123' for position in value):
			raise ValueError('-c accepts only codon position digits 1, 2, and 3')
	options = dict(parsed_options)
	if '-h' in options or '--help' in options:
		sys.stdout.write(HELP.format(program=sys.argv[0]))
		return 0
	# Perl matches paths and FASTA data as bytes, including values supplied on the command line.
	indir = os.fsencode(options.get('-i', ''))
	outfile = option_value(options, '-o', 'all.fas')
	file_format = option_value(options, '-t', 'phyloaln')
	fill = os.fsencode(option_value(options, '-f', '-'))
	suffix = os.fsencode(option_value(options, '-x', '.fa'))
	blockfile = option_value(options, '-b')
	nexus = '-n' in options
	codon_positions = os.fsencode(options.get('-c', ''))
	# Perl negates each separator byte in the capture, including UTF-8 continuation bytes.
	sep = re.escape(os.fsencode(option_value(options, '-s', '.')))
	separator = re.compile(rb'([^' + sep + rb']+)' + sep)
	taxon_list = option_value(options, '-l') or make_list(indir, suffix, file_format, separator)

	with ExitStack() as files:
		taxa = files.enter_context(open(taxon_list, 'rb'))
		matrix = files.enter_context(open(outfile, 'wb'))
		partitions = None
		if blockfile:
			partitions = files.enter_context(open(blockfile, 'wb'))
			if nexus:
				partitions.write(b'#nexus\nbegin sets;\n')
		for line in taxa:
			taxon = line.rstrip(b'\n')
			sequence = []
			end = 0
			filenames = alignment_files(indir, suffix)
			if partitions is not None:
				filenames = list(filenames)
				labels = partition_labels(filenames, suffix, nexus)
			for index, filename in enumerate(filenames):
				gene = gene_name(filename, suffix)
				length = 0
				for seqid, seq in read_fasta(filename):
					if not length:
						length = len(seq)
					gene, seqid = parse_id(seqid, gene, filename, file_format, separator)
					if taxon == seqid:
						sequence.append(seq)
						break
				else:
					sys.stdout.buffer.write(b'No %s in %s!\n' % (gene, taxon))
					sequence.append(fill * length)
				if partitions is not None:
					start = end + 1
					end += length
					write_partition(partitions, labels[index], start, end, codon_positions, nexus)
			seq = re.sub(rb'\s', b'', b''.join(sequence))
			matrix.write(b'>%s\n%s\n' % (taxon, seq))
			# Partition coordinates in the Perl script come from the first taxon only.
			if partitions is not None:
				if nexus:
					partitions.write(b'end;\n')
				partitions.close()
				partitions = None


if __name__ == '__main__':
	try:
		sys.exit(main(sys.argv[1:]))
	except (GetoptError, OSError, ValueError, re.error) as error:
		sys.exit(f'Error: {error}')
