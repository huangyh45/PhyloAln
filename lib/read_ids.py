"""Compact target names, raw FASTQ retrieval and duplicate read groups."""
from array import array
from bisect import bisect_left, bisect_right
from contextlib import closing, contextmanager, ExitStack
import gzip
import hashlib
import re
from heapq import merge
import mmap
import os
import struct
import sys
import tempfile
import zlib

from Bio import bgzf

WORD = struct.Struct('<Q')
RANK = struct.Struct('<QI')
OFFSETS = 'all.raw.fasta.offsets'
RANKS = 'all.raw.fasta.ranks'
FORMAT = 'compact-fastq-v1\n'
SHARD_PARSER_LIMIT = 20000000
# Text splitting treats these ASCII separators and some Unicode characters as whitespace.
TEXT_SEPARATORS = re.compile(rb'[\x1c-\x1f\x80-\xff]')
# Control bytes can split text IDs or sort before the compact index's tab delimiter.
UNSAFE_COMPACT_BYTES = re.compile(rb'[\x00-\x20\x7f]')
ORIGINAL_TARGET = 'all.target.original.fasta'

# The leading byte cannot start a legacy UTF-8 table. Each section indexes
# up to 256 independent blocks. A key packs a 24-bit name hash and block ID.
GROUP_MAGIC = b'\xffPhAl1\n'
GROUP_HEADER = struct.Struct('<QIII')  # index offset, blocks, keys, index checksum
GROUP_END = GROUP_HEADER.pack(0, 0, 0, 0)
GROUP_BLOCK_SIZE = 8192


def group_blocks(groups):
	"""Keep groups whole and ordered. DEFLATE shares repeated ID prefixes and tags."""
	rows = []
	size = 0
	for row in groups:
		if rows and size + len(row) > GROUP_BLOCK_SIZE:
			yield rows
			rows = []
			size = 0
		rows.append(row)
		size += len(row) + 1
	if rows:
		yield rows


def write_groups(output, groups):
	"""Write one merge batch with bounded, embedded lookup directories."""
	offsets = []
	keys = []
	def flush():
		keys.sort()
		index = struct.pack(f'<{len(offsets)}Q{len(keys)}I', *offsets, *keys)
		output.write(index)
		end = output.tell()
		output.seek(offsets[0] - GROUP_HEADER.size)
		output.write(GROUP_HEADER.pack(offsets[-1], len(offsets) - 1, len(keys), zlib.crc32(index)))
		output.seek(end)
		offsets.clear()
		keys.clear()
	for rows in group_blocks(groups):
		if not offsets:
			if not output.tell():
				output.write(GROUP_MAGIC)
			output.write(GROUP_END)  # Fill the header once all block offsets are known.
			offsets.append(output.tell())
		for row in rows:
			key = zlib.crc32(row[:row.index(b' ')]) & 0xffffff00
			keys.append(key | (len(offsets) - 1))
		if len(rows[0]) > GROUP_BLOCK_SIZE:
			# A single group can contain millions of IDs. Stream it without copying.
			encoder = zlib.compressobj(1)
			view = memoryview(rows[0])
			for start in range(0, len(view), 65536):
				output.write(encoder.compress(view[start:start+65536]))
			output.write(encoder.flush())
		else:
			output.write(zlib.compress(b'\n'.join(rows), 1))
		offsets.append(output.tell())
		if len(offsets) == 257:
			flush()
	if offsets:
		flush()


def matching_rows(source, hits):
	magic = source.read(len(GROUP_MAGIC))
	if not magic.startswith(b'\xff'):
		source.seek(0)
		yield from source  # Legacy text or an empty table.
		return
	if magic != GROUP_MAGIC:
		raise ValueError('Unknown merged read format')
	wanted = {zlib.crc32(name.encode()) & 0xffffff00 for name in hits}
	for header in iter(lambda: source.read(GROUP_HEADER.size), GROUP_END):
		if len(header) != GROUP_HEADER.size:
			raise EOFError('Incomplete merged read table')
		position, count, nkeys, checksum = GROUP_HEADER.unpack(header)
		if not 1 <= count <= 256 or not count <= nkeys <= count * GROUP_BLOCK_SIZE:
			raise ValueError('Invalid merged read header')
		source.seek(position)
		index = source.read(8 * (count + 1) + 4 * nkeys)
		if zlib.crc32(index) != checksum:
			raise ValueError('Invalid merged read index')
		offsets = struct.unpack_from(f'<{count+1}Q', index)
		keys = array('I')
		keys.frombytes(memoryview(index)[8 * (count + 1):])
		if sys.byteorder != 'little':
			keys.byteswap()
		# For dense loci scan the compact keys once instead of probing every hit.
		if len(wanted) * 10 >= nkeys:
			selected = {entry & 255 for entry in keys if entry & 0xffffff00 in wanted}
		else:
			selected = set()
			for key in wanted:
				for entry in keys[bisect_left(keys, key):bisect_right(keys, key | 255)]:
					selected.add(entry & 255)
		end = source.tell()
		for i in sorted(selected):
			source.seek(offsets[i])
			block = zlib.decompress(source.read(offsets[i+1] - offsets[i]))
			yield from block.split(b'\n')
		source.seek(end)
	if source.read(1):
		raise ValueError('Trailing data in merged read table')


def merged_groups(hits):
	"""Read only possible matches, verifying full names even on hash collisions."""
	if hits:
		with open('merged_redundance.txt', 'rb') as source:
			for row in matching_rows(source, hits):
				end = row.find(b' ')
				if end >= 0 and row[:end].decode() in hits:
					yield row.decode().rstrip().split(' ')


def publish_marker(path, value=''):
	with open(path + '.tmp', 'w') as pending:
		pending.write(value)
	os.replace(path + '.tmp', path)


def has_long_option(options, name):
	# Easel accepts unambiguous abbreviations and values attached with '='.
	return any(flag.startswith('--') and name.startswith(flag.split('=', 1)[0]) for flag in options)


def name_sensitive(options):
	long_options = ('--tblout', '--domtblout', '--pfamtblout', '--restrictdb_stkey')
	return (any(flag.startswith(('-A', '-o')) for flag in options) or
		any(has_long_option(options, name) for name in long_options))


def raw_opener(path, large):
	if not large:
		return gzip.open if os.fspath(path).endswith('.gz') else open
	# SeqIO's old indexed path detected compression by content, and accepted
	# BGZF for random access. Match its input check, then stream decompression.
	with open(path, 'rb') as source:
		if source.read(2) != b'\x1f\x8b':
			return open
	try:
		with bgzf.BgzfReader(path, 'rb'):
			pass
	except ValueError:
		raise ValueError('Gzipped files are not suitable for indexing, '
			'please use BGZF (blocked gzip format) instead.') from None
	return gzip.open


def target_base(name):
	if name.endswith(('_pos1', '_pos2', '_pos3')):
		name = name[:-5]
	if name.endswith('_rev'):
		name = name[:-4]
	return name


def write_original_target():
	# Frames for each read are adjacent. Resolve each original name once.
	with closing(RawReads()) as reads, open('all.target.fasta') as source, open(ORIGINAL_TARGET + '.tmp', 'w') as output:
		last = None
		for line in source:
			if line.startswith('>'):
				target = line[1:].rstrip()
				token = target_base(target)
				if token != last:
					name = reads.name(token)
					last = token
				line = f">{name}{target[len(token):]}\n"
			output.write(line)
	os.replace(ORIGINAL_TARGET + '.tmp', ORIGINAL_TARGET)


@contextmanager
def sort_scratch(parent, scope, reclaim_only=False):
	# A preparation owns one directory per output, including one per parallel
	# shard. A retry can reclaim its own sort runs even after SIGKILL.
	tag = hashlib.sha256(os.fsencode(scope)).hexdigest()[:24]
	path = os.path.join(parent, '.phyloaln-sort-' + tag)
	if reclaim_only and not os.path.lexists(path):
		yield
		return
	ownership = '.phyloaln-sort-v1-' + tag
	owner = os.path.join(path, ownership)
	try:
		os.mkdir(path, 0o700)
	except FileExistsError:
		if os.path.islink(path) or not os.path.isdir(path):
			raise ValueError(f'Unexpected sort scratch path {path}')
		if os.path.lexists(owner):
			if os.path.islink(owner) or not os.path.isfile(owner) or os.path.getsize(owner):
				raise ValueError(f'Unexpected sort scratch owner {owner}')
		elif os.listdir(path):
			raise ValueError(f'Unrecognized sort scratch contents in {path}')
	if not os.path.lexists(owner):
		open(owner, 'xb').close()
	def remove_runs():
		for entry in os.scandir(path):
			if re.fullmatch(r'run-[0-9]+(?:\.merged)*', entry.name) and entry.is_file(follow_symlinks=False):
				os.remove(entry.path)
	remove_runs()
	try:
		yield path
	finally:
		remove_runs()
		if os.listdir(path) == [ownership]:
			os.remove(owner)
			os.rmdir(path)


def compact_targets():
	try:
		with open(os.path.join('ok', 'prepare_target.ok')) as marker:
			return marker.readline() == FORMAT
	except FileNotFoundError:
		return False


def fasta_records(infile):
	"""Stream the generated FASTA, including wrapped records from FASTA input."""
	name = None
	lines = []
	for line in infile:
		if line.startswith('>'):
			if name is not None:
				yield name, ''.join(lines)
			name = line.rstrip().split(' ', 1)[0].lstrip('>')
			lines = []
		elif name:
			lines.append(line.rstrip())
	if name is not None:
		yield name, ''.join(lines)


def sorted_names(paths, files):
	return merge(*(files.enter_context(open(path, 'rb')) for path in paths))


def spill_run(tmp, runs, batch):
	path = os.path.join(tmp, 'run-' + str(len(runs)))
	batch.sort()
	with open(path, 'xb') as output:
		output.writelines(batch)
	runs.append(path)
	batch.clear()


def merge_sorted_runs(runs, batch):
	batch.sort()
	while len(runs) > 32:
		next_runs = []
		for i in range(0, len(runs), 32):
			group = runs[i:i+32]
			path = group[0] + '.merged'
			with ExitStack() as files, open(path, 'xb') as output:
				output.writelines(sorted_names(group, files))
			for old in group:
				os.remove(old)
			next_runs.append(path)
		runs = next_runs
	with ExitStack() as files:
		yield from merge(sorted_names(runs, files), batch)


def index_key_error(header, key):
	if TEXT_SEPARATORS.search(key):
		words = header[1:].decode().split(None, 1)
		parsed = words[0] if words else ''
		indexed = key.decode()
		if parsed != indexed:
			return f"Key did not match ({indexed} vs {parsed})"
	return None


def repeated_headers(raw, large, target, opener):
	"""Find only repeated IDs, with bounded sorting memory even on legacy shards."""
	repeated = {}
	key_error = None
	with sort_scratch(os.path.dirname(os.path.abspath(target)), 'shard:' + os.path.abspath(target)) as tmp:
		batch = []
		runs = []
		size = ordinal = 0
		header = b'>' if large else '>'
		with opener(raw, 'rb' if large else 'rt') as infile:
			for line in infile:
				if line.startswith(header):
					if large:
						name = line[1:].split(None, 1)[0]
						if key_error is None:
							key_error = index_key_error(line, name)
					else:
						name = line.rstrip().split(' ', 1)[0].lstrip('>').encode()
					row = name.hex().encode() + b'\t%016x\n' % ordinal
					ordinal += 1
					batch.append(row)
					size += len(row) + 48
					if size >= 8 * 1024 * 1024:
						spill_run(tmp, runs, batch)
						size = 0
		previous = None
		for row in merge_sorted_runs(runs, batch):
			name, ordinal = row.rsplit(b'\t', 1)
			if name == previous:
				if large:
					raise ValueError('Duplicate key? UNIQUE constraint failed: offset_data.key')
				# The small-shard parser uses the final record with this name.
				repeated[bytes.fromhex(name.decode()).decode()] = int(ordinal, 16)
			previous = name
	# The legacy index rejects duplicate keys before validating records on retrieval.
	if key_error:
		raise ValueError(key_error)
	return repeated


def last_sequences(records, repeated, infile, target):
	"""Spool final duplicate payloads in one pass, then emit in first-seen order."""
	scratch = os.path.dirname(os.path.abspath(target))
	with tempfile.TemporaryFile(mode='w+t', dir=scratch) as final:
		for ordinal, (name, sequence) in enumerate(records):
			if repeated.get(name) == ordinal:
				repeated[name] = final.tell()
				final.write(sequence + '\n')
		infile.seek(0)
		for name, sequence in fasta_records(infile):
			if name in repeated:
				offset = repeated[name]
				if offset is None:
					continue
				final.seek(offset)
				sequence = final.readline().rstrip('\n')
				repeated[name] = None
			yield name, sequence


def build_index(shards):
	"""Rank original names in HMMER's bytewise tie order, after shard consolidation."""
	starts = []
	count = offset = size = 0
	batch = []
	runs = []
	# Bound sorting memory independently of --merge_storage. Remove intermediate
	# sorted runs as soon as their merge is complete.
	with sort_scratch('.', 'compact-index') as tmp:
		for shard in shards:
			starts.append(count)
			strip_leading_gt = os.path.getsize(shard) <= SHARD_PARSER_LIMIT
			with open(shard, 'rb') as reads:
				for header in reads:
					sequence = reads.readline()
					name = header[1:-1]
					if not name or UNSAFE_COMPACT_BYTES.search(name) or (strip_leading_gt and name.startswith(b'>')):
						return starts, 0
					if (not strip_leading_gt or not name.isascii()) and index_key_error(header, name):
						return starts, 0
					row = name + b'\t%d\t%d\n' % (count, offset)
					batch.append(row)
					size += len(row) + 48
					count += 1
					offset += len(header) + len(sequence)
					if size >= 8 * 1024 * 1024:
						spill_run(tmp, runs, batch)
						size = 0
		if not count:
			return starts, 0
		width = write_tables(count, merge_sorted_runs(runs, batch))
		return starts, width


def write_tables(count, rows):
	width = len(f'{count-1:x}')
	with open(RANKS, 'w+b') as ranks, open(OFFSETS, 'wb') as offsets:
		offsets.write(WORD.pack(width))
		ranks.truncate(count * RANK.size)
		with mmap.mmap(ranks.fileno(), 0) as rank_table:
			previous = root = None
			for rank, line in enumerate(rows):
				name, ordinal, offset = line.rsplit(b'\t', 2)
				if name == previous:
					# The legacy raw index diagnoses nonunique record identifiers.
					break
				# Keep the tail when a name extends another (e.g. fastx1/fastx10).
				# Replacing their shared prefix preserves the order with frame suffixes.
				if root is None or not name.startswith(root):
					root, root_rank = name, rank
				RANK.pack_into(rank_table, int(ordinal) * RANK.size, root_rank, len(name) - len(root))
				offsets.write(WORD.pack(int(offset)))
				previous = name
			else:
				return width
	os.remove(RANKS)
	os.remove(OFFSETS)
	return 0


class RawReads:
	def __init__(self):
		self.reads = open('all.raw.fasta', 'rb')
		self.offsets = open(OFFSETS, 'rb')

		self.width, = WORD.unpack(self.offsets.read(WORD.size))
		self.count = os.fstat(self.offsets.fileno()).st_size // WORD.size - 1

	def _header(self, rank):
		self.offsets.seek((rank + 1) * WORD.size)
		offset, = WORD.unpack(self.offsets.read(WORD.size))
		self.reads.seek(offset)
		return self.reads.readline()[1:].rstrip()

	def record(self, token):
		return self.name(token), self.sequence()

	def name(self, token):
		"""Resolve a token, leaving the raw file positioned at its sequence."""
		end = self.width + 1
		rank = int(token[1:end], 16)
		name = self._header(rank)
		if token[end:]:
			wanted = name + token[end:].encode()
			self.find_name(wanted, rank + 1)
			name = wanted
		return name.decode()

	def find_name(self, wanted, lo=0):
		hi = self.count
		while lo < hi:
			middle = (lo + hi) // 2
			name = self._header(middle)
			if name == wanted:
				return
			if name < wanted:
				lo = middle + 1
			else:
				hi = middle
		raise KeyError(wanted)

	def sequence(self):
		return self.reads.readline().translate(None, b' \t\r\n').decode()

	def close(self):
		self.reads.close()
		self.offsets.close()
