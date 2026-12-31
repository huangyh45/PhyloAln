import sys
import os
import shutil
import gzip
import subprocess
from multiprocessing import Pool, set_start_method
from threading import Condition
from Bio.SeqIO import index_db

parentdir = os.path.dirname(os.path.realpath(__file__))
PhyloAlndir = os.path.dirname(parentdir)
MMSEQS_TARGETS = os.path.join('map', 'mmseqs.targets.bin')


class FastaTarget:
	"""A chromosome in the shared, unwrapped MMseqs2 FASTA hit file."""
	def __init__(self, source, offset, length):
		self.source = source
		self.offset = offset
		self.length = length

	def __len__(self):
		return self.length

	def upper(self):
		# Already stored in uppercase. Never copy the entire chromosome per hit.
		return self

	def __getitem__(self, key):
		if isinstance(key, slice):
			start, end, step = key.indices(self.length)
			if step != 1:
				raise ValueError('Only contiguous sequence slices are supported')
			length = max(0, end - start)
		else:
			start = key if key >= 0 else self.length + key
			if not 0 <= start < self.length:
				raise IndexError(key)
			length = 1
		self.source.seek(self.offset + start)
		sequence = self.source.read(length)
		if len(sequence) != length:
			raise EOFError('Incomplete MMseqs2 FASTA target file')
		return sequence.decode('ascii')

# check if the programs exist in the path
def check_programs(progs):
	for program in progs:
		fullpath = shutil.which(program)
		if not fullpath:
			print("\nError: fail to find {}! Please install and add to it into the path!".format(program))
			sys.exit(1)

# get the path of assemble or assemble.py
def check_assemble():
	if os.path.exists(os.path.join(parentdir, 'assemble')):
		return os.path.join(parentdir, 'assemble')
	else:
		return os.path.join(parentdir, 'assemble.py')

# run the command
def runcmd(cmd, log, env=None, stdout=True, error=False):
	child_env = None
	if env:
		child_env = os.environ.copy()
		child_env['PATH'] = env + os.pathsep + child_env.get('PATH', os.defpath)
		if stdout:
			print('PATH: +' + env)
		log.write('PATH: +' + env + "\n")
	log.write(' '.join(cmd) + "\n")
	if stdout:
		print(' '.join(cmd))
	with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=child_env) as p:
		try:
			# Drain the pipe even if the child has already exited.
			for line in p.stdout:
				cmdout = line.decode("utf8")
				log.write(cmdout)
				if stdout:
					print(cmdout.rstrip("\n"))
			p.wait()
		except BaseException:
			# Reap the child even when an interrupt shortened the original wait.
			p.kill()
			p.wait()
			raise

	# if error occurs, stop the script and exit
	if p.returncode != 0:
		if error:
			print("\nError in '" + ' '.join(cmd) + "'!")
			sys.exit(1)
		else:
			# if not 'error', return the state
			return False
	elif not error:
		return True

# run the function by single process with pbar
def run_sp(function, args_list, kwds={}, total=None, finish=0):
	# If total number is set, the number will be use, otherwise the length of the list will be used as total number
	if total is None:
		total = len(args_list)
	results = []

	for args in args_list:
		if kwds:
			# add the fixed parameters
			result = function(*args, **kwds)
		else:
			result = function(*args)
		results.append(result)
		# refresh the pbar
		finish += 1
		sys.stdout.write("[{}] {}{}/{} ({}%)\r".format(("+" * int((finish/total)*50)) + (" " * (50 - int((finish/total)*50))), (" " * (len(str(total))-len(str(finish)))), finish, total, '%.2f' %(finish/total*100)))
		sys.stdout.flush()

	return results

# run the function by multiprocess with pbar
def run_mp(function, args_list, cpus, kwds={}, sp_list=[]):
	multinum = len(args_list)
	total = multinum + len(sp_list)
	results = []

	if cpus == 1:
		# when using 1 cpu, use the function directly instead of multiprocess
		results.extend(run_sp(function, args_list, kwds=kwds, total=total))
	elif multinum > 0:
		# use multiprocess
		# setup multiprocess method using less memory
		try:
			set_start_method('spawn')
		except RuntimeError:
			# avoid setting repeatedly
			pass
		completion = Condition()
		completed = 0

		def record_completion(_):
			nonlocal completed
			with completion:
				completed += 1
				completion.notify()

		kwds = kwds or {}
		with Pool(cpus) as p:
			for args in args_list:
				results.append(p.apply_async(function, args=args, kwds=kwds,
					callback=record_completion, error_callback=record_completion))
			p.close()
			finish = 0
			while finish < multinum:
				with completion:
					completion.wait_for(lambda: completed > finish)
					finish = completed
				sys.stdout.write("[{}] {}{}/{} ({}%)\r".format(("+" * int((finish/total)*50)) + (" " * (50 - int((finish/total)*50))), (" " * (len(str(total))-len(str(finish)))), finish, total, '%.2f' %(finish/total*100)))
				sys.stdout.flush()
			p.join()
			# Retrieve results in submission order after all tasks have finished.
			results = [result.get() for result in results]

	# finally manage the list of single process if set
	if sp_list:
		results.extend(run_sp(function, sp_list, kwds=kwds, finish=multinum, total=total))

	# end the pbar
	print("\n")
	return results

# read the FASTQ or FASTA file
def read_fastx(fastx, file_format='guess', select_list=None, return_iter=False, temp_idx=False):
	seqs = {}
	if file_format.endswith('_db'):
		file_format = file_format.split('_db')[0]
		if temp_idx:
			idx = 'temp.idx'
		else:
			idx = fastx + '.idx'
		try:
			db_dict = index_db(idx, fastx, file_format)
		except:
			# avoid unfinished/partial database due to last interruption, or error of reusing empty database
			os.remove(idx)
			db_dict = index_db(idx, fastx, file_format)
		# return the database iteration instead of directly reading the sequences
		if return_iter:
			return db_dict
		for seqid, seqinfo in db_dict.items():
			if select_list is None or seqid in select_list:
				seqs[seqid] = str(seqinfo.seq)
		db_dict.close()
		return seqs
	elif fastx.endswith('.gz'):
		reads = gzip.open(fastx, 'rt')
	else:
		reads = open(fastx)
	if file_format == 'guess':
		for line in reads:
			if line.startswith('@'):
				file_format = 'fastq'
			elif line.startswith('>'):
				file_format = 'fasta'
			break
		# recover the file iteration
		if fastx.endswith('.gz'):
			reads = gzip.open(fastx, 'rt')
		else:
			reads = open(fastx)
		print("File: '{}'\tDetected format: {}".format(fastx, file_format))
	if return_iter:
		# return the file iteration and file format instead of reading the sequences
		return reads, file_format
	seqid = None
	line_num = 0
	for line in reads:
		line = line.rstrip()
		if file_format == 'fastq' and line.startswith('@') and line_num % 4 == 0:
			seqid = line.replace('@', '', 1).replace(' ', '_')
			if select_list is not None:
				if seqid not in select_list:
					seqid = None
		elif file_format == 'fasta' and line.startswith('>'):
			arr = line.split(" ")
			seqid = arr[0].lstrip('>')
			if select_list is None or seqid in select_list:
				seqs[seqid] = ''
			else:
				seqid = None
		elif seqid:
			if file_format == 'fastq':
				seqs[seqid] = line
				seqid = None
			else:
				seqs[seqid] += line
		line_num += 1
	return seqs

