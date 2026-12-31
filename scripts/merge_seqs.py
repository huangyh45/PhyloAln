#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys

USAGE = f"""Usage: {sys.argv[0]} output_dir PhyloAln_dir1 [PhyloAln_dir2 ...]
Merge .fa files from one or more runs with the same reference alignments.
Use a new output directory. The first run determines which of nt_out and
aa_out to merge. Later records replace earlier ones with the same ID."""

if len(sys.argv) == 1 or sys.argv[1] in ('-h', '--help'):
    print(USAGE)
    sys.exit(0)
if len(sys.argv) < 3:
    print("Error: options < 2!\n" + USAGE)
    sys.exit(1)

os.mkdir(sys.argv[1])
if os.path.isdir(os.path.join(sys.argv[2], 'aa_out')):
	os.mkdir(os.path.join(sys.argv[1], 'aa_out'))
if os.path.isdir(os.path.join(sys.argv[2], 'nt_out')):
	os.mkdir(os.path.join(sys.argv[1], 'nt_out'))

aafiles = {}
ntfiles = {}
if os.path.isdir(os.path.join(sys.argv[2], 'aa_out')):
	for dirname in sys.argv[2:]:
		filenames = os.listdir(os.path.join(dirname, 'aa_out'))
		for filename in filenames:
			if not filename.endswith('.fa'):
				continue
			if aafiles.get(filename) is None:
				aafiles[filename] = []
			aafiles[filename].append(os.path.join(dirname, 'aa_out', filename))
if os.path.isdir(os.path.join(sys.argv[2], 'nt_out')):
	for dirname in sys.argv[2:]:
		filenames = os.listdir(os.path.join(dirname, 'nt_out'))
		for filename in filenames:
			if not filename.endswith('.fa'):
				continue
			if ntfiles.get(filename) is None:
				ntfiles[filename] = []
			ntfiles[filename].append(os.path.join(dirname, 'nt_out', filename))

for aafile, filenames in aafiles.items():
	seqs = {}
	for filename in filenames:
		seqid = ''
		for line in open(filename):
			line = line.rstrip()
			if line.startswith('>'):
				arr = line.split(" ")
				seqid = arr[0].lstrip('>')
				seqs[seqid] = ''
			elif seqs.get(seqid) is not None:
				seqs[seqid] += line
	outfile = open(os.path.join(sys.argv[1], 'aa_out', aafile), 'w')
	for seqid, seqstr in seqs.items():
		outfile.write(">{}\n{}\n".format(seqid, seqstr))
	outfile.close()
for ntfile, filenames in ntfiles.items():
	seqs = {}
	for filename in filenames:
		seqid = ''
		for line in open(filename):
			line = line.rstrip()
			if line.startswith('>'):
				arr = line.split(" ")
				seqid = arr[0].lstrip('>')
				seqs[seqid] = ''
			elif seqs.get(seqid) is not None:
				seqs[seqid] += line
	outfile = open(os.path.join(sys.argv[1], 'nt_out', ntfile), 'w')
	for seqid, seqstr in seqs.items():
		outfile.write(">{}\n{}\n".format(seqid, seqstr))
	outfile.close()

