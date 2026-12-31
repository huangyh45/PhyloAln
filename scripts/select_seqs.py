#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys

USAGE = f"""Usage: {sys.argv[0]} input_dir names output_dir [suffix [separator [exclude]]]
Supply comma-separated species names or sequence IDs. Each name matches
a full ID or an ID starting with the name followed by the separator.
Defaults are .fa and . for the suffix and separator. Omit the last argument
to keep matches. Supply yes to exclude them."""

if len(sys.argv) == 1 or sys.argv[1] in ('-h', '--help'):
    print(USAGE)
    sys.exit(0)
if len(sys.argv) < 4:
    print("Error: options < 3!\n" + USAGE)
    sys.exit(1)

select_list = sys.argv[2].split(',')
suffix = '.fa'
if len(sys.argv) > 4:
	suffix = sys.argv[4]
sep = '.'
if len(sys.argv) > 5:
	sep = sys.argv[5]
if_select = True
if len(sys.argv) > 6:
	if sys.argv[6] == 'no':
		print("Error: omit the last argument to keep matches, or use yes to exclude them.")
		sys.exit(1)
	if_select = False


if not os.path.isdir(sys.argv[3]):
	os.mkdir(sys.argv[3])

files = os.listdir(sys.argv[1])
for filename in files:
	if not filename.endswith(suffix):
		continue
	outfile = open(os.path.join(sys.argv[3], filename), 'w')
	if_output = False
	for line in open(os.path.join(sys.argv[1], filename)):
		if line.startswith('>'):
			seqid = line.lstrip('>').rstrip().split(' ')[0]
			if if_select:
				if_output = False
			else:
				if_output = True
			for sp in select_list:
				if if_select:
					if seqid == sp or seqid.startswith(sp + sep):
						if_output = True
						break
				else:
					if seqid == sp or seqid.startswith(sp + sep):
						if_output = False
						break
		if if_output:
			outfile.write(line)
	outfile.close()

