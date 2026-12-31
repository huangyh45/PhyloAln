#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import os
from ete3 import Tree

USAGE = f"""Usage: {sys.argv[0]} input.nwk output.nwk [outgroup]
Root a Newick tree at the midpoint by default. Supply a leaf name or a
comma-separated list of leaves to root on their common ancestor."""

if len(sys.argv) == 1 or sys.argv[1] in ('-h', '--help'):
	print(USAGE)
	sys.exit(0)
if len(sys.argv) < 3:
	print("Error: options < 2!\n" + USAGE)
	sys.exit(1)

tree = Tree(sys.argv[1])
if len(sys.argv) > 3:
	outgroup = sys.argv[3]
	if ',' in outgroup:
		outgroup = tree.get_common_ancestor(outgroup.split(','))
else:
	outgroup = tree.get_midpoint_outgroup()
tree.set_outgroup(outgroup)
tree.write(outfile=sys.argv[2])
