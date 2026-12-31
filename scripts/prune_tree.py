#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import os
from ete3 import Tree

USAGE = f"""Usage: {sys.argv[0]} input.nwk output.nwk clade1 [clade2 ...]
Remove one or more clades from a Newick tree. Give a leaf name to remove
one leaf or comma-separated names to remove the entire clade rooted at
their common ancestor."""

if len(sys.argv) == 1 or sys.argv[1] in ('-h', '--help'):
	print(USAGE)
	sys.exit(0)
if len(sys.argv) < 4:
	print("Error: options < 3!\n" + USAGE)
	sys.exit(1)

tree = Tree(sys.argv[1])
leafids = []
for leaf in tree:
	leafids.append(leaf.name)
dists = {}
for seqids in sys.argv[3:]:
	if ',' in seqids:
		clade = tree.get_common_ancestor(seqids.split(','))
		for leaf in clade:
			leafids.remove(leaf.name)
	else:
		clade = tree.search_nodes(name=seqids)[0]
		leafids.remove(seqids)
	parent = clade.up
	if len(parent.children) == 2:
		sis_leaves = []
		for leaf in parent:
			if leaf not in clade and leaf.name != clade.name:
				sis_leaves.append(leaf.name)
		dists[','.join(sis_leaves)] = parent.dist + parent.children[0].dist + parent.children[1].dist - clade.dist
	#clade.detach()
tree.prune(leafids)
for seqids, dist in dists.items():
	if ',' in seqids:
		tree.get_common_ancestor(seqids.split(',')).dist = dist
	else:
		tree.search_nodes(name=seqids)[0].dist = dist 
tree.write(outfile=sys.argv[2])
