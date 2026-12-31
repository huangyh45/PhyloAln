#!/usr/bin/env python3
"""Test the PhyloAln installation with the bundled example data."""

import argparse
from pathlib import Path
import subprocess
import sys


TESTS = Path(__file__).resolve().parent
ROOT = TESTS.parent


def run(script, *args):
    subprocess.run([sys.executable, script, *args], cwd=ROOT, check=True)


def main():
    argparse.ArgumentParser(description=__doc__, allow_abbrev=False).parse_args()

    references = sorted((TESTS / 'ref').glob('*.fa'))
    if not references:
        sys.exit('No reference files found in tests/ref/*.fa')
    (TESTS / 'aln').mkdir(exist_ok=True)
    for ref in references:
        run('scripts/alignseq.py', '-i', f'tests/ref/{ref.name}',
            '-o', f'tests/aln/{ref.name}', '-a', 'codon', '-n', '5')

    with (TESTS / 'run_test.config').open('w') as config:
        for name in ('DMELA', 'DWILL'):
            config.write(f'{name}\t{TESTS}/{name}_1.fq.gz,{TESTS}/{name}_2.fq.gz\n')

    run('PhyloAln', '-d', 'tests/aln', '-x', '.fa', '-c', 'tests/run_test.config',
        '-o', 'tests/PhyloAln_out', '-p', '5', '-m', 'codon', '-u', 'SLEBA')
    run('scripts/connect.py', '-i', 'tests/PhyloAln_out/nt_out', '-f', 'N',
        '-b', 'all.block', '-n', '-c', '123')
    for script in ('check_aln.py', 'merge_seqs.py', 'prune_tree.py', 'root_tree.py',
                   'select_seqs.py', 'test_effect.py', 'trim_matrix.py'):
        run(f'scripts/{script}', '-h')

    print('Successfully installed')


if __name__ == '__main__':
    try:
        main()
    except (OSError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
