#!/usr/bin/env python3

import os
import shlex
import subprocess
import sys
import tempfile
from contextlib import nullcontext


HELP = """Align sequences in a file with MAFFT.

Usage: {program} -i input.fa -o output.fa [options]
-i   input sequences file
-o   output sequences file
-a   alignment type (direct/translate/codon/complement (experimental)/ncRNA (experimental), default: direct)
     translate aligns amino acid translations and codon also back-translates
     ncRNA requires MXSCARNA
-g   genetic code (default: 1, invertebrate mitochondrion: 5)
-t   symbol of termination (default: 'X')
-c 0|1   translate an incomplete final codon to 'X' in translate or codon (default: 0)
-m 0|1   delete intermediate amino acid files on success (default: 0)
-f   folder containing the MAFFT executables (default: use PATH)
-n   number of threads (default: 1)
-l   append to this log file (default: alignseq.log, use '-' for stdout)
-h, --help   show this help message and exit

Example:
{program} -i input.fa -o output.fa -a codon -g 5 -m 1 -n 2

Written by Yu-Hao Huang (2017-2024) huangyh45@giz.gd.cn
"""

HELP_HINT = b"\nYou can use '-h' to watch detailed help.\n"
MODES = {
    'direct': ('linsi', ()),
    'translate': ('linsi', ()),
    'codon': ('linsi', ()),
    'complement': ('mafft', ('--adjustdirectionaccurately',)),
    'ncRNA': ('mafft-qinsi', ()),
}


class AlignmentError(Exception):
    pass


def parse_options(args):
    options = {'a': 'direct', 'g': '1', 't': 'X', 'n': '1', 'l': 'alignseq.log'}
    args = iter(args)
    for arg in args:
        if not arg.startswith('-') or arg in ('-', '--'):
            break
        if arg == '--help':
            options['h'] = True
            continue
        if arg.startswith('--'):
            sys.exit(f'Unknown option: {arg}')
        for index, flag in enumerate(arg[1:], start=1):
            if flag in 'ioagtcmfnl':
                options[flag] = arg[index + 1:] or next(args, None)
                break
            if flag == 'h':
                options['h'] = True
            elif flag != ':':
                sys.stderr.buffer.write(os.fsencode(f'Unknown option: {flag}\n'))
    return options


def perl_true(value):
    return value not in (None, '', '0')


def paths_alias(first, second):
    if os.path.realpath(first) == os.path.realpath(second):
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def validate_paths(input_name, output_name, log_name):
    if input_name and output_name and paths_alias(input_name, output_name):
        raise AlignmentError('Error: input and output refer to the same file!')
    if log_name and log_name != '-':
        for role, path in (('input', input_name), ('output', output_name)):
            if path and paths_alias(log_name, path):
                raise AlignmentError(f'Error: log and {role} refer to the same file!')


def reserve_intermediate(path, suffix, protected_paths):
    directory, basename = os.path.split(path)
    stem, _ = os.path.splitext(basename)
    protected_paths = {os.path.realpath(protected) for protected in protected_paths}
    number = 0
    while True:
        infix = f'.{number}' if number else ''
        candidate = os.path.join(directory, stem + infix + suffix)
        if os.path.realpath(candidate) not in protected_paths:
            try:
                descriptor = os.open(candidate, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
            except FileExistsError:
                pass
            else:
                os.close(descriptor)
                return candidate
        number += 1


def helper_path(path):
    # Preserve leading whitespace for the helpers and leading hyphens for MAFFT.
    return os.path.join('.', path) if path[0].isspace() or path.startswith('-') else path


def log_message(log, message):
    log.write(message)
    sys.stdout.buffer.write(message)
    if sys.stdout.line_buffering:
        sys.stdout.buffer.flush()


def log_command(log, command):
    log_message(log, os.fsencode(command) + b'\n')
    # Perl's system flushes pending output before a child opens files or writes logs.
    log.flush()
    sys.stdout.buffer.flush()
    sys.stderr.buffer.flush()


def run_helper(log, script, parameters):
    script_dir = os.path.realpath(os.path.dirname(__file__))
    executable = os.path.join(script_dir, script)
    args = [executable, '--ordered', '--literal-log']
    for flag, value in parameters:
        if perl_true(value) or (flag in ('-c', '-l') and value is not None):
            args.extend((flag, value))

    # The Perl log had two spaces between the program name and the first option.
    log_command(log, f'{shlex.quote(executable)}  ' + ' '.join(map(shlex.quote, args[1:])))
    try:
        status = subprocess.run(args).returncode
    except OSError as error:
        sys.stderr.buffer.write(os.fsencode(f'{executable}: {error.strerror}\n'))
        status = 1
    if status:
        raise AlignmentError(f'Error in {script}!')


def run_mafft(log, executable, extra_args, threads, input_name, output_name):
    args = [executable, '--thread', threads or '', *extra_args, input_name]
    command = ' '.join(shlex.quote(arg) if arg else '' for arg in args)
    # An empty thread option occupied a space in the log but no argument in MAFFT.
    if not threads:
        del args[2]
    log_command(log, f'{command} > {shlex.quote(output_name)}')

    try:
        output = open(output_name, 'wb')
    except OSError as error:
        sys.stderr.buffer.write(os.fsencode(f'{output_name}: {error.strerror}\n'))
        raise AlignmentError(f"Error: {output_name} can't open!") from error

    with output, tempfile.TemporaryFile() as progress:
        try:
            status = subprocess.run(args, stdout=output, stderr=progress).returncode
        except OSError as error:
            progress.write(os.fsencode(f'{executable}: {error.strerror}\n'))
            status = 1
        progress.seek(0)
        for line in progress:
            log_message(log, line)
    if status:
        raise AlignmentError(f'Error in {executable}!')


def align(log, options, input_name, output_name, mode):
    translated = aligned_aa = None
    mafft_input, mafft_output = input_name, output_name
    if mode in ('translate', 'codon'):
        input_name, output_name = helper_path(input_name), helper_path(output_name)
        protected_paths = [input_name, output_name]
        if options['l'] != '-':
            protected_paths.append(options['l'])
        translated = reserve_intermediate(input_name, '.trans.fas', protected_paths)
        run_helper(log, 'transseq.py', (
            ('-i', input_name), ('-o', translated), ('-g', options['g']),
            ('-t', options['t']), ('-c', options.get('c')), ('-n', options['n']),
            ('-l', options['l']),
        ))
        mafft_input, mafft_output = translated, output_name
    if mode == 'codon':
        aligned_aa = reserve_intermediate(output_name, '.aa.fas', [*protected_paths, translated])
        mafft_output = aligned_aa

    tool, extra_args = MODES[mode]
    threads = options['n']
    if mode in ('translate', 'codon'):
        count = int(threads or '1')
        if count == -1 or count > 1:
            # MAFFT's multithreaded iterative refinement can vary across runs.
            extra_args += ('--threadit', '0')
    folder_prefix = options.get('f') or ''
    if perl_true(folder_prefix):
        folder_prefix += '/'
    executable = folder_prefix + tool
    run_mafft(log, executable, extra_args, threads, mafft_input, mafft_output)

    if mode == 'codon':
        run_helper(log, 'revertransseq.py', (
            ('-i', input_name), ('-b', aligned_aa), ('-o', output_name),
            ('-g', options['g']), ('-t', options['t']), ('-n', options['n']),
            ('-l', options['l']),
        ))
    if perl_true(options.get('m')):
        for path in (translated, aligned_aa):
            if path is not None:
                try:
                    os.unlink(path)
                except OSError as error:
                    raise AlignmentError(f'Error: {path} fail to delete!') from error


def main(args):
    options = parse_options(args)
    if options.get('h'):
        sys.stdout.write(HELP.format(program=sys.argv[0]))
        return 0

    input_name, output_name = options.get('i'), options.get('o')
    mode = options['a']
    log_name = options['l'] or ''
    try:
        validate_paths(input_name, output_name, log_name)
    except (AlignmentError, OSError) as error:
        sys.stderr.buffer.write(os.fsencode(f'\n{error}\n') + HELP_HINT)
        return 1
    try:
        log_context = nullcontext(sys.stdout.buffer) if log_name == '-' else open(log_name, 'ab')
    except OSError:
        sys.stderr.buffer.write(os.fsencode(f"\nError: {log_name} can't open!\n"))
        return 1

    with log_context as log:
        try:
            if not (perl_true(input_name) and perl_true(output_name)):
                raise AlignmentError('Error: no input file or output file was set!')
            if mode not in MODES:
                raise AlignmentError('Error: invalid alignment type was set!')
            log_message(log, b'\n##### Alignment begins #####\n')
            align(log, options, input_name, output_name, mode)
            log_message(log, b'##### Alignment complished #####\n\n')
        except (AlignmentError, OSError) as error:
            message = os.fsencode(f'\n{error}\n')
            log.write(message)
            sys.stderr.buffer.write(message + HELP_HINT)
            return 1
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
