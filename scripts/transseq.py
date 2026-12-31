#!/usr/bin/env python3

import os
import re
import sys
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from concurrent.futures.process import BrokenProcessPool
from contextlib import closing, nullcontext
from functools import lru_cache
from itertools import chain, product
from multiprocessing import get_context

from Bio.Data import CodonTable, IUPACData


HELP = """Translate nucleotide sequences in a file to amino acid sequences.

Usage: {program} -i nt.fa -o aa.fa [options]
-i   input nucleotide FASTA file
-o   output amino acid FASTA file
-g   genetic code (default: 1, invertebrate mitochondrion: 5)
-t   symbol of termination (default: '*')
-c 0|1   translate an incomplete final codon into 'X' (default: 0)
-a 0|1   write six frames in order 0, 1, 2, -1, -2, -3 (default: 0, frame 0 only)
-n   number of workers (default: 1)
--ordered   write records in input order with multiple workers
-l   append to this log file (default: transseq.log, use '-' for stdout)
-h, --help   show this help message and exit

Example:
{program} -i nt.fa -o aa.fa -g 5 -t X -c 1 -a 1 -n 2 -l transseq.log

Written by Yu-Hao Huang (2017-2024) huangyh45@giz.gd.cn
"""

BEGIN = b'\n##### Sequences translation begins #####\n'
END = b'#####i Sequences translation complished #####\n\n'
HELP_HINT = b"\nYou can use '-h' to watch detailed help.\n"
HEADER = re.compile(rb'\s*(\S+)\s*(.*)')
VALID_SEQUENCE = re.compile(rb'^[A-Za-z.\-*?=~]*$')
INVALID_SEQUENCE = re.compile(rb'[^A-Za-z.\-*?=~]')
FASTA_ERROR = b"The sequence does not appear to be FASTA format (lacks a descriptor line '>')"
NO_ALPHABET = b'Got a sequence without letters. Could not guess alphabet'
DNA_COMPLEMENT = bytes.maketrans(b'ACGTRYMKSWHBVDNX', b'TGCAYRKMSWDVBHNX')
AMBIGUOUS_BASES = {ord(base): choices.encode('ascii')
                   for base, choices in IUPACData.ambiguous_dna_values.items()}
CODONS = tuple(bytes(codon) for codon in product(b'TCAG', repeat=3))
EMPTY_TABLE_IDS = {7, 8, 15, 17, 18, 19, 20}
NUMBER_PREFIX = re.compile(rb'\s*([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)')
# The original progress printf supplies no arguments. Match directives without
# interpreting any FASTA ID as a Python or C format string.
PROGRESS_DIRECTIVE = re.compile(
    rb'%(?:[1-9][0-9]*\$)?(?P<flags>[ 0#+-]*)(?P<vector>(?:\*(?:[1-9][0-9]*\$)?)?v)?'
    rb'(?P<width>[0-9]+|\*(?:[1-9][0-9]*\$)?)?'
    rb'(?:\.(?P<precision>[0-9]*|\*(?:[1-9][0-9]*\$)?))?'
    rb'(?:hh|ll|[hlLqjtz])?(?P<kind>(?(vector)[bBdiDoOuUxX]|[%aAbBcdiDeEfFgGnoOsuUxX]))'
)


class SequenceError(Exception):
    pass


class LengthMismatch(Exception):
    pass


def perl_true(value):
    return value not in (None, '', '0', b'', b'0')


def diagnostic(message, warning=False):
    if warning:
        heading = b'--------------------- WARNING ---------------------'
    else:
        heading = b'------------- EXCEPTION -------------'
    sys.stderr.buffer.write(b'\n%s\nMSG: %s\n%s\n' % (heading, message, b'-' * len(heading)))
    sys.stderr.buffer.flush()


def parse_options(args):
    options = {'g': '1', 't': '*', 'n': '1', 'l': 'transseq.log'}
    args = iter(args)
    for arg in args:
        if not arg.startswith('-') or arg in ('-', '--'):
            break
        if arg == '--help':
            options['h'] = True
            continue
        if arg in ('--ordered', '--literal-log'):
            options[arg[2:]] = True
            continue
        for index, flag in enumerate(arg[1:], start=1):
            if flag in 'iogtcanl':
                options[flag] = arg[index + 1:] or next(args, None)
                break
            if flag == 'h':
                options['h'] = True
            else:
                sys.stderr.write(f'Unknown option: {flag}\n')
    return options


def read_fasta(handle):
    lines = iter(handle)
    first = next(lines, b'')
    if not first.startswith(b'>'):
        if any(line.strip() for line in chain((first,), lines)):
            raise SequenceError(FASTA_ERROR)
        return

    parts = None
    for line in chain((first,), lines):
        if line.startswith(b'>'):
            if parts is not None:
                yield seqid, description, b''.join(parts)
            top, _, sequence = line[1:].replace(b'\r\n', b'\n').replace(b'\r', b'\n').partition(b'\n')
            match = HEADER.match(top)
            seqid, description = match.groups() if match else (None, b'')
            parts = [sequence.translate(None, b' \t\n\r>')] if sequence else []
        else:
            parts.append(line.translate(None, b' \t\n\r>'))
    yield seqid, description, b''.join(parts)


def guess_alphabet(sequence):
    letters = sequence.upper().translate(None, b'-.?')
    if not letters:
        diagnostic(NO_ALPHABET, warning=True)
        return None
    nucleotide_count = len(letters) - len(letters.translate(None, b'ATUGCNWSKM'))
    if re.search(rb'[EFIJLOPQXZ]', letters) or nucleotide_count / len(letters) <= 0.7:
        return 'protein'
    return 'rna' if b'U' in letters else 'dna'


def validate_sequence(sequence):
    # BioPerl's end anchor allows a final newline.
    if not VALID_SEQUENCE.match(sequence):
        raise SequenceError(b'Invalid sequence characters: %s' % b''.join(INVALID_SEQUENCE.findall(sequence)))


@lru_cache(maxsize=32)
def codon_table(table_id):
    if table_id in EMPTY_TABLE_IDS:
        # BioPerl stores two literal apostrophes at each of these array indices.
        return dict(zip(CODONS, [b"'", b"'"] + [b''] * 62))
    table = CodonTable.unambiguous_dna_by_id[table_id or 1]
    # For dual-coding stops, BioPerl uses the amino acid assignment.
    codons = {codon: table.forward_table.get(codon.decode('ascii'), '*').encode('ascii') for codon in CODONS}
    if table_id in (27, 28, 29, 30):
        codons[b'CTG'] = b'A'
    return codons


def select_code(value):
    match = NUMBER_PREFIX.match(value)
    try:
        table_id = int(float(match[1])) if match else 0
    except (ValueError, OverflowError):
        table_id = 32
    if -32 <= table_id < 0:
        table_id += 32
    if 0 <= table_id <= 31:
        return table_id
    diagnostic(b'Not a valid codon table ID [%s], using [1] instead ' % value, warning=True)
    return 1


@lru_cache(maxsize=16384)
def translate_codon(table_id, codon):
    table = codon_table(table_id)
    if codon in table:
        return table[codon]
    if codon == b'---':
        return b'-'
    choices = [AMBIGUOUS_BASES.get(base, b'') for base in codon]
    amino_acids = {table[bytes(bases)] for bases in product(*choices)}
    if len(amino_acids) == 1:
        return amino_acids.pop()
    if amino_acids == {b'D', b'N'}:
        return b'B'
    if amino_acids == {b'E', b'Q'}:
        return b'Z'
    return b'X'


def reverse_complement(sequence, alphabet):
    if alphabet is None:
        diagnostic(b'Sequence is not dna or rna, but []. Attempting to revcom, but unsure if this is right.',
                   warning=True)
    reverse = sequence.upper()
    if alphabet == 'rna':
        reverse = reverse.replace(b'U', b'T')
    reverse = reverse.translate(DNA_COMPLEMENT)[::-1]
    if alphabet == 'rna':
        reverse = reverse.replace(b'T', b'U')
    validate_sequence(reverse)
    return reverse, guess_alphabet(reverse) if reverse or alphabet is None else alphabet


def translate_frame(record, code, terminator, pad, all_frames, frame):
    seqid, description, sequence, alphabet = record
    length = len(sequence)
    name = seqid or b''
    offset = frame
    if frame < 0:
        sequence, alphabet = reverse_complement(sequence, alphabet)
        offset = -frame - 1

    table_id = select_code(code)
    if alphabet == 'protein':
        raise SequenceError(b"Can't translate an amino acid sequence.")
    trimmed = sequence[offset:]
    seq = trimmed.upper().replace(b'U', b'T')
    amino_acids = b''.join(translate_codon(table_id, seq[i:i + 3]) for i in range(0, len(seq) - 2, 3))
    amino_acids = amino_acids.replace(b'*', terminator)
    validate_sequence(amino_acids)
    if amino_acids or alphabet is None:
        guess_alphabet(amino_acids)

    if not length:
        raise SequenceError(b'trunc start,end -- there was no end for %d' % (offset + 1))
    validate_sequence(trimmed)
    if trimmed:
        guess_alphabet(trimmed)

    difference = len(trimmed) - 3 * len(amino_acids)
    output_id, output_description = name, description
    if pad and difference:
        if difference not in (1, 2):
            raise LengthMismatch(b'\nError: nt length does not match the aa length in %s!\n' % name)
        amino_acids += b'X'
        output_description = b''
    if all_frames:
        span_length = len(trimmed) if pad else len(trimmed) - len(trimmed) % 3
        if span_length == 0:
            start, end = 0, 0
        elif frame < 0:
            start = length - offset
            end = start - span_length + 1
        else:
            start = offset + 1
            end = start + span_length - 1
        output_id = b'%s|%d-%d|%d' % (name, start, end, frame)
        output_description = b''
        # The Perl path constructs a new sequence and guesses its alphabet again.
        if trimmed:
            guess_alphabet(amino_acids)
    return output_id, output_description, amino_acids


def translate_record(record, code, terminator, pad, all_frames):
    name = record[0] or b''
    frames = (0, 1, 2, -1, -2, -3) if all_frames else (0,)
    try:
        translated = [translate_frame(record, code, terminator, pad, all_frames, frame) for frame in frames]
    except LengthMismatch:
        raise
    except Exception as error:
        label = name or b'[unidentified sequence]'
        message = error.args[0] if isinstance(error, SequenceError) else os.fsencode(str(error))
        raise SequenceError(b"Sequence '%s': %s" % (label, message)) from error
    return name, translated


def translate_records(records, settings, workers, ordered=False):
    if workers < 2:
        for record in records:
            yield translate_record(record, *settings)
        return

    # Keep at most one outstanding record per worker, including completed results.
    pending = {}
    try:
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('spawn')) as pool:
            for record in records:
                if len(pending) == workers:
                    yield from completed_records(pending, ordered)
                pending[pool.submit(translate_record, record, *settings)] = record[0]
            while pending:
                yield from completed_records(pending, ordered)
    except BrokenProcessPool as error:
        # Shutdown has settled the futures, including any which completed before the break.
        affected = [seqid or b'[unidentified sequence]' for future, seqid in pending.items()
                    if future.done() and not future.cancelled()
                    and isinstance(future.exception(), BrokenProcessPool)]
        message = b'Translation worker pool failed: %s' % os.fsencode(str(error))
        if affected:
            message += b'\nAffected input records: ' + b', '.join(affected)
        raise SequenceError(message) from error


def completed_records(pending, ordered=False):
    if ordered:
        # Pending futures were inserted in submission order, even for duplicate IDs.
        finished = (next(iter(pending)),)
    else:
        finished, _ = wait(pending, return_when=FIRST_COMPLETED)
    for future in finished:
        result = future.result()
        del pending[future]
        yield result


def format_progress_directive(match):
    if match['vector']:
        return b''
    width = match['width'] or b''
    precision = match['precision']
    # Leave enormous fields literal to avoid allocating output out of scale with a progress line.
    if len(width) > 6 or (precision is not None and len(precision) > 6):
        return match[0]
    width = int(width) if width.isdigit() else 0
    if precision is not None:
        precision = int(precision) if precision.isdigit() else 0
    flags = match['flags']
    kind = match['kind']
    if kind == b'n':
        sys.stderr.write('Missing argument for %n in printf\n')
        raise SystemExit(255)
    if kind in b'eEfFgG':
        field = b'%' + flags + str(width).encode('ascii')
        if precision is not None:
            field += b'.' + str(precision).encode('ascii')
        return (field + kind) % 0.0

    prefix = b''
    zero_pad = b'0' in flags
    if kind in b'%cs':
        value = {b'%': b'%', b'c': b'\0', b's': b''}[kind][:precision]
    else:
        if kind in b'aAdiD':
            prefix = b'+' if b'+' in flags else b' ' if b' ' in flags else b''
        if kind in b'aA':
            prefix += b'0x' if kind == b'a' else b'0X'
            fraction = b'.' + b'0' * (precision or 0) if precision or b'#' in flags else b''
            value = b'0' + fraction + (b'p+0' if kind == b'a' else b'P+0')
        else:
            value = b'0' * (precision if precision is not None else 1)
            if kind in b'oO' and b'#' in flags:
                value = value or b'0'
            zero_pad = zero_pad and precision is None
    padding = max(0, width - len(prefix) - len(value))
    if b'-' in flags:
        return prefix + value + b' ' * padding
    if zero_pad:
        return prefix + b'0' * padding + value
    return b' ' * padding + prefix + value


def log_message(log, message):
    log.write(message)
    log.flush()
    stdout_message = PROGRESS_DIRECTIVE.sub(format_progress_directive, message)
    sys.stdout.buffer.write(stdout_message)
    sys.stdout.buffer.flush()


def write_fasta(output, records):
    for seqid, description, sequence in records:
        output.write(b'>%s%s\n' % (seqid, b' ' + description if perl_true(description) else b''))
        if not sequence:
            output.write(b'\n')
        for index in range(0, len(sequence), 60):
            output.write(sequence[index:index + 60].rstrip(b' \t\r\n\f\v\0') + b'\n')


def main(args):
    options = parse_options(args)
    if options.get('h'):
        sys.stdout.write(HELP.format(program=sys.argv[0]))
        return 0
    log_name = options.get('l') or ''
    log_path = log_name if options.get('literal-log') else log_name.strip()
    try:
        log = open(log_path, 'ab') if log_path != '-' else nullcontext(sys.stdout.buffer)
    except OSError as error:
        sys.stderr.buffer.write(b"\nError: %s can't open!\n" % os.fsencode(log_name))
        return error.errno or 1

    input_name, output_name = options.get('i'), options.get('o')
    with log as handle:
        if not perl_true(input_name) or not perl_true(output_name):
            message = b'\nError: no input file or output file was set!\n'
            handle.write(message)
            sys.stderr.buffer.write(message + HELP_HINT)
            return 255
        log_message(handle, BEGIN)
        input_name = input_name.lstrip()
        try:
            source = open(input_name, 'rb')
        except IsADirectoryError:
            source = nullcontext(())
        except OSError as error:
            diagnostic(os.fsencode(f"Could not read file '{input_name}': {error.strerror}"))
            return error.errno or 1

        with source as fasta:
            count = options.get('n') or ''
            if not re.fullmatch(r'[0-9]+', count):
                sys.stderr.write('Invalid number of workers: -n requires a nonnegative integer.\n')
                return 255
            workers = int(count)
            ordered = options.get('ordered', False)
            settings = (os.fsencode(options.get('g') or '1'), os.fsencode(options.get('t') or '*'),
                        perl_true(options.get('c')), perl_true(options.get('a')))
            records = ((seqid, desc, seq, guess_alphabet(seq) if perl_true(seq) else None)
                       for seqid, desc, seq in read_fasta(fasta))
            results = []
            try:
                with closing(translate_records(records, settings, workers, ordered)) as translations:
                    for name, translated in translations:
                        results.extend(translated)
                        log_message(handle, b'Translation of %s finished.\n' % name)
            except LengthMismatch as error:
                handle.write(error.args[0])
                sys.stderr.buffer.write(error.args[0] + HELP_HINT)
                return 255
            except SequenceError as error:
                diagnostic(error.args[0])
                return 255
        log_message(handle, END)

    output_name = output_name.lstrip()
    try:
        with open(output_name, 'wb') as output:
            write_fasta(output, results)
    except OSError as error:
        diagnostic(os.fsencode(f"Could not write file '{output_name}': {error.strerror}"))
        return error.errno or 1
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
