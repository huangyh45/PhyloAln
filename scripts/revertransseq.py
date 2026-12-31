#!/usr/bin/env python3

import os
import re
import stat
import sys
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing, nullcontext
from dataclasses import dataclass
from functools import lru_cache
from glob import glob
from itertools import chain
from multiprocessing import get_context

# Running this CLI should not require writing alongside the installed scripts.
_previous_bytecode_setting = sys.dont_write_bytecode
try:
    sys.dont_write_bytecode = True
    from transseq import (FASTA_ERROR, HELP_HINT, INVALID_SEQUENCE, VALID_SEQUENCE,
                          SequenceError, completed_records, diagnostic, guess_alphabet,
                          log_message, perl_true, read_fasta, select_code, translate_codon,
                          write_fasta)
finally:
    sys.dont_write_bytecode = _previous_bytecode_setting


HELP = """Reverse-translate an aligned amino acid FASTA to aligned nucleotide sequences.

Usage: {program} -i nt.fa -b aligned-aa.fa -o aligned-nt.fa [options]
-i   nucleotide FASTA files or directories, separated by commas
-b   aligned amino acid FASTA to use as the blueprint
-o   output aligned nucleotide FASTA file
-g   genetic code (default: 1, invertebrate mitochondrion: 5)
-t   symbol of termination in the blueprint (default: '*')
-n   number of workers (default: 1)
--ordered   write records in blueprint order with multiple workers
-l   append to this log file (default: revertransseq.log, use '-' for stdout)
-h, --help   show this help message and exit

Example:
{program} -i nt1.fa,nt2.fa -b aligned-aa.fa -o aligned-nt.fa -g 5 -t X -n 2 -l revertransseq.log

Written by Yu-Hao Huang (2017-2024) huangyh45@giz.gd.cn
"""

BEGIN = b'\n##### Sequences reverse-translation begins #####\n'
END = b'##### Sequences reverse-translation complished #####\n\n'
INDEXED_HEADER = re.compile(rb'^>(\S+)')
FASTA_EXTENSIONS = b'fa FA fasta FASTA fast FAST dna DNA fna FNA faa FAA fsa FSA'.split()


def parse_options(args):
    options = {'g': '1', 't': '*', 'n': '1', 'l': 'revertransseq.log'}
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
        if arg.startswith('--'):
            sys.exit(f'Unknown option: {arg}')
        for index, flag in enumerate(arg[1:], start=1):
            if flag in 'ibogtnl':
                options[flag] = arg[index + 1:] or next(args, None)
                break
            if flag == 'h':
                options['h'] = True
            else:
                sys.stderr.write(f'Unknown option: {flag}\n')
    return options


@dataclass(frozen=True)
class IndexedSequence:
    path: bytes
    offset: int
    size: int
    line_width: int
    newline_width: int

    @property
    def length(self):
        # Bio::PrimarySeq::Fasta computes abs(stop - start) + 1, even for zero bases.
        return self.size or 1

    def subseq(self, handle, start, stop):
        # Calculate offsets from the first line, as Bio::DB::Fasta does.
        bases_per_line = self.line_width - self.newline_width
        if bases_per_line == 0:
            raise SequenceError(b'Illegal division by zero')

        def byte_offset(position):
            position = min(max(position, 0), self.size - 1)
            line = position // bases_per_line
            return self.offset + line * self.line_width + position % bases_per_line

        first = byte_offset(start)
        last = byte_offset(stop)
        handle.seek(first)
        return handle.read(last - first + 1).translate(None, b'\n\r')


def index_fasta(path, handle, newline_width, index):
    seqid = None
    offset = position = line_width = sequence_lines = 0
    previous_width = previous_previous_width = 0
    blank_line = False
    last_line = b''

    for line_number, line in enumerate(handle, start=1):
        if line.startswith(b'>'):
            match = INDEXED_HEADER.match(line)
            if match is None:
                raise SequenceError(b"FASTA header doesn't match '>(\\S+)': " + line)
            if seqid is not None:
                size = position - offset - newline_width * sequence_lines
                index[seqid] = IndexedSequence(path, offset, size, line_width, newline_width)
            seqid = match[1]
            offset = position + len(line)
            line_width = sequence_lines = previous_width = previous_previous_width = 0
            blank_line = False
        elif not line.strip():
            blank_line = True
            position += len(line)
            continue
        else:
            if previous_previous_width and previous_width != previous_previous_width:
                raise SequenceError(b'Each line of the fasta entry must be the same length except the last. '
                                    b"Line above #%d '%s..' is %d != %d chars."
                                    % (line_number, line[:20], previous_width, previous_previous_width))
            if blank_line:
                raise SequenceError(b'Blank lines can only precede header lines, found preceding line #%d'
                                    % line_number)
            previous_previous_width, previous_width = previous_width, len(line)
            line_width = line_width or len(line)
            sequence_lines += 1
        position += len(line)
        last_line = line

    if line_width > 65535:
        raise SequenceError(b'Each line of the file must be less than 65,536 characters. Line %d is %d chars.'
                            % (line_number, line_width))
    if seqid is not None:
        # The last indexed record accounts for a missing final newline.
        if line_width:
            sequence_lines -= not last_line[-1:].isspace()
            size = position - offset - newline_width * sequence_lines
        else:
            size = 0
        index[seqid] = IndexedSequence(path, offset, size, line_width, newline_width)


@lru_cache(maxsize=None)
def nucleotide_index(source):
    try:
        mode = os.stat(source).st_mode
    except OSError:
        raise SequenceError(b"No file or directory called '%s'" % source)
    if stat.S_ISDIR(mode):
        # Perl's directory glob splits unquoted whitespace and sorts each
        # extension group case-insensitively, with a bytewise tie-break.
        *paths, pattern = os.path.join(source, b'*.').split()
        for extension in FASTA_EXTENSIONS:
            paths.extend(sorted(glob(pattern + extension), key=lambda path: (path.lower(), path)))
    elif stat.S_ISREG(mode):
        paths = [source]
    else:
        raise SequenceError(b"No file or directory called '%s'" % source)

    index = {}
    newline_width = 1
    for number, path in enumerate(paths):
        try:
            with open(path, 'rb') as handle:
                if number == 0 and handle.readline().endswith(b'\r\n'):
                    newline_width = 2
                handle.seek(0)
                index_fasta(path, handle, newline_width, index)
        except OSError as error:
            raise SequenceError(b'Could not open %s: %s' % (path, os.fsencode(error.strerror))) from error
    return index


def find_nucleotide(seqid, sources):
    for source in sources:
        index = nucleotide_index(source)
        if seqid is None:
            raise SequenceError(b'Need to provide a sequence ID')
        if perl_true(seqid) and seqid in index:
            return index[seqid]
    return None


def codon_translation(codon, table_id):
    # Bare CodonTable::translate leaves a partial codon untranslated.
    normalized = codon.upper().replace(b'U', b'T')
    return b''.join(translate_codon(table_id, normalized[i:i + 3])
                    for i in range(0, len(normalized) - 2, 3))


class ReverseTranslationError(Exception):
    pass


def reverse_translate(seqid, amino_acids, nucleotide, handle, code, terminator, messages):
    output = bytearray()
    i = j = 0
    nt_length = nucleotide.length
    while i < len(amino_acids):
        base = amino_acids[i:i + 1]
        if base == b'-':
            output.extend(b'---')
            i += 1
            continue
        if j >= nt_length:
            raise ReverseTranslationError(b'\nError: no codon can be extracted in %s: %d-%s!'
                                          % (seqid, i + 1, base))

        end = min(j + 3, nt_length)
        codon = nucleotide.subseq(handle, j, end - 1)
        translated = codon_translation(codon, select_code(code))
        j = end
        if len(codon) < 3 and base == b'X':
            output.extend(codon.ljust(3, b'-'))
            messages.append(b'\nWarning: there is an incomplete codon in %s: %d-%s-%s(%s)\n'
                            % (seqid, i + 1, base, translated, codon))
        elif base == translated:
            output.extend(codon)
        elif translated == b'*':
            if base != terminator:
                if j < nt_length:
                    messages.append(b'\nWarning: unexpected internal stop codon %s in %s at protein alignment '
                                    b'column %d (expected %s) was skipped. Retrying the same column.\n'
                                    % (codon, seqid, i + 1, base))
                else:
                    messages.append(b'\nWarning: there is an unexpected termination codon in %s: %d-%s-%s(%s)\n'
                                    % (seqid, i + 1, base, translated, codon))
                continue
            output.extend(codon)
            if j < nt_length:
                messages.append(b'\nWarning: there is a middle termination codon in %s: %d-%s-%s(%s)\n'
                                % (seqid, i + 1, base, translated, codon))
        else:
            raise ReverseTranslationError(b'\nError: the codon does not match the amino acid in %s: %d-%s-%s(%s)\n'
                                          % (seqid, i + 1, base, translated, codon))
        i += 1

    remaining = nt_length - j
    if remaining == 3:
        codon = nucleotide.subseq(handle, j, j + 2)
        # BioPerl recognizes a stop only when every expansion translates as '*'.
        if len(codon) == 3 and codon_translation(codon, select_code(code)) == b'*':
            messages.append(b'\nWarning: there is an unexpected termination codon in %s: %d-end-*(%s)\n'
                            % (seqid, i + 1, codon))
            remaining = 0
    if remaining in (1, 2):
        codon = nucleotide.subseq(handle, j, nt_length - 1)
        messages.append(b'\nWarning: there is an incomplete codon in %s: %d-end-(%s)\n'
                        % (seqid, i + 1, codon))
    elif remaining:
        raise ReverseTranslationError(b'\nError: nt length does not match the aa length in %s!' % seqid)
    return bytes(output)


def reverse_record(record, sources, source_names, code, terminator):
    seqid, _, amino_acids = record
    nucleotide = find_nucleotide(seqid, sources)
    if nucleotide is None:
        return b'', b"\nError: blueprint ID '%s' was not found in nucleotide sources: %s\n" % (seqid, source_names), None
    messages = []
    try:
        with open(nucleotide.path, 'rb') as handle:
            sequence = reverse_translate(seqid, amino_acids, nucleotide, handle, code, terminator, messages)
    except ReverseTranslationError as error:
        return b''.join(messages), error.args[0], None
    except OSError as error:
        raise SequenceError(b"Can't open file %s" % os.path.basename(nucleotide.path)) from error

    if sequence:
        if not VALID_SEQUENCE.match(sequence):
            raise SequenceError(b"Failed validation of sequence '1'. Invalid characters were: %s"
                                % b''.join(INVALID_SEQUENCE.findall(sequence)))
        guess_alphabet(sequence)
    messages.append(b'Reverse-translation of %s finished.\n' % seqid)
    return b''.join(messages), b'', (seqid, b'', sequence)


def read_blueprint(handle):
    lines = iter(handle)
    first = next(lines, b'')
    if first and not first.startswith(b'>'):
        # Bio::SeqIO rejects a non-FASTA prelude before the first header.
        if first.strip() or any(line.strip() for line in lines):
            raise SequenceError(FASTA_ERROR)
        return
    for record in read_fasta(chain((first,), lines)):
        if perl_true(record[2]):
            guess_alphabet(record[2])
        yield record


class WorkerSequenceError(SequenceError):
    pass


def completed_reverse_records(pending, ordered=False):
    try:
        yield from completed_records(pending, ordered)
    except SequenceError as error:
        raise WorkerSequenceError(*error.args) from error


def reverse_records(records, settings, workers, ordered=False):
    if workers == 0:
        for record in records:
            yield reverse_record(record, *settings)
        return
    pending = {}
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('spawn')) as pool:
        for record in records:
            if len(pending) == workers:
                yield from completed_reverse_records(pending, ordered)
            pending[pool.submit(reverse_record, record, *settings)] = record[0]
        while pending:
            yield from completed_reverse_records(pending, ordered)


def command_error(log, message):
    log.write(message)
    sys.stderr.buffer.write(message + HELP_HINT)
    return 255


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

    source_names = os.fsencode(options.get('i') or '')
    sources = source_names.rstrip(b',').split(b',') if source_names.rstrip(b',') else []
    blueprint_name = options.get('b')
    output_name = options.get('o')
    with log as handle:
        if not sources or not perl_true(blueprint_name) or not perl_true(output_name):
            return command_error(handle, b'\nError: no input file, blueprint file or output file was set!\n')
        log_message(handle, BEGIN)
        blueprint_name = blueprint_name.lstrip()
        try:
            blueprint = open(blueprint_name, 'rb')
        except IsADirectoryError:
            blueprint = nullcontext(())
        except OSError as error:
            diagnostic(os.fsencode(f"Could not read file '{blueprint_name}': {error.strerror}"))
            return error.errno or 1

        results = []
        with blueprint as fasta:
            count = options.get('n') or ''
            if not re.fullmatch(r'[0-9]+\n?', count):
                sys.stderr.write("Missing required arguments: max_proc\n")
                return 255
            workers = int(count)
            ordered = options.get('ordered', False)
            if workers == 0 and count != '0':
                sys.stderr.write('Invalid number of workers: write zero as -n 0.\n')
                return 255
            code = os.fsencode(options['g']) if options['g'] is not None else b'1'
            settings = (sources, source_names, code, os.fsencode(options['t'] or ''))
            try:
                records = read_blueprint(fasta)
                with closing(reverse_records(records, settings, workers, ordered)) as reversed_records:
                    for messages, error, record in reversed_records:
                        log_message(handle, messages)
                        if record is None:
                            return command_error(handle, error)
                        results.append(record)
            except (SequenceError, OSError, RuntimeError, ValueError) as error:
                message = error.args[0] if isinstance(error, SequenceError) else os.fsencode(str(error))
                diagnostic(message)
                if isinstance(error, WorkerSequenceError):
                    sys.stderr.write("Can't use an undefined value as an ARRAY reference\n")
                return 255

        output_name = output_name.lstrip()
        try:
            with open(output_name, 'wb') as output:
                write_fasta(output, results)
        except OSError as error:
            diagnostic(os.fsencode(f"Could not write file '{output_name}': {error.strerror}"))
            return error.errno or 1

        log_message(handle, END)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
