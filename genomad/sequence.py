import gzip
import textwrap
from pathlib import Path

import numpy as np

from genomad import utils


class Sequence:
    def __init__(self, header: str, seq: str, compress: bool = False) -> None:
        self._compress = compress
        self._header = header
        if self._compress:
            self._seq = gzip.compress(seq.encode("ascii"), 1)
        else:
            self._seq = seq.encode("ascii")

    @property
    def header(self) -> str:
        return self._header

    @property
    def accession(self) -> str:
        return self._header.split()[0]

    @property
    def seq(self) -> str:
        return self._raw.decode()

    @property
    def _raw(self) -> bytes:
        return gzip.decompress(self._seq) if self._compress else self._seq

    @property
    def seq_ascii(self) -> bytes:
        return self._raw.upper()

    def count(self, substring: str) -> int:
        return self.seq.count(substring)

    def rc(self):
        tab = self.seq.maketrans("ACTGNactgn", "TGACNtgacn")
        return Sequence(self.header, self.seq.translate(tab)[::-1], self._compress)

    def has_dtr(self, min_length: int = 21) -> bool:
        substring = self.seq.casefold()[:min_length]
        pos = self.seq.casefold().rfind(substring)
        if pos < len(self) / 2:
            return False
        substring = self.seq.casefold()[pos:]
        return self.seq.casefold()[: len(substring)] == substring

    def has_itr(self, min_len: int = 21) -> bool:
        rev = self.rc().seq
        return self.seq.casefold()[:min_len] == rev.casefold()[:min_len]

    def __str__(self) -> str:
        return (
            f">{self.header}\n{textwrap.fill(self.seq, 60, break_on_hyphens=False)}\n"
        )

    def __repr__(self) -> str:
        if len(self) > 40:
            start = self.seq[:34]
            end = self.seq[-3:]
            seq = f"{start}...{end}"
        else:
            seq = self.seq
        return f"Sequence({self.accession}, {seq})"

    def __len__(self) -> int:
        return len(self._raw)

    def __getitem__(self, k: int | slice):
        # Slice raw bytes to avoid decoding the whole sequence
        seq = self._raw[k].decode() if isinstance(k, slice) else self.seq[k]
        return Sequence(self.header, seq, self._compress)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, self.__class__):
            return self.seq.casefold() == other.seq.casefold()
        if isinstance(other, str):
            return self.seq.casefold() == other.casefold()
        return NotImplemented

    def __hash__(self) -> int:
        return hash(self.seq.casefold())

    def __add__(self, other: object):
        if not isinstance(other, self.__class__):
            return NotImplemented
        compress = other._compress or self._compress
        return Sequence(
            f"{self.accession}+{other.accession}", f"{self.seq}{other.seq}", compress
        )


def read_fasta(filepath, uppercase=False, strip_n=False, compress=False):
    with utils.open_file(filepath) as fin:
        last = None
        while True:
            if not last:
                for line in fin:
                    if line[0] == ">":
                        last = line.removesuffix("\n")
                        break
            if not last:
                break
            name, seqs, last = last[1:], [], None
            for line in fin:
                if line[0] == ">":
                    last = line.removesuffix("\n")
                    break
                seqs.append(line.removesuffix("\n"))
            seqs = "".join(seqs)
            if uppercase:
                seqs = seqs.upper()
            if strip_n:
                seqs = seqs.strip("nN")
            if len(seqs):
                yield Sequence(name, seqs, compress)
            if not last:
                break


def check_fasta(filepath, count_sequences: bool = False) -> tuple[bool, int | None]:
    accessions = set()
    n_sequences = 0
    for seq in read_fasta(filepath):
        accessions.add(seq.accession)
        n_sequences += 1
    # Keep reading after duplicates so later parsing errors aren't hidden.
    valid = n_sequences > 0 and len(accessions) == n_sequences
    return valid, (n_sequences if count_sequences else None)


def count_seqs(filepath: Path) -> int:
    return sum(line.startswith(">") for line in utils.read_file(filepath))


def filter_fasta(
    input_filepath, output_filepath, selected_seqs, ignore_gene_suffix=False
):
    with open(output_filepath, "w") as fout:
        for seq in read_fasta(input_filepath):
            seq_name = (
                seq.accession.rsplit("_", 1)[0] if ignore_gene_suffix else seq.accession
            )
            if seq_name in selected_seqs:
                fout.write(f"{seq}\n")


def seq_windows(
    seq: Sequence,
    length: int,
    min_length: int = 0,
    force_first_window: bool = True,
    max_windows: int = None,
) -> Sequence:
    win = 0
    while win * length < len(seq):
        seq_window = seq[win * length : (win + 1) * length]
        if len(seq_window) < min_length:
            if win == 0 and force_first_window:
                yield seq_window
            break
        yield seq_window
        win += 1
        if max_windows and win == max_windows:
            break


# Ambiguous bases are 0xFF, which is -1 as int8
_BASE_CODES = {ord(base): code for code, base in enumerate("ACGT")}
_DNA_TRANSLATION_TABLE = bytes(_BASE_CODES.get(i, 0xFF) for i in range(256))


def tokenize_dna(seq: bytes, word_size: int) -> np.ndarray:
    if not 1 <= word_size <= 15:
        raise ValueError("word_size must be between 1 and 15")
    n = len(seq) - word_size + 1
    if n <= 0:
        return np.empty(0, dtype=np.int32)
    codes = seq.translate(_DNA_TRANSLATION_TABLE)
    bases = np.frombuffer(codes, dtype=np.int8).astype(np.int32)
    kmers = bases[:n].copy()
    for i in range(1, word_size):
        kmers <<= 2
        kmers |= bases[i : i + n]
    # Words with ambiguous bases are negative and map to token 0
    kmers += 1
    return np.maximum(kmers, 0, out=kmers)
