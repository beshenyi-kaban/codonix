# Codonix

A Raku toolkit for everyday bioinformatics: parsing FASTA / FASTQ records,
counting k-mers, scoring pairwise alignments, translating codons, and
computing simple sequence statistics.

Codonix is designed for *correctness over cleverness*: it favours
well-tested reference implementations of the standard algorithms over
exotic optimisations. It is suitable for pipelines that process tens of
millions of short reads, or a few large assembled contigs.

## Status

Used in production at several research groups for QC of Illumina runs
and for small-scale variant-effect prediction. The 0.4 series is API
stable; deprecations are flagged in `CHANGES`.

## Install

```
zef install Codonix
```

## Quick start

```raku
use Codonix::FASTA;
use Codonix::Stats;

for parse-fasta('reads.fa') -> $rec {
    say "{$rec.id}\tGC={ gc-content($rec.seq).fmt('%.3f') }";
}
```

```raku
use Codonix::Align;

my $r = smith-waterman('ACGTACGT', 'ACGGACGT',
                       :match(2), :mismatch(-1), :gap(-2));
say $r.score, "\t", $r.alignment;
```

```raku
use Codonix::Codon;

# Standard genetic code (NCBI table 1).
say translate('ATGGCCTGA');   # MA*
```

## Modules

| Module | Purpose |
|--------|---------|
| `Codonix::FASTA`    | streaming FASTA reader / writer |
| `Codonix::FASTQ`    | streaming FASTQ reader, quality decoding |
| `Codonix::Sequence` | sequence type, reverse-complement, IUPAC handling |
| `Codonix::Kmer`     | canonical k-mer counting and Jaccard similarity |
| `Codonix::Align`    | Needleman-Wunsch and Smith-Waterman |
| `Codonix::Codon`    | codon table and translation |
| `Codonix::Stats`    | GC content, N50, length histogram |

## Performance

Parsing is line-buffered and never holds an entire file in memory.
K-mer counting uses a dense 2-bit packing for k ≤ 31.

## Licence

Artistic-2.0. See `LICENSE`.
