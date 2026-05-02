use v6.d;
use lib 'lib';
use Codonix;
use Codonix::FASTA;
use Codonix::Kmer;
use Codonix::Codon;
use Codonix::Align;

# Parse a small in-memory FASTA, print stats for each record, then run
# a Smith-Waterman alignment between the first two sequences.
my $fa = q:to/END/;
>seq1 chromosome 1, fragment
ACGTACGTACGTACGTNNNACGT
ACGTACGTACGT
>seq2 chromosome 1, fragment with SNP
ACGTACGTACGGACGTACGTACGT
END

my @recs = parse-fasta-str($fa).list;
for @recs -> $r {
    say "{$r.id}\tlen={$r.length}";
}

if @recs >= 2 {
    my $r = smith-waterman(@recs[0].seq, @recs[1].seq);
    say "score: ", $r.score;
    say $r.alignment;
}

# Top 5 most common 5-mers in seq1.
my %k = count-kmers(@recs[0].seq, 5);
for %k.sort(*.value).reverse.head(5) -> $p {
    say decode-kmer($p.key, 5), "\t", $p.value;
}

say translate('ATGGCCAAATGA');   # expected: MAK*
