use v6.d;

unit module Codonix;

# Umbrella module. Re-exports the most commonly used symbols so that
# casual users can `use Codonix;` and get going.

use Codonix::FASTA;
use Codonix::FASTQ;
use Codonix::Sequence;
use Codonix::Kmer;
use Codonix::Align;
use Codonix::Codon;
use Codonix::Stats;

our constant VERSION = '0.4.2';

# IUPAC ambiguity alphabet, used by validators across the library.
our constant IUPAC = set <A C G T U R Y S W K M B D H V N>;

sub is-nucleotide(Str:D $s --> Bool) is export {
    # Empty strings are not valid sequences.
    return False if $s eq '';
    # Accept upper or lower case; convert once.
    my $u = $s.uc;
    for $u.comb -> $c {
        return False unless $c (elem) IUPAC;
    }
    True;
}
