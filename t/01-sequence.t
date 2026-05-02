use v6.d;
use lib 'lib';
use Test;
use Codonix::Sequence;

is canonicalise("acg t\n acg"), 'ACGTACG', 'canonicalise strips ws and uppercases';

is revcomp('ACGT'),   'ACGT', 'revcomp ACGT is palindrome';
is revcomp('AAAA'),   'TTTT', 'revcomp AAAA';
is revcomp('GATTACA'),'TGTAATC','revcomp GATTACA';
is revcomp('acgt'),   'acgt', 'revcomp preserves case';

# IUPAC ambiguity round-trip.
is revcomp(revcomp('RYSWKMBDHVN')), 'RYSWKMBDHVN',
   'IUPAC double revcomp is identity';

# GC fraction.
is-approx gc-fraction('GCGC'),   1.0,  'all GC';
is-approx gc-fraction('ATAT'),   0.0,  'no GC';
is-approx gc-fraction('GCAT'),   0.5,  'half GC';
is-approx gc-fraction('GCATNN'), 0.5,  'N excluded from denom';

done-testing;
