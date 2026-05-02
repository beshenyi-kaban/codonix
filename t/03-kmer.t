use v6.d;
use lib 'lib';
use Test;
use Codonix::Kmer;

is encode-kmer('A'), 0, 'A=0';
is encode-kmer('T'), 3, 'T=3';
is decode-kmer(encode-kmer('ACGT'), 4), 'ACGT', 'encode/decode roundtrip';

my %k = count-kmers('ACGTACGT', 3);
ok %k.elems > 0, 'k-mers counted';

my %a = count-kmers('ACGTACGT', 4);
my %b = count-kmers('ACGTACGT', 4);
is jaccard(%a, %b), 1, 'jaccard with self is 1';

done-testing;
