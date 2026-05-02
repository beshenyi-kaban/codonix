use v6.d;
use lib 'lib';
use Test;
use Codonix::FASTA;

my $txt = q:to/END/;
>r1 first
ACGT
ACGT
>r2 second sequence
TTTT
END

my @recs = parse-fasta-str($txt).list;
is @recs.elems, 2, 'two records';
is @recs[0].id, 'r1';
is @recs[0].seq, 'ACGTACGT';
is @recs[1].seq, 'TTTT';

done-testing;
