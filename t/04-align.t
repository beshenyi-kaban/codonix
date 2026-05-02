use v6.d;
use lib 'lib';
use Test;
use Codonix::Align;

my $r = needleman-wunsch('GATTACA', 'GCATGCU');
ok $r.score.defined, 'NW returns a score';
is $r.aln-a.chars, $r.aln-b.chars, 'NW aligned strings have equal length';

my $s = smith-waterman('ACGTACGT', 'TTACGTAC',
                       :match(2), :mismatch(-1), :gap(-2));
ok $s.score >= 0, 'SW score non-negative';

is hamming('ACGT', 'ACCT'), 1, 'hamming of one diff';
dies-ok { hamming('A', 'AC') }, 'hamming dies on length mismatch';

done-testing;
