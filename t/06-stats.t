use v6.d;
use lib 'lib';
use Test;
use Codonix::Stats;

is n50([2, 2, 2, 2, 2]), 2, 'uniform N50';
is n50([8, 2, 2, 2, 1]), 8, 'big contig dominates';

my (\m, \sd) = mean-sd([2, 4, 4, 4, 5, 5, 7, 9]);
is m, 5, 'mean is 5';
is-approx sd, 2, 'sample sd is 2';

done-testing;
