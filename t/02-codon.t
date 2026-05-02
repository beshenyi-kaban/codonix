use v6.d;
use lib 'lib';
use Test;
use Codonix::Codon;

is translate('ATGGCCAAATAA'), 'MAK*', 'standard translation, TAA stop';
is translate('ATGGCCAAATAG'), 'MAK*', 'TAG stop';
is translate('AUGGCC'),       'MA',   'U converted to T';
is translate('ATGNNNGCC'),    'MXA',  'ambiguity to X';

# Reading frames.
is translate('AATGGCC', :frame(1)), 'MA', 'frame +2';

done-testing;
