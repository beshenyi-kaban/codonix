use v6.d;

unit module Codonix::Sequence;

# A nucleotide sequence record. `id` is the FASTA header up to the
# first whitespace; `desc` is whatever follows. `seq` is stored
# uppercase with all whitespace removed.
class Record is export {
    has Str $.id   is rw = '';
    has Str $.desc is rw = '';
    has Str $.seq  is rw = '';

    method length(--> Int) { $!seq.chars }

    method Str { ">$!id $!desc\n$!seq" }
}

# Complement table covering the full IUPAC ambiguity alphabet.
# Pairs follow the standard Watson-Crick mapping plus the symmetric
# rules for two- and three-base codes (see NC-IUB 1985).
my %COMPLEMENT =
    A => 'T', T => 'A', C => 'G', G => 'C', U => 'A', N => 'N',
    R => 'Y', Y => 'R',          # A/G  <-> C/T
    S => 'S', W => 'S',          # G/C  <-> A/T
    K => 'M', M => 'K',          # G/T  <-> A/C
    B => 'V', V => 'B',          # not-A <-> not-T
    D => 'H', H => 'D',          # not-C <-> not-G
    a => 't', t => 'a', c => 'g', g => 'c', u => 'a', n => 'n',
    r => 'y', y => 'r',
    s => 's', w => 's',
    k => 'm', m => 'k',
    b => 'v', v => 'b',
    d => 'h', h => 'd';

#| Return the reverse complement of a nucleotide string.
#| Preserves case. Unknown characters are passed through unchanged
#| so that gap characters in alignments survive a round trip.
sub revcomp(Str:D $s --> Str) is export {
    my $out = '';
    for $s.comb -> $c {
        $out ~= %COMPLEMENT{$c} // $c;
    }
    $out.flip;
}

#| In-place style helper: reverse complement a Record's seq.
sub revcomp-record(Record:D $r --> Record) is export {
    $r.seq = revcomp($r.seq);
    $r;
}

#| Strip whitespace and uppercase. Used by parsers before storing seq.
sub canonicalise(Str:D $s --> Str) is export {
    $s.subst(/\s+/, '', :g).uc;
}

#| GC fraction over A/C/G/T only; ambiguity codes are excluded from
#| both numerator and denominator so the result is always in [0,1].
sub gc-fraction(Str:D $s --> Rat) is export {
    my $g = 0; my $c = 0; my $a = 0; my $t = 0;
    for $s.uc.comb -> $ch {
        given $ch {
            when 'G' { $g++ }
            when 'C' { $c++ }
            when 'A' { $a++ }
            when 'T' { $t++ }
        }
    }
    my $denom = $a + $c + $g + $t;
    return 0.0 if $denom == 0;
    ($g + $c) / $denom;
}
