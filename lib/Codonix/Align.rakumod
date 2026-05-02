use v6.d;

unit module Codonix::Align;

class Result is export {
    has Int $.score;
    has Str $.aln-a;
    has Str $.aln-b;
    method alignment(--> Str) { "$!aln-a\n$!aln-b" }
}

# Direction codes used in the traceback matrix.
my constant STOP = 0;
my constant DIAG = 1;
my constant UP   = 2;
my constant LEFT = 3;

#| Needleman-Wunsch global alignment with linear gap penalty.
#| `gap` should be a non-positive integer (e.g. -2 for an affine-free model).
sub needleman-wunsch(
    Str:D $a, Str:D $b,
    Int :$match    =  1,
    Int :$mismatch = -1,
    Int :$gap      = -2,
    --> Result
) is export {
    my $m = $a.chars;
    my $n = $b.chars;
    my @s = (^($m+1)).map: { [0 xx ($n+1)] };
    my @t = (^($m+1)).map: { [STOP xx ($n+1)] };

    # Initialise edges with cumulative gap penalties.
    for 1..$m -> $i { @s[$i][0] = $i * $gap; @t[$i][0] = UP }
    for 1..$n -> $j { @s[0][$j] = $j * $gap; @t[0][$j] = LEFT }

    my @ac = $a.comb;
    my @bc = $b.comb;

    for 1..$m -> $i {
        for 1..$n -> $j {
            my $w = @ac[$i-1] eq @bc[$j-1] ?? $match !! $mismatch;
            my $d = @s[$i-1][$j-1] + $w;
            my $u = @s[$i-1][$j]   + $gap;
            my $l = @s[$i][$j-1]   + $gap;
            my $best = $d;
            my $dir  = DIAG;
            if $u > $best { $best = $u; $dir = UP }
            if $l > $best { $best = $l; $dir = LEFT }
            @s[$i][$j] = $best;
            @t[$i][$j] = $dir;
        }
    }

    # Traceback from (m, n) to (0, 0).
    my $i = $m; my $j = $n;
    my $aa = ''; my $bb = '';
    while $i > 0 || $j > 0 {
        given @t[$i][$j] {
            when DIAG { $aa = @ac[$i-1] ~ $aa; $bb = @bc[$j-1] ~ $bb; $i--; $j-- }
            when UP   { $aa = @ac[$i-1] ~ $aa; $bb = '-'        ~ $bb; $i-- }
            when LEFT { $aa = '-'        ~ $aa; $bb = @bc[$j-1] ~ $bb; $j-- }
            default   { last }
        }
    }

    Result.new(score => @s[$m][$n], aln-a => $aa, aln-b => $bb);
}

#| Smith-Waterman local alignment. Returns the highest-scoring local
#| alignment; ties are broken by preferring the upper-left cell.
sub smith-waterman(
    Str:D $a, Str:D $b,
    Int :$match    =  2,
    Int :$mismatch = -1,
    Int :$gap      = -2,
    --> Result
) is export {
    my $m = $a.chars;
    my $n = $b.chars;
    my @s = (^($m+1)).map: { [0 xx ($n+1)] };
    my @t = (^($m+1)).map: { [STOP xx ($n+1)] };

    my @ac = $a.comb;
    my @bc = $b.comb;

    my $best = 0;
    my $bi   = 0;
    my $bj   = 0;

    for 1..$m -> $i {
        for 1..$n -> $j {
            my $w = @ac[$i-1] eq @bc[$j-1] ?? $match !! $mismatch;
            my $d = @s[$i-1][$j-1] + $w;
            my $u = @s[$i-1][$j]   + $gap;
            my $l = @s[$i][$j-1]   + $gap;
            my $cell = 0;
            my $dir  = STOP;
            if $d > $cell { $cell = $d; $dir = DIAG }
            if $u > $cell { $cell = $u; $dir = UP }
            if $l > $cell { $cell = $l; $dir = LEFT }
            @s[$i][$j] = $cell;
            @t[$i][$j] = $dir;
            if $cell > $best {
                $best = $cell;
                $bi = $i;
                $bj = $j;
            }
        }
    }

    my $i = $bi; my $j = $bj;
    my $aa = ''; my $bb = '';
    while @t[$i][$j] != STOP {
        given @t[$i][$j] {
            when DIAG { $aa = @ac[$i-1] ~ $aa; $bb = @bc[$j-1] ~ $bb; $i--; $j-- }
            when UP   { $aa = @ac[$i-1] ~ $aa; $bb = '-'        ~ $bb; $i-- }
            when LEFT { $aa = '-'        ~ $aa; $bb = @bc[$j-1] ~ $bb; $j-- }
        }
    }

    Result.new(score => $best, aln-a => $aa, aln-b => $bb);
}

#| Hamming distance for equal-length strings. Throws on length mismatch.
sub hamming(Str:D $a, Str:D $b --> Int) is export {
    die "hamming: length mismatch" unless $a.chars == $b.chars;
    my $d = 0;
    my @ac = $a.comb;
    my @bc = $b.comb;
    for ^$a.chars -> $i {
        $d++ if @ac[$i] ne @bc[$i];
    }
    $d;
}
