use v6.d;

use Codonix::Sequence;

unit module Codonix::Kmer;

# 2-bit encoding for A/C/G/T. Anything else (N, ambiguity codes) breaks
# a k-mer; we skip windows containing such characters.
my %BASE2 = A => 0, C => 1, G => 2, T => 3;

#| Encode a k-mer string to a 64-bit unsigned integer.
#| k must be in [1, 31]; k=32 would overflow the sign bit on systems
#| where Raku's Int is unboxed to 64-bit.
sub encode-kmer(Str:D $kmer --> Int) is export {
    my $h = 0;
    for $kmer.uc.comb -> $c {
        my $b = %BASE2{$c};
        die "non-ACGT base in k-mer: $c" without $b;
        $h = ($h +< 2) +| $b;
    }
    $h;
}

sub decode-kmer(Int:D $code, Int:D $k --> Str) is export {
    my @rev = <A C G T>;
    my $out = '';
    my $h = $code;
    for ^$k {
        $out = @rev[$h +& 3] ~ $out;
        $h = $h +> 2;
    }
    $out;
}

#| Reverse complement on the encoded form, in O(k).
#| Used to canonicalise k-mers (smaller of fwd / revcomp).
sub revcomp-code(Int:D $code, Int:D $k --> Int) is export {
    my $h = $code;
    my $r = 0;
    for ^$k {
        # Complement is bitwise NOT of the 2-bit base, masked.
        $r = ($r +< 2) +| ((($h +& 3) +^ 3));
        $h = $h +> 2;
    }
    $r;
}

#| Count canonical k-mers across a sequence.
#| Returns a Hash mapping the canonical encoded k-mer to its count.
sub count-kmers(Str:D $seq, Int:D $k --> Hash) is export {
    die "k out of range" unless 1 <= $k <= 31;
    my %h;
    my $s = $seq.uc;
    my $n = $s.chars;
    return %h if $n < $k;

    my $bad = -1;       # position of last invalid base seen
    my $code = 0;
    my $mask = (1 +< (2 * $k)) - 1;

    for ^$n -> $i {
        my $c = $s.substr($i, 1);
        my $b = %BASE2{$c};
        if $b.defined {
            $code = (($code +< 2) +| $b) +& $mask;
        }
        else {
            $bad = $i;
            $code = 0;
        }
        if $i - $bad >= $k {
            my $rc  = revcomp-code($code, $k);
            my $can = $code min $rc;
            %h{$can}++;
        }
    }
    %h;
}

#| Jaccard similarity between two k-mer count hashes.
#| Defined as |A ∩ B| / |A ∪ B| over distinct canonical k-mers.
sub jaccard(%a, %b --> Numeric) is export {
    my $inter = 0;
    my $union = %a.elems + %b.elems;
    for %a.keys -> $k {
        if %b{$k}:exists {
            $inter++;
            $union--;
        }
    }
    return 0 if $union == 0;
    $inter / $union;
}
