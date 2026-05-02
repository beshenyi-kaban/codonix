use v6.d;

use Codonix::Sequence;

unit module Codonix::Stats;

#| GC content as a fraction in [0, 1]. Convenience wrapper.
sub gc-content(Str:D $s --> Numeric) is export {
    Codonix::Sequence::gc-fraction($s);
}

#| N50 of an iterable of sequence lengths.
#| Defined as the length L such that contigs of length >= L cover
#| at least half of the total assembly length.
sub n50(@lengths --> Int) is export {
    return 0 unless @lengths;
    my @sorted = @lengths.sort.reverse;     # descending
    my $total = [+] @sorted;
    my $half  = $total / 2;
    my $cum   = 0;
    for @sorted -> $L {
        $cum += $L;
        return $L if $cum >= $half;
    }
    @sorted[*-1];
}

#| Build a length histogram with the given bin width.
#| Returns a Hash mapping the lower bound of each bin to a count.
sub length-histogram(@lengths, Int :$bin = 100 --> Hash) is export {
    die "bin must be positive" unless $bin > 0;
    my %h;
    for @lengths -> $L {
        my $b = ($L div $bin) * $bin;
        %h{$b}++;
    }
    %h;
}

#| Mean and (sample) standard deviation of a numeric list.
#| Returns a 2-element list (mean, sd). For n < 2, sd is 0.
sub mean-sd(@xs --> List) is export {
    my $n = @xs.elems;
    return (0, 0) if $n == 0;
    my $mean = ([+] @xs) / $n;
    return ($mean, 0) if $n < 2;
    my $ss = [+] @xs.map: { ($_ - $mean) ** 2 };
    my $sd = sqrt($ss / $n);
    ($mean, $sd);
}
