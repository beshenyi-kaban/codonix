use v6.d;

unit module Codonix::FASTQ;

class Read is export {
    has Str   $.id   is rw = '';
    has Str   $.seq  is rw = '';
    has Str   $.qual is rw = '';
    has Int   @.phred;        # decoded Phred scores, populated lazily.

    method length(--> Int) { $!seq.chars }
}

#| Decode a Sanger / Illumina-1.8+ quality string (Phred+33) into integer
#| scores. For legacy Illumina 1.3/1.5 data, use :offset(64).
sub decode-quality(Str:D $q, Int :$offset = 33 --> Array[Int]) is export {
    my Int @scores;
    for $q.comb -> $c {
        @scores.push: $c.ord - $offset;
    }
    @scores;
}

#| Mean Phred score across a quality string.
sub mean-quality(Str:D $q, Int :$offset = 33 --> Numeric) is export {
    return 0 if $q.chars == 0;
    my $sum = 0;
    for $q.comb -> $c { $sum += $c.ord - $offset }
    $sum / $q.chars;
}

#| Convert a Phred score to its base-call error probability:
#|   P = 10 ** (-Q / 10)
sub phred-to-prob(Int:D $q --> Numeric) is export {
    10 ** (-$q / 10);
}

#| Streaming FASTQ parser. Yields Read objects.
#| Lines must come in groups of four: @id, seq, +sep, qual.
sub parse-fastq(Str:D $path --> Seq) is export {
    my $fh = open $path, :r;
    gather {
        loop {
            my $h = $fh.get; last without $h;
            my $s = $fh.get;
            my $p = $fh.get;
            my $q = $fh.get;

            # Strip leading '@' from header. Keep description after first
            # whitespace, since downstream tools sometimes encode UMI here.
            my $id = $h.substr(1);
            my $r = Read.new(id => $id, seq => $s, qual => $q);
            take $r;
        }
        $fh.close;
    }
}

#| Trim 3' end where rolling-mean quality drops below `:min-q`.
#| Returns a new Read with seq and qual truncated; phred not recomputed.
sub trim-3prime(Read:D $r, Int :$window = 4, Int :$min-q = 20,
                Int :$offset = 33 --> Read) is export {
    my @q = decode-quality($r.qual, :$offset);
    my $cut = $r.seq.chars;
    # Walk from the 3' end backwards looking for the first window
    # whose mean quality meets the threshold.
    loop (my $i = @q.elems - $window; $i >= 0; $i--) {
        my $sum = 0;
        $sum += @q[$i + $_] for ^$window;
        my $mean = $sum / $window;
        if $mean >= $min-q {
            $cut = $i + $window;
            last;
        }
    }
    Read.new(
        id   => $r.id,
        seq  => $r.seq.substr(0, $cut),
        qual => $r.qual.substr(0, $cut),
    );
}
