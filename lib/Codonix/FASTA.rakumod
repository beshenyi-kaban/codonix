use v6.d;

use Codonix::Sequence;

unit module Codonix::FASTA;

#| Parse a FASTA file lazily. Yields Codonix::Sequence::Record objects.
#| The file handle is opened with the default UTF-8 encoding and is
#| closed automatically when the iterator is exhausted.
sub parse-fasta(Str:D $path --> Seq) is export {
    my $fh = open $path, :r;
    gather {
        my $cur = Codonix::Sequence::Record.new;
        my $in-record = False;
        for $fh.lines -> $line {
            next if $line ~~ /^ \s* $/;
            next if $line.starts-with(';');     # FASTA comment lines
            if $line.starts-with('>') {
                take $cur if $in-record;
                my $header = $line.substr(1);
                my @parts = $header.split(/\s+/, 2);
                $cur = Codonix::Sequence::Record.new(
                    id   => @parts[0] // '',
                    desc => @parts[1] // '',
                    seq  => '',
                );
                $in-record = True;
            }
            else {
                # Append the (whitespace-stripped, uppercased) line.
                $cur.seq ~= Codonix::Sequence::canonicalise($line);
            }
        }
        take $cur if $in-record;
    }
}

#| Parse a FASTA string (in-memory). Convenience wrapper used in tests.
sub parse-fasta-str(Str:D $text --> Seq) is export {
    gather {
        my $cur = Codonix::Sequence::Record.new;
        my $in-record = False;
        for $text.lines -> $line {
            next if $line ~~ /^ \s* $/;
            next if $line.starts-with(';');
            if $line.starts-with('>') {
                take $cur if $in-record;
                my $header = $line.substr(1);
                my @parts = $header.split(/\s+/, 2);
                $cur = Codonix::Sequence::Record.new(
                    id   => @parts[0] // '',
                    desc => @parts[1] // '',
                    seq  => '',
                );
                $in-record = True;
            }
            else {
                $cur.seq ~= Codonix::Sequence::canonicalise($line);
            }
        }
        take $cur if $in-record;
    }
}

#| Write records out, wrapping sequence lines at the given width.
#| A width of 0 disables wrapping (single-line sequences).
sub write-fasta(IO::Handle:D $fh, @records, Int :$width = 80 --> Nil) is export {
    for @records -> $r {
        $fh.put: ">{$r.id} {$r.desc}";
        if $width <= 0 {
            $fh.put: $r.seq;
        }
        else {
            my $s = $r.seq;
            my $i = 0;
            while $i < $s.chars {
                $fh.put: $s.substr($i, $width);
                $i += $width;
            }
        }
    }
}
