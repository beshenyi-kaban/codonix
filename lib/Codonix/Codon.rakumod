use v6.d;

unit module Codonix::Codon;

# NCBI translation table 1 — the standard genetic code.
# Stop codons (TAA, TAG, TGA) are encoded as '*'.
our %CODON = (
    'TTT' => 'F', 'TTC' => 'F', 'TTA' => 'L', 'TTG' => 'L',
    'CTT' => 'L', 'CTC' => 'L', 'CTA' => 'L', 'CTG' => 'L',
    'ATT' => 'I', 'ATC' => 'I', 'ATA' => 'I', 'ATG' => 'M',
    'GTT' => 'V', 'GTC' => 'V', 'GTA' => 'V', 'GTG' => 'V',

    'TCT' => 'S', 'TCC' => 'S', 'TCA' => 'S', 'TCG' => 'S',
    'CCT' => 'P', 'CCC' => 'P', 'CCA' => 'P', 'CCG' => 'P',
    'ACT' => 'T', 'ACC' => 'T', 'ACA' => 'T', 'ACG' => 'T',
    'GCT' => 'A', 'GCC' => 'A', 'GCA' => 'A', 'GCG' => 'A',

    'TAT' => 'Y', 'TAC' => 'Y', 'TAA' => '*', 'TAG' => '*',
    'CAT' => 'H', 'CAC' => 'H', 'CAA' => 'Q', 'CAG' => 'Q',
    'AAT' => 'N', 'AAC' => 'N', 'AAA' => 'K', 'AAG' => 'K',
    'GAT' => 'D', 'GAC' => 'D', 'GAA' => 'E', 'GAG' => 'E',

    'TGT' => 'C', 'TGC' => 'C', 'TGA' => 'W', 'TGG' => 'W',
    'CGT' => 'R', 'CGC' => 'R', 'CGA' => 'R', 'CGG' => 'R',
    'AGT' => 'S', 'AGC' => 'S', 'AGA' => 'R', 'AGG' => 'R',
    'GGT' => 'G', 'GGC' => 'G', 'GGA' => 'G', 'GGG' => 'G',
);

#| Translate a nucleotide string in the +1 reading frame.
#| Trailing nucleotides that do not form a complete codon are ignored.
#| Codons containing ambiguity codes are translated to 'X'.
sub translate(Str:D $nt, Int :$frame = 0 --> Str) is export {
    die "frame must be in 0..2" unless 0 <= $frame <= 2;
    my $s = $nt.uc.subst('U', 'T', :g);
    my $out = '';
    my $i = $frame;
    while $i + 3 <= $s.chars {
        my $codon = $s.substr($i, 3);
        my $aa = %CODON{$codon} // 'X';
        $out ~= $aa;
        $i += 3;
    }
    $out;
}

#| Translate all six reading frames (3 forward, 3 reverse-complement).
#| Returns a list of 6 strings in the order +1, +2, +3, -1, -2, -3.
sub six-frames(Str:D $nt --> List) is export {
    use Codonix::Sequence;
    my $rc = Codonix::Sequence::revcomp($nt);
    (
        translate($nt, :frame(0)),
        translate($nt, :frame(1)),
        translate($nt, :frame(2)),
        translate($rc, :frame(0)),
        translate($rc, :frame(1)),
        translate($rc, :frame(2)),
    );
}
