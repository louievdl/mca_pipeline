#!/usr/bin/env perl

use strict;
use warnings;
use autodie;
use File::Basename qw(basename);
use File::Path qw(make_path);
use File::Spec;
use IO::Uncompress::Gunzip qw(gunzip $GunzipError);

# Experimental paired-end FASTQ trimmer.
#
# For each read, retain the longest prefix whose cumulative expected error does
# not exceed BAD_BP_THRESHOLD. Keep the pair only when the two retained prefix
# lengths sum to more than MIN_COMBINED_LENGTH. Output remains uncompressed to
# preserve the interface of the original utility.

sub usage {
    my ($status) = @_;
    my $stream = $status == 0 ? *STDOUT : *STDERR;
    print {$stream} <<'USAGE';
Usage:
  qual_trim_n_bad.pl READ1.fastq.gz READ2.fastq.gz BAD_BP_THRESHOLD \
    MIN_COMBINED_LENGTH OUTPUT_DIRECTORY

BAD_BP_THRESHOLD is a non-negative expected-error total applied separately to
read 1 and read 2. Output files use the input basenames with a terminal .gz
suffix removed.
USAGE
    exit $status;
}

@ARGV == 5 or usage(64);
my ($read1_path, $read2_path, $bad_bp_threshold, $minimum_combined_length, $output_dir) = @ARGV;

-f $read1_path or die "Read-1 FASTQ does not exist: $read1_path\n";
-f $read2_path or die "Read-2 FASTQ does not exist: $read2_path\n";
$bad_bp_threshold =~ /\A(?:\d+(?:\.\d*)?|\.\d+)\z/
    or die "BAD_BP_THRESHOLD must be a non-negative number.\n";
$minimum_combined_length =~ /\A\d+\z/
    or die "MIN_COMBINED_LENGTH must be a non-negative integer.\n";
$bad_bp_threshold += 0;
$minimum_combined_length += 0;

make_path($output_dir) unless -d $output_dir;

sub output_name {
    my ($input_path, $directory) = @_;
    my $name = basename($input_path);
    $name =~ s/\.gz\z//i;
    return File::Spec->catfile($directory, $name);
}

my $read1_output = output_name($read1_path, $output_dir);
my $read2_output = output_name($read2_path, $output_dir);
my $read1_partial = "$read1_output.partial.$$";
my $read2_partial = "$read2_output.partial.$$";

my $read1_handle = IO::Uncompress::Gunzip->new($read1_path)
    or die "Cannot open $read1_path: $GunzipError\n";
my $read2_handle = IO::Uncompress::Gunzip->new($read2_path)
    or die "Cannot open $read2_path: $GunzipError\n";
open my $read1_out, '>', $read1_partial;
open my $read2_out, '>', $read2_partial;

my $installed = 0;
END {
    return if $installed;
    unlink $read1_partial if defined $read1_partial && -e $read1_partial;
    unlink $read2_partial if defined $read2_partial && -e $read2_partial;
}

sub read_fastq_record {
    my ($handle, $source, $record_number) = @_;
    my @lines;
    for (1 .. 4) {
        my $line = <$handle>;
        if (!defined $line) {
            return undef if $_ == 1;
            die "Truncated FASTQ record $record_number in $source.\n";
        }
        push @lines, $line;
    }
    chomp $lines[1];
    chomp $lines[3];
    $lines[1] =~ s/\r\z//;
    $lines[3] =~ s/\r\z//;
    $lines[0] =~ /^\@/ or die "Invalid FASTQ header in record $record_number of $source.\n";
    $lines[2] =~ /^\+/ or die "Invalid FASTQ separator in record $record_number of $source.\n";
    length($lines[1]) == length($lines[3])
        or die "Sequence and quality lengths differ in record $record_number of $source.\n";
    return \@lines;
}

sub read_identifier {
    my ($header) = @_;
    my ($identifier) = split /\s+/, $header;
    $identifier =~ s/^\@//;
    $identifier =~ s{/(?:1|2)\z}{};
    return $identifier;
}

sub retained_prefix_length {
    my ($quality, $threshold, $record_number, $source) = @_;
    my $expected_error = 0;
    my $retained_length = 0;

    for my $character (split //, $quality) {
        my $phred = ord($character) - 33;
        $phred >= 0
            or die "Invalid Phred+33 quality character in record $record_number of $source.\n";
        my $error_probability = 10 ** (-$phred / 10);
        last if $expected_error + $error_probability > $threshold;
        $expected_error += $error_probability;
        ++$retained_length;
    }
    return $retained_length;
}

sub write_trimmed_record {
    my ($handle, $record, $length) = @_;
    print {$handle} $record->[0];
    print {$handle} substr($record->[1], 0, $length), "\n";
    print {$handle} $record->[2];
    print {$handle} substr($record->[3], 0, $length), "\n";
}

my $records_read = 0;
my $pairs_retained = 0;
my $read1_bases_retained = 0;
my $read2_bases_retained = 0;

while (1) {
    my $record_number = $records_read + 1;
    my $read1_record = read_fastq_record($read1_handle, $read1_path, $record_number);
    my $read2_record = read_fastq_record($read2_handle, $read2_path, $record_number);

    last if !defined($read1_record) && !defined($read2_record);
    defined($read1_record) && defined($read2_record)
        or die "Read files contain different numbers of FASTQ records.\n";

    my $id1 = read_identifier($read1_record->[0]);
    my $id2 = read_identifier($read2_record->[0]);
    $id1 eq $id2
        or die "Paired-read identifiers differ in record $record_number: $id1 versus $id2.\n";

    ++$records_read;
    my $length1 = retained_prefix_length(
        $read1_record->[3], $bad_bp_threshold, $record_number, $read1_path
    );
    my $length2 = retained_prefix_length(
        $read2_record->[3], $bad_bp_threshold, $record_number, $read2_path
    );

    # Preserve the original strict comparison: equality is not sufficient.
    if ($length1 + $length2 > $minimum_combined_length) {
        write_trimmed_record($read1_out, $read1_record, $length1);
        write_trimmed_record($read2_out, $read2_record, $length2);
        ++$pairs_retained;
        $read1_bases_retained += $length1;
        $read2_bases_retained += $length2;
    }
}

close $read1_handle;
close $read2_handle;
close $read1_out;
close $read2_out;

rename $read1_partial, $read1_output;
rename $read2_partial, $read2_output;
$installed = 1;

my $fraction = $records_read ? $pairs_retained / $records_read : 0;
print "Processed paired records: $records_read\n";
print "Retained paired records: $pairs_retained\n";
printf "Pair retention: %.2f%%\n", 100 * $fraction;
print "Read-1 output: $read1_output\n";
print "Read-2 output: $read2_output\n";
if ($pairs_retained) {
    printf "Mean retained read-1 length: %.1f\n", $read1_bases_retained / $pairs_retained;
    printf "Mean retained read-2 length: %.1f\n", $read2_bases_retained / $pairs_retained;
}
