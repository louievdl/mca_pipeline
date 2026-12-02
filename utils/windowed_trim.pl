#!/usr/bin/env perl

use strict;
use warnings;
use autodie;
use IO::Uncompress::Gunzip qw($GunzipError);

# Experimental paired-end window-quality trimmer.
# Retain each read to the base immediately before the first full sliding window
# whose mean Phred score falls below the configured threshold. Apply optional
# maximum lengths, report per-read diagnostics, and write only pairs satisfying
# the average-quality and minimum-combined-length criteria.

sub usage {
    my ($status) = @_;
    my $stream = $status == 0 ? *STDOUT : *STDERR;
    print {$stream} <<'USAGE';
Usage:
  windowed_trim.pl MIN_MEAN_QUALITY WINDOW_SIZE WINDOW_MEAN_QUALITY \
    MIN_COMBINED_LENGTH READ1.fastq.gz READ2.fastq.gz \
    READ1_MAX_LENGTH READ2_MAX_LENGTH READ1_OUTPUT READ2_OUTPUT NUM_LINES

Diagnostics are written as tab-separated text to standard output. NUM_LINES is
retained for compatibility and must be a non-negative multiple of four; the
script also validates the actual FASTQ streams.
USAGE
    exit $status;
}

@ARGV == 11 or usage(64);
my (
    $minimum_mean_quality,
    $window_size,
    $minimum_window_quality,
    $minimum_combined_length,
    $read1_path,
    $read2_path,
    $read1_max_length,
    $read2_max_length,
    $read1_output,
    $read2_output,
    $declared_line_count,
) = @ARGV;

sub require_nonnegative_number {
    my ($value, $name) = @_;
    $value =~ /\A(?:\d+(?:\.\d*)?|\.\d+)\z/
        or die "$name must be a non-negative number.\n";
    return $value + 0;
}

sub require_nonnegative_integer {
    my ($value, $name) = @_;
    $value =~ /\A\d+\z/
        or die "$name must be a non-negative integer.\n";
    return int($value);
}

$minimum_mean_quality = require_nonnegative_number($minimum_mean_quality, 'MIN_MEAN_QUALITY');
$window_size = require_nonnegative_integer($window_size, 'WINDOW_SIZE');
$window_size > 0 or die "WINDOW_SIZE must be greater than zero.\n";
$minimum_window_quality = require_nonnegative_number($minimum_window_quality, 'WINDOW_MEAN_QUALITY');
$minimum_combined_length = require_nonnegative_integer($minimum_combined_length, 'MIN_COMBINED_LENGTH');
$read1_max_length = require_nonnegative_integer($read1_max_length, 'READ1_MAX_LENGTH');
$read2_max_length = require_nonnegative_integer($read2_max_length, 'READ2_MAX_LENGTH');
$declared_line_count = require_nonnegative_integer($declared_line_count, 'NUM_LINES');
$declared_line_count % 4 == 0 or die "NUM_LINES must be a multiple of four.\n";
-f $read1_path or die "Read-1 FASTQ does not exist: $read1_path\n";
-f $read2_path or die "Read-2 FASTQ does not exist: $read2_path\n";

my $read1_partial = "$read1_output.partial.$$";
my $read2_partial = "$read2_output.partial.$$";
my $installed = 0;
END {
    return if $installed;
    unlink $read1_partial if defined $read1_partial && -e $read1_partial;
    unlink $read2_partial if defined $read2_partial && -e $read2_partial;
}

my $read1_handle = IO::Uncompress::Gunzip->new($read1_path)
    or die "Cannot open $read1_path: $GunzipError\n";
my $read2_handle = IO::Uncompress::Gunzip->new($read2_path)
    or die "Cannot open $read2_path: $GunzipError\n";
open my $read1_out, '>', $read1_partial;
open my $read2_out, '>', $read2_partial;

sub read_record {
    my ($handle, $source, $record_number) = @_;
    my @record;
    for (1 .. 4) {
        my $line = <$handle>;
        if (!defined $line) {
            return undef if $_ == 1;
            die "Truncated FASTQ record $record_number in $source.\n";
        }
        push @record, $line;
    }
    chomp $record[1];
    chomp $record[3];
    $record[1] =~ s/\r\z//;
    $record[3] =~ s/\r\z//;
    $record[0] =~ /^\@/ or die "Invalid FASTQ header in record $record_number of $source.\n";
    $record[2] =~ /^\+/ or die "Invalid FASTQ separator in record $record_number of $source.\n";
    length($record[1]) == length($record[3])
        or die "Sequence and quality lengths differ in record $record_number of $source.\n";
    return \@record;
}

sub pair_identifier {
    my ($header) = @_;
    my ($id) = split /\s+/, $header;
    $id =~ s/^\@//;
    $id =~ s{/(?:1|2)\z}{};
    return $id;
}

sub analyse_quality {
    my ($quality_text, $maximum_length, $window, $window_threshold, $record_number, $source) = @_;
    my @quality = map {
        my $q = ord($_) - 33;
        $q >= 0 or die "Invalid Phred+33 quality character in record $record_number of $source.\n";
        $q;
    } split //, $quality_text;

    my $limit = @quality;
    $limit = $maximum_length if $maximum_length < $limit;
    return {
        mean => 0, retained_length => 0, error_sum => 0,
        maximum_error => 0, maximum_error_position => -1,
    } if $limit == 0;

    my $quality_sum = 0;
    my $error_sum = 0;
    my $maximum_error = -1;
    my $maximum_error_position = -1;
    my $retained_length = $limit;
    my $window_sum = 0;

    for my $index (0 .. $limit - 1) {
        my $q = $quality[$index];
        $quality_sum += $q;
        my $error_probability = 10 ** (-$q / 10);
        $error_sum += $error_probability;
        if ($error_probability > $maximum_error) {
            $maximum_error = $error_probability;
            $maximum_error_position = $index;
        }

        $window_sum += $q;
        if ($index >= $window) {
            $window_sum -= $quality[$index - $window];
        }
        if ($index + 1 >= $window) {
            my $window_mean = $window_sum / $window;
            if ($window_mean < $window_threshold) {
                # Preserve the source convention: the reported length is the
                # current zero-based position, i.e. bases before the failing end.
                $retained_length = $index;
                last;
            }
        }
    }

    my $evaluated_length = $retained_length < $limit ? $retained_length + 1 : $limit;
    my $mean_quality = $evaluated_length ? $quality_sum / $evaluated_length : 0;
    return {
        mean => $mean_quality,
        retained_length => $retained_length,
        error_sum => $error_sum,
        maximum_error => $maximum_error < 0 ? 0 : $maximum_error,
        maximum_error_position => $maximum_error_position,
    };
}

sub write_record {
    my ($handle, $record, $length) = @_;
    print {$handle} $record->[0];
    print {$handle} substr($record->[1], 0, $length), "\n";
    print {$handle} $record->[2];
    print {$handle} substr($record->[3], 0, $length), "\n";
}

print join("\t", qw(
    read1_mean_quality read1_retained_length read1_expected_errors
    read1_max_error read1_max_error_position read2_mean_quality
    read2_retained_length read2_expected_errors read2_max_error
    read2_max_error_position read_id retained
)), "\n";

my $records_read = 0;
my $records_retained = 0;
while (1) {
    my $record_number = $records_read + 1;
    my $read1_record = read_record($read1_handle, $read1_path, $record_number);
    my $read2_record = read_record($read2_handle, $read2_path, $record_number);
    last if !defined($read1_record) && !defined($read2_record);
    defined($read1_record) && defined($read2_record)
        or die "Read files contain different numbers of FASTQ records.\n";

    my $read_id_1 = pair_identifier($read1_record->[0]);
    my $read_id_2 = pair_identifier($read2_record->[0]);
    $read_id_1 eq $read_id_2
        or die "Paired identifiers differ in record $record_number: $read_id_1 versus $read_id_2.\n";

    my $read1_metrics = analyse_quality(
        $read1_record->[3], $read1_max_length, $window_size,
        $minimum_window_quality, $record_number, $read1_path
    );
    my $read2_metrics = analyse_quality(
        $read2_record->[3], $read2_max_length, $window_size,
        $minimum_window_quality, $record_number, $read2_path
    );

    my $retain =
        $read1_metrics->{mean} > $minimum_mean_quality &&
        $read2_metrics->{mean} > $minimum_mean_quality &&
        $read1_metrics->{retained_length} + $read2_metrics->{retained_length}
            > $minimum_combined_length;

    print join("\t",
        sprintf('%.2f', $read1_metrics->{mean}),
        $read1_metrics->{retained_length},
        sprintf('%.4f', $read1_metrics->{error_sum}),
        sprintf('%.4f', $read1_metrics->{maximum_error}),
        $read1_metrics->{maximum_error_position},
        sprintf('%.2f', $read2_metrics->{mean}),
        $read2_metrics->{retained_length},
        sprintf('%.4f', $read2_metrics->{error_sum}),
        sprintf('%.4f', $read2_metrics->{maximum_error}),
        $read2_metrics->{maximum_error_position},
        $read_id_1,
        $retain ? 1 : 0,
    ), "\n";

    if ($retain) {
        write_record($read1_out, $read1_record, $read1_metrics->{retained_length});
        write_record($read2_out, $read2_record, $read2_metrics->{retained_length});
        ++$records_retained;
    }
    ++$records_read;

    if ($declared_line_count && $records_read * 4 > $declared_line_count) {
        die "Input contains more records than NUM_LINES declared.\n";
    }
}

if ($declared_line_count && $records_read * 4 != $declared_line_count) {
    die "Actual FASTQ line count does not equal NUM_LINES: actual ",
        $records_read * 4, ", declared $declared_line_count.\n";
}

close $read1_handle;
close $read2_handle;
close $read1_out;
close $read2_out;
rename $read1_partial, $read1_output;
rename $read2_partial, $read2_output;
$installed = 1;

printf STDERR "Processed %d pairs; retained %d (%.2f%%).\n",
    $records_read,
    $records_retained,
    $records_read ? 100 * $records_retained / $records_read : 0;
