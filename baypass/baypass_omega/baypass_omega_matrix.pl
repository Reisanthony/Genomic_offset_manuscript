#!/usr/bin/perl
use strict;
use warnings;
use Parallel::ForkManager;

# max number of parallel processes
my $max = 24;
my $pm = Parallel::ForkManager->new($max);

# common parameters
my $seed = 100;

# haploid size files
my $autosomes_size = "../baypass_autosomes_haploid_size.txt";
my $sexchrom_size = "../baypass_sex_chromosomes_haploid_size.txt";

# pool files
my @files = (
    "../baypass_combined_clean_filt_lycpool_1.txt",
    "../baypass_combined_clean_filt_lycpool_2.txt",
    "../baypass_combined_clean_filt_lycpool_3.txt",
    "../baypass_combined_clean_filt_lycpool_4.txt",
    "../baypass_combined_clean_filt_lycpool_5.txt",
    "../baypass_combined_clean_filt_lycpool_6.txt",
    "../baypass_combined_clean_filt_lycpool_7.txt",
    "../baypass_combined_clean_filt_lycpool_8.txt",
    "../baypass_combined_clean_filt_lycpool_9.txt",
    "../baypass_combined_clean_filt_lycpool_10.txt",
    "../baypass_combined_clean_filt_lycpool_11.txt",
    "../baypass_combined_clean_filt_lycpool_12.txt",
    "../baypass_combined_clean_filt_lycpool_13.txt",
    "../baypass_combined_clean_filt_lycpool_14.txt",
    "../baypass_combined_clean_filt_lycpool_15.txt",
    "../baypass_combined_clean_filt_lycpool_16.txt",
    "../baypass_combined_clean_filt_lycpool_17.txt",
    "../baypass_combined_clean_filt_lycpool_18.txt",
    "../baypass_combined_clean_filt_lycpool_19.txt",
    "../baypass_combined_clean_filt_lycpool_20.txt",
    "../baypass_combined_clean_filt_lycpool_21_combined.txt",
    "../baypass_combined_clean_filt_lycpool_22.txt",
    "../baypass_combined_clean_filt_lycpool_Z.txt"
);

foreach my $file (@files) {
    $pm->start and next;  # fork

    # determine haploid size file
    my $sizefile = ($file =~ /_Z\.txt$/) ? $sexchrom_size : $autosomes_size;

    # set output prefix
    my $outprefix = $file;
    $outprefix =~ s/^\.\.\///;   # drop ../
    $outprefix =~ s/\.txt$//;  # remove extension

    # run BayPass
    system("../g_baypass -pooldatafile $file -poolsizefile $sizefile -outprefix $outprefix -seed $seed") == 0
        or warn "Failed to run BayPass on $file\n";

    $pm->finish;
}

$pm->wait_all_children;


