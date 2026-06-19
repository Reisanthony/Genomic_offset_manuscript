#!/usr/bin/perl
use strict;
use warnings;
use Parallel::ForkManager;

# max number of parallel processes
my $max = 24;
my $pm = Parallel::ForkManager->new($max);

# common parameters
my $seed = 300;

# environmental variables
my $efile     = "../baypass_climdat_clean.txt";

# haploid size files
my $autosomes_size = "../baypass_autosomes_haploid_size.txt";
my $sexchrom_size  = "../baypass_sex_chromosomes_haploid_size.txt";

# pool  files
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

    # choose haploid size file based on Z chromosome
    my $sizefile = ($file =~ /_Z\.txt$/) ? $sexchrom_size : $autosomes_size;
    
    # omega file corresponding to chromosome
    my $omegafile = $file;
    $omegafile =~ s/^\.\.\///;                     # remove ../
    $omegafile =~ s/\.txt$/_mat_omega.out/;        # change extension
    $omegafile = "../baypass_omega/$omegafile";    # prepend omega folder

    # output prefix (remove ../ and .txt)
    my $outprefix = $file;
    $outprefix =~ s/^\.\.\///;   # drop ../
    $outprefix =~ s/\.txt$//;
    # prepend gea_fit_3_
    $outprefix = "gea_fit_3_" . $outprefix;


    # Run BayPass with environmental covariates
    my $cmd = "../g_baypass "
            . "-pooldatafile $file "
            . "-efile $efile "
            . "-nocovscaling "
            . "-poolsizefile $sizefile "
            . "-omegafile $omegafile "
            . "-outprefix $outprefix "
            . "-seed $seed";

    system($cmd) == 0
        or warn "Failed to run BayPass on $file\n";

    $pm->finish;
}

$pm->wait_all_children;







