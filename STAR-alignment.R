die "\n\tUsage: perl STAR_mapping_2.pl Output_Path SINGLE/PAIRED GENOME(hg19/hg38/dm6/mm39/cel)\n
  (It will generate a MAPPING folder in the Output_Path where all outputs will be stored.)\n
  ** Run this script in the folder where the Fastq files are!\n";

my $OUT=$ARGV[0];
my $END=$ARGV[1];
my $GEN=$ARGV[2];

# Genome index selection
elsif ($GEN=~ /hg38/) { $genomepath=".../hg38_index/"; }

# Collect paired-end files in folder (patterns)
@fq1list = <*_1.fastq.gz>;
push @fq1list, <*.1.fq.gz>;

@fq2list = <*_2.fastq.gz>;
push @fq2list, <*.2.fq.gz>;

# Pairing consistency check
unless (scalar @fq1list == scalar @fq2list) {
  die "\n\tError: number of read1/read2 fastq files is not matching.";
}
print `mkdir $OUT/MAPPING`;
print "\nPAIRED-END FASTQ files considered:\n";
print join("\n",@fq1list);
print "\n--> " . scalar @fq1list . " pairs of files\n";

# For PAIRED-END
foreach $fq1 (@fq1list){
  $fq2=$fq1;
  $fq2=~ s/1.fastq.gz/2.fastq.gz/;
  $fq2=~ s/1.fq.gz/2.fq.gz/;

  # Derive sample prefix ($cond)
  $fq1 =~ /([0-9a-zA-Z_]+)_1.fastq.gz/;
  $fq1 =~ /([0-9a-zA-Z_]+).1.fq.gz/;
  $cond=$1 . "_";

    # run the main command
  print `STAR \
    --limitGenomeGenerateRAM 15000000000 \
    --limitBAMsortRAM 50483979972 \
    --outBAMsortingThreadN 1 \
    --runThreadN 3 \
    --readFilesCommand zcat \
    --sysShell /bin/bash \
    --outSJfilterReads Unique \
    --outFilterType BySJout \
    --outFilterMultimapNmax 10 \
    --alignSJoverhangMin 6 \
    --alignSJDBoverhangMin 3 \
    --outFilterMismatchNoverLmax 0.1 \
    --alignIntronMin 20 \
    --alignIntronMax 1000000 \
    --outSAMstrandField intronMotif \
    --outFilterIntronMotifs RemoveNoncanonicalUnannotated \
    --outSAMtype BAM SortedByCoordinate \
    --outWigType bedGraph \
    --seedSearchStartLmax 50 \
    --quantMode GeneCounts \
    --genomeDir $genomepath 
    --readFilesIn $fq1 $fq2 \
    --outFileNamePrefix $OUT/MAPPING/$cond`;
}
