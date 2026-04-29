# ---- species / liftover handling ----
$sp_liftover="";
if($sp eq "Hsa38"){ $sp="Hsa"; $sp_liftover="-a hg38"; }
if($sp eq "Mmu10"){ $sp="Mmu"; $sp_liftover="-a mm10"; }

# ---- temporary directory for standardized sample naming ----
# (random_string is created earlier from A..Z,a..z,0..9)
$tmpdir=cwd()."/temporary_vts_input_".$random_string;
mkdir($tmpdir);

# ---- per-sample parsing ----
@fs=split(",",$fqs);        # one entry per sample
@nms=split(",",$names);     # sample names (same order), unless use_original_filenames
$files = $fs[$i];           # e.g. "S1_R1.fq.gz:S1_R2.fq.gz"
@fs2   = split(":",$files); # fs2[0]=read1, fs2[1]=read2 (paired-end)

# ---- symlink naming for paired-end ----
# $n1 and $n2 are *symlinks* in $tmpdir, not the original FASTQs:
$n1="$tmpdir/$name.fq.gz";
$n2="$tmpdir/${name}_2.fq.gz";
`ln -s $(readlink -f $fs2[0]) $n1`;
`ln -s $(readlink -f $fs2[1]) $n2`;

# ---- VAST-TOOLS alignment (paired-end) ----
$cmd="vast-tools align $n1 $n2 -sp $sp -c 4 -o $outdir --IR_version 2 --expr";

# ---- optional merge of replicates ----
$cmd=" vast-tools merge -g $grouping -o $outdir -sp $sp --IR_version 2 --expr";

# ---- combine to final PSI/cRPKM tables ----
$cmd=" vast-tools combine -o $outdir -sp $sp --IR_version 2 -C $sp_liftover";

# ---- cleanup ----
$cmd=" rm -rf $tmpdir";
