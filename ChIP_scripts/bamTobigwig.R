##samtools view -H file.bam|grep @SQ|sed 's/@SQ\tSN:\|LN://g' > genome.sizes.athaliana ## makes the genomesize file from your own BAM if it has a header ##

# Variables
in=/mnt/g/Julia_lab/bowtie
out=/mnt/g/Julia_lab/bigwigs
sorted_out=/mnt/g/Julia_lab/sorted_bams
genomesize=/mnt/g/shade/genome.sizes.athaliana
ext=50
tmp=/home/cuquito/tmp_processing

threads=2         # number of BAMs to process in parallel
cpus_per_job=4    # threads per bamCoverage

mkdir -p "$out" "$sorted_out" "$tmp"

find "$in" -maxdepth 1 -name "*.bam" \
| parallel -j $threads '
    f={};
    input=$(basename $f _trimmomatic_mapped.bam)

    echo "Processing $input ..."

    # Copy BAM to tmp
    cp "$f" "'$tmp'/$input.bam"

    # Ensure BAM is sorted (overwrite in tmp)
    samtools sort -o "'$tmp'/$input.sorted.bam" "'$tmp'/$input.bam"
    mv "'$tmp'/$input.sorted.bam" "'$tmp'/$input.bam"

    # Create a fresh index for the sorted BAM
    samtools index "'$tmp'/$input.bam"

    # Run bamCoverage
    bamCoverage \
        -b "'$tmp'/$input.bam" \
        -o "'$tmp'/${input}_nolowup_extended_'$ext'bp.bw" \
        --extendReads '$ext' \
        --binSize 1 \
        --numberOfProcessors '$cpus_per_job'

    # Move bigWig to output dir
    mv "'$tmp'/${input}_nolowup_extended_'$ext'bp.bw" "'$out'/"

    # Move BAM + BAI to sorted_bams dir
    mv "'$tmp'/$input.bam" "'$sorted_out'/$input.bam"
    mv "'$tmp'/$input.bam.bai" "'$sorted_out'/$input.bam.bai"

    echo "Done with $input"
'