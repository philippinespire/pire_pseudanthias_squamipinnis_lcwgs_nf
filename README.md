# pire_pseudanthias_squamipinnis_lcwgs_nf
Nextflow pipelines run on Psq PGal. Start from Jem's work on [pire_pseudanthias_squamipinnis_lcwgs](https://github.com/philippinespire/pire_pseudanthias_squamipinnis_lcwgs). Goal is to see if the new pipelines address the peak at 0.5 in the SFS and neutral Fst > all snp FST.

## 1. Paralog detection
Try the paralog-detection pipeline. Start by copying over the nextflow pipeline:
```
rsync -a --exclude='work/' --exclude='inputfiles/' --exclude='results/' --exclude='data' --exclude='.nextflow/' --exclude='.nextflow.log*' /archive/carpenterlab/pire/mpinsky/nf-pipelines/nf-paralog/ nf-paralog/

cd nf-paralog
```

Create symlinks to the fastq files from Jem's analysis (e.g., Psq-AGal_001-Ex1-12E-lcwgs-1-2.1.fq.gz) and rename them appropriately (e.g., `<sampleID>_<extraction>_<index>-<lane>_R1.fq.gz`):
```
mkdir /archive/carpenterlab/pire/mpinsky/pire_pseudanthias_squamipinnis_lcwgs_nf/nf-paralog/data/
mkdir /archive/carpenterlab/pire/mpinsky/pire_pseudanthias_squamipinnis_lcwgs_nf/nf-paralog/data/symlinks
bash

for f in /archive/carpenterlab/pire/pire_pseudanthias_squamipinnis_lcwgs/{1st,2nd}_sequencing_run/fq_raw/Psq-*.fq.gz; do
    [ -e "$f" ] || continue

    if [[ "$f" =~ Psq-([^-]+)_([0-9]+)-([^-]+)-([^-]+)-lcwgs-([0-9-]+)\.([12])\.fq\.gz$ ]]; then
        lot="${BASH_REMATCH[1]}"        # AGal, CGal, or CVer
        sample_num="${BASH_REMATCH[2]}" # e.g., 009
        extraction="${BASH_REMATCH[3]}" # e.g., Ex1
        index_tag="${BASH_REMATCH[4]}"  # e.g., 1E
        run_tag="${BASH_REMATCH[5]}"    # e.g., 1-1, 4-1, 1-2, or 4-2
        read_pair="${BASH_REMATCH[6]}"  # 1 or 2

        new_name="Psq${lot}${sample_num}_${extraction}_${index_tag}-${run_tag}_R${read_pair}.fq.gz"
        target_path="$(readlink -f "$f")"

        ln -sf "${target_path}" "data/symlinks/${new_name}"
    fi
done
```

Create `samplesheet.csv` from the symlinks using the 4th filename character (e.g, PsqAGal) to determine era:
```
bash
mkdir inputfiles
(echo "sample,era"; ls ./data/symlinks/*fq.gz | xargs -n1 basename | cut -d "_" -f1,2,3 | uniq | awk '{
    type = substr($0, 4, 1)
    if (type == "A") 
        print $0 ",historical"
    else if (type == "C") 
        print $0 ",modern"
    else 
        print $0 ",modern"
}') > ./inputfiles/samplesheet.csv
```

Compared `/archive/carpenterlab/pire/pire_pseudanthias_squamipinnis_lcwgs/2nd_sequencing_run/GenErode/config/psq_historical_samples.txt`
and `psq_modern_samples.txt`, this has 55 additional samples. Not sure why.

Update `main.nf` with the `reference` path for Psq (using the same as Jem). Run DUPHMM with BIC.
```
params.duphmm_merge_dist = -1  // Maximum distance (bp) between regions to merge in output from dupHMM
params.duphmm_min_len    = 1  // Minimum length (bp) threshold for retained regions in output from dupHMM
params.dupcovmin = 0  // Minimum coverage density bound for duplication HMM [default 0]. Increase if dupHMM produces an error that all duplicated coverage emission probabilities are zero.
params.mask_window   = 1000  // Distance (bp) to extend masking in both directions around identified paralogous regions/SNPs
```

Run the pipeline:
```
tmux new -s psqpara
cd /archive/carpenterlab/pire/mpinsky/pire_pseudanthias_squamipinnis_lcwgs_nf/nf-paralog
module load container_env nextflow
bash # loads my local miniconda environment
nextflow run main.nf -profile wahab -resume
```

Pull out some results:
```
grep -A 5 "\[ANGSD_HWE_DEPTH\]" .nextflow.log
grep -rn -A 5 "Calculated Average Read Length" work/ --include=".command.out"
```

[ANGSD_HWE_DEPTH] Total BAMs: 64 | Calculated minInd: 32.\ 
Calculated Average Read Length: 147.784 bp.\
Estimated Mean Population Depth: 203.239x.\
Setting ANGSD -setMaxDepth input filter for depthGlobal histogram to 1016 to filter out coverage spikes.\
High depth cutoff (0.995 quantile) for flagging problematic high-depth regions: 100 total depth.


BED files, fastp reports, site allele balance, bam files and other results in the `results/` directory (including `large_data/` not tracked by git). Key plots are:

![Allele balance](nf-paralog/results/plots/allele_balance_vs_het.png)

![Manhattan plot of mapped depth](nf-paralog/results/plots/angsd_depth_manhattan.png)

![Manhattan plot of HWE disequilibrium](nf-paralog/results/plots/angsd_hwe_manhattan.png)

![Manhattan plot of ngsParalog likelihood ratios for paralogous regions](nf-paralog/results/plots/ngsparalog_lr_manhattan.png)

![Histogram of the length of regions flagged by each method](nf-paralog/results/plots/filter_region_length_histograms.png)

![Barplot of overlap among the regions flagged by each methods](nf-paralog/results/plots/paralog_filter_overlaps.png)

![Manhattan plot of the overlap among regions flagged by each method](nf-paralog/results/plots/filter_overlaps_manhattan.png)

Some high depth regions. DUPHMM didn't flag anything.

### 1.2 Clean up
_Note: To do as of November 2026_
Remove the 233G temporary directory:
```
du -h nf-paralog/ --max-depth=1
rm -r nf-pipelines/nf-paralog/work/
```

## 2. Mapping
Using `nf-trim-generode`

Start by copying over the nextflow pipeline plus the samplesheet from `nf-paralog`:
```
rsync -a --exclude='work/' --exclude='results/' --exclude='data' --exclude='.nextflow/' --exclude='.nextflow.log*' /archive/carpenterlab/pire/mpinsky/nf-pipelines/nf-trim-generode/ nf-trim-generode/
mkdir -p nf-trim-generode/inputfiles
cp /archive/carpenterlab/pire/pire_pseudanthias_squamipinnis_lcwgs/nf-angsd-diversity-all/inputfiles/samplesheet.csv nf-trim-generode/inputfiles/
cd nf-trim-generode
```

Manually adjust the samplesheet file to keep only the Psq individuals that Jem Baldisimo identified from her no-outlier run of [nf-angsd-diversity](/archive/carpenterlab/pire/pire_pseudanthias_squamipinnis_lcwgs/nf-angsd-diversity-nooutlier/inputfiles/samplesheet.csv).

Update `main.nf` to

* Use the symlinks from `nf-paralog`
* Use the Psq reference genome
* Use the filtered, padded paralog exclusion bed file, even though none were found


Run nf-trim-generode on the new genome with output in `results` (see parameters in `main.nf`). 
```
tmux new -s psqtrimgen
cd /archive/carpenterlab/pire/mpinsky/pire_pseudanthias_squamipinnis_lcwgs_nf/nf-trim-generode
bash
module load container_env nextflow
nextflow run main.nf -c nextflow.config -profile wahab
```
See `results` for the output.

Some of the qualty control plots:
![amber read length](nf-trim-generode/results-iridian/summary_reports/amber_read_length_distribution.png)
![contig depths](nf-trim-generode/results-iridian/summary_reports/depth_by_contig_histogram.png)
![individual depths](nf-trim-generode/results-iridian/summary_reports/depth_by_individual_histogram.png)
![individual summary stats](nf-trim-generode/results-iridian/summary_reports/individual_summary_metrics_boxplots.png)
![amber mismatches](nf-trim-generode/results-iridian/summary_reports/amber_mismatch_frequencies.png)
![mapdamage mismatches](nf-trim-generode/results-iridian/summary_reports/mapdamage_overlay.png)

Genome masking plots:
![genome masking summary](nf-trim-generode/results-iridian/summary_reports/genome_masking_summary_bar.png)
![genome masking tracks](nf-trim-generode/results-iridian/summary_reports/genome_masking_manhattan.png)


