# pire_pseudanthias_squamipinnis_lcwgs_nf
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25597887.svg)](https://doi.org/10.5281/zenodo.25597887)

Nextflow pipelines run on Psq PGal. Start from Jem's work on [pire_pseudanthias_squamipinnis_lcwgs](https://github.com/philippinespire/pire_pseudanthias_squamipinnis_lcwgs). 

Note that we now recognize this species as _P. cheirospilos_. See Kuiter, R.H. (2004) _Serranidae and Plesiopidae. A Comprehensive Guide to Basslets, Hamlets, Longfins & relatives_. Aquatic Photographics, Seaford, Victoria, Australia, 212 pp.

Analysis to accompany:  
Baldisimo-Sepulveda, J., R. A. Abesamis, A. A. Bucol, R. D. Clark, M. Dehasque, K. S. Fitz, E. Garcia, C. Jablonski, G. Mazzei, I. R. Lopez, S. F. Magnuson, R. N. Muallil, L. R. Parenti, B. N. Reid, J. Rodriguez, M. L. Salvador, J. D. Selwyn, J. C. Whalen, C. E. Bird, M. L. Pinsky, K. E. Carpenter†. Winners and losers among coral reef fishes in Isla Verde, Philippines, after more than a century of environmental and anthropogenic change.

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
Remove the 233G temporary directory:
```
du -h nf-paralog/ --max-depth=1
rm -r nf-paralog/work/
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

Manually adjust the samplesheet file to keep only the Psq individuals that Jem Baldisimo identified from her no-outlier run of `nf-angsd-diversity` (`/archive/carpenterlab/pire/pire_pseudanthias_squamipinnis_lcwgs/nf-angsd-diversity-nooutlier/inputfiles/samplesheet.csv`).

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

### Summary plots
Expected historical damage patterns. Lots of soft-clipping.
![amber mismatches](nf-trim-generode/results/summary_reports/amber_mismatch_frequencies.png)
![mapdamage mismatches](nf-trim-generode/results/summary_reports/mapdamage_overlay.png)
![amber read length](nf-trim-generode/results/summary_reports/amber_read_length_distribution.png)

Some contigs have very high depth:
![contig depths](nf-trim-generode/results/summary_reports/depth_by_contig_histogram.png)

What are they?
```
awk 'NR==1 || $3 > 10' nf-trim-generode/results/summary_reports/contig_depth_summary.tsv
```
The output:
```
contig  era     depth
NODE_1309_length_41580_cov_35.796847    historical      11.9579
NODE_1606_length_38708_cov_6.956798     historical      243.882
NODE_1606_length_38708_cov_6.956798     modern  15.2831
NODE_1843_length_36783_cov_4.965325     historical      13.0436
NODE_1843_length_36783_cov_4.965325     modern  12.0464
NODE_1889_length_36414_cov_4.574886     historical      53.5266
NODE_1889_length_36414_cov_4.574886     modern  12.9216
NODE_264_length_64601_cov_81.211947     historical      15.3483
NODE_3010_length_30302_cov_78.907460    historical      15.9671
NODE_305_length_62736_cov_6.184364      historical      17.2653
NODE_3176_length_29675_cov_6.205234     historical      10.2004
NODE_3545_length_28377_cov_7.575111     historical      57.9675
NODE_3571_length_28269_cov_23.403195    historical      14.817
NODE_3657_length_28015_cov_5.358110     historical      11.5542
NODE_3701_length_27871_cov_7.444981     historical      13.7726
NODE_4013_length_26949_cov_5.127300     historical      16.3424
NODE_4013_length_26949_cov_5.127300     modern  19.6521
NODE_4084_length_26725_cov_5.769887     historical      10.7272
NODE_4676_length_25122_cov_4.200336     historical      16.2188
NODE_4812_length_24779_cov_7.599919     historical      11.6532
NODE_5107_length_24055_cov_6.020120     historical      40.093
NODE_5107_length_24055_cov_6.020120     modern  101.707
NODE_5144_length_23989_cov_7.851109     historical      31.7476
NODE_5144_length_23989_cov_7.851109     modern  10.8355
NODE_5246_length_23756_cov_7.566217     historical      12.1555
NODE_5302_length_23637_cov_5.903433     historical      74.4999
NODE_5749_length_22761_cov_3.797238     modern  25.5218
NODE_5930_length_22420_cov_5.728776     historical      39.5572
NODE_5930_length_22420_cov_5.728776     modern  42.5146
NODE_6431_length_21566_cov_17.935296    historical      10.2716
NODE_6547_length_21353_cov_6.125294     historical      13.1538
NODE_6762_length_20992_cov_18.847174    historical      19.9141
NODE_6847_length_20845_cov_6.922057     historical      258.675
NODE_6847_length_20845_cov_6.922057     modern  59.4996
NODE_702_length_50482_cov_5.670425      historical      14.9579
```

Save these:
```
awk 'NR==1 || $3 > 10' nf-trim-generode/results/summary_reports/contig_depth_summary.tsv > nf-trim-generode/results/summary_reports/high_depth_contigs.tsv
```

Quite a few individuals have depth < 1.
![individual depths](nf-trim-generode/results/summary_reports/depth_by_individual_histogram.png)
![individual summary stats](nf-trim-generode/results/summary_reports/individual_summary_metrics_boxplots.png)

Genome masking plots:
![genome masking tracks](nf-trim-generode/results/summary_reports/genome_masking_manhattan.png)

Add up how much was masked by repeatmodeler and CpG extraction:
```
bash
awk '
FNR==NR { total_bp += $2; next }
{ masked_bp += ($3 - $2) }
END {
    printf "Total genome bp:  %d\n", total_bp
    printf "Total masked bp:  %d\n", masked_bp
    printf "Percent masked:   %.2f%%\n", (masked_bp / total_bp) * 100
}' /archive/carpenterlab/pire/pire_pseudanthias_squamipinnis_lcwgs/2nd_sequencing_run/GenErode/reference/reference.denovoSSL.Psq20k.rename.fasta.fai nf-trim-generode/results/large_data/reference/reference.denovoSSL.Psq20k.rename.combined_mask.bed
```
Reports:
```
Total genome bp:  240707005
Total masked bp:  79512095
Percent masked:   33.03%
```

### Clean up
Remove the 438G temporary work directory:
```
du -h nf-trim-generode/ --max-depth=1
rm -r nf-trim-generode/work/
```


## 3 Genotyping and pop gen
Malin, 2026 November with `nf-angsd-selection`.

Start by copying over the pipeline from the repo:
```
rsync -a --exclude='work/' --exclude='results/' --exclude='data' --exclude='.nextflow/' --exclude='.nextflow.log*' /archive/carpenterlab/pire/mpinsky/nf-pipelines/nf-angsd-selection/ nf-angsd-selection/
cd nf-angsd-selection
```

Make a contig list for the genome, keeping only the first column when contig names have spaces in them:
```
awk '/^>/ {sub(/^>/, ""); print $1}' /archive/carpenterlab/pire/pire_pseudanthias_squamipinnis_lcwgs/2nd_sequencing_run/GenErode/reference/reference.denovoSSL.Psq20k.rename.fasta > inputfiles/contig_list.txt
```
Remove the contigs that had unusually high depth from `nf-trim-generode`. Do this with a script because there are so many:
```
awk 'NR==FNR { if (NR>1) bad[$1]=1; next } !($1 in bad)' \
    nf-trim-generode/results/summary_reports/high_depth_contigs.tsv \
    nf-angsd-selection/inputfiles/contig_list.txt > nf-angsd-selection/inputfiles/contig_list.filtered.txt
```

Make the samplesheet with a custom script:
```
bash nf-angsd-selection/scripts/make_samplesheet_from_bam.sh
```

No need to remove individuals to match Jem Baldisimo, since those were already removed from `nf-trim-generode`. 

Many historical individuals have low depth. Drop `min_ind_frac` to 0.5. Set to use the reference and the repeat-masking from `nf-trim-generode`. Set the use the filtered list of contigs. Set generations to 63 based on a generation time of 1.8 years (see `/archive/carpenterlab/pire/pire_pseudanthias_squamipinnis_lcwgs/nf-angsd-diversity-nooutlier/scripts/Ne_estimation_1site_Psq.R`).

Start nextflow:
```
tmux new -s psqangsel
bash
module load container_env nextflow/23.10.1
cd /archive/carpenterlab/pire/mpinsky/pire_pseudanthias_squamipinnis_lcwgs_nf/nf-angsd-selection
nextflow run main.nf -profile wahab -resume
```

### 3.1 Plots
#### QA/QC plots
The site frequency spectra from the pipeline look good:

![sfs](nf-angsd-selection/results/fst/sfs_summary_all_datasets.png)

QC plots. Reference allele frequencies aren't obviously different between Albatross and modern samples. Strand bias is ok. The heterozygosity vs. depth plot show higher diversity in low-depth modern and historical individuals, as expected from damage.
![qc plots](nf-angsd-selection/results/qc_bias/qc_bias_plots.png)
![het vs depth](nf-angsd-selection/results/qc_bias/ind_het_vs_depth.png)

#### Selection
A large number of loci across the genome are flagged as being putatively under selection.
![chisq selection manhattan plot](nf-angsd-selection/results/selection/chisq_manhattan_PGal_final.png).

In total, 5975 SNPs are excluded ([here](nf-angsd-selection/results/selection/iteration_summary.tsv)) and Ne = 1219 [1208, 1231] ([here](nf-angsd-selection/results/selection/ne_bootstrap.tsv)).

This leaves (results [here](nf-angsd-selection/results/sites/site_counts.tsv)):
```
all_callable	113381356
all_snps	1975727
selected_loci	5975
callable_neutral	113375381
snps_neutral	1969752
snps_pruned	332700
snps_pruned_neutral	331673
```

#### Sliding window FST
Low divergence through time (from all SNPs):
![temporal fst sliding window](nf-angsd-selection/results/fst/PGal_all_callable_fst_manhattan.png)

Low divergence with the putatively neutral set of loci:
![neutral temporal fst sliding window](nf-angsd-selection/results/fst/PGal_callable_neutral_fst_manhattan.png)


Weighted FST at neutral loci is [0.0156](nf-angsd-selection/results/fst/PGal_callable_neutral_hist_vs_mod.global_fst.txt), which is very slightly lower thans all SNPs at [0.0162](nf-angsd-selection/results/fst/PGal_all_callable_hist_vs_mod.global_fst.txt).

#### Structure
In the PCA, pcangsd picked K=2, which means only the first PC is significant. These are made from putatively neutral, LD-pruned loci.
![PCA](nf-angsd-selection/results/PCAngsd/Psq.pcangsd.plot.png)

The admixture plot suggests little historical vs. modern differentiation.
![admixture plot](nf-angsd-selection/results/PCAngsd/Psq.admixture.png)

#### Diversity
Pi declined through time at putatively neutral loci (no LD pruning here):

![pi through time neutral](nf-angsd-selection/results/diversity/pi_historic_vs_modern_PGal_callable_neutral.png)

Same for all SNPs:
![pi through time all](nf-angsd-selection/results/diversity/pi_historic_vs_modern_PGal_all_callable.png)

Watterson's theta increased through time:
![tW through time neutral](nf-angsd-selection/results/diversity/tW_historic_vs_modern_PGal_callable_neutral.png)

Same for all SNPs:
![tW through time all](nf-angsd-selection/results/diversity/tW_historic_vs_modern_PGal_all_callable.png)

Tajima's D declined slightly through time:
![D through time neutral](nf-angsd-selection/results/diversity/tajima_historic_vs_modern_PGal_callable_neutral.png)

Same for all SNPs:
![D through time all](nf-angsd-selection/results/diversity/tajima_historic_vs_modern_PGal_all_callable.png)

### 3.2 Clean up
Remove the 82G temporary work directory:
```
du -h nf-angsd-selection/ --max-depth=1
rm -r nf-angsd-selection/work/
```
