# Softwares used in the cnv_sv module

## [AutoMap](https://github.com/mquinodo/AutoMap)
Tool to find regions of homozygosity (ROHs) from sequencing data of human samples. Used in analysis of germline samples. Takes a `.vcf` file as input and generates a list of ROHs.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__automap__automap#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__automap__automap#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__automap#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__automap#

---

## [bgzip](http://www.htslib.org/doc/bgzip.html)
Compress a `.vcf` file using bgzip.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__bgzip__bgzip#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__bgzip__bgzip#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__bgzip#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__bgzip#

---

## CNVkit

### [CNVkit_batch](https://github.com/etal/cnvkit)
CNVkit calls copy number variation in cancer samples. The program uses a panel of normals to correct for biases and adjust calls based on estimated tumor content (external data). This rule produces copy number segments that are not adjusted for tumor content.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__cnvkit__cnvkit_batch#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__cnvkit__cnvkit_batch#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__cnvkit_batch#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__cnvkit_batch#

---

### [CNVkit_call](https://github.com/etal/cnvkit)
CNVkit calls copy number variation in cancer samples. The program uses a panel of normals to correct for biases and adjust calls based on estimated tumor content (external data). This rule produces copy number segments that are adjusted for tumor content.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__cnvkit__cnvkit_call#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__cnvkit__cnvkit_call#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__cnvkit_call#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__cnvkit_call#

---

### [CNVkit_diagram](https://github.com/etal/cnvkit)
CNVkit calls copy number variation in cancer samples. The program uses a panel of normals to correct for biases and adjust calls based on estimated tumor content (external data). This rule produces an overview plot of each chromosome with copy number aberrations color coded based on the variant type

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__cnvkit__cnvkit_diagram#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__cnvkit__cnvkit_diagram#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__cnvkit_diagram#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__cnvkit_diagram#

---

### [CNVkit_scatter](https://github.com/etal/cnvkit)
CNVkit calls copy number variation in cancer samples. The program uses a panel of normal to correct for biases and adjust calls based on estimated tumor content (external data). This rule produces a copy number plot over the entire genome.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__cnvkit__cnvkit_scatter#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__cnvkit__cnvkit_scatter#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__cnvkit_scatter#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__cnvkit_scatter#

---

### [CNVkit_vcf](https://github.com/hydra-genetics/cnv_sv/blob/develop/workflow/scripts/cnvkit_vcf.py)
An in-house script that converts the GATK segmentation into a file compatible with the `vcf` file format used for downstream analysis.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__cnvkit__cnvkit_vcf#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__cnvkit__cnvkit_vcf#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__cnvkit_vcf#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__cnvkit_vcf#

---

### [CNVkit_export_seg](https://github.com/etal/cnvkit)
CNVkit calls copy number variation in cancer samples. The program uses a panel of normals to correct for biases and adjust calls based on estimated tumor content (external data). This rule exports the called segments into a 'seg' file used in downstream analysis.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__cnvkit__cnvkit_export_seg#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__cnvkit__cnvkit_export_seg#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__cnvkit_export_seg#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__cnvkit_export_seg#

---

## CNVpytor

### [CNVpytor_readdepth](https://github.com/abyzovlab/CNVpytor)
CNVpytor calls copy number variation in WGS germline samples. This rule calculates read depths and creates a binary 'pytor' file containing copy number data.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__cnvpytor__cnvpytor_readdepth#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__cnvpytor__cnvpytor_readdepth#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__cnvpytor_readdepth#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__cnvpytor_readdepth#

---

### [CNVpytor_filter](https://github.com/abyzovlab/CNVpytor)
CNVpytor calls copy number variation in WGS germline samples. This rule creates filtered and unfiltered 'vcf' files with called CNVs.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__cnvpytor__cnvpytor_filter#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__cnvpytor__cnvpytor_filter#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__cnvpytor_filter#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__cnvpytor_filter#

---

### [CNVpytor_plot_manhattan](https://github.com/abyzovlab/CNVpytor)
CNVpytor calls copy number variation in WGS germline samples. This rule generates a manhattan plot of read depth from the binary 'pytor' file, providing a genome-wide overview of copy number changes.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__cnvpytor__cnvpytor_plot_manhattan#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__cnvpytor__cnvpytor_plot_manhattan#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__cnvpytor_plot_manhattan#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__cnvpytor_plot_manhattan#

---

## ExomeDepth

### [ExomeDepth_call](https://github.com/vplagnol/ExomeDepth)
ExomeDepth is a R package designed to detect inherited copy number variants (CNVs) using high throughput DNA sequence data (WES or panles). This rule calls the CNVs.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__exomedepth__exomedepth_call#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__exomedepth__exomedepth_call#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__exomedepth_call#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__exomedepth_call#

---

## [ExpansionHunter](https://github.com/Illumina/ExpansionHunter)
Expansion Hunter aims to estimate sizes of selected repeats by performing a targeted search through a BAM/CRAM file for reads that span, flank, and are fully contained in each repeat.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__expansionhunter__expansionhunter#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__expansionhunter__expansionhunter#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__expansionhunter#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__expansionhunter#

---

## GATK CNV

### [gatk_collect_read_counts](https://gatk.broadinstitute.org/hc/en-us/articles/360037592671-CollectReadCounts)
A collection of rules for GATK CNV calling in somatic samples using a panel of normal following GATK [guide](https://gatk.broadinstitute.org/hc/en-us/articles/360035531092--How-to-part-I-Sensitively-detect-copy-ratio-alterations-and-allelic-segments). This rule goes through the `bam` file of the sample and collects coverage statistics.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__gatk__gatk_collect_read_counts#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__gatk__gatk_collect_read_counts#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__gatk_collect_read_counts#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__gatk_collect_read_counts#

---

### [gatk_collect_allelic_counts](https://gatk.broadinstitute.org/hc/en-us/articles/360037594071-CollectAllelicCounts)
A collection of rules for GATK CNV calling in somatic samples using a panel of normal following GATK [guide](https://gatk.broadinstitute.org/hc/en-us/articles/360035531092--How-to-part-I-Sensitively-detect-copy-ratio-alterations-and-allelic-segments). This rule collects allele counts for germline SNPs specified in input.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__gatk__gatk_collect_allelic_counts#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__gatk__gatk_collect_allelic_counts#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__gatk_collect_allelic_counts#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__gatk_collect_allelic_counts#

---

### [gatk_denoise_read_counts](https://gatk.broadinstitute.org/hc/en-us/articles/360040508731-DenoiseReadCounts)
A collection of rules for GATK CNV calling in somatic samples using a panel of normal following GATK [guide](https://gatk.broadinstitute.org/hc/en-us/articles/360035531092--How-to-part-I-Sensitively-detect-copy-ratio-alterations-and-allelic-segments). This rule uses a panel of normal to corrects the coverage data collected by the rule gatk_collect_read_counts.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__gatk__gatk_denoise_read_counts#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__gatk__gatk_denoise_read_counts#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__gatk_denoise_read_counts#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__gatk_denoise_read_counts#

---

### [gatk_model_segments](https://gatk.broadinstitute.org/hc/en-us/articles/360037225892-ModelSegments)
A collection of rules for GATK CNV calling in somatic samples using a panel of normal following GATK [guide](https://gatk.broadinstitute.org/hc/en-us/articles/360035531092--How-to-part-I-Sensitively-detect-copy-ratio-alterations-and-allelic-segments). This rule makes the actual copy number segmentation.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__gatk__gatk_model_segments#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__gatk__gatk_model_segments#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__gatk_model_segments#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__gatk_model_segments#

---

### [gatk_call_copy_ratio_segments](https://gatk.broadinstitute.org/hc/en-us/articles/360037593771-CallCopyRatioSegments)
A collection of rules for GATK CNV calling in somatic samples using a panel of normal following GATK [guide](https://gatk.broadinstitute.org/hc/en-us/articles/360035531092--How-to-part-I-Sensitively-detect-copy-ratio-alterations-and-allelic-segments). Calls amplifications and deletion based on a statistical test.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__gatk__gatk_call_copy_ratio_segments#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__gatk__gatk_call_copy_ratio_segments#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__gatk_call_copy_ratio_segments#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__gatk_call_copy_ratio_segments#

---

### [gatk_to_vcf](https://github.com/hydra-genetics/cnv_sv/blob/develop/workflow/scripts/gatk_to_vcf.py)
An in-house script that converts the GATK segmentation into a file compatible with the `vcf` file format used for downstream analysis.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__gatk__gatk_to_vcf#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__gatk__gatk_to_vcf#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__gatk_to_vcf#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__gatk_to_vcf#

---

## HiFiCNV

### [hificnv](https://github.com/PacificBiosciences/HiFiCNV)
HiFiCNV is a tool for calling copy number variants (CNVs) from HiFi sequencing data.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__hificnv__hificnv#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__hificnv__hificnv#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__hificnv#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__hificnv#

---

## ichorCNA offtarget

### [ichorcna_offtarget_read_counter](https://github.com/shahcompbio/hmmcopy_utils)
Bins and counts reads from a BAM file using the HMMcopy Suite's `readCounter`, producing the wig-format input ichorCNA needs.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__ichorcna_offtarget__ichorcna_offtarget_read_counter#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__ichorcna_offtarget__ichorcna_offtarget_read_counter#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__ichorcna_offtarget_read_counter#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__ichorcna_offtarget_read_counter#

---

### [ichorcna_offtarget_run](https://github.com/broadinstitute/ichorCNA)
Estimates tumor fraction and copy number from off-target/antitarget bins in targeted panel sequencing, using ichorCNA's standard tumor-only workflow ([GavinHaLab/ichorCNA_offtarget](https://github.com/GavinHaLab/ichorCNA_offtarget)).

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__ichorcna_offtarget__ichorcna_offtarget_run#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__ichorcna_offtarget__ichorcna_offtarget_run#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__ichorcna_offtarget_run#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__ichorcna_offtarget_run#

---

## Jumble

### [jumble_run](https://github.com/ClinSeq/jumble)
The somatic CNV caller Jumble is an improved CNVkit caller using a PoN for references. It also produces Genomic Instability Score (GIS) based HRD scores.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__jumble__jumble_run#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__jumble__jumble_run#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__jumble_run#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__jumble_run#

---

### [jumble_cnvkit_call](https://github.com/etal/cnvkit))
Uses CNVkit call function to incorporate purity estimates and baf-signals.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__jumble__jumble_cnvkit_call#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__jumble__jumble_cnvkit_call#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__jumble_cnvkit_call#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__jumble_cnvkit_call#

---

### [jumble_vcf](https://github.com/hydra-genetics/cnv_sv/blob/develop/workflow/scripts/cnvkit_vcf.py)
An in-house script that converts the GATK segmentation into a file compatible with the `vcf` file format used for downstream analysis.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__jumble__jumble_vcf#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__jumble__jumble_vcf#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__jumble_vcf#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__jumble_vcf#

---

### [jumblecnv_run](https://github.com/ClinSeq/JumbleCNV)
JumbleCNV, the successor of Jumble, normalizes and segments log2 copy number ratios against a reference panel of normal
samples. It also gives the JumbleHRD score, a probability of homologous-recombination deficiency over assumed tumor DNA
fractions for breast, ovary, pancreas and prostate cancer.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__jumblecnv__jumblecnv_run#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__jumblecnv__jumblecnv_run#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__jumblecnv_run#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__jumblecnv_run#

---

## Manta

### [manta_config_tn](https://github.com/Illumina/manta)
Manta calls structural variants (SVs) and indels from mapped paired-end sequencing reads. This rule configures a python script that runs Manta to call somatic variants in tumor normal mode. 

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__manta__manta_config_tn#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__manta__manta_config_tn#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__manta_config_tn#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__manta_config_tn#

---

### [manta_run_workflow_tn](https://github.com/Illumina/manta)
Manta calls structural variants (SVs) and indels from mapped paired-end sequencing reads. This rule runs Manta to call somatic variants in tumor normal mode. 


#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__manta__manta_run_workflow_tn#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__manta__manta_run_workflow_tn#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__manta_run_workflow_tn#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__manta_run_workflow_tn#

---

### [manta_config_t](https://github.com/Illumina/manta)
Manta calls structural variants (SVs) and indels from mapped paired-end sequencing reads. This rule configures a python script that runs Manta to call somatic variants in tumor only mode. 

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__manta__manta_config_t#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__manta__manta_config_t#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__manta_config_t#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__manta_config_t#

---

### [manta_run_workflow_t](https://github.com/Illumina/manta)
Manta calls structural variants (SVs) and indels from mapped paired-end sequencing reads. This rule runs Manta to call somatic variants in tumor only mode. 

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__manta__manta_run_workflow_t#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__manta__manta_run_workflow_t#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__manta_run_workflow_t#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__manta_run_workflow_t#

---

### [manta_config_n](https://github.com/Illumina/manta)
Manta calls structural variants (SVs) and indels from mapped paired-end sequencing reads. This rule configures a python script that runs Manta to call germline variants in normal samples. 

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__manta__manta_config_n#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__manta__manta_config_n#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__manta_config_n#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__manta_config_n#

---

### [manta_run_workflow_n](https://github.com/Illumina/manta)
Manta calls structural variants (SVs) and indels from mapped paired-end sequencing reads. This rule runs Manta to call germline variants in normal samples. 

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__manta__manta_run_workflow_n#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__manta__manta_run_workflow_n#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__manta_run_workflow_n#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__manta_run_workflow_n#

---

## [melt](https://melt.igs.umaryland.edu/index.php)
The Mobile Element Locator Tool (MELT) is a software package, written in Java, that discovers, annotates, and genotypes non-reference Mobile Element Insertions (MEIs) in Illumina DNA paired-end whole genome sequencing (WGS) and whole exome (WES) data.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__melt__melt#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__melt__melt#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__melt#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__melt#

---

## [melt_concat](https://github.com/samtools/bcftools)
Concatenates the VCF files generated by MELT for each mobile element type using bcftools.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__melt__melt_concat#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__melt__melt_concat#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__melt_concat#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__melt_concat#

---

## [melt_vcf](https://github.com/hydra-genetics/cnv_sv/blob/develop/workflow/scripts/melt_vcf.py)
A custom script that converts MELT VCF files into a format compatible with downstream `vcf` workflows.
### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__melt__melt_vcf#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__melt__melt_vcf#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__melt_vcf#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__melt_vcf#

---

## [paraphase](https://github.com/PacificBiosciences/paraphase)
Paraphase is a Python tool that takes HiFi aligned BAMs as input (whole-genome or enrichment), phases haplotypes for genes of the same family, determines copy numbers and makes phased variant calls.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__paraphase__paraphase#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__paraphase__paraphase#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__paraphase#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__paraphase#

---

## PBSV

### [pbsv_call](https://github.com/PacificBiosciences/pbsv)
pbsv is a suite of tools to call and analyze structural variants in diploid genomes from PacBio HiFi reads.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__pbsv__pbsv_call#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__pbsv__pbsv_call#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__pbsv_call#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__pbsv_call#

---

### [pbsv_discover](https://github.com/PacificBiosciences/pbsv)
pbsv is a suite of tools to call and analyze structural variants in diploid genomes from PacBio HiFi reads.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__pbsv__pbsv_discover#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__pbsv__pbsv_discover#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__pbsv_discover#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__pbsv_discover#
---

## Pindel

### [pindel_generate_config](https://github.com/genome/pindel)
Pindel can detect breakpoints of large deletions, medium sized insertions, inversions, tandem duplications and other structural variants at single-based resolution from next-gen sequence data. This rule generates a config file that is used when running the actual pindel calling.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__pindel__pindel_generate_config#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__pindel__pindel_generate_config#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__pindel_generate_config#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__pindel_generate_config#

---

### [pindel_call](https://github.com/genome/pindel)
Pindel can detect breakpoints of large deletions, medium sized insertions, inversions, tandem duplications and other structural variants at single-based resolution from next-gen sequence data. This rule call variants using pindel.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__pindel__pindel_call#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__pindel__pindel_call#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__pindel_call#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__pindel_call#

---

### [pindel2vcf](https://github.com/genome/pindel)
Pindel can detect breakpoints of large deletions, medium sized insertions, inversions, tandem duplications and other structural variants at single-based resolution from next-gen sequence data. This rule collects all variants called by pindel into one `vcf` file.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__pindel__pindel2vcf#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__pindel__pindel2vcf#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__pindel2vcf#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__pindel2vcf#

---

### [pindel_update_vcf](https://gatk.broadinstitute.org/hc/en-us/articles/360037425731-UpdateVCFSequenceDictionary)
Pindel can detect breakpoints of large deletions, medium sized insertions, inversions, tandem duplications and other structural variants at single-based resolution from next-gen sequence data. This rule adds contigs to header of the `vcf` file to make it a valid `vcf` file.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__pindel__pindel2vcf#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__pindel__pindel2vcf#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__pindel2vcf#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__pindel2vcf#

---

## PureCN

### [purecn_coverage](https://github.com/lima1/PureCN)
PureCN is a tool developed for tumor-only diagnostic sequencing using hybrid-capture protocols. It  purity and ploidy estimation. This rule calculates coverage estimates from a `bam` file.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__purecn__purecn_coverage#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__purecn__purecn_coverage#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__purecn_coverage#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__purecn_coverage#

---

### [purecn](https://github.com/lima1/PureCN)
PureCN is a tool developed for tumor-only diagnostic sequencing using hybrid-capture protocols. It  purity and ploidy estimation. This rule generates purecn output files depending on the configurations and put them in a temp directory which is then handled by purecn_copy_output.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__purecn__purecn#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__purecn__purecn#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__purecn#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__purecn#

---

### purecn_copy_output
PureCN is a tool developed for tumor-only diagnostic sequencing using hybrid-capture protocols. It  purity and ploidy estimation. This rule copies files from a temporary directory to a results directory using bash.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__purecn__purecn_copy_output#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__purecn__purecn_copy_output#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__purecn_copy_output#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__purecn_copy_output#

---

### purecn_purity_file
PureCN is a tool developed for tumor-only diagnostic sequencing using hybrid-capture protocols. It  purity and ploidy estimation. This rule extracts the purity information using awk.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__purecn__purecn_purity_file#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__purecn__purecn_purity_file#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__purecn_purity_file#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__purecn_purity_file#

---

## Reviewer

### [reviewer_generate_locus_list](https://github.com/Illumina/REViewer)
REViewer is a tool for visualizing alignments of reads in regions containing tandem repeats. REViewer requires a BAMlet with graph-realigned reads generated by ExpansionHunter and the corresponding variant catalog. This rule generates a locus list file similar to ExpansionHunter.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__reviewer__reviewer_generate_locus_list#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__reviewer__reviewer_generate_locus_list#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__reviewer_generate_locus_list#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__reviewer_generate_locus_list#

---

### [reviewer_bam_sort](https://github.com/Illumina/REViewer)
Sort and index the realigned BAM file from ExpansionHunter using samtools.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__reviewer__reviewer_bam_sort#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__reviewer__reviewer_bam_sort#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__reviewer_bam_sort#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__reviewer_bam_sort#

---

### [reviewer](https://github.com/Illumina/REViewer)
REViewer is a tool for visualizing alignments of reads in regions containing tandem repeats. REViewer requires a BAMlet with graph-realigned reads generated by ExpansionHunter and the corresponding variant catalog. This rule generates read pileup `svg` files for each locus.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__reviewer__reviewer#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__reviewer__reviewer#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__reviewer#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__reviewer#

---

## [sawfish_discover](https://github.com/PacificBiosciences/sawfish)
Sawfish calls structural variants from mapped HiFi sequencing reads. It discovers germline variants from local sequence assembly and jointly genotypes variants across multiple samples.
The discover step identifies candidate structural variant (SV) regions and assembles each local SV haplotype.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__sawfish__sawfish_discover#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__sawfish__sawfish_discover#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__sawfish_discover#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__sawfish_discover#

---

## [sawfish_joint_call_single](https://github.com/PacificBiosciences/sawfish)
Sawfish calls structural variants from mapped HiFi sequencing reads. It discovers germline variants from local sequence assembly and can jointly genotype variants across multiple samples.
The joint call step takes the output of the sawfish 'discover' step for one to many samples and provides jointly genotyped SV calls over the sample set. The sawfish_joint_call_single performs calling for a single sample.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__sawfish__sawfish_joint_call_single#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__sawfish__sawfish_joint_call_single#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__sawfish_joint_call_single#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__sawfish_joint_call_single#

---

## [scanitd](https://github.com/ylab-hi/ScanITD)
Scanitd calls internal tandem duplications in selected regions. Use filtering module to postfilter vcf-files.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__scanitd__scanitd#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__scanitd__scanitd#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__scanitd#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__scanitd#

---

## SCRAMble

## [scramble_cluster_analysis](https://github.com/GeneDx/scramble)
The Soft Clipped Read Alignment Mapper (SCRAMble) is a mobile element insertion (MEI) detection tool, written in R, that identifies soft clipped reads and calls MEI and deletions. It is primarily developed for application to targeted capture sequencing (exome sequencing)

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__scramble__scramble_cluster_analysis#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__scramble__scramble_cluster_analysis#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__scramble_cluster_analysis#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__scramble_cluster_analysis#

---

## [scramble_cluster_identifier](https://github.com/GeneDx/scramble)
The Soft Clipped Read Alignment Mapper (SCRAMble) is a mobile element insertion (MEI) detection tool, written in R, that identifies soft clipped reads and calls MEI and deletions. It is primarily developed for application to targeted capture sequencing (exome sequencing)

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__scramble__scramble_cluster_identifier#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__scramble__scramble_cluster_identifier#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__scramble_cluster_identifier#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__scramble_cluster_identifier#

---

## [scramble_vcf](https://github.com/hydra-genetics/cnv_sv/blob/scramble_mobile_elements/workflow/scripts/scramble_vcf.py)
An in-house script that converts the SCRAMble read cluster analysis output into a file compatible with the `vcf` file format used for downstream analysis.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__scramble__scramble_vcf#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__scramble__scramble_vcf#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__scramble_vcf#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__scramble_vcf#

---

## [scramble_sort](http://samtools.github.io/bcftools/bcftools.html)
Reheaders and sorts the VCF file generated by scramble_vcf using bcftools reheader and bcftools sort.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__scramble__scramble_sort#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__scramble__scramble_sort#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__scramble_sort#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__scramble_sort#

---

## Severus

### [severus_t_only](https://github.com/KolmogorovLab/Severus)
Severus is a somatic structural variation (SV) caller for long reads (both PacBio and ONT).
It is designed for matching tumor/normal analysis, supports multiple tumor samples, and produces accurate and complete somatic and germline calls.
Severus takes advantage of long-read phasing and uses the breakpoint graph framework to model complex chromosomal rearrangements.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__severus__severus_t_only#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__severus__severus_t_only#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__severus_t_only#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__severus_t_only#

---

### [severus_tn](https://github.com/KolmogorovLab/Severus)
Severus is a somatic structural variation (SV) caller for long reads (both PacBio and ONT).
It is designed for matching tumor/normal analysis, supports multiple tumor samples, and produces accurate and complete somatic and germline calls.
Severus takes advantage of long-read phasing and uses the breakpoint graph framework to model complex chromosomal rearrangements.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__severus__severus_tn#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__severus__severus_tn#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__severus_tn#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__severus_tn#

---

## SMNCopyNumberCaller

### [smn_manifest](https://github.com/Illumina/SMNCopyNumberCaller)
SMNCopyNumberCaller is a tool to call the copy number of full-length SMN1, full-length SMN2, as well as SMN2Δ7–8 (SMN2 with a deletion of Exon7-8) from a whole-genome sequencing (WGS) BAM file. This rule generates a manifest file which is used by smn_caller to call SMN gene CNVs.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__smncopynumbercaller__smn_manifest#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__smncopynumbercaller__smn_manifest#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__smn_manifest#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__smn_manifest#

---

### [smn_caller](https://github.com/Illumina/SMNCopyNumberCaller)
SMNCopyNumberCaller is a tool to call the copy number of full-length SMN1, full-length SMN2, as well as SMN2Δ7–8 (SMN2 with a deletion of Exon7-8) from a whole-genome sequencing (WGS) BAM file. This rule calls SMN gene CNVs.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__smncopynumbercaller__smn_caller#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__smncopynumbercaller__smn_caller#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__smn_caller#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__smn_caller#

---

### [smn_charts](https://github.com/Illumina/SMNCopyNumberCaller)
SMNCopyNumberCaller is a tool to call the copy number of full-length SMN1, full-length SMN2, as well as SMN2Δ7–8 (SMN2 with a deletion of Exon7-8) from a whole-genome sequencing (WGS) BAM file. This rule generates [visualization](https://github.com/Illumina/SMNCopyNumberCaller/blob/master/charts/data/smn_HG03458.pdf) for the called SMN CNVs.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__smncopynumbercaller__smn_charts#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__smncopynumbercaller__smn_charts#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__smn_charts#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__smn_charts#

---

## [sniffles2_call](https://github.com/fritzsedlazeck/sniffles)
Sniffles2 calls germline or somatic structural variants on PacBio and Oxford Nanopore read data.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__sniffles2__sniffles2_call#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__sniffles2__sniffles2_call#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__sniffles2_call#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__sniffles2_call#

## [sniffles2_joint_call](https://github.com/fritzsedlazeck/sniffles)
Sniffles2 performs joint (multi-sample) structural variant calling from the per-unit `.snf` files produced by `sniffles2_call`.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__sniffles2__sniffles2_joint_call#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__sniffles2__sniffles2_joint_call#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__sniffles2_joint_call#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__sniffles2_joint_call#

## SVDB

### [svdb_merge](https://github.com/J35P312/SVDB)
SVDB is a toolkit for constructing and querying structural variant databases. This rule merges `vcf` files from different structural variant callers into one `vcf` file where overlapping calls are merged as a single record.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__svdb__svdb_merge#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__svdb__svdb_merge#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__svdb_merge#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__svdb_merge#

---

### [svdb_query](https://github.com/J35P312/SVDB)
SVDB is a toolkit for constructing and querying structural variant databases. This rule queries an SVDB database file and report the frequencies of similar structural variants in the database.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__svdb__svdb_query#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__svdb__svdb_query#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__svdb_query#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__svdb_query#

---

## [tabix](http://www.htslib.org/doc/tabix.html)
Creates an index file for faster processing of positions in a bgzipped vcf file.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__tabix__tabix#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__tabix__tabix#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__tabix#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__tabix#

---

## [tiddit](https://github.com/SciLifeLab/TIDDIT)
TIDDIT is a tool to used to identify chromosomal rearrangements using Mate Pair or Paired End sequencing data.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__tiddit__tiddit#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__tiddit__tiddit#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__tiddit#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__tiddit#

---

## [trgt_genotype](https://github.com/PacificBiosciences/trgt)
TRGT is a tool for targeted genotyping of tandem repeats from PacBio HiFi data.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__trgt__trgt_genotype#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__trgt__trgt_genotype#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__trgt_genotype#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__trgt_genotype#

---

## [trgt_bam_sort](https://www.htslib.org/doc/samtools-sort.html)
The trgt_bam_sort rule uses samtools sort to sort and index the spanning reads bam file produced by trgt genotype.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__trgt__trgt_bam_sort#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__trgt__trgt_bam_sort#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__trgt_bam_sort#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__trgt_bam_sort#

---

## [trgt_plot](https://github.com/PacificBiosciences/trgt)
The trgt plot command produces read pileup images of reads supporting the genotype
call made by trgt genotype.

### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__trgt__trgt_plot#

#### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__trgt__trgt_plot#

### :wrench: Configuration

#### Software settings (`config.yaml`)

#CONFIGSCHEMA__trgt_plot#

#### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__trgt_plot#

---

## upd

### [upd_regions](https://github.com/bjhall/upd)
Call UPD regions from germline exome/wgs trios.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__upd__upd_regions#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__upd__upd_regions#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__upd_regions#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__upd_regions#

---

### [upd_sites](https://github.com/bjhall/upd)
Call UPD informative sites from germline exome/wgs trios.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__upd__upd_sites#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__upd__upd_sites#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__upd_sites#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__upd_sites#

---

## SAVANA

### [savana_pb_to](https://github.com/cortes-ciriano-lab/savana)
SAVANA is a somatic structural variant (SV) and copy number aberrations (CNA) caller for long-read data.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__savana__savana_pb_to#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__savana__savana_pb_to#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__savana_pb_to#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__savana_pb_to#

---

### [savana_pb_tn](https://github.com/cortes-ciriano-lab/savana)
SAVANA is a somatic structural variant (SV) and copy number aberrations (CNA) caller for long-read data.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__savana__savana_pb_tn#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__savana__savana_pb_tn#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__savana_pb_tn#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__savana_pb_tn#

---

### [savana_ont_to](https://github.com/cortes-ciriano-lab/savana)
SAVANA is a somatic structural variant (SV) and copy number aberrations (CNA) caller for long-read data.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__savana__savana_ont_to#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__savana__savana_ont_to#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__savana_ont_to#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__savana_ont_to#

---

### [savana_ont_tn](https://github.com/cortes-ciriano-lab/savana)
SAVANA is a somatic structural variant (SV) and copy number aberrations (CNA) caller for long-read data.

#### :snake: Rule

#SNAKEMAKE_RULE_SOURCE__savana__savana_ont_tn#

##### :left_right_arrow: input / output files

#SNAKEMAKE_RULE_TABLE__savana__savana_ont_tn#

#### :wrench: Configuration

##### Software settings (`config.yaml`)

#CONFIGSCHEMA__savana_ont_tn#

##### Resources settings (`resources.yaml`)

#RESOURCESSCHEMA__savana_ont_tn#
