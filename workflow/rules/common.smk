# vim: syntax=python tabstop=4 expandtab
# coding: utf-8

__author__ = "Jonas Almlöf"
__copyright__ = "Copyright 2021, Jonas Almlöf"
__email__ = "jonas.almlof@igp.uu.se"
__license__ = "GPL-3"

import pandas as pd
from snakemake.utils import validate
from snakemake.utils import min_version

from hydra_genetics.utils.resources import load_resources
from hydra_genetics.utils.samples import *
from hydra_genetics.utils.units import *
from hydra_genetics.utils.misc import get_input_aligned_bam, get_input_haplotagged_bam

min_version("7.8.3")

### Set and validate config file

if not workflow.overwrite_configfiles:
    sys.exit("At least one config file must be passed using --configfile/--configfiles, by command line or a profile!")


validate(config, schema="../schemas/config.schema.yaml")
config = load_resources(config, config["resources"])
validate(config, schema="../schemas/resources.schema.yaml")


### Read and validate samples file

samples = pd.read_table(config["samples"], dtype={"sample": str}).set_index("sample", drop=False)
validate(samples, schema="../schemas/samples.schema.yaml")

### Read and validate units file
units = pandas.read_table(config["units"], dtype=str)

if units.platform.iloc[0] in ["PACBIO", "ONT"]:
    units = units.set_index(["sample", "type", "processing_unit", "barcode"], drop=False).sort_index()
else:  # assume that the platform Illumina data with a lane and flowcell columns
    units = units.set_index(["sample", "type", "flowcell", "lane", "barcode"], drop=False).sort_index()
validate(units, schema="../schemas/units.schema.yaml")

### Set wildcard constraints


wildcard_constraints:
    sample="|".join(samples.index),
    type="N|T|R",
    file="^cnv_sv/.+",


def get_sample_sex(sample):
    """
    Get the sex of a sample from the samples dataframe.
    """
    if "sex" not in samples.columns:
        return "NA"

    sex = samples.at[sample, "sex"]

    return sex


def get_karyotype(wildcards):
    """
    Translate sex to karyotype for trgt. If sex is unknown
    or sex is not in the samples.tsv file then 'XX' is returned
    as default
    """

    sex = get_sample_sex(wildcards.sample)

    if sex == "male":
        karyotype = "XY"
    else:
        karyotype = "XX"

    return karyotype


def get_expected_cn(wildcards):
    """
    Find the expected copy number BED file path for sawfish discover.
    These bed are typically used to specify ploidy in the non-PAR regions of the sex chromosomes.
    """

    sex = get_sample_sex(wildcards.sample)

    if sex == "male":
        expected_cn = config.get("sawfish_discover", {}).get("expected_cn", {}).get("male", "")
        sawfish_param = f"--expected-cn {expected_cn}"
    elif sex == "female":
        expected_cn = config.get("sawfish_discover", {}).get("expected_cn", {}).get("female", "")
        sawfish_param = f"--expected-cn {expected_cn}"
    else:  # when sex not set to male or female in samples.tsv treat all regions as diploid
        sawfish_param = ""

    return sawfish_param


def get_tc(wildcards):
    """
    Get the tumor cell content of a sample. If the tumor content
    cannot be identified, return an empty string.
    """
    tc_method = wildcards.tc_method
    if tc_method == "pathology":
        sample = get_sample(samples, wildcards)
        if not "tumor_content" in sample:
            return ""
        return get_sample(samples, wildcards)["tumor_content"]
    else:
        tc_file = f"cnv_sv/{tc_method}_purity_file/{wildcards.sample}_{wildcards.type}.purity.txt"
        if not os.path.exists(tc_file):
            return ""
        else:
            with open(tc_file, "r") as f:
                tc = f.read()
            return tc


def get_tc_file(wildcards):
    tc_method = wildcards.tc_method
    if tc_method == "pathology":
        return config.get("samples")
    else:
        return f"cnv_sv/{tc_method}_purity_file/{wildcards.sample}_{wildcards.type}.purity.txt"


def get_median_insert_size(wildcards, input: snakemake.io.InputFiles):
    """
    Parse the Picard insert_size_metrics file and return the median insert size.
    """

    # Read the metrics file with pandas, skipping comment lines
    df = pd.read_table(input.metrics, comment="#", nrows=1)

    if "MEDIAN_INSERT_SIZE" not in df.columns:
        raise ValueError(f"MEDIAN_INSERT_SIZE column not found in {input.metrics}")

    median_insert_size = int(float(df["MEDIAN_INSERT_SIZE"].iloc[0]))
    return median_insert_size


def get_purecn_inputs(wildcards: snakemake.io.Wildcards):
    inputs = {k: v for k, v in config.get("purecn", {}).items() if k in ["normaldb", "mapping_bias_file", "snp_blacklist"]}
    segmentation_method = config.get("purecn", {}).get("segmentation_method", "")
    if segmentation_method == "internal":
        inputs.update(
            {
                "tumor": f"cnv_sv/purecn_coverage/{wildcards.sample}_{wildcards.type}_coverage_loess.txt.gz",
                "intervals": config.get("purecn", {}).get("intervals"),
                "normaldb": config.get("purecn", {}).get("normaldb"),
            }
        )
    elif segmentation_method == "GATK4":
        inputs.update(
            {
                "tumor": f"cnv_sv/gatk_collect_read_counts/{wildcards.sample}_{wildcards.type}.counts.hdf5",
                "seg_file": f"cnv_sv/gatk_model_segments/{wildcards.sample}_{wildcards.type}.clean.modelFinal.seg",
                "log_ratio_file": f"cnv_sv/gatk_denoise_read_counts/{wildcards.sample}_{wildcards.type}.clean.denoisedCR.tsv",
            }
        )
    elif segmentation_method == "cnvkit":
        inputs.update(
            {
                "tumor": f"cnv_sv/cnvkit_batch/{wildcards.sample}/{wildcards.sample}_{wildcards.type}.cnr",
                "seg_file": f"cnv_sv/cnvkit_export_seg/{wildcards.sample}_{wildcards.type}.seg",
            }
        )

    return inputs


def get_purecn_extra(wildcards: snakemake.io.Wildcards, input: snakemake.io.InputFiles, threads: int):
    log_ratio_file = input.get("log_ratio_file")
    seg_file = input.get("seg_file")
    intervals = input.get("intervals")
    normaldb = input.get("normaldb")
    mapping_bias_file = input.get("mapping_bias_file")
    snp_blacklist = input.get("snp_blacklist")

    extra = "".join(
        [
            config.get("purecn", {}).get("extra", ""),
            f" --log-ratio-file={log_ratio_file}" if log_ratio_file is not None else "",
            f" --seg-file={seg_file}" if seg_file is not None else "",
            f" --intervals={intervals}" if intervals is not None else "",
            (f" --mapping-bias-file={mapping_bias_file}" if mapping_bias_file is not None else ""),
            f" --normaldb={normaldb}" if normaldb is not None else "",
            f" --snp-blacklist={snp_blacklist}" if snp_blacklist is not None else "",
            f" --parallel --cores={threads}" if threads > 1 else "",
        ]
    )

    return extra


def get_ichorcna_offtarget_run_extra(wildcards):
    # normalPanel is optional, if the path is not set, it will not be added to the command
    normal_panel = config.get("ichorcna_offtarget_run", {}).get("normal_panel", "")
    extra = "".join(
        [
            config.get("ichorcna_offtarget_run", {}).get("extra", ""),
            f" --normalPanel {normal_panel}" if normal_panel else "",
        ]
    )

    return extra


def get_exomedepth_ref(wildcards):
    sex = get_sample_sex(wildcards.sample)

    if sex == "male":
        ref = config.get("exomedepth_call", {}).get("male_reference", "")
    else:  # use female ref in the case of female or NA
        ref = config.get("exomedepth_call", {}).get("female_reference", "")

    return ref


def get_locus_str(loci):
    with open(loci, "r") as catfile:
        loc_str = catfile.readline().rstrip()
    return loc_str


def get_vcfs_for_svdb_merge(wildcards, add_suffix=False):
    vcf_dict = {}
    # Use .get() safely to avoid KeyError
    tc_configs = config.get("svdb_merge", {}).get("tc_method", [])

    for v in tc_configs:
        tc_name = v["name"]
        callers = v.get("cnv_caller", [])

        for caller in callers:
            caller_suffix = f":{caller}" if add_suffix else ""

            # Using a template string is much safer in Python 3.12
            path_template = "cnv_sv/{caller}_vcf/{sample}_{type}.{tc}.vcf{suffix}"
            path = path_template.format(
                caller=caller, sample=wildcards.sample, type=wildcards.type, tc=tc_name, suffix=caller_suffix
            )

            if tc_name not in vcf_dict:
                vcf_dict[tc_name] = []
            vcf_dict[tc_name].append(path)

    return vcf_dict[wildcards.tc_method]


def get_priority(wildcards):
    priority_dict = {}
    for v in config.get("svdb_merge", {}).get("tc_method"):
        tc_method = v["name"]
        priority_dict[tc_method] = v["priority"]

    return priority_dict[wildcards.tc_method]


def get_parent_samples(wildcards, trio_member):
    proband_sample = samples[samples.index == wildcards.sample]
    trio_id = proband_sample.at[wildcards.sample, "trioid"]

    parent_sample = samples[(samples.trio_member == trio_member) & (samples.trioid == trio_id)].index[0]

    parent_sample_id = f"{parent_sample}_{wildcards.type}"

    return parent_sample_id


def get_trgt_loci(wildcards):
    trgt_bed = config.get("trgt_genotype", {}).get("bed", "")
    rep_ids = []
    with open(trgt_bed, "r") as infile:
        for line in infile:
            cols = line.split("\t")
            rep_id = cols[3].split(";")[0]
            rep_ids.append(rep_id.split("=")[1])
    return rep_ids


def get_severus_tn_input(wildcards):
    """
    Get haplotagged BAM paths for both tumor (T) and normal (N) for severus_tn.
    Respects haplotag_path and haplotag_suffix from config, same as get_input_haplotagged_bam.
    """
    from types import SimpleNamespace

    wc_t = SimpleNamespace(sample=wildcards.sample, type="T")
    wc_n = SimpleNamespace(sample=wildcards.sample, type="N")
    bam_t, bai_t = get_input_haplotagged_bam(wc_t, config)
    bam_n, bai_n = get_input_haplotagged_bam(wc_n, config)
    return {
        "bam_t": bam_t,
        "bai_t": bai_t,
        "bam_n": bam_n,
        "bai_n": bai_n,
    }


def get_tr_bed(wildcards):
    tr_bed = config.get("sniffles2_call", {}).get("tandem_repeats", "")

    if tr_bed != "":
        tr_bed = f"--tandem-repeats {tr_bed}"

    return tr_bed


def compile_output_list(wildcards):
    platform = units.platform.iloc[0]
    files = {
        "cnv_sv/trgt_genotype": ["vcf.gz"],
        "cnv_sv/sniffles2_call": ["vcf.gz", "vcf.gz.tbi", "snf"],
        "cnv_sv/sawfish_joint_call_single": ["vcf.gz"],
    }
    output_files = [
        f"{prefix}/{sample}_{unit_type}.{suffix}"
        for prefix in files.keys()
        for sample in get_samples(samples)
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform in ["ONT", "PACBIO"]
        for suffix in files[prefix]
    ]

    output_files += [
        f"cnv_sv/sniffles2_joint_call/{sample}.vcf.gz"
        for sample in get_samples(samples)
        for platform in units.loc[(sample,)].platform
        if platform in ["ONT", "PACBIO"]
    ]

    files = {
        "cnv_sv/trgt_plot": [config.get("trgt_plot", {}).get("image", "svg")],
    }
    output_files += [
        f"{prefix}/{sample}_{unit_type}_{locus}.{suffix}"
        for prefix in files.keys()
        for sample in get_samples(samples)
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform in ["ONT", "PACBIO"]
        for locus in get_trgt_loci(wildcards)
        for suffix in files[prefix]
    ]

    files = {
        "cnv_sv/paraphase": ["bam"],
        "cnv_sv/paraphase": [".bam.bai"],
        "cnv_sv/paraphase": ["json"],
    }
    output_files += [
        f"{prefix}/paraphase_{sample}_{unit_type}/{sample}_{unit_type}.paraphase.{suffix}"
        for prefix in files.keys()
        for sample in get_samples(samples)
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform in ["ONT", "PACBIO"]
        for suffix in files[prefix]
    ]

    files = {
        "cnv_sv/paraphase": ["vcf.gz"],
    }
    output_files += [
        f"{prefix}/paraphase_{sample}_{unit_type}/{sample}_{unit_type}_paraphase_vcfs/{sample}_{unit_type}_{gene}.{suffix}"
        for prefix in files.keys()
        for sample in get_samples(samples)
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform in ["ONT", "PACBIO"]
        for gene in config.get("paraphase", {}).get("genes", "")
        for suffix in files[prefix]
    ]

    files = {
        "cnv_sv/cnvkit_call": ["pathology.loh.cns"],
        "cnv_sv/cnvkit_diagram": ["pdf"],
        "cnv_sv/cnvkit_scatter": ["png"],
        "cnv_sv/cnvkit_vcf": ["pathology.vcf.gz"],
        "cnv_sv/cnvpytor": ["vcf.gz"],
        "cnv_sv/cnvpytor": ["manhattan.global.0000.png"],
        "cnv_sv/expansionhunter": ["vcf.gz"],
        "cnv_sv/gatk_vcf": ["pathology.vcf.gz"],
        "cnv_sv/svdb_merge": ["no_tc.merged.vcf.gz", "pathology.merged.vcf.gz"],
        "cnv_sv/svdb_query": ["no_tc.svdb_query.vcf.gz", "pathology.svdb_query.vcf.gz"],
        "cnv_sv/exomedepth_call": ["txt", "RData"],
        "cnv_sv/pindel_vcf": ["no_tc.vcf.gz"],
        "cnv_sv/tiddit": ["vcf.gz"],
        "cnv_sv/scanitd": ["vcf"],
        # "cnv_sv/melt": ["vcf.gz"],
    }
    output_files += [
        "%s/%s_%s.%s" % (prefix, sample, unit_type, suffix)
        for prefix in files.keys()
        for sample in get_samples(samples[pd.isnull(samples["trioid"])])
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform not in ["ONT", "PACBIO"]
        for suffix in files[prefix]
    ]

    files = {
        "cnv_sv/scramble_cluster_analysis": ["MEIs.txt"],
    }
    output_files += [
        "%s/%s_%s_%s" % (prefix, sample, unit_type, suffix)
        for prefix in files.keys()
        for sample in get_samples(samples[pd.isnull(samples["trioid"])])
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform not in ["ONT", "PACBIO"]
        for suffix in files[prefix]
    ]

    files = {
        "cnv_sv/scramble_vcf": ["sorted.vcf.gz"],
    }
    output_files += [
        f"{prefix}/{sample}_{unit_type}.{suffix}"
        for prefix in files.keys()
        for sample in get_samples(samples[pd.isnull(samples["trioid"])])
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform not in ["ONT", "PACBIO"]
        for suffix in files[prefix]
    ]

    output_files += [
        "cnv_sv/reviewer/%s_%s/" % (sample, unit_type)
        for sample in get_samples(samples[pd.isnull(samples["trioid"])])
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform not in ["ONT", "PACBIO"]
    ]
    output_files += [
        "cnv_sv/automap/%s_%s/%s_%s.HomRegions.tsv" % (sample, unit_type, sample, unit_type)
        for sample in get_samples(samples[pd.isnull(samples["trioid"])])
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform not in ["ONT", "PACBIO"]
    ]
    output_files.append(
        [
            "cnv_sv/manta_run_workflow_tn/%s/results/variants/somaticSV.vcf.gz" % (sample)
            for sample in get_samples(samples[pd.isnull(samples["trioid"])])
            for platform in units.loc[(sample,)].platform
            if platform not in ["ONT", "PACBIO"]
        ]
    )
    output_files.append(
        [
            "cnv_sv/manta_run_workflow_t/%s/results/variants/tumorSV.vcf.gz" % (sample)
            for sample in get_samples(samples[pd.isnull(samples["trioid"])])
            for platform in units.loc[(sample,)].platform
            if platform not in ["ONT", "PACBIO"]
        ]
    )
    output_files.append(
        [
            "cnv_sv/manta_run_workflow_n/%s/results/variants/candidateSV.vcf.gz" % (sample)
            for sample in get_samples(samples[pd.isnull(samples["trioid"])])
            for platform in units.loc[(sample,)].platform
            if platform not in ["ONT", "PACBIO"]
        ]
    )
    files = {
        "upd": ["upd_regions.bed", "upd_sites.bed"],
    }
    output_files += [
        "cnv_sv/%s/%s_%s.%s" % (prefix, sample, unit_type, suffix)
        for prefix in files.keys()
        for sample in samples[samples.trio_member == "proband"].index
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform not in ["ONT", "PACBIO"]
        for suffix in files[prefix]
    ]
    output_files += [
        f"cnv_sv/severus_t_only/{sample}_{unit_type}_somatic_sv.vcf"
        for sample in get_samples(samples)
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform in ["ONT", "PACBIO"]
    ]

    output_files += [
        f"cnv_sv/severus_tn/{sample}_T_somatic_sv.vcf"
        for sample in get_samples(samples)
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform in ["ONT", "PACBIO"] and unit_type == "T"
    ]

    files = {
        "cnv_sv/pbsv_discover": ["svsig.gz"],
        "cnv_sv/pbsv_call": ["vcf"],
    }
    output_files += [
        f"{prefix}/{sample}_{unit_type}.{suffix}"
        for prefix in files.keys()
        for sample in get_samples(samples)
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform in ["ONT", "PACBIO"]
        for suffix in files[prefix]
    ]
    files = {
        "cnv_sv/hificnv": ["vcf.gz"],
        "cnv_sv/hificnv": ["depth.bw"],
        "cnv_sv/hificnv": ["copynum.bedgraph"],
    }
    output_files += [
        f"{prefix}/{sample}_{unit_type}.{suffix}"
        for prefix in files.keys()
        for sample in get_samples(samples)
        for unit_type in get_unit_types(units, sample)
        for platform in units.loc[(sample,)].platform
        if platform in ["ONT", "PACBIO"]
        for suffix in files[prefix]
    ]

    # Since it is not possible to create integration test without a full dataset purecn will not be subjected to integration
    # testing and we can not guarantee that it will work
    # output_files.append(
    #   [
    #       "cnv_sv/purecn_coverage/%s_%s_coverage_loess.txt.gz" % (sample, unit_type)
    #       for sample in get_samples(samples)
    #       for unit_type in get_unit_types(units, sample)
    #   ]
    # )
    # output_files.append(["cnv_sv/purecn/%s_T.csv" % (sample) for sample in get_samples(samples)])

    # Since it is not possible to create integration test without a large dataset SMNCopyNumberCaller will not be subjected to integration
    # testing and we can not guarantee that it will work
    # output_files += [
    #     ""cnv_sv/smn_caller"" % (sample, unit_type)
    #     for sample in get_samples(samples)
    #     for unit_type in get_unit_types(units, sample)
    # ]
    # output_files += [
    #     "cnv_sv/smn_charts/smn_%s_%s.pdf" % (sample, unit_type)
    #     for sample in get_samples(samples)
    #     for unit_type in get_unit_types(units, sample)
    # ]

    # Since it is not possible to create integration test without a large dataset jumble will not be subjected to integration
    # testing and we can not guarantee that it will work
    # output_files += [
    #     "cnv_sv/jumble_vcf/%s_%s.pathology.vcf" % (sample, unit_type)
    #     for sample in get_samples(samples)
    #     for unit_type in get_unit_types(units, sample)
    # ]
    # output_files += [
    #     "cnv_sv/jumble_run/%s_%s/%s_%s.jumble_gis.csv" % (sample, unit_type, sample, unit_type)
    #     for sample in get_samples(samples)
    #     for unit_type in get_unit_types(units, sample)
    # ]
    # output_files += [
    #     "cnv_sv/jumblecnv_run/%s_%s/%s_%s.jumble_hrd.csv" % (sample, unit_type, sample, unit_type)
    #     for sample in get_samples(samples)
    #     for unit_type in get_unit_types(units, sample)
    # ]

    # Due to the licensing restrictions we are not make a hydra-genetics docker available for MELT.
    # Therefore an integration test for MELT is not possible.
    # Test output files from MELT are included in the test data, to ensure dowmstream tools can be tested.
    # files = {
    #    "melt": ["ALU.final_comp.vcf", "LINE1.final_comp.vcf", "SVA.final_comp.vcf", HERVK.final_comp.vcf],
    # }
    # output_files += [
    #    "cnv_sv/%s/%s_%s/%s" % (prefix, sample, unit_type, suffix)
    #    for prefix in files.keys()
    #    for sample in get_samples(samples[pd.isnull(samples["trioid"])])
    #    for unit_type in get_unit_types(units, sample)
    #    for suffix in files[prefix]
    # ]

    return output_files
