# ============================================================================
# Dengue Phylogenomic and Phylogeographic Pipeline
# ============================================================================
# This pipeline processes dengue genomic data through:
# 1. Data acquisition from GenBank and GISAID
# 2. Data cleaning, filtering, and quality control
# 3. Serotype and genotype classification
# 4. Sequence alignment and region extraction
# 5. Subsampling and phylogenetic inference (ML + time-calibration)
# 6. Iterative outlier removal and tree pruning
# 7. Phylogeographic analysis (mugration)
# 8. Auspice visualization preparation
# 9. Transmission lineage extraction (Fertree)
# 10. BEAST phylodynamic analysis
# ============================================================================

import csv
import pandas as pd
import glob
import os
import sys
import yaml
import logging

# Load configuration
configfile: "config/config_dengue.yaml"

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

def get_max_date(infoTbl):
    """
    Reads a CSV file and returns the maximum decimal date from the 'date' column.
    
    Parameters:
        infoTbl (str): Path to the CSV file.
    
    Returns:
        str or None: The maximum date as a string (e.g., "2020.234") or None if no dates are found.
    """
    max_date = None
    try:
        with open(infoTbl, 'r') as f:
            reader = csv.DictReader(f)
            for row in reader:
                date_str = row.get('date')
                if date_str:
                    try:
                        date = float(date_str)
                        if (max_date is None) or (date > max_date):
                            max_date = date
                    except ValueError:
                        continue
    except FileNotFoundError:
        return None
    
    return str(max_date) if max_date else None


def get_clock_filter(dataset, iteration):
    """Determine clock filter value based on dataset and iteration."""
    if dataset == "main":
        return 3 if iteration == "1" else 0  # Dengue uses 3 IQD for first pass
    else:  # clade/genotype-specific
        return 3 if iteration == "1" else 0


def get_tree_for_pruning(dataset, iteration, major_lineages):
    """Determine which tree to prune based on iteration."""
    if iteration == "1":
        return DIRS["ml_trees"] + f"_{major_lineages}_ml_tree/subsampled_{major_lineages}_cleaned.treefile"
    else:
        prev_iter = str(int(iteration) - 1)
        return DIRS["timetrees_alt"] + f"/timetree_{major_lineages}/iteration_{prev_iter}/tree_pruned.treefile"


def calculate_background_needed(metadata_file, location_file, max_total=2500):
    """
    Calculate how many background sequences needed to reach max_total.
    Reads the metadata and location file to count local sequences,
    then returns the number of background sequences needed.
    """
    import pandas as pd
    
    try:
        # Read metadata
        df = pd.read_csv(metadata_file)
        
        # Read location configuration to determine what counts as "local"
        location_config = pd.read_csv(location_file, strip_white=True)
        location_col = location_config.columns[0]
        locations_of_interest = location_config.iloc[:, 0].tolist()
        
        # Standardize location names to match what the R script does
        locations_of_interest = [str(loc).replace("_", " ").replace("Viet Nam", "Vietnam") 
                                for loc in locations_of_interest]
        
        # Count local sequences
        num_local = df[df[location_col].isin(locations_of_interest)].shape[0]
        
        # Calculate background needed
        background_needed = max(0, max_total - num_local)
        
        logging.info(f"Local sequences: {num_local}, Background needed: {background_needed}")
        
        return background_needed
        
    except Exception as e:
        logging.warning(f"Could not calculate background dynamically: {e}")
        # Fallback to default
        return 1000

def calculate_burnin_states(chain_length, burnin_percent=10):
    """Calculate number of states to discard as burnin."""
    return int(chain_length * (burnin_percent / 100.0))

import math  # Add at top of file with other imports

def calculate_resample_frequency(chain_length, log_every, burnin_percent, target_trees=3000, n_replicates=3):
    """Calculate resample frequency that is a multiple of log_every."""
    states_after_burnin = chain_length * (1 - burnin_percent / 100.0)
    samples_per_rep = states_after_burnin / log_every
    total_samples = samples_per_rep * n_replicates

    raw_resample = (states_after_burnin * n_replicates) / target_trees

    # Round UP to nearest multiple of log_every
    resample = int(math.ceil(raw_resample / log_every) * log_every)

    actual_trees = int(total_samples / (resample / log_every))
    logging.info(f"Target: {target_trees}, Resample: {resample}, Expected trees: {actual_trees}")

    return resample


# ----------------------------------------------------------------------------
# Per-genotype GLM-DTA LogCombiner overrides
# ----------------------------------------------------------------------------
# The default calculate_burnin_states / calculate_resample_frequency assume
# the GLM-DTA chain reached its configured length. Our chains were killed at
# varying completion levels, so per-genotype overrides keep ~2000 trees in
# each combined output instead of the 89 we got with global defaults.
#
# burnin    ~= 10% x min(last_state across the 3 reps)
# resample  tuned to target ~2000 combined trees per genotype
#
# If you extend or re-run a chain to completion, remove that genotype from
# this dict (or update its values) so the global defaults take over again.
# ----------------------------------------------------------------------------

GLM_DTA_COMBINE_OVERRIDES = {
    "1I":  {"burnin":  2077000, "resample":  30000},  # ~21% complete -> ~1870 trees
    "2II": {"burnin":  5045000, "resample":  70000},  # ~51% complete -> ~1950 trees
    "2V":  {"burnin":  9375000, "resample": 130000},  # ~94% complete -> ~1950 trees
    "4I":  {"burnin":  9627000, "resample": 130000},  # ~98% complete -> ~2000 trees
}


def glm_dta_burnin(major_lineages):
    """Per-genotype burnin in states, falling back to the global default."""
    if major_lineages in GLM_DTA_COMBINE_OVERRIDES:
        return GLM_DTA_COMBINE_OVERRIDES[major_lineages]["burnin"]
    return calculate_burnin_states(
        config['beast'].get('glm_dta_chain_length', 100000000),
        config['beast']['burnin_percent']
    )


def glm_dta_resample(major_lineages):
    """Per-genotype resample frequency, falling back to the global default."""
    if major_lineages in GLM_DTA_COMBINE_OVERRIDES:
        return GLM_DTA_COMBINE_OVERRIDES[major_lineages]["resample"]
    return calculate_resample_frequency(
        config['beast'].get('glm_dta_chain_length', 100000000),
        config['beast'].get('glm_dta_log_every', 10000),
        config['beast']['burnin_percent'],
        config['beast'].get('target_combined_trees', 3000)
    )


# ============================================================================
# PATHS AND CONSTANTS
# ============================================================================

# Extract variables from config
serotypes = config['serotypes']
genotypes = config['genotypes']

# Define the mapping of genotypes to serotypes
genotype_serotype_map = config['genotype_serotype_map']

# Directory structure
DIRS = {
    "data": "data",
    "clean_genbank": "results/clean_metadata_and_fasta",
    "clean_gisaid": "results/clean_metadata_and_fasta_gisaid",
    "merged": "results/merged_data",
    "filtered": "results/filter_sequences_SEA",
    "unaligned": "results/Unaligned_output",
    "nextclade": "results/nextclade_output",
    "aligned": "results/Aligned",
    "e_gene": "results/E_gene_Dengue",
    "wg": "results/WG_Dengue",
    "genotypes": "results/major_lineages_specific",
    "subsampled": "results/subsampled",
    "ml_trees": "results/subsampled",
    "timetrees": "results/timetrees",
    "timetrees_alt": "results/timetrees_non_nextstrain",
    "mugration": "results/mugration",
    "tree_events": "results/tree_events",
    "plots": "results/plots",
    "auspice_files": "results/auspice_files",
    "auspice": "auspice",
    "fertree": "results/fertree",
    "beast": "results/beast"
}

logging.info(f"Extracted Genotypes: {genotypes}")

# ============================================================================
# GLOBAL WILDCARD CONSTRAINTS & RULE ORDERING
# ============================================================================

wildcard_constraints:
    major_lineages = r"[A-Za-z0-9]+",
    serotype       = r"Dengue_\d",
    iteration      = r"\d+",
    next_iter      = r"\d+",
    replicate      = r"[123]",
    target         = r"[A-Za-z][A-Za-z_]*"

ruleorder: combine_glm_dta_history_trees > run_beast_dta
ruleorder: combine_glm_dta_history_trees > run_beast_glm_dta
ruleorder: combine_glm_dta_logs          > run_beast_glm_dta
ruleorder: combine_glm_dta_trees         > run_beast_glm_dta

# ============================================================================
# TARGET RULE
# ============================================================================

# Default: only generate XMLs
rule all:
    input:
        # Wait for genotypes to be split
        DIRS["genotypes"] + "/.all_split_complete",
        
        # Request final iteration outputs for all genotypes
        lambda wildcards: expand(
            DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_pruned.fasta",
            major_lineages=get_available_genotypes(wildcards)
        ),
        
        # BEAST XMLs for all replicates (3 per genotype)
        lambda wildcards: expand(
            DIRS["beast"] + "/{major_lineages}/rep{replicate}/{major_lineages}_rep{replicate}.xml",
            major_lineages=get_available_genotypes(wildcards),
            replicate=[1, 2, 3]
        )


# Rule to run BEAST only (existing)
rule run_all_beast:
    input:
        lambda wildcards: expand(
            [
                DIRS["beast"] + "/{major_lineages}/rep{replicate}/lineage_{major_lineages}_rep{replicate}.log",
                DIRS["beast"] + "/{major_lineages}/rep{replicate}/lineage_{major_lineages}_rep{replicate}.trees"
            ],
            major_lineages=get_available_genotypes(wildcards),
            replicate=[1, 2, 3]
        )

# New rule to do BEAST + post-processing
rule process_all_beast:
    input:
        # Combined logs
        lambda wildcards: expand(
            DIRS["beast"] + "/{major_lineages}/combined/lineage_{major_lineages}_combined.log",
            major_lineages=get_available_genotypes(wildcards)
        ),
        # Combined trees
        lambda wildcards: expand(
            DIRS["beast"] + "/{major_lineages}/combined/lineage_{major_lineages}_combined.trees",
            major_lineages=get_available_genotypes(wildcards)
        ),
        # MCC trees
        lambda wildcards: expand(
            DIRS["beast"] + "/{major_lineages}/combined/lineage_{major_lineages}_MCC.tree",
            major_lineages=get_available_genotypes(wildcards)
        )

# Run just one genotype
rule run_beast_genotype:
    input:
        expand(
            [
                DIRS["beast"] + "/{major_lineages}/rep{replicate}/lineage_{major_lineages}_rep{replicate}.log",
                DIRS["beast"] + "/{major_lineages}/rep{replicate}/lineage_{major_lineages}_rep{replicate}.trees"
            ],
            major_lineages=config.get('target_genotype', '2II'),  # Set in config or command line
            replicate=[1, 2, 3]
        )
# ============================================================================
# SECTION 1: DATA ACQUISITION
# ============================================================================

rule acquire_genbank_data:
    """Acquire genomic data and metadata from GenBank using NCBI datasets."""
    output:
        zip = DIRS["data"] + "/genbank_data.zip",
        metadata = DIRS["data"] + "/metadata.tsv",
        fasta = DIRS["data"] + "/ncbi_dataset/data/genomic.fna"
    params:
        date = config['acquisition']['genbank_start_date']
    log:
        "logs/01_acquire_genbank.log"
    message:
        "Acquiring Dengue genomic data from NCBI database"
    conda:
        "config/ncbi_datasets_env.yaml"
    shell:
        """
        datasets download virus genome taxon "Dengue Virus" \
            --filename {output.zip} \
            --released-after {params.date} &> {log}
        
        datasets summary virus genome taxon "Dengue Virus" \
            --released-after {params.date} \
            --as-json-lines | \
            dataformat tsv virus-genome > {output.metadata} 2>> {log}
        
        # Unzip the downloaded data
        unzip -o -d {DIRS[data]} {output.zip}
        """

# ============================================================================
# SECTION 2: DATA CLEANING AND PROCESSING
# ============================================================================

rule process_genbank_data:
    """Clean and filter GenBank metadata and sequences."""
    input:
        script = "code/clean_metadata_and_fasta_general_v2.R",
        metadata = DIRS["data"] + "/metadata.tsv",
        fasta = DIRS["data"] + "/ncbi_dataset/data/genomic.fna"
    output:
        fasta = DIRS["clean_genbank"] + "/Unaligned.fasta",
        info_txt = DIRS["clean_genbank"] + "/infoTbl.txt",
        info_csv = DIRS["clean_genbank"] + "/infoTbl.csv"
    params:
        start_date = config['filtering']['start_date'],
        end_date = config['filtering']['end_date'],
        host = config['filtering']['genbank_host']
    conda:
        "config/r_env.yaml"
    log:
        "logs/02_process_genbank.log"
    message:
        "Processing and cleaning data from NCBI"
    shell:
        """
        Rscript {input.script} \
            --metadata {input.metadata} \
            --fasta {input.fasta} \
            --start_date {params.start_date} \
            --end_date {params.end_date} \
            --host "{params.host}" \
            --outfile_fasta {output.fasta} \
            --outfile_csv {output.info_csv} \
            --outfile_tsv {output.info_txt} \
            > {log} 2>&1
        """


rule process_gisaid_data:
    """Clean and filter GISAID metadata and sequences (optional)."""
    input:
        script = "code/clean_metadata_and_fasta_GISAID_v4_no_year_and_state_only.R",
        metadata = config['input']['gisaid_metadata'],
        fasta = config['input']['gisaid_sequences']
    output:
        fasta = DIRS["clean_gisaid"] + "/Unaligned_gisaid.fasta",
        info_txt = DIRS["clean_gisaid"] + "/infoTbl_gisaid.txt",
        info_csv = DIRS["clean_gisaid"] + "/infoTbl_gisaid.csv"
    params:
        start_date = config['filtering']['start_date'],
        end_date = config['filtering']['end_date'],
        host = config['filtering']['gisaid_host']
    conda:
        "config/r_env.yaml"
    log:
        "logs/03_process_gisaid.log"
    message:
        "Processing and cleaning data from GISAID"
    shell:
        """
        Rscript {input.script} \
            --metadata {input.metadata} \
            --fasta {input.fasta} \
            --start_date {params.start_date} \
            --end_date {params.end_date} \
            --host "{params.host}" \
            --outfile_fasta {output.fasta} \
            --outfile_csv {output.info_csv} \
            --outfile_tsv {output.info_txt} \
            > {log} 2>&1
        """


rule merge_genbank_gisaid:
    """Merge GenBank and GISAID data, removing duplicates."""
    input:
        fasta_genbank = DIRS["clean_genbank"] + "/Unaligned.fasta",
        metadata_genbank = DIRS["clean_genbank"] + "/infoTbl.csv",
        fasta_gisaid = DIRS["clean_gisaid"] + "/Unaligned_gisaid.fasta",
        metadata_gisaid = DIRS["clean_gisaid"] + "/infoTbl_gisaid.csv",
        script = "code/remove_duplicates_genbank_gisaid.R"
    output:
        fasta = DIRS["merged"] + "/merged_sequences.fasta",
        metadata = DIRS["merged"] + "/merged_metadata.csv"
    conda:
        "config/r_env.yaml"
    log:
        "logs/04_merge_data.log"
    message:
        "Merging GenBank and GISAID data, removing duplicates"
    shell:
        """
        Rscript {input.script} \
            --metadata_genbank {input.metadata_genbank} \
            --metadata_gisaid {input.metadata_gisaid} \
            --fasta_genbank {input.fasta_genbank} \
            --fasta_gisaid {input.fasta_gisaid} \
            --outfile_fasta {output.fasta} \
            --outfile_csv {output.metadata} \
            > {log} 2>&1
        """

# ============================================================================
# SECTION 3: GEOGRAPHIC FILTERING AND SEROTYPE SPLITTING
# ============================================================================

rule filter_sea_sequences:
    """Filter sequences from Southeast Asian countries with geocoded data."""
    input:
        script = "code/filter_SEA.R",
        metadata = DIRS["merged"] + "/merged_metadata.csv",
        metadata_vietnam = config['input']['vietnam_metadata'],
        metadata_china = config['input']['china_metadata'],
        fasta = DIRS["merged"] + "/merged_sequences.fasta"
    output:
        fasta = DIRS["filtered"] + "/Unaligned_SEA.fasta",
        csv = DIRS["filtered"] + "/Unaligned_SEA_infoTbl.csv",
        tsv = DIRS["filtered"] + "/Unaligned_SEA_infoTbl.tsv"
    log:
        "logs/05_filter_sea.log"
    conda:
        "config/r_env.yaml"
    message:
        "Filtering sequences from Southeast Asia with geocoded locations"
    shell:
        """
        Rscript {input.script} \
            --metadata {input.metadata} \
            --metadata_vietnam {input.metadata_vietnam} \
            --metadata_china {input.metadata_china} \
            --fasta {input.fasta} \
            --outfile {DIRS[filtered]}/Unaligned_SEA \
            > {log} 2>&1
        """


rule split_by_serotype:
    """Split sequences by serotype and add serotype to sequence names."""
    input:
        script = "code/split_dengue.R",
        metadata = DIRS["filtered"] + "/Unaligned_SEA_infoTbl.csv",
        fasta = DIRS["filtered"] + "/Unaligned_SEA.fasta"
    output:
        fasta = DIRS["unaligned"] + "/Unaligned_{serotype}.fasta",
        csv = DIRS["unaligned"] + "/Unaligned_{serotype}_infoTbl.csv",
        tsv = DIRS["unaligned"] + "/Unaligned_{serotype}_infoTbl.txt"
    conda:
        "config/r_env.yaml"
    log:
        "logs/06_split_serotype_{serotype}.log"
    message:
        "Splitting by serotype and generating serotype-specific metadata"
    shell:
        """
        mkdir -p {DIRS[unaligned]}
        Rscript {input.script} \
            --metadata {input.metadata} \
            --fasta {input.fasta} \
            --outfile {DIRS[unaligned]}/Unaligned_ \
            > {log} 2>&1
        """

# ============================================================================
# SECTION 4: GENOTYPE ASSIGNMENT
# ============================================================================

rule assign_genotype_nextclade:
    """Assign genotype using Nextclade."""
    input:
        dataset = "dengue-lineages-workflow/datasets/{serotype}",
        fasta = DIRS["unaligned"] + "/Unaligned_{serotype}.fasta"
    output:
        csv = DIRS["nextclade"] + "_{serotype}/nextclade.csv"
    params:
        outdir = DIRS["nextclade"] + "_{serotype}/"
    conda:
        "config/nextstrain_all.yaml"
    log:
        "logs/07_nextclade_{serotype}.log"
    message:
        "Assigning genotypes with Nextclade for {wildcards.serotype}"
    shell:
        """
        mkdir -p {params.outdir}
        nextclade run \
            --input-dataset {input.dataset} \
            --output-all={params.outdir} \
            {input.fasta} > {log} 2>&1
        """


rule add_genotype_to_metadata:
    """Add genotype and lineage information to metadata."""
    input:
        script = "code/add_genotype_information_to_metadata.R",
        metadata = DIRS["unaligned"] + "/Unaligned_{serotype}_infoTbl.csv",
        genotype = DIRS["nextclade"] + "_{serotype}/nextclade.csv"
    output:
        csv = DIRS["unaligned"] + "/Unaligned_{serotype}_infoTbl_with_genotype.csv"
    conda:
        "config/r_env.yaml"
    log:
        "logs/08_add_genotype_{serotype}.log"
    message:
        "Adding genotype information to metadata for {wildcards.serotype}"
    shell:
        """
        Rscript {input.script} \
            --metadata {input.metadata} \
            --genotype {input.genotype} \
            --outfile_csv {output.csv} \
            > {log} 2>&1
        """

# ============================================================================
# SECTION 5: SEQUENCE ALIGNMENT AND QC
# ============================================================================

rule align_serotype_sequences:
    """Align sequences using Nextalign with serotype-specific references."""
    input:
        sequences = DIRS["unaligned"] + "/Unaligned_{serotype}.fasta",
        reference = "reference_genomes/reference_{serotype}.fasta",
        genemap = "genemap/genemap_{serotype}.gff"
    output:
        fasta = DIRS["aligned"] + "_{serotype}/nextalign.aligned.fasta"
    log:
        "logs/09_align_{serotype}.log"
    conda:
        "config/alignment.yaml"
    message:
        "Aligning sequences for {wildcards.serotype}"
    shell:
        """
        mkdir -p {DIRS[aligned]}_{wildcards.serotype}/data
        nextalign run \
            {input.sequences} \
            --reference={input.reference} \
            --genemap={input.genemap} \
            --output-fasta={output.fasta} \
            > {log} 2>&1
        """


rule extract_e_gene_and_wg:
    """Extract E gene and whole genome sequences with quality control."""
    input:
        fasta = DIRS["aligned"] + "_{serotype}/nextalign.aligned.fasta"
    output:
        e_gene = DIRS["e_gene"] + "/{serotype}_EG.fasta",
        wg = DIRS["wg"] + "/{serotype}_WG.fasta"
    params:
        wg_threshold = config['filtering']['wg_completeness'],
        eg_threshold = config['filtering']['eg_completeness']
    log:
        "logs/10_extract_regions_{serotype}.log"
    conda:
        "config/r_env.yaml"
    message:
        "Extracting E gene and whole genome for {wildcards.serotype}"
    shell:
        """
        Rscript code/Seperate_EG_and_WG.R \
            --fasta {input.fasta} \
            --WG_threshold {params.wg_threshold} \
            --EG_threshold {params.eg_threshold} \
            --outfile_fasta_eg {output.e_gene} \
            --outfile_fasta_wg {output.wg} \
            > {log} 2>&1
        """


rule filter_genotypes_by_abundance:
    """Remove small genotypes based on target country abundance."""
    input:
        script = "code/filter_classification.R",
        metadata = DIRS["unaligned"] + "/Unaligned_{serotype}_infoTbl_with_genotype.csv",
        fasta = DIRS["e_gene"] + "/{serotype}_EG.fasta"
    output:
        fasta = DIRS["e_gene"] + "/{serotype}_EG_filtered.fasta",
        csv = DIRS["unaligned"] + "/Unaligned_{serotype}_infoTbl_with_genotype_filtered.csv"
    params:
        min_count = config['filtering']['min_genotype_count'],
        target = config['filtering']['target_country'],
        classification = "Genotype"
    conda:
        "config/r_env.yaml"
    log:
        "logs/11_filter_genotypes_{serotype}.log"
    message:
        "Filtering small genotypes for {wildcards.serotype}"
    shell:
        """
        Rscript {input.script} \
            --metadata {input.metadata} \
            --fasta {input.fasta} \
            --fasta_outfile {output.fasta} \
            --min_count {params.min_count} \
            --target {params.target} \
            --classification {params.classification} \
            --csv_outfile {output.csv} \
            > {log} 2>&1
        """

# ============================================================================
# SECTION 6: GENOTYPE-SPECIFIC PROCESSING
# ============================================================================

rule split_by_genotype:
    """Partition sequences by genotype/major lineage for each serotype."""
    input:
        metadata = DIRS["unaligned"] + "/Unaligned_{serotype}_infoTbl_with_genotype_filtered.csv",
        fasta = DIRS["e_gene"] + "/{serotype}_EG_filtered.fasta"
    output:
        marker = touch(DIRS["genotypes"] + "/.{serotype}_genotypes_split.done")
    params:
        outfile = DIRS["genotypes"] + "/"
    conda:
        "config/r_env.yaml"
    log:
        "logs/12_split_genotypes_{serotype}.log"
    shell:
        """
        Rscript code/split_genotype.r \
            --metadata {input.metadata} \
            --fasta {input.fasta} \
            --outfile {params.outfile} \
            > {log} 2>&1
        """


# Checkpoint to dynamically find which genotype files actually exist
checkpoint genotypes_split:
    input:
        expand(DIRS["genotypes"] + "/.{serotype}_genotypes_split.done", serotype=serotypes)
    output:
        touch(DIRS["genotypes"] + "/.all_split_complete")


def get_available_genotypes(wildcards):
    """Return list of genotypes that actually exist after splitting."""
    import glob
    import os
    
    # Wait for checkpoint to complete
    checkpoints.genotypes_split.get()
    
    # Find all genotype fasta files that were created
    fasta_files = glob.glob(os.path.join(DIRS["genotypes"], "*.fasta"))
    
    # Extract genotype names from filenames
    available_genotypes = [os.path.basename(f).replace(".fasta", "") for f in fasta_files]
    
    return available_genotypes


rule subsample_sequences:
    """Subsample sequences for phylogenetic analysis."""
    input:
        fasta = DIRS["genotypes"] + "/{major_lineages}.fasta",
        metadata = DIRS["genotypes"] + "/{major_lineages}_infoTbl.csv",
        location_local = config['subsampling']['location_file']
    output:
        fasta = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}.fasta",
        csv = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}_infoTbl.csv"
    params:
        number_local = config['subsampling']['number_local'],
        max_total = config['subsampling'].get('max_total', 2500),
        number_background = lambda wildcards, input: calculate_background_needed(
            input.metadata, 
            input.location_local,
            config['subsampling'].get('max_total', 2500)
        ),
        time_interval = config['subsampling']['time_interval'],
        sampling_method = config['subsampling']['method'],
        outfile_fasta_csv = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}",
        outfile_plots = DIRS["subsampled"] + "_{major_lineages}/{major_lineages}_"
    log:
        "logs/13_subsample_{major_lineages}.log"
    conda:
        "config/r_env.yaml"
    message:
        "Subsampling sequences for {wildcards.major_lineages} (max {params.max_total} total)"
    shell:
        """
        Rscript code/subsampler_genotype.R \
            --metadata {input.metadata} \
            --fasta {input.fasta} \
            --time_interval {params.time_interval} \
            --location_local {input.location_local} \
            --number_sequences_local {params.number_local} \
            --number_sequences_background {params.number_background} \
            --sampling_method {params.sampling_method} \
            --outfile_plots {params.outfile_plots} \
            --outfile_fasta_csv {params.outfile_fasta_csv} \
            > {log} 2>&1
        """


rule reformat_for_phylogenetics:
    """Reformat sequences and metadata for IQ-TREE and TreeTime."""
    input:
        fasta = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}.fasta",
        metadata = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}_infoTbl.csv"
    output:
        fasta = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}_cleaned.fasta",
        metadata = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}_cleaned_infoTbl.csv"
    conda:
        "config/r_env.yaml"
    log:
        "logs/14_reformat_{major_lineages}.log"
    message:
        "Reformatting for phylogenetics: {wildcards.major_lineages}"
    shell:
        """
        Rscript code/reformatting_iqtree_treetime.R \
            --metadata {input.metadata} \
            --fasta {input.fasta} \
            --output_dir_fasta {output.fasta} \
            --output_dir_csv {output.metadata} \
            > {log} 2>&1
        """

# ============================================================================
# SECTION 7: PHYLOGENETIC INFERENCE (ML + ITERATIVE TREETIME)
# ============================================================================

rule infer_ml_tree:
    """Infer maximum likelihood phylogenetic tree with IQ-TREE."""
    input:
        aln = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}_cleaned.fasta"
    output:
        tree = DIRS["ml_trees"] + "_{major_lineages}_ml_tree/subsampled_{major_lineages}_cleaned.treefile"
    params:
        prefix = DIRS["ml_trees"] + "_{major_lineages}_ml_tree/subsampled_{major_lineages}_cleaned",
        model = config['phylogenetics']['iqtree_model']
    conda:
        "config/iqtree.yaml"
    log:
        "logs/15_iqtree_{major_lineages}.log"
    message:
        "Inferring ML tree for {wildcards.major_lineages}"
    shell:
        """
        iqtree2 -s {input.aln} \
            -m {params.model} \
            -pre {params.prefix} \
            -redo \
            > {log} 2>&1
        """


rule prepare_iteration_1:
    """Prepare inputs for first TreeTime iteration."""
    input:
        sequences = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}_cleaned.fasta",
        tree = DIRS["ml_trees"] + "_{major_lineages}_ml_tree/subsampled_{major_lineages}_cleaned.treefile",
        metadata = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}_cleaned_infoTbl.csv"
    output:
        sequences = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_1/sequences.fasta",
        tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_1/tree.treefile",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_1/metadata.csv"
    shell:
        """
        mkdir -p {DIRS[timetrees_alt]}/timetree_{wildcards.major_lineages}/iteration_1
        cp {input.sequences} {output.sequences}
        cp {input.tree} {output.tree}
        cp {input.metadata} {output.metadata}
        """


rule time_calibrate_tree_treetime:
    """Build time-calibrated tree using TreeTime (iterative outlier removal)."""
    input:
        aln = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/sequences.fasta",
        ml_tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/tree.treefile",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/metadata.csv"
    output:
        tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/timetree.nexus",
        outliers = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/outliers.tsv"
    conda:
        "config/treetime.yaml"
    params:
        clock_filter = lambda wc: get_clock_filter("main", wc.iteration),
        clock_rate = config['phylogenetics']['clock_rate'],
        clock_rate_std = config['phylogenetics']['clock_rate_std'],
        outdir = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}"
    log:
        "logs/17_treetime_{major_lineages}_iter{iteration}.log"
    message:
        "Time-calibrating with TreeTime for {wildcards.major_lineages} (iteration {wildcards.iteration})"
    shell:
        """
        mkdir -p {params.outdir}
        treetime \
            --aln {input.aln} \
            --tree {input.ml_tree} \
            --dates {input.metadata} \
            --clock-filter {params.clock_filter} \
            --outdir {params.outdir} \
            > {log} 2>&1
        
        # Create empty outliers file if it doesn't exist (when clock-filter=0)
        if [ ! -f {output.outliers} ]; then
            echo -e "strain\tdate" > {output.outliers}
        fi
        """

# ============================================================================
# SECTION 8: OUTLIER REMOVAL AND TREE PRUNING
# ============================================================================

rule prune_outliers:
    """Remove temporal outliers from phylogenetic tree."""
    input:
        outliers = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/outliers.tsv",
        tree = lambda wc: get_tree_for_pruning("main", wc.iteration, wc.major_lineages)
    output:
        pruned_tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/tree_pruned.treefile"
    log:
        "logs/18_prune_{major_lineages}_iter{iteration}.log"
    container:
        "docker://evolbioinfo/gotree:v0.2.8b"
    shell:
        """
        # Extract outlier names (skip header)
        tail -n +2 {input.outliers} | cut -f1 > {input.outliers}.list
        
        # Check if there are any outliers to prune
        if [ -s {input.outliers}.list ]; then
            gotree prune \
                -f {input.outliers}.list \
                -i {input.tree} \
                --format newick \
                > {output.pruned_tree} 2> {log}
        else
            # No outliers, just copy the tree
            cp {input.tree} {output.pruned_tree}
            echo "No outliers to prune" > {log}
        fi
        """


rule remove_incongruent_sequences:
    """Update sequences and metadata to match pruned tree (uses original cleaned data)."""
    input:
        aln = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}_cleaned.fasta",
        ml_tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/tree_pruned.treefile",
        metadata = DIRS["subsampled"] + "_{major_lineages}/subsampled_{major_lineages}_cleaned_infoTbl.csv"
    output:
        pruned_fasta = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/filtered_pruned.fasta",
        pruned_csv = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{iteration}/filtered_infoTbl_pruned.csv"
    log:
        "logs/19_remove_incongruent_{major_lineages}_iter{iteration}.log"
    conda:
        "config/r_env.yaml"
    shell:
        """
        Rscript code/remove_incongruent_sequences.R \
            --fasta {input.aln} \
            --tree {input.ml_tree} \
            --metadata {input.metadata} \
            --outfile {DIRS[timetrees_alt]}/timetree_{wildcards.major_lineages}/iteration_{wildcards.iteration}/filtered \
            > {log} 2>&1
        """


rule prepare_next_iteration:
    """Prepare inputs for subsequent TreeTime iterations."""
    input:
        sequences = lambda wc: DIRS["timetrees_alt"] + f"/timetree_{wc.major_lineages}/iteration_{int(wc.next_iter)-1}/filtered_pruned.fasta",
        tree = lambda wc: DIRS["timetrees_alt"] + f"/timetree_{wc.major_lineages}/iteration_{int(wc.next_iter)-1}/tree_pruned.treefile",
        metadata = lambda wc: DIRS["timetrees_alt"] + f"/timetree_{wc.major_lineages}/iteration_{int(wc.next_iter)-1}/filtered_infoTbl_pruned.csv"
    output:
        sequences = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{next_iter}/sequences.fasta",
        tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{next_iter}/tree.treefile",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_{next_iter}/metadata.csv"
    wildcard_constraints:
        next_iter = r"\d+"
    shell:
        """
        mkdir -p {DIRS[timetrees_alt]}/timetree_{wildcards.major_lineages}/iteration_{wildcards.next_iter}
        cp {input.sequences} {output.sequences}
        cp {input.tree} {output.tree}
        cp {input.metadata} {output.metadata}
        """

# ============================================================================
# SECTION 9: AUGUR PIPELINE FOR AUSPICE
# ============================================================================

rule time_calibrate_tree_augur:
    """Build time-calibrated tree using Augur refine (for Auspice)."""
    input:
        aln = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_pruned.fasta",
        ml_tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/tree_pruned.treefile",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        tree = DIRS["timetrees"] + "/timetree_{major_lineages}.tree",
        branch_lengths = DIRS["timetrees"] + "/{major_lineages}_branch_lengths.json"
    conda:
        "config/nextstrain_all.yaml"
    params:
        clock_filter = config['phylogenetics']['clock_filter'],
        clock_rate = config['phylogenetics']['clock_rate'],
        clock_rate_std = config['phylogenetics']['clock_rate_std']
    log:
        "logs/16_treetime_augur_{major_lineages}.log"
    message:
        "Time-calibrating tree for {wildcards.major_lineages} with Augur (post-pruning)"
    shell:
        """
        augur refine \
            --tree {input.ml_tree} \
            --alignment {input.aln} \
            --metadata {input.metadata} \
            --output-tree {output.tree} \
            --output-node-data {output.branch_lengths} \
            --timetree \
            --coalescent opt \
            --date-confidence \
            --clock-filter-iqd 0 \
            --root best \
            > {log} 2>&1
        """


rule infer_mutations:
    """Infer ancestral mutations across the tree."""
    input:
        aln = DIRS["genotypes"] + "/{major_lineages}.fasta",
        time_tree = DIRS["timetrees"] + "/timetree_{major_lineages}.tree"
    output:
        mutations = DIRS["auspice_files"] + "/subsampled_{major_lineages}_cleaned_mutations.json"
    conda:
        "config/nextstrain_all.yaml"
    log:
        "logs/20_mutations_{major_lineages}.log"
    message:
        "Inferring ancestral mutations for {wildcards.major_lineages}"
    shell:
        """
        augur ancestral \
            --tree {input.time_tree} \
            --alignment {input.aln} \
            --output-node-data {output.mutations} \
            --inference joint \
            > {log} 2>&1
        """


rule translate_sequences:
    """Translate nucleotide sequences to amino acids."""
    input:
        mutations = DIRS["auspice_files"] + "/subsampled_{major_lineages}_cleaned_mutations.json",
        time_tree = DIRS["timetrees"] + "/timetree_{major_lineages}.tree",
        ref_genomes = lambda wildcards: f"reference_genomes/reference_{genotype_serotype_map[wildcards.major_lineages]}.gb"
    output:
        amino = DIRS["auspice_files"] + "/aa_muts_{major_lineages}.json"
    conda:
        "config/nextstrain_all.yaml"
    log:
        "logs/21_translation_{major_lineages}.log"
    params:
        genes = "E"
    message:
        "Translating sequences for {wildcards.major_lineages}"
    shell:
        """
        augur translate \
            --tree {input.time_tree} \
            --ancestral-sequences {input.mutations} \
            --reference-sequence {input.ref_genomes} \
            --genes {params.genes} \
            --output {output.amino} \
            > {log} 2>&1
        """

rule discrete_trait_reconstruction:
    """Perform discrete trait reconstruction (mugration) for geographic locations."""
    input:
        time_tree = DIRS["timetrees"] + "/timetree_{major_lineages}.tree",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        traits = DIRS["auspice_files"] + "/traits_{major_lineages}.json"
    conda:
        "config/nextstrain_all.yaml"
    log:
        "logs/22_mugration_augur_{major_lineages}.log"
    message:
        "Performing discrete trait reconstruction for {wildcards.major_lineages}"
    shell:
        """
        augur traits \
            --tree {input.time_tree} \
            --metadata {input.metadata} \
            --columns Country State \
            --confidence \
            --output {output.traits} \
            > {log} 2>&1
        """


rule export_for_auspice:
    """Export data for Auspice visualization."""
    input:
        tree = DIRS["timetrees"] + "/timetree_{major_lineages}.tree",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv",
        branch_lengths = DIRS["timetrees"] + "/{major_lineages}_branch_lengths.json",
        traits = DIRS["auspice_files"] + "/traits_{major_lineages}.json",
        aa_muts = DIRS["auspice_files"] + "/aa_muts_{major_lineages}.json",
        nt_muts = DIRS["auspice_files"] + "/subsampled_{major_lineages}_cleaned_mutations.json",
        auspice_config = "config/auspice_config.json"
    output:
        auspice_json = DIRS["auspice"] + "/dengue_{major_lineages}.json"
    conda:
        "config/nextstrain_all.yaml"
    log:
        "logs/23_export_{major_lineages}.log"
    message:
        "Exporting for Auspice visualization: {wildcards.major_lineages}"
    shell:
        """
        augur export v2 \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --node-data {input.branch_lengths} {input.traits} {input.nt_muts} {input.aa_muts} \
            --auspice-config {input.auspice_config} \
            --output {output.auspice_json} \
            > {log} 2>&1
        """

# ============================================================================
# SECTION 10: PHYLOGEOGRAPHIC ANALYSIS WITH TREETIME
# ============================================================================

rule mugration_country:
    """Perform mugration analysis at country level."""
    input:
        tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/timetree.nexus",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        mugration = DIRS["mugration"] + "/mugration_country_{major_lineages}/annotated_tree.nexus"
    conda:
        "config/treetime.yaml"
    params:
        attribute = "Country"
    log:
        "logs/24_mugration_country_{major_lineages}.log"
    message:
        "Mugration analysis (country) for {wildcards.major_lineages}"
    shell:
        """
        mkdir -p {DIRS[mugration]}/mugration_country_{wildcards.major_lineages}
        treetime mugration \
            --tree {input.tree} \
            --states {input.metadata} \
            --attribute {params.attribute} \
            --outdir {DIRS[mugration]}/mugration_country_{wildcards.major_lineages} \
            > {log} 2>&1
        """


rule mugration_state:
    """Perform mugration analysis at state/province level."""
    input:
        tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/timetree.nexus",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        mugration = DIRS["mugration"] + "/mugration_state_{major_lineages}/annotated_tree.nexus"
    conda:
        "config/treetime.yaml"
    params:
        attribute = "State"
    log:
        "logs/25_mugration_state_{major_lineages}.log"
    message:
        "Mugration analysis (state) for {wildcards.major_lineages}"
    shell:
        """
        mkdir -p {DIRS[mugration]}/mugration_state_{wildcards.major_lineages}
        treetime mugration \
            --tree {input.tree} \
            --states {input.metadata} \
            --attribute {params.attribute} \
            --outdir {DIRS[mugration]}/mugration_state_{wildcards.major_lineages} \
            > {log} 2>&1
        """


rule mugration_continent:
    """Perform mugration analysis at continent level."""
    input:
        tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/timetree.nexus",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        mugration = DIRS["mugration"] + "/mugration_continent_{major_lineages}/annotated_tree.nexus"
    conda:
        "config/treetime.yaml"
    params:
        attribute = "Continent"
    log:
        "logs/26_mugration_continent_{major_lineages}.log"
    message:
        "Mugration analysis (continent) for {wildcards.major_lineages}"
    shell:
        """
        mkdir -p {DIRS[mugration]}/mugration_continent_{wildcards.major_lineages}
        treetime mugration \
            --tree {input.tree} \
            --states {input.metadata} \
            --attribute {params.attribute} \
            --outdir {DIRS[mugration]}/mugration_continent_{wildcards.major_lineages} \
            > {log} 2>&1
        """

# ============================================================================
# SECTION 11: EXTRACT MIGRATION EVENTS
# ============================================================================

rule extract_tree_events_country:
    """Extract import/export events at country level."""
    input:
        tree_file = DIRS["mugration"] + "/mugration_country_{major_lineages}/annotated_tree.nexus",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        events_file = DIRS["tree_events"] + "/{major_lineages}/annotated_tree_events_country.csv"
    conda:
        "config/python.yaml"
    log:
        "logs/27_events_country_{major_lineages}.log"
    shell:
        """
        python code/AncestralChanges.py \
            --input {input.tree_file} \
            --metadata {input.metadata} \
            --output {output.events_file} \
            --trait Country \
            > {log} 2>&1
        """


rule extract_tree_events_state:
    """Extract import/export events at state level."""
    input:
        tree_file = DIRS["mugration"] + "/mugration_state_{major_lineages}/annotated_tree.nexus",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        events_file = DIRS["tree_events"] + "/{major_lineages}/annotated_tree_events_state.csv"
    conda:
        "config/python.yaml"
    log:
        "logs/28_events_state_{major_lineages}.log"
    shell:
        """
        python code/AncestralChanges.py \
            --input {input.tree_file} \
            --metadata {input.metadata} \
            --output {output.events_file} \
            --trait State \
            > {log} 2>&1
        """


rule plot_viral_movements:
    """Plot viral movements on geographic map."""
    input:
        events_file = DIRS["tree_events"] + "/{major_lineages}/annotated_tree_events_country.csv"
    output:
        plot_file = DIRS["plots"] + "/{major_lineages}/viral_movements_map.png"
    conda:
        "config/r_env_maps.yaml"
    log:
        "logs/29_plot_movements_{major_lineages}.log"
    params:
        script = "code/plot_viral_movements.R"
    shell:
        """
        Rscript {params.script} \
            --input {input.events_file} \
            --output {output.plot_file} \
            > {log} 2>&1
        """

# ============================================================================
# SECTION 12: TRANSMISSION LINEAGE EXTRACTION (FERTREE)
# ============================================================================

rule extract_transmission_lineages:
    """Extract transmission lineages using Fertree."""
    input:
        dta_tree = DIRS["mugration"] + "/mugration_continent_{major_lineages}/annotated_tree.nexus",
        infoTbl = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        tl_table = DIRS["fertree"] + "/transmission_lineages_{major_lineages}.tsv"
    conda:
        "config/rust.yaml"
    params:
        spatial_scale = config['fertree']['spatial_scale'],
        location = config['fertree']['target_location'],
        origin_time = lambda wildcards, input: get_max_date(input.infoTbl)
    log:
        "logs/30_fertree_{major_lineages}.log"
    message:
        "Extracting transmission lineages for {wildcards.major_lineages}"
    shell:
        """
        cd fertree
        
        # Checkout specific commit for stability
        # git checkout 5c7947d
        
        # Install if needed
        # cargo install --path . --root "$PWD/../fertree_install"
        
        fertree_bin="$PWD/../fertree_install/bin/fertree"
        cd ..
        
        "$fertree_bin" transmission-lineages \
            -k {params.spatial_scale} \
            -t {params.location} \
            -o {params.origin_time} \
            -i {input.dta_tree} \
            --taxa \
            -n > {output.tl_table} 2> {log}
        """

# ============================================================================
# SECTION 13: BEAST PHYLODYNAMIC ANALYSIS
# ============================================================================

rule remove_tree_annotations:
    """Remove TreeTime annotations from tree for BEAST compatibility."""
    input:
        tree = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/timetree.nexus"
    output:
        cleaned_tree = DIRS["beast"] + "/timetree_{major_lineages}/timetree_no_annotations.nexus"
    log:
        "logs/31_remove_annotations_{major_lineages}.log"
    container:
        "docker://evolbioinfo/gotree:v0.2.8b"
    shell:
        """
        mkdir -p {DIRS[beast]}/timetree_{wildcards.major_lineages}
        gotree comment clear \
            -i {input.tree} \
            --format nexus \
            1> {output.cleaned_tree} 2> {log}
        """


rule combine_taxa_and_tree:
    """Combine taxa block with cleaned tree for BEAST input."""
    input:
        original = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/timetree.nexus",
        cleaned = DIRS["beast"] + "/timetree_{major_lineages}/timetree_no_annotations.nexus"
    output:
        combined = DIRS["beast"] + "/timetree_{major_lineages}/timetree_combined.nexus"
    shell:
        """
        # Remove old Trees block
        sed '/^begin trees;/I, /^end;/I d' {input.original} > tmp_{wildcards.major_lineages}.nexus
        
        # Insert new Trees block
        echo "Begin Trees;" >> tmp_{wildcards.major_lineages}.nexus
        echo -n "Tree tree1= " >> tmp_{wildcards.major_lineages}.nexus
        cat {input.cleaned} >> tmp_{wildcards.major_lineages}.nexus
        echo ";" >> tmp_{wildcards.major_lineages}.nexus
        echo "End;" >> tmp_{wildcards.major_lineages}.nexus
        
        mv tmp_{wildcards.major_lineages}.nexus {output.combined}
        """


rule generate_beast_xml:
    """Generate BEAST XML file from template (3 replicates with different seeds, each in own folder)."""
    input:
        script = "code/xml_parser.py",
        nexus = DIRS["beast"] + "/timetree_{major_lineages}/timetree_combined.nexus",
        template = "beauti_template/template.j2"
    output:
        xml_rep1 = DIRS["beast"] + "/{major_lineages}/rep1/{major_lineages}_rep1.xml",
        xml_rep2 = DIRS["beast"] + "/{major_lineages}/rep2/{major_lineages}_rep2.xml",
        xml_rep3 = DIRS["beast"] + "/{major_lineages}/rep3/{major_lineages}_rep3.xml"
    params:
        chain_length = config['beast']['chain_length'],
        log_every = config['beast']['log_every'],
        rep1_dir = DIRS["beast"] + "/{major_lineages}/rep1",
        rep2_dir = DIRS["beast"] + "/{major_lineages}/rep2",
        rep3_dir = DIRS["beast"] + "/{major_lineages}/rep3"
    conda:
        "config/python_env_beast.yaml"
    log:
        "logs/32_beast_xml_{major_lineages}.log"
    shell:
        """
        # Create directories for each replicate
        mkdir -p {params.rep1_dir}
        mkdir -p {params.rep2_dir}
        mkdir -p {params.rep3_dir}
        
        # Generate replicate 1 (seed 12345)
        python3 {input.script} \
            -n {input.nexus} \
            -o lineage_{wildcards.major_lineages}_rep1 \
            -c {params.chain_length} \
            -l {params.log_every} \
            -f {output.xml_rep1} \
            -p {input.template} \
            --seed 12345 \
            > {log} 2>&1
        
        # Generate replicate 2 (seed 67890)
        python3 {input.script} \
            -n {input.nexus} \
            -o lineage_{wildcards.major_lineages}_rep2 \
            -c {params.chain_length} \
            -l {params.log_every} \
            -f {output.xml_rep2} \
            -p {input.template} \
            --seed 67890 \
            >> {log} 2>&1
        
        # Generate replicate 3 (seed 11111)
        python3 {input.script} \
            -n {input.nexus} \
            -o lineage_{wildcards.major_lineages}_rep3 \
            -c {params.chain_length} \
            -l {params.log_every} \
            -f {output.xml_rep3} \
            -p {input.template} \
            --seed 11111 \
            >> {log} 2>&1
        
        echo "Generated 3 BEAST XMLs for {wildcards.major_lineages}" >> {log}
        echo "Chain length: {params.chain_length}" >> {log}
        echo "Log every: {params.log_every}" >> {log}
        """
        
rule run_beast:
    """Execute BEAST phylodynamic analysis with BEAGLE GPU (per replicate, each in own folder)."""
    input:
        xml = DIRS["beast"] + "/{major_lineages}/rep{replicate}/{major_lineages}_rep{replicate}.xml"
    output:
        log = DIRS["beast"] + "/{major_lineages}/rep{replicate}/lineage_{major_lineages}_rep{replicate}.log",
        trees = DIRS["beast"] + "/{major_lineages}/rep{replicate}/lineage_{major_lineages}_rep{replicate}.trees"
        # Removed checkpoint - not reliably produced
    params:
        beast_jar = config['beast']['beast_jar'],
        beagle_lib = config['beast']['beagle_lib'],
        java_path = config['beast'].get('java_path', 'java'),
        work_dir = DIRS["beast"] + "/{major_lineages}/rep{replicate}",
        memory = config['beast'].get('memory', '16g'),
        beagle_flags = config['beast'].get('beagle_flags', '-beagle_GPU -beagle_double')
    threads: 4
    resources:
        gpu=1
    wildcard_constraints:
        replicate="[123]"
    log:
        "logs/33_run_beast_{major_lineages}_rep{replicate}.log"
    shell:
        """
        # Set library path for BEAGLE
        export LD_LIBRARY_PATH={params.beagle_lib}:$LD_LIBRARY_PATH
        
        # Store the full path to the log file BEFORE changing directories
        LOGFILE=$(pwd)/{log}
        WORKDIR=$(pwd)/{params.work_dir}
        
        # Change to working directory so all BEAST outputs go here
        cd "$WORKDIR"
        
        echo "Starting BEAST for {wildcards.major_lineages} replicate {wildcards.replicate}" > "$LOGFILE"
        echo "Working directory: $(pwd)" >> "$LOGFILE"
        echo "Using seed from XML file" >> "$LOGFILE"
        echo "BEAGLE library path: {params.beagle_lib}" >> "$LOGFILE"
        echo "" >> "$LOGFILE"
        
        {params.java_path} \
            -Xms{params.memory} \
            -Xmx{params.memory} \
            -Djava.library.path={params.beagle_lib} \
            -jar {params.beast_jar} \
            {params.beagle_flags} \
            -threads {threads} \
            -overwrite \
            $(basename {input.xml}) \
            >> "$LOGFILE" 2>&1
        
        EXIT_CODE=$?
        echo "" >> "$LOGFILE"
        echo "BEAST exit code: $EXIT_CODE" >> "$LOGFILE"
        
        if [ $EXIT_CODE -eq 0 ]; then
            echo "BEAST completed successfully for {wildcards.major_lineages} replicate {wildcards.replicate}" >> "$LOGFILE"
        else
            echo "BEAST FAILED for {wildcards.major_lineages} replicate {wildcards.replicate}" >> "$LOGFILE"
            exit $EXIT_CODE
        fi
        """
        
rule combine_beast_logs:
    """Combine BEAST log files from three replicates using LogCombiner."""
    input:
        log1 = DIRS["beast"] + "/{major_lineages}/rep1/lineage_{major_lineages}_rep1.log",
        log2 = DIRS["beast"] + "/{major_lineages}/rep2/lineage_{major_lineages}_rep2.log",
        log3 = DIRS["beast"] + "/{major_lineages}/rep3/lineage_{major_lineages}_rep3.log"
    output:
        combined = DIRS["beast"] + "/{major_lineages}/combined/lineage_{major_lineages}_combined.log"
    params:
        burnin = lambda wc: calculate_burnin_states(
            config['beast']['chain_length'],
            config['beast']['burnin_percent']
        ),
        resample = lambda wc: calculate_resample_frequency(
    config['beast']['chain_length'],
    config['beast']['log_every'],
    config['beast']['burnin_percent'],
    config['beast']['target_combined_trees']
),
        outdir = DIRS["beast"] + "/{major_lineages}/combined"
    conda:
        "config/beast.yaml"
    log:
        "logs/34_combine_logs_{major_lineages}.log"
    shell:
        """
        mkdir -p {params.outdir}
        
        echo "Combining BEAST logs for {wildcards.major_lineages}" > {log}
        echo "Burnin: {params.burnin} states" >> {log}
        echo "Resample frequency: {params.resample}" >> {log}
        echo "" >> {log}
        
        logcombiner \
            -burnin {params.burnin} \
            -resample {params.resample} \
            {input.log1} \
            {input.log2} \
            {input.log3} \
            {output.combined} \
            >> {log} 2>&1
        
        echo "LogCombiner completed successfully" >> {log}
        """
        
rule combine_beast_trees:
    """Combine BEAST tree files from three replicates using LogCombiner."""
    input:
        trees1 = DIRS["beast"] + "/{major_lineages}/rep1/lineage_{major_lineages}_rep1.trees",
        trees2 = DIRS["beast"] + "/{major_lineages}/rep2/lineage_{major_lineages}_rep2.trees",
        trees3 = DIRS["beast"] + "/{major_lineages}/rep3/lineage_{major_lineages}_rep3.trees"
    output:
        combined = DIRS["beast"] + "/{major_lineages}/combined/lineage_{major_lineages}_combined.trees"
    params:
        burnin = lambda wc: calculate_burnin_states(
            config['beast']['chain_length'],
            config['beast']['burnin_percent']
        ),
        resample = lambda wc: calculate_resample_frequency(
            config['beast']['chain_length'],
            config['beast']['log_every'],
            config['beast']['burnin_percent'],
            config['beast']['target_combined_trees']
        ),
        outdir = DIRS["beast"] + "/{major_lineages}/combined"
    conda:
        "config/beast.yaml"
    log:
        "logs/35_combine_trees_{major_lineages}.log"
    shell:
        """
        mkdir -p {params.outdir}
    
    echo "Combining BEAST trees for {wildcards.major_lineages}" > {log}
    echo "Burnin: {params.burnin} states" >> {log}
    echo "Resample frequency: {params.resample}" >> {log}
    echo "" >> {log}
    
    logcombiner \
        -trees \
        -burnin {params.burnin} \
        -resample {params.resample} \
        {input.trees1} \
        {input.trees2} \
        {input.trees3} \
        {output.combined} \
        >> {log} 2>&1
    
    echo "Tree combination completed successfully" >> {log}
        """
        
rule annotate_mcc_tree:
    """Create Maximum Clade Credibility tree using TreeAnnotator."""
    input:
        trees = DIRS["beast"] + "/{major_lineages}/combined/lineage_{major_lineages}_combined.trees"
    output:
        mcc = DIRS["beast"] + "/{major_lineages}/combined/lineage_{major_lineages}_MCC.tree"
    params:
        treeannotator_jar = config['beast']['treeannotator_jar'],
        heights = config['beast'].get('mcc_heights', 'mean'),
        memory = config['beast'].get('memory', '16g')
    threads: 2
    log:
        "logs/36_treeannotator_{major_lineages}.log"
    shell:
        """
        echo "Creating MCC tree for {wildcards.major_lineages}" > {log}
    echo "Height summary: {params.heights}" >> {log}
    echo "" >> {log}
    
    java -Xmx{params.memory} -cp {params.treeannotator_jar} dr.app.tools.treeannotator.TreeAnnotator \
        -heights {params.heights} \
        -limit 0.5 \
        {input.trees} \
        {output.mcc} \
        >> {log} 2>&1
    
    echo "TreeAnnotator completed successfully" >> {log}
    
    if [ -f {output.mcc} ]; then
        echo "MCC tree created successfully: $(wc -l < {output.mcc}) lines" >> {log}
    else
        echo "ERROR: MCC tree file not created" >> {log}
        exit 1
    fi
        """
# ============================================================================
# SECTION 14: DISCRETE TRAIT ANALYSIS (DTA) WITH EMPIRICAL TREE DISTRIBUTION
# ============================================================================

rule generate_dta_xml:
    input:
        script = "code/xml_parser_dta.py",
        trees = DIRS["beast"] + "/{major_lineages}/combined/lineage_{major_lineages}_combined.trees",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv",
        template = "beauti_template/template_dta.j2"
    output:
        xml = DIRS["beast"] + "/{major_lineages}/dta/{major_lineages}_dta.xml",
        trees_copy = DIRS["beast"] + "/{major_lineages}/dta/lineage_{major_lineages}_combined.trees"
    params:
        chain_length = config['beast'].get('dta_chain_length', 10000000),
        log_every = config['beast'].get('dta_log_every', 1000),
        output_stem = "lineage_{major_lineages}_dta",
        work_dir = DIRS["beast"] + "/{major_lineages}/dta"
    conda:
        "config/python_env_beast.yaml"
    log:
        "logs/37_dta_xml_{major_lineages}.log"
    shell:
        """
        mkdir -p {params.work_dir}
        
        # Copy trees file into DTA working directory so BEAST can find it
        cp {input.trees} {params.work_dir}/lineage_{wildcards.major_lineages}_combined.trees
        
        python3 {input.script} \
            -t {input.trees} \
            -m {input.metadata} \
            -o {params.output_stem} \
            -p {input.template} \
            -c {params.chain_length} \
            -l {params.log_every} \
            --seed 12345 \
            --trees_file_in_xml lineage_{wildcards.major_lineages}_combined.trees \
            -f {output.xml} \
            > {log} 2>&1
        """

rule run_beast_dta:
    input:
        xml = DIRS["beast"] + "/{major_lineages}/dta/{major_lineages}_dta.xml",
        trees = DIRS["beast"] + "/{major_lineages}/dta/lineage_{major_lineages}_combined.trees"
    output:
        log_file = DIRS["beast"] + "/{major_lineages}/dta/lineage_{major_lineages}_dta.log",
        trees_file = DIRS["beast"] + "/{major_lineages}/dta/lineage_{major_lineages}_dta.trees",
        history_trees = DIRS["beast"] + "/{major_lineages}/dta/lineage_{major_lineages}_dta.location.history.trees"
    params:
        beast_jar = config['beast']['beast_jar'],
        beagle_lib = config['beast']['beagle_lib'],
        java_path = config['beast'].get('java_path', 'java'),
        work_dir = DIRS["beast"] + "/{major_lineages}/dta",
        memory = config['beast'].get('memory', '16g'),
        beagle_flags = config['beast'].get('beagle_flags', '-beagle_GPU -beagle_double')
    threads: 4
    resources:
        gpu=1
    log:
        "logs/38_run_beast_dta_{major_lineages}.log"
    shell:
        """
        export LD_LIBRARY_PATH={params.beagle_lib}:$LD_LIBRARY_PATH
        
        LOGFILE=$(pwd)/{log}
        WORKDIR=$(pwd)/{params.work_dir}
        
        cd "$WORKDIR"
        
        echo "Starting BEAST DTA for {wildcards.major_lineages}" > "$LOGFILE"
        echo "Working directory: $(pwd)" >> "$LOGFILE"
        echo "" >> "$LOGFILE"
        
        {params.java_path} \
            -Xms{params.memory} \
            -Xmx{params.memory} \
            -Djava.library.path={params.beagle_lib} \
            -jar {params.beast_jar} \
            {params.beagle_flags} \
            -threads {threads} \
            -overwrite \
            $(basename {input.xml}) \
            >> "$LOGFILE" 2>&1
        
        EXIT_CODE=$?
        echo "" >> "$LOGFILE"
        echo "BEAST DTA exit code: $EXIT_CODE" >> "$LOGFILE"
        
        if [ $EXIT_CODE -ne 0 ]; then
            echo "BEAST DTA FAILED for {wildcards.major_lineages}" >> "$LOGFILE"
            exit $EXIT_CODE
        fi
        """


# Target rule to run DTA for all genotypes
rule run_all_dta:
    input:
        lambda wildcards: expand(
            [
                DIRS["beast"] + "/{major_lineages}/dta/lineage_{major_lineages}_dta.log",
                DIRS["beast"] + "/{major_lineages}/dta/lineage_{major_lineages}_dta.trees",
                DIRS["beast"] + "/{major_lineages}/dta/lineage_{major_lineages}_dta.location.history.trees"
            ],
            major_lineages=get_available_genotypes(wildcards)
        )
        
#start GLM processing of predictors

rule process_glm_predictors_global:
    """Process GLM predictors using ALL locations — VIF done once globally."""
    input:
        script = "code/process_glm_predictors.R",
        shapefile = "climate_data/india_foi_combined_asia.geojson",
        temp_rds = "climate_data/temp_extraction.rds",
        precip_rds = "climate_data/precip_extraction.rds",
        pop_raster = "climate_data/Asia_PPP_2020_adj_v2.tif",
        aridity = "climate_data/ai_v3_yr.tif",
        ndvi = "climate_data/MOD13A3_NDVI.tif",
        evi = "climate_data/MOD13A3_EVI.tif",
        hfp = "climate_data/hfp2022.tif"
    output:
        locations = DIRS["beast"] + "/global_glm_predictors/locations.txt",
        manifest = DIRS["beast"] + "/global_glm_predictors/predictor_manifest.rds"
    params:
        output_dir = DIRS["beast"] + "/global_glm_predictors"
    conda:
        "config/r_env_glm.yaml"
    log:
        "logs/39a_glm_predictors_global.log"
    message:
        "Processing GLM predictors globally (all locations, single VIF)"
    shell:
        """
        Rscript {input.script} \
            --shapefile {input.shapefile} \
            --temperature_rds {input.temp_rds} \
            --precipitation_rds {input.precip_rds} \
            --population_raster {input.pop_raster} \
            --aridity_raster {input.aridity} \
            --ndvi_raster {input.ndvi} \
            --evi_raster {input.evi} \
            --hfp_raster {input.hfp} \
            --output_dir {params.output_dir} \
            > {log} 2>&1
        """


rule subset_glm_predictors:
    """Subset global GLM predictors to genotype-specific locations + compute sample sizes."""
    input:
        script = "code/subset_glm_predictors.R",
        global_locations = DIRS["beast"] + "/global_glm_predictors/locations.txt",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        locations = DIRS["beast"] + "/{major_lineages}/glm_predictors/locations.txt",
        manifest = DIRS["beast"] + "/{major_lineages}/glm_predictors/predictor_manifest.rds"
    params:
        global_dir = DIRS["beast"] + "/global_glm_predictors",
        output_dir = DIRS["beast"] + "/{major_lineages}/glm_predictors"
    conda:
        "config/r_env_glm.yaml"
    log:
        "logs/39b_subset_glm_{major_lineages}.log"
    message:
        "Subsetting GLM predictors for {wildcards.major_lineages}"
    shell:
        """
        Rscript {input.script} \
            --global_dir {params.global_dir} \
            --metadata {input.metadata} \
            --output_dir {params.output_dir} \
            > {log} 2>&1
        """
        
rule run_all_glm_predictors:
    input:
        lambda wildcards: expand(
            DIRS["beast"] + "/{major_lineages}/glm_predictors/locations.txt",
            major_lineages=get_available_genotypes(wildcards)
        )

rule generate_glm_dta_xml:
    input:
        script = "code/xml_parser_glm_dta.py",
        trees = DIRS["beast"] + "/{major_lineages}/combined/lineage_{major_lineages}_combined.trees",
        metadata = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv",
        template = "beauti_template/template_glm_dta.j2",
        predictor_locations = DIRS["beast"] + "/{major_lineages}/glm_predictors/locations.txt",
        predictor_manifest = DIRS["beast"] + "/{major_lineages}/glm_predictors/predictor_manifest.rds"
    output:
        xml_rep1 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep1/lineage_{major_lineages}_glm_dta_rep1.xml",
        xml_rep2 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep2/lineage_{major_lineages}_glm_dta_rep2.xml",
        xml_rep3 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep3/lineage_{major_lineages}_glm_dta_rep3.xml",
        trees_copy_rep1 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep1/lineage_{major_lineages}_combined.trees",
        trees_copy_rep2 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep2/lineage_{major_lineages}_combined.trees",
        trees_copy_rep3 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep3/lineage_{major_lineages}_combined.trees"
    params:
        predictor_dir = DIRS["beast"] + "/{major_lineages}/glm_predictors",
        chain_length = config['beast'].get('glm_dta_chain_length', 100000000),
        log_every    = config['beast'].get('glm_dta_log_every', 10000),
        rep1_dir = DIRS["beast"] + "/{major_lineages}/glm_dta/rep1",
        rep2_dir = DIRS["beast"] + "/{major_lineages}/glm_dta/rep2",
        rep3_dir = DIRS["beast"] + "/{major_lineages}/glm_dta/rep3"
    conda:
        "config/python_env_beast.yaml"
    log:
        "logs/40_glm_dta_xml_{major_lineages}.log"
    shell:
        """
        mkdir -p {params.rep1_dir} {params.rep2_dir} {params.rep3_dir}

        cp {input.trees} {output.trees_copy_rep1}
        cp {input.trees} {output.trees_copy_rep2}
        cp {input.trees} {output.trees_copy_rep3}

        for rep_info in "1 12345 {output.xml_rep1}" "2 67890 {output.xml_rep2}" "3 11111 {output.xml_rep3}"; do
            set -- $rep_info
            REP=$1; SEED=$2; OUT=$3
            python3 {input.script} \
                -t {input.trees} \
                -m {input.metadata} \
                -d {params.predictor_dir} \
                -o lineage_{wildcards.major_lineages}_glm_dta_rep${{REP}} \
                -p {input.template} \
                -c {params.chain_length} \
                -l {params.log_every} \
                --seed $SEED \
                --trees_file_in_xml lineage_{wildcards.major_lineages}_combined.trees \
                -f $OUT \
                >> {log} 2>&1
        done
        """


rule run_beast_glm_dta:
    input:
        xml   = DIRS["beast"] + "/{major_lineages}/glm_dta/rep{replicate}/lineage_{major_lineages}_glm_dta_rep{replicate}.xml",
        trees = DIRS["beast"] + "/{major_lineages}/glm_dta/rep{replicate}/lineage_{major_lineages}_combined.trees"
    output:
        log_file      = DIRS["beast"] + "/{major_lineages}/glm_dta/rep{replicate}/lineage_{major_lineages}_glm_dta_rep{replicate}.log",
        tree_file     = DIRS["beast"] + "/{major_lineages}/glm_dta/rep{replicate}/lineage_{major_lineages}_glm_dta_rep{replicate}.trees",
        history_trees = DIRS["beast"] + "/{major_lineages}/glm_dta/rep{replicate}/lineage_{major_lineages}_glm_dta_rep{replicate}.location.history.trees"
    params:
        beast_jar    = config['beast']['beast_jar'],
        beagle_lib   = config['beast']['beagle_lib'],
        java_path    = config['beast'].get('java_path', 'java'),
        work_dir     = DIRS["beast"] + "/{major_lineages}/glm_dta/rep{replicate}",
        memory       = config['beast'].get('memory', '16g'),
        beagle_flags = config['beast'].get('beagle_flags', '-beagle_GPU -beagle_double')
    threads: 4
    resources:
        gpu = 1
    wildcard_constraints:
        replicate = "[123]"
    log:
        "logs/41_beast_glm_dta_{major_lineages}_rep{replicate}.log"
    shell:
        """
        export LD_LIBRARY_PATH={params.beagle_lib}:$LD_LIBRARY_PATH
        LOGFILE=$(pwd)/{log}
        WORKDIR=$(pwd)/{params.work_dir}
        cd "$WORKDIR"

        echo "Starting BEAST GLM-DTA {wildcards.major_lineages} rep {wildcards.replicate}" > "$LOGFILE"

        {params.java_path} \
            -Xms{params.memory} -Xmx{params.memory} \
            -Djava.library.path={params.beagle_lib} \
            -jar {params.beast_jar} \
            {params.beagle_flags} \
            -threads {threads} \
            -overwrite \
            $(basename {input.xml}) \
            >> "$LOGFILE" 2>&1
        """


rule combine_glm_dta_logs:
    input:
        log1 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep1/lineage_{major_lineages}_glm_dta_rep1.log",
        log2 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep2/lineage_{major_lineages}_glm_dta_rep2.log",
        log3 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep3/lineage_{major_lineages}_glm_dta_rep3.log"
    output:
        combined = DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.log"
    params:
        burnin   = lambda wc: glm_dta_burnin(wc.major_lineages),
        resample = lambda wc: glm_dta_resample(wc.major_lineages),
        outdir   = DIRS["beast"] + "/{major_lineages}/glm_dta/combined"
    conda:
        "config/beast.yaml"
    log:
        "logs/42_combine_glm_dta_logs_{major_lineages}.log"
    shell:
        """
        mkdir -p {params.outdir}
        echo "Combining GLM-DTA logs for {wildcards.major_lineages}" > {log}
        echo "Burnin: {params.burnin} states" >> {log}
        echo "Resample: {params.resample}" >> {log}
        echo "" >> {log}

        logcombiner \
            -burnin {params.burnin} \
            -resample {params.resample} \
            {input.log1} {input.log2} {input.log3} \
            {output.combined} \
            >> {log} 2>&1
        """


rule combine_glm_dta_trees:
    input:
        trees1 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep1/lineage_{major_lineages}_glm_dta_rep1.trees",
        trees2 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep2/lineage_{major_lineages}_glm_dta_rep2.trees",
        trees3 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep3/lineage_{major_lineages}_glm_dta_rep3.trees"
    output:
        combined = DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.trees"
    params:
        burnin   = lambda wc: glm_dta_burnin(wc.major_lineages),
        resample = lambda wc: glm_dta_resample(wc.major_lineages),
        outdir   = DIRS["beast"] + "/{major_lineages}/glm_dta/combined"
    conda:
        "config/beast.yaml"
    log:
        "logs/43_combine_glm_dta_trees_{major_lineages}.log"
    shell:
        r"""
        mkdir -p {params.outdir}

        # ------------------------------------------------------------------
        # Stage 1: sanitise rep .trees files (end-of-file fix).
        # BEAST only writes "End;" on clean exit; killed chains leave the
        # file with a partial last tree or a complete last tree but no End;.
        # ------------------------------------------------------------------
        ensure_terminated() {{
            local F="$1"
            [ -f "$F" ] || return
            if tail -c 100 "$F" | grep -q "^End;"; then return; fi
            local LAST_LINE
            LAST_LINE=$(tail -c 2000000 "$F" | tail -1)
            if [[ "$LAST_LINE" =~ \;[[:space:]]*$ ]]; then
                echo "End;" >> "$F"
                echo "  $F: appended End;" >> {log}
            else
                local LAST
                LAST=$(awk '/^tree STATE_[0-9]+/ && /;[[:space:]]*$/ {{n=NR}} END {{print n}}' "$F")
                head -n "$LAST" "$F" > "$F.tmp" && mv "$F.tmp" "$F"
                echo "End;" >> "$F"
                echo "  $F: truncated to $LAST lines + End;" >> {log}
            fi
        }}

        echo "Combining GLM-DTA trees for {wildcards.major_lineages}" > {log}
        echo "Burnin: {params.burnin} states" >> {log}
        echo "Resample: {params.resample}" >> {log}
        echo "" >> {log}
        echo "Stage 1: sanitising rep files..." >> {log}
        ensure_terminated {input.trees1}
        ensure_terminated {input.trees2}
        ensure_terminated {input.trees3}
        echo "" >> {log}

        # ------------------------------------------------------------------
        # Stage 2: LogCombiner -> raw combined file
        # ------------------------------------------------------------------
        echo "Stage 2: LogCombiner..." >> {log}
        logcombiner -trees \
            -burnin {params.burnin} \
            -resample {params.resample} \
            {input.trees1} {input.trees2} {input.trees3} \
            {output.combined}.raw \
            >> {log} 2>&1

        # ------------------------------------------------------------------
        # Stage 3: validate each combined tree and drop malformed ones.
        # Mid-file corruption (e.g. from BEAST being killed or partially
        # writing during a GPU-driver fallback) can leave individual trees
        # with unbalanced parens or square brackets, or no trailing ';'.
        # LogCombiner passes those through unchanged; TreeAnnotator chokes
        # on them. This drops bad trees but keeps every well-formed one.
        # ------------------------------------------------------------------
        echo "" >> {log}
        echo "Stage 3: per-tree validation..." >> {log}
        python3 - "{output.combined}.raw" "{output.combined}" >> {log} 2>&1 << 'PYEOF'
import sys
src, dst = sys.argv[1], sys.argv[2]
kept = bad = total = 0
with open(src) as fin, open(dst, 'w') as fout:
    for line in fin:
        if line.startswith('tree STATE_'):
            total += 1
            if (line.count('(') == line.count(')')
                and line.count('[') == line.count(']')
                and line.rstrip().endswith(';')):
                fout.write(line)
                kept += 1
            else:
                bad += 1
        else:
            fout.write(line)
print('Validated combined trees: kept %d/%d, dropped %d malformed' % (kept, total, bad))
PYEOF

        rm -f {output.combined}.raw
        """


rule combine_glm_dta_history_trees:
    input:
        h1 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep1/lineage_{major_lineages}_glm_dta_rep1.location.history.trees",
        h2 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep2/lineage_{major_lineages}_glm_dta_rep2.location.history.trees",
        h3 = DIRS["beast"] + "/{major_lineages}/glm_dta/rep3/lineage_{major_lineages}_glm_dta_rep3.location.history.trees"
    output:
        combined = DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.location.history.trees"
    params:
        burnin   = lambda wc: glm_dta_burnin(wc.major_lineages),
        resample = lambda wc: glm_dta_resample(wc.major_lineages),
        outdir   = DIRS["beast"] + "/{major_lineages}/glm_dta/combined"
    conda:
        "config/beast.yaml"
    log:
        "logs/44_combine_glm_dta_history_{major_lineages}.log"
    shell:
        r"""
        mkdir -p {params.outdir}

        # Same 3-stage pipeline as combine_glm_dta_trees:
        # 1. end-of-file sanitisation on each rep
        # 2. LogCombiner into a raw combined file
        # 3. per-tree validation, dropping any malformed tree

        ensure_terminated() {{
            local F="$1"
            [ -f "$F" ] || return
            if tail -c 100 "$F" | grep -q "^End;"; then return; fi
            local LAST_LINE
            LAST_LINE=$(tail -c 2000000 "$F" | tail -1)
            if [[ "$LAST_LINE" =~ \;[[:space:]]*$ ]]; then
                echo "End;" >> "$F"
                echo "  $F: appended End;" >> {log}
            else
                local LAST
                LAST=$(awk '/^tree STATE_[0-9]+/ && /;[[:space:]]*$/ {{n=NR}} END {{print n}}' "$F")
                head -n "$LAST" "$F" > "$F.tmp" && mv "$F.tmp" "$F"
                echo "End;" >> "$F"
                echo "  $F: truncated to $LAST lines + End;" >> {log}
            fi
        }}

        echo "Combining GLM-DTA history trees for {wildcards.major_lineages}" > {log}
        echo "Burnin: {params.burnin} states" >> {log}
        echo "Resample: {params.resample}" >> {log}
        echo "" >> {log}
        echo "Stage 1: sanitising rep files..." >> {log}
        ensure_terminated {input.h1}
        ensure_terminated {input.h2}
        ensure_terminated {input.h3}
        echo "" >> {log}

        echo "Stage 2: LogCombiner..." >> {log}
        logcombiner -trees \
            -burnin {params.burnin} \
            -resample {params.resample} \
            {input.h1} {input.h2} {input.h3} \
            {output.combined}.raw \
            >> {log} 2>&1

        echo "" >> {log}
        echo "Stage 3: per-tree validation..." >> {log}
        python3 - "{output.combined}.raw" "{output.combined}" >> {log} 2>&1 << 'PYEOF'
import sys
src, dst = sys.argv[1], sys.argv[2]
kept = bad = total = 0
with open(src) as fin, open(dst, 'w') as fout:
    for line in fin:
        if line.startswith('tree STATE_'):
            total += 1
            if (line.count('(') == line.count(')')
                and line.count('[') == line.count(']')
                and line.rstrip().endswith(';')):
                fout.write(line)
                kept += 1
            else:
                bad += 1
        else:
            fout.write(line)
print('Validated combined history trees: kept %d/%d, dropped %d malformed' % (kept, total, bad))
PYEOF

        rm -f {output.combined}.raw
        """


rule run_all_glm_dta:
    input:
        lambda wildcards: expand(
            [
                DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.log",
                DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.trees",
                DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.location.history.trees"
            ],
            major_lineages=get_available_genotypes(wildcards)
        )
# ============================================================================
# SECTION 15: FERTREE POSTERIOR EXTRACTION
# ============================================================================

VIETNAM_LOCATIONS = ["Southern_Vietnam", "Northern_Vietnam", "Central_Vietnam"]

rule extract_transmission_lineages_posterior:
    """Run fertree across posterior GLM-DTA trees for introduction distributions."""
    input:
        history_trees = DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.location.history.trees",
        infoTbl = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv",
        wrapper = "code/run_fertree_posterior.sh"
    output:
        posterior_tl = DIRS["fertree"] + "/posterior_introductions_{major_lineages}.tsv"
    params:
        spatial_scale = config['fertree'].get('spatial_scale', 'region'),
        trait_key = config['fertree'].get('trait_key', 'location.states'),
        targets_csv = ",".join(config['fertree'].get('targets', VIETNAM_LOCATIONS)),
        fertree_bin = config['fertree'].get('fertree_bin', 'fertree/fertree_install/bin/fertree'),
        burnin = config['fertree'].get('burnin', 0.1),
        thin = config['fertree'].get('posterior_thin', 200),
        cores = config['fertree'].get('posterior_cores', 4)
    conda:
        "config/rust.yaml"
    log:
        "logs/42_fertree_posterior_{major_lineages}.log"
    message:
        "Extracting introduction distributions from GLM-DTA posterior for {wildcards.major_lineages}"
    shell:
        r"""
        bash {input.wrapper} \
            --trees {input.history_trees} \
            --metadata {input.infoTbl} \
            --trait-key "{params.trait_key}" \
            --targets "{params.targets_csv}" \
            --spatial-scale "{params.spatial_scale}" \
            --output {output.posterior_tl} \
            --burnin {params.burnin} \
            --thin {params.thin} \
            --fertree-bin {params.fertree_bin} \
            --cores {params.cores} \
            > {log} 2>&1
        """
        
rule summarise_introduction_distributions:
    """Summarise posterior introduction distributions across genotypes."""
    input:
        posterior_tls = lambda wildcards: expand(
            DIRS["fertree"] + "/posterior_introductions_{major_lineages}.tsv",
            major_lineages=get_available_genotypes(wildcards)
        ),
        script = "code/summarise_introduction_distributions.R"
    output:
        summary_csv = DIRS["fertree"] + "/posterior_summary/introduction_events_posterior.csv",
        stats = DIRS["fertree"] + "/posterior_summary/posterior_summary_stats.csv",
        plot_bubble = DIRS["fertree"] + "/posterior_summary/plots/bubble_timing_size.png",
        plot_counts = DIRS["fertree"] + "/posterior_summary/plots/introduction_counts.png",
        plot_season = DIRS["fertree"] + "/posterior_summary/plots/introduction_seasonality.png"
    params:
        fertree_dir = DIRS["fertree"],
        genotypes = lambda wildcards: get_available_genotypes(wildcards)
    conda:
        "config/r_env.yaml"
    log:
        "logs/43_summarise_introductions.log"
    script:
        "code/summarise_introduction_distributions.R"
# ============================================================================
# SNAKEMAKE INTERFACE
# ============================================================================

rule run_all_fertree_posterior_glm:
    input:
        lambda wildcards: expand(
            DIRS["fertree"] + "/posterior_introductions_{major_lineages}.tsv",
            major_lineages=get_available_genotypes(wildcards)
        ),
        summary = DIRS["fertree"] + "/posterior_summary/posterior_summary_stats.csv"

rule run_all_fertree_posterior:
    input:
        lambda wildcards: expand(
            DIRS["fertree"] + "/posterior_introductions_{major_lineages}.tsv",
            major_lineages=get_available_genotypes(wildcards)
        ),
        summary = DIRS["fertree"] + "/posterior_summary/posterior_summary_stats.csv"

# ============================================================================
# SECTION 16: MCC FERTREE (single-tree introductions)
# ============================================================================
# Build an MCC summary tree from the combined GLM-DTA posterior, then run
# fertree against it for a quick read on introduction timings + lineage size.
# Use this for fast inspection; for full uncertainty propagation use
# `run_all_fertree_posterior_glm` which runs fertree across all posterior trees.
# ============================================================================

# Genotypes to run MCC-based fertree on. Override on the command line with:
#   --config mcc_fertree_genotypes='["2II","2V"]'
MCC_FERTREE_GENOTYPES = config.get('mcc_fertree_genotypes', ["2II", "2V"])
MCC_FERTREE_TARGETS   = config['fertree'].get('targets', VIETNAM_LOCATIONS)


rule annotate_mcc_glm_dta:
    """MCC summary tree from combined GLM-DTA trees (TreeAnnotator).

    Reads the regular .trees file (NOT the .location.history.trees file).

    Why .trees and not .location.history.trees:
      - .trees has node-level discrete-trait annotations as `location="X"`
        — exactly the form TreeAnnotator expects to summarise into
        `location=`, `location.prob=`, etc. on the MCC.
      - .location.history.trees is the Markov jump output: nodes are
        annotated under the different key `location.states="X"`, and each
        branch carries the full jump-history annotation plus dozens of
        per-state counts and rewards. TreeAnnotator's default trait
        discovery doesn't pick up `location.states`, and the jump-tracking
        annotations overwhelm any summarisation it does manage.
      - fertree separately consumes .location.history.trees because it
        needs the branch-level jump sequences. Two files, two consumers.

    This rule depends on the per-tree validator in combine_glm_dta_trees,
    which drops malformed trees from the combined .trees file. Without
    that validator, TreeAnnotator silently produces an MCC stripped of
    discrete-trait annotations when it hits broken trees in the input —
    which is what caused the original "MCC has no location" symptom.
    """
    input:
        trees = DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.trees"
    output:
        mcc = DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_MCC.tree"
    params:
        treeannotator_jar = config['beast']['treeannotator_jar'],
        heights = config['beast'].get('mcc_heights', 'mean'),
        # 32g is generous for plain .trees input — leaving it in place so the
        # rule still has headroom for large posteriors. Override via
        # config['beast']['mcc_memory'] if needed.
        memory = config['beast'].get('mcc_memory', '32g')
    threads: 2
    log:
        "logs/45_treeannotator_glm_dta_{major_lineages}.log"
    message:
        "Creating GLM-DTA MCC tree (with location annotations) for {wildcards.major_lineages}"
    shell:
        """
        echo "Creating GLM-DTA MCC tree for {wildcards.major_lineages}" > {log}
        echo "Input:  {input.trees}" >> {log}
        echo "Output: {output.mcc}" >> {log}
        echo "Height summary: {params.heights}" >> {log}
        echo "JVM heap: {params.memory}" >> {log}
        echo "" >> {log}

        java -Xmx{params.memory} -cp {params.treeannotator_jar} dr.app.tools.treeannotator.TreeAnnotator \
            -heights {params.heights} \
            -limit 0.5 \
            {input.trees} \
            {output.mcc} \
            >> {log} 2>&1

        if [ -f {output.mcc} ]; then
            echo "MCC tree created: $(wc -l < {output.mcc}) lines" >> {log}
        else
            echo "ERROR: MCC tree not produced" >> {log}
            exit 1
        fi
        """


rule extract_transmission_lineages_mcc:
    """Run fertree on the GLM-DTA MCC tree for a single target location."""
    input:
        mcc_tree = DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_MCC.tree",
        infoTbl  = DIRS["timetrees_alt"] + "/timetree_{major_lineages}/iteration_2/filtered_infoTbl_pruned.csv"
    output:
        tl_table = DIRS["fertree"] + "/mcc_transmission_lineages_{major_lineages}_{target}.tsv"
    conda:
        "config/rust.yaml"
    params:
        spatial_scale = config['fertree'].get('spatial_scale', 'region'),
        fertree_bin   = config['fertree'].get('fertree_bin', 'fertree/fertree_install/bin/fertree'),
        origin_time   = lambda wildcards, input: get_max_date(input.infoTbl)
    log:
        "logs/46_fertree_mcc_{major_lineages}_{target}.log"
    message:
        "fertree on MCC: {wildcards.major_lineages} → {wildcards.target}"
    shell:
        """
        FERTREE_BIN="$(pwd)/{params.fertree_bin}"

        "$FERTREE_BIN" transmission-lineages \
            -k {params.spatial_scale} \
            -t {wildcards.target} \
            -o {params.origin_time} \
            -i {input.mcc_tree} \
            --taxa \
            -n > {output.tl_table} 2> {log}
        """


rule run_mcc_fertree:
    """Target: build GLM-DTA MCC + fertree for configured genotypes × targets.
    Default: 2II and 2V × Southern/Northern/Central Vietnam."""
    input:
        expand(
            DIRS["fertree"] + "/mcc_transmission_lineages_{major_lineages}_{target}.tsv",
            major_lineages = MCC_FERTREE_GENOTYPES,
            target         = MCC_FERTREE_TARGETS
        )


# ============================================================================
# SECTION 17: COMPREHENSIVE GLM-DTA POST-PROCESSING TARGET
# ============================================================================
# One-shot target. For every available genotype, produces:
#   (a) Combined log / trees / location.history.trees   (LogCombiner over reps)
#         -> feeds fertree (posterior or MCC) and your own GLM log analysis
#   (b) MCC summary tree (TreeAnnotator) from combined GLM-DTA trees
#
# All component rules already exist higher up in the Snakefile:
#   - combine_glm_dta_logs           (Section: BEAST post-processing)
#   - combine_glm_dta_trees          (Section: BEAST post-processing)
#   - combine_glm_dta_history_trees  (Section: BEAST post-processing)
#   - annotate_mcc_glm_dta           (Section 16)
#
# This target just fans them out across every available genotype.
# ============================================================================

rule run_glm_dta_complete:
    """Combine the 3 reps + build an MCC tree + run posterior fertree, for ALL available genotypes."""
    input:
        # (a) Combined LogCombiner outputs — your GLM log analysis inputs,
        #     and what fertree (posterior) consumes downstream
        combined_logs    = lambda wc: expand(
            DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.log",
            major_lineages = get_available_genotypes(wc)
        ),
        combined_trees   = lambda wc: expand(
            DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.trees",
            major_lineages = get_available_genotypes(wc)
        ),
        combined_history = lambda wc: expand(
            DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_combined.location.history.trees",
            major_lineages = get_available_genotypes(wc)
        ),
        # (b) MCC tree per genotype (existing annotate_mcc_glm_dta rule)
        mcc_trees        = lambda wc: expand(
            DIRS["beast"] + "/{major_lineages}/glm_dta/combined/lineage_{major_lineages}_glm_dta_MCC.tree",
            major_lineages = get_available_genotypes(wc)
        ),
        # (c) Posterior fertree introductions per genotype, plus the
        #     cross-genotype summary CSVs and plots.
        posterior_tls    = lambda wc: expand(
            DIRS["fertree"] + "/posterior_introductions_{major_lineages}.tsv",
            major_lineages = get_available_genotypes(wc)
        ),
        intro_summary    = DIRS["fertree"] + "/posterior_summary/introduction_events_posterior.csv"
