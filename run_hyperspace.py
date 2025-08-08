'''
hyperspace
ben demaree 2022
run_hyperspace.py: main execution script
'''

# imports
import argparse
import pandas as pd
import numpy as np
import os
import subprocess
import shutil
import toml
import psutil
from resources import compute_intersections, conservation, extract_spacers, find_gene, offtarget_search, output_reports, \
    validate_input
from datetime import datetime
from types import SimpleNamespace

pd.set_option('display.max_colwidth', 100)
pd.set_option('display.max_rows', 100)

test = "test"


def main(task,
         config,
         options=None):
    # get version number from repo file
    with open('VERSION', 'r') as file:
        pipeline_version = file.read().rstrip()

    # ascii art for startup
    ascii_logo = '''
     __                                                                                                 
    |  \                                                                                                
    | $$____   __    __   ______    ______    ______    _______   ______    ______    _______   ______  
    | $$    \ |  \  |  \ /      \  /      \  /      \  /       \ /      \  |      \  /       \ /      \ 
    | $$$$$$$\| $$  | $$|  $$$$$$\|  $$$$$$\|  $$$$$$\|  $$$$$$$|  $$$$$$\  \$$$$$$\|  $$$$$$$|  $$$$$$
    | $$  | $$| $$  | $$| $$  | $$| $$    $$| $$   \$$ \$$    \ | $$  | $$ /      $$| $$      | $$    $$
    | $$  | $$| $$__/ $$| $$__/ $$| $$$$$$$$| $$       _\$$$$$$\| $$__/ $$|  $$$$$$$| $$_____ | $$$$$$$$
    | $$  | $$ \$$    $$| $$    $$ \$$     \| $$      |       $$| $$    $$ \$$    $$ \$$     \ \$$     
     \$$   \$$ _\$$$$$$$| $$$$$$$   \$$$$$$$ \$$       \$$$$$$$ | $$$$$$$   \$$$$$$$  \$$$$$$$  \$$$$$$$
              |  \__| $$| $$                                    | $$                                    
               \$$    $$| $$                                    | $$                                    
                \$$$$$$  \$$                                     \$$                                    
    
    
    hyperspace: an all-in-one toolbox for spacer design and analysis
    oleh krupa 2025, adapted from ben demaree 2023

    
    version: %s
    ''' % pipeline_version

    # setup argument parser
    # define a new class that allows raw text formatting with default value printing
    class RawTextArgumentDefaultsHelpFormatter(argparse.RawTextHelpFormatter,
                                               argparse.ArgumentDefaultsHelpFormatter):
        pass

    parser = argparse.ArgumentParser(description=ascii_logo + '''
    
    See GitHub for full README:
    https://github.com/stxcode/hyperspace-xtid
    
    ''', formatter_class=RawTextArgumentDefaultsHelpFormatter)

    # record start time
    start_time = datetime.now()

    # get the type of task being performed
    args = dict()
    tasks = {'gene': 'design_around_gene', 'promoter': 'design_around_promoter', 'region': 'design_in_region'}
    task = tasks[task]

    # overwrite fields where options are specified for a multi gene list
    if options is not None:
        for k, v in options.items():
            if not pd.isna(v):
                config[f"{k}"] = v

    # Set fixed parameters based on the task
    if task == 'design_around_gene' or task == 'design_around_promoter':
        config['start_coord'] = -1
        config['end_coord'] = -1
        config['coordinates'] = None
        config['transcript_searching'] = 1
        config['sort_order'] = 'tss_dist'
        if task == 'design_around_promoter':
            folder_name = f"{config['gene_name']}_{config['pam']}_{config['genome']}_promoter_{str(start_time).split(' ')[0].replace('-', '')}"
            config['promoter_only'] = True
            config['tss_window'] = config['downstream_bases']
        else:
            folder_name = f"{config['gene_name']}_{config['pam']}_{config['genome']}_gene_{str(start_time).split(' ')[0].replace('-', '')}"
            config['promoter_only'] = False
            config['tss_window'] = -1
            config['promoter_file'] = None
            config['promoter_ot_window'] = None
            config['seed_len'] = None
            config['seed_mm_max'] = None
    else:
        raise ValueError(f"Can only run 'design_around_gene' or 'design_around_promoter' tasks currently")
        config['sort_order'] = 'start_pos'

    args = SimpleNamespace(**config)
    args.task = task
    args.output_directory = os.path.join(args.out_base, folder_name)
    args.annotation_db = 'refseq'
    args.avoid_collisions = False
    args.window_center = -3
    args.window_radius = 5
    args.skip_ot_failed_seqs = False
    args.allow_n_base_snps = True
    args.opencl_type = 'gpu'
    args.opencl_devices = config['devices']
    args.spacer_id_format = 'HS'
    args.win_radius = 10
    args.rna_bulge_max = 0
    args.use_experimental_casoffinder = True

    cpu_loads = psutil.cpu_percent(percpu=True)
    least_busy_cores = sorted(range(len(cpu_loads)), key=lambda i: cpu_loads[i])[:config['cpu_cores']]
    os.sched_setaffinity(0, set(least_busy_cores))
    print(ascii_logo)

    if not os.path.exists(args.output_directory):
        os.makedirs(args.output_directory)

    ########################################################################################################################
    #                                          SET REFERENCE/TEMP FILE LOCATIONS
    ########################################################################################################################
    print(f'Searching in {args.genome}')

    if args.genome == 'hg38':
        # set transcript table path
        if args.annotation_db == 'refseq':
            transcript_table_path = 'refs/hg38/ncbiRefSeqCurated_hg38_240531.txt'
        else:
            raise ValueError("Only refseq annotations are supported")

        # hg38 fasta files, by chromosome
        fasta_dir = 'references/genomes/hg38'
        encode_ccre_bed = 'references/ccre/hg38/GRCh38-cCREs.bed'

        # CpG island
        cpg_filepath = "references/cpg_islands/cpgIslandExt.txt.gz"
        if not os.path.exists('references/cpg_islands'):
            os.makedirs('references/cpg_islands')

        if not os.path.exists(cpg_filepath):
            print("Downloading CpG island data")
            cmd = f"wget  -O {cpg_filepath} http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz"
            result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
            if not result.returncode == 0:
                raise RuntimeError(f"Error downloading CpG island data")

        # check if promoter fa is generated
        if task == 'design_around_promoter':
            promoter_filepath = f"references/promoters/hg38/hg38_promoters.fa"
            if not os.path.exists('references/promoters/hg38'):
                os.makedirs('references/promoters/hg38')

            if not os.path.exists(promoter_filepath):
                print("Extracting promoters from hg38...")
                hg38_path = "references/genomes/hg38/hg38.fa"
                tss_bed_path = f"refs/hg38/tss_6kb.bed"

                # Create a merged BED file to handle overlapping regions while preserving gene names
                merged_bed_path = f"refs/hg38/tss_6kb_merged.bed"

                # Sort and merge overlapping regions, preserving gene names
                print("Merging overlapping regions while preserving gene names...")

                # Sort the BED file and merge overlapping regions, collapsing gene names
                sort_cmd = f"sort -k1,1 -k2,2n {tss_bed_path}"
                # Merge intervals and collapse the gene names from column 4, preserve strand from column 6
                merge_cmd = f"bedtools merge -i stdin -c 4,6 -o collapse,distinct"

                # Combine sort and merge commands
                full_cmd = f"{sort_cmd} | {merge_cmd} > {merged_bed_path}"
                result = subprocess.run(full_cmd, shell=True, capture_output=True, text=True)
                if not result.returncode == 0:
                    raise RuntimeError(f"Error merging overlapping regions: {result.stderr}")

                # Check what the merged file looks like (for debugging)
                print("Checking merged BED file format...")
                with open(merged_bed_path, 'r') as f:
                    for i, line in enumerate(f):
                        print(f"Line {i + 1}: {line.strip()}")
                        if i >= 2:  # Show first 3 lines
                            break

                # Extract sequences from merged regions with gene names
                # Use -name option which will use column 4 as the name
                cmd = f"bedtools getfasta -fi {hg38_path} -bed {merged_bed_path} -name -fo {promoter_filepath}"
                result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
                if not result.returncode == 0:
                    raise RuntimeError(f"Error generating the hg38 promoter fasta file: {result.stderr}")

                # Clean up temporary merged BED file (optional)
                if os.path.exists(merged_bed_path):
                    os.remove(merged_bed_path)

        # genehancer files
        # interactions between genehancer regulatory elements and genes (double elite)
        genehancer_interactions_de_bed = 'references/genehancer_latest/GH_interactions1_doubleElite.bed'
        # enhancers and promoters from genehancer v5.10
        genehancer_bed = 'references/genehancer_latest/GeneHancer.bed'

        # dbsnp bigBed file
        dbsnp_bb = 'references/dbsnp/hg38/dbSnp153Common.bb'

    elif args.genome == 'mm39':
        # set transcript table path
        if args.annotation_db == 'refseq':
            transcript_table_path = 'refs/mm39/ncbiRefSeqCurated_mm39_250716.txt'
        else:
            raise ValueError("Only refseq annotations are supported")
        fasta_dir = 'references/genomes/mm39/'

        # encode candidate cis-regulatory element bed file N/A
        cpg_filepath = None
        encode_ccre_bed = None
        genehancer_interactions_de_bed = None
        genehancer_bed = None
        dbsnp_bb = None


    elif args.genome == 'T2T-MFA8v1.1':
        # set transcript table path
        if args.annotation_db == 'refseq':
            transcript_table_path = None
        else:
            raise ValueError("Only refseq annotations are supported")

        fasta_dir = 'references/genomes/T2T-MFA8v1.1/'

        # encode candidate cis-regulatory element bed file N/A
        cpg_filepath = None
        encode_ccre_bed = None
        genehancer_interactions_de_bed = None
        genehancer_bed = None
        dbsnp_bb = None

    else:
        raise ValueError(f"Unknown genome {args.genome}")

    # create temporary directory
    if not os.path.exists(args.output_directory):
        os.mkdir(args.output_directory)

    temp_dir = os.path.join(args.output_directory, 'temp/')
    args.temp_dir = temp_dir
    try:
        os.makedirs(args.temp_dir)
    except FileExistsError:
        shutil.rmtree(args.temp_dir)
        os.makedirs(args.temp_dir)

    ########################################################################################################################
    #                                                  VALIDATE INPUT
    ########################################################################################################################

    # validate input args
    args = validate_input.validate_args(args)

    ########################################################################################################################
    #                                                   FIND GENES
    ########################################################################################################################

    # get gene information from gene lookup table (with user selection)
    gene_info = find_gene.gene_lookup(args.gene_name,
                                      fasta_dir,
                                      args.transcript_id,
                                      args.coordinates,
                                      transcript_table_path,
                                      args.transcript_searching)

    # validate the selected genomic locus
    gene_info = find_gene.validate_region(gene_info,
                                          args.upstream_bases + len(args.pam) + 20,
                                          args.downstream_bases + len(args.pam) + 20,
                                          args.avoid_collisions,
                                          fasta_dir)

    # define a prefix for all output reports/plots
    prefix = '%s_%s_' % (gene_info.gene_name, args.pam)

    ########################################################################################################################
    #                                                 EXTRACT SPACERS
    ########################################################################################################################

    # get spacer sequences and coordinates from selected gene locus and save to objects
    spacers = extract_spacers.get_spacers(gene_info,
                                          args.genome,
                                          args.pam,
                                          args.spacer_length,
                                          args.sort_order,
                                          args.tss_window,
                                          args.start_coord,
                                          args.end_coord,
                                          args.additional_lengths,
                                          args.promoter_only)

    # check RNA sequence complementarity
    spacers = extract_spacers.check_complementarity(spacers,
                                                    args.scaffold_sequence,
                                                    args.complementarity_min_overlap,
                                                    args.complementarity_gc_fraction)

    # check poly-N stretches
    spacers = extract_spacers.check_poly_n_stretches(spacers)

    ########################################################################################################################
    #                                      INTERSECT SPACERS WITH GENOMIC FEATURES
    ########################################################################################################################

    # create pybedtools objects for spacers and their predicted cut windows
    spacer_bed, spacer_bed_windows = compute_intersections.make_beds(spacers,
                                                                     args.pam,
                                                                     gene_info,
                                                                     args.window_center,
                                                                     args.window_radius)

    # Only perform gene feature check for transcript searching
    if args.transcript_searching == 1:
        # create pybedtools object for gene features
        exon_bed, intron_bed, cds_bed, utr_5_bed, utr_3_bed = compute_intersections.make_gene_feature_beds(gene_info)

        # compute intersections of spacers/cut windows with select genomic elements

        # calculate spacer window size (in bp)
        window_size = 2 * args.window_radius

        # gene features (intron, exon, etc...)
        spacers = compute_intersections.get_intersections_gene(spacers,
                                                               gene_info,
                                                               spacer_bed_windows,
                                                               exon_bed,
                                                               intron_bed,
                                                               cds_bed,
                                                               utr_5_bed,
                                                               utr_3_bed,
                                                               window_size)

    # cpg islands
    if cpg_filepath is not None:
        spacers = compute_intersections.get_intersections_cpg(spacers,
                                                              cpg_filepath)

    # encode candidate cis-regulatory elements (cCREs)
    if encode_ccre_bed is not None:
        spacers, _ = compute_intersections.get_intersections_ccres(spacers,
                                                                   spacer_bed_windows,
                                                                   encode_ccre_bed)
    # genehancer double-elite elements
    # Transcript_searching: only report those with annotated associations to target gene
    # Intergenic_searching: report all hits
    if genehancer_bed is not None:
        spacers, _ = compute_intersections.get_intersections_genehancer(spacers,
                                                                        gene_info,
                                                                        spacer_bed_windows,
                                                                        genehancer_bed,
                                                                        args.transcript_searching,
                                                                        genehancer_interactions_de_bed,
                                                                        genehancer_bed)

    # common sites of variation in dbsnp
    if dbsnp_bb is not None:
        spacers, _ = compute_intersections.get_intersections_dbsnp(spacers,
                                                                   args.pam,
                                                                   gene_info,
                                                                   spacer_bed,
                                                                   dbsnp_bb,
                                                                   temp_dir)

    ########################################################################################################################
    #                                               ANALYZE CONSERVATION
    ########################################################################################################################

    if args.check_conservation:
        if not isinstance(args.conservation_genomes, list):
            cons_genomes = [args.conservation_genomes]
        else:
            cons_genomes = args.conservation_genomes

        for idx, cons_genome in enumerate(cons_genomes):
            print(f"Analyzing conservation in {cons_genome}...\n")

            # Check NHP conservation
            search_window = max(args.upstream_bases, args.downstream_bases) + 100
            spacers = conservation.check_conservation(spacers, cons_genome, idx, args.gene_name, args.pam,
                                                      search_window,
                                                      args.cons_max_mismatches, args.cpu_cores)

    ########################################################################################################################
    #                                       SEARCH FOR OFFTARGETS USING CASOFFINDER
    ########################################################################################################################

    if args.check_ot:
        print(f"\nPerforming off-target analysis with up to {args.mm_search_max}bp mismatches...\n")

        offtarget_search.run_cas_offinder(spacers, args.genome, args.ot_pam, args.casoffinder_path, args.mm_search_max,
                                          args.dna_bulge_max, args.check_trimmed_seq, args.trimmed_seq_len,
                                          args.promoter_only, args.promoter_file, args.promoter_ot_window,
                                          args.seed_len, args.seed_mm_max)

    ########################################################################################################################
    #                                      GENERATE OUTPUT REPORTS AND PLOTS
    ########################################################################################################################

    # create report with pipeline inputs and output metrics
    output_summary = output_reports.summary_report(spacers,
                                                   prefix,
                                                   args,
                                                   gene_info,
                                                   start_time,
                                                   ascii_logo,
                                                   pipeline_version)

    # create excel spreadsheet with spacer metrics
    output_reports.spacer_table(spacers,
                                gene_info,
                                prefix,
                                output_summary,
                                args.output_directory)

    shutil.rmtree(temp_dir, ignore_errors=True)
    print('\nThe pipeline completed successfully!\n')


def generate_multi_input_options(task,
                                 multi_input_file,
                                 config):
    """Generate an 'options' dictionary to overwrite defaults when running multiple genes"""

    # Run hyperspace on each gene in the list that is not skipped
    if task == "gene":
        required_columns = ["skip", "gene_name", "transcript_id"]
    elif task == "promoter":
        required_columns = ["skip", "gene_name", "transcript_id"]
    elif task == "region":
        required_columns = ["skip", "coordinates"]
    else:
        raise ValueError(f"Unrecognized task {task}. Choose one of 'gene', 'promoter', or 'region'")

    # Read the csv file
    df = pd.read_csv(multi_input_file)

    # Check for missing values
    if df.isna().any().any():
        raise ValueError(f"The input file {multi_input_file} cannot contain blank values")

    # Check for required column
    for column in required_columns:
        if column not in df.columns:
            raise ValueError(f"Required column {column} is not present in the multi input file")

    # Skip any genes specified
    df = df[~df['skip']].drop('skip', axis=1)

    # Check that genes and transcripts exist
    if config['genome'] == 'hg38' and "gene_name" in required_columns:
        transcript_table_path = 'refs/hg38/ncbiRefSeqCurated_hg38_240531.txt'
        transcript_df = find_gene.load_transcript_table(transcript_table_path)
        for i, r in df.iterrows():
            if not any(transcript_df['GeneName'] == r['gene_name']):
                raise ValueError(f"Gene name {r['gene_name']} is not present in the transcript table")

            if not any(transcript_df['Transcript_ID'] == r['transcript_id']):
                raise ValueError(f"Transcript {r['transcript_id']} is not present in the transcript table")

    # Convert to a list of dictionaries
    options = [{k: v for k, v in r.to_dict().items() if not pd.isna(v)} for i, r in df.iterrows()]

    return options


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="XTID implementation of hyperspace")
    parser.add_argument("task", type=str, help="Specify one of 'gene', 'promoter', or 'region'")
    parser.add_argument("--multi_input_file", type=str, help="Specify path to gene list csv file", default="")
    args = parser.parse_args()

    # read toml file
    tasks = {'gene': 'design_around_gene', 'promoter': 'design_around_promoter', 'region': 'design_in_region'}
    with open(tasks[args.task] + '.toml', 'r') as file:
        config = toml.load(file)

    # Run hyperspace
    if args.multi_input_file == "":
        # Run hyperspace on one gene
        main(task=args.task, config=config, options=None)

    else:
        # Generate options to overwrite and run for each gene
        options = generate_multi_input_options(task=args.task, multi_input_file=args.multi_input_file, config=config)

        for option in options:
            try:
                main(task=args.task, config=config, options=option)
            except:
                if args.task == "region":
                    print(f"Errors occurred while running hyperspace on region {option['coordinates']}")
                else:
                    print(f"Errors occurred while running hyperspace on gene {option['gene_name']}")
