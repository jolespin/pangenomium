"""Cluster proteins into orthogroups using MMseqs2"""
from __future__ import print_function, division
import sys
import os
import argparse
import gzip
import shutil
from multiprocessing import cpu_count
from loguru import logger
from pyexeggutor import RunShellCommand, format_header
from .. import __version__
from ..utils import setup_directories, setup_logger, print_header, get_protein_cluster_prevalence, get_protein_cluster_sets, generate_upsetplot

def parse_input(input_path, directories):
    """Parse input as either single FASTA or list of FASTAs, autodetecting format
    
    Supports:
    - Single protein FASTA file
    - List of protein FASTA files (one per line)
    - stdin for piping
    """
    # Handle stdin
    if input_path == "stdin" or input_path == "-":
        input_handle = sys.stdin
    else:
        if not os.path.exists(input_path):
            raise FileNotFoundError(f"Input file not found: {input_path}")
        input_handle = open(input_path, 'r')
    
    try:
        # Read first line to detect format
        first_line = input_handle.readline().strip()
        
        # Check if first line starts with '>' (FASTA format) or is a filepath
        if first_line.startswith('>'):
            # It's a FASTA file - return the path
            if input_path == "stdin" or input_path == "-":
                # Need to save stdin to a file
                protein_fasta = os.path.join(directories["intermediate"], "stdin_proteins.faa")
                with open(protein_fasta, "w") as f_out:
                    f_out.write(first_line + '\n')
                    f_out.write(input_handle.read())
                return protein_fasta
            else:
                # It's a regular FASTA file
                input_handle.close()
                return input_path
        
        else:
            # It's a list of files - concatenate them
            protein_fasta = os.path.join(directories["intermediate"], "concatenated_proteins.faa")
            
            with open(protein_fasta, "w") as f_out:
                # Process first file
                if first_line:
                    filepath = first_line.strip()
                    if os.path.exists(filepath):
                        if filepath.endswith(".gz"):
                            opener = gzip.open
                            mode = "rt"
                        else:
                            opener = open
                            mode = "r"
                        
                        with opener(filepath, mode) as f_in:
                            for line in f_in:
                                f_out.write(line)
                
                # Process remaining files
                for line in input_handle:
                    filepath = line.strip()
                    if not filepath:
                        continue
                    
                    if not os.path.exists(filepath):
                        logger.warning(f"File not found, skipping: {filepath}")
                        continue
                    
                    if filepath.endswith(".gz"):
                        opener = gzip.open
                        mode = "rt"
                    else:
                        opener = open
                        mode = "r"
                    
                    with opener(filepath, mode) as f_in:
                        for line in f_in:
                            f_out.write(line)
            
            return protein_fasta
    
    finally:
        if input_handle != sys.stdin:
            input_handle.close()

def register_parser(subparsers):
    """Register the cluster-proteins subcommand parser"""
    parser = subparsers.add_parser(
        'cluster-proteins',
        help='Cluster proteins into orthogroups using MMseqs2',
        description='Cluster proteins into orthogroups based on sequence similarity',
        formatter_class=argparse.RawTextHelpFormatter
    )
    
    # I/O arguments
    parser_io = parser.add_argument_group('I/O arguments')
    parser_io.add_argument(
        "-i", "--input",
        type=str,
        default="stdin",
        help="Input: protein FASTA file OR list of protein FASTA files (one per line) [Default: stdin]"
    )
    parser_io.add_argument("-o", "--output_directory", type=str, default="pangenomium_output/protein_clustering", help="Output directory [Default: pangenomium_output/protein_clustering]")
    parser_io.add_argument("--proteins_to_genomes", type=str, default=None, help="Headerless 2-column TSV mapping protein IDs to genome IDs (optional, recommended). When provided, generates a pangenome prevalence table (genomes × protein clusters). [Default: None]")
    
    # Utility arguments
    parser_utility = parser.add_argument_group('Utility arguments')
    parser_utility.add_argument("--n_threads", type=int, default=1, help="Number of threads [Default: 1]")
    parser_utility.add_argument("--keep_temporary", action="store_true", help="Keep temporary directories (default: remove after completion)")
    
    # MMseqs2 arguments
    parser_mmseqs = parser.add_argument_group('MMseqs2 arguments')
    # Upset plot arguments
    parser_upsetplot = parser.add_argument_group('Upset plot arguments')
    parser_upsetplot.add_argument("--generate_upsetplots", action="store_true", help="Generate UpSet plots for pangenome prevalence tables")
    parser_upsetplot.add_argument("--upsetplot_format", type=str, default="pdf", choices=["pdf", "png", "svg", "eps"], help="UpSet plot format [Default: pdf]")

    parser_mmseqs.add_argument("-P", "--protein_clustering_algorithm", type=str, default="mmseqs-cluster", choices=["mmseqs-cluster", "mmseqs-linclust"], help="Clustering algorithm [Default: mmseqs-cluster]")
    parser_mmseqs.add_argument("-t", "--minimum_identity_threshold", type=float, default=50.0, help="Identity threshold (0-100) [Default: 50.0]")
    parser_mmseqs.add_argument("-c", "--minimum_coverage_threshold", type=float, default=0.8, help="Coverage threshold (0-1) [Default: 0.8]")
    parser_mmseqs.add_argument("--mmseqs2_options", type=str, default="", help="Additional MMseqs2 options")
    
    # Clustering arguments
    parser_clustering = parser.add_argument_group('Clustering arguments')
    parser_clustering.add_argument("--cluster_prefix", type=str, default="SSPC-", help="Cluster prefix [Default: 'SSPC-']")
    parser_clustering.add_argument("--cluster_suffix", type=str, default="", help="Cluster suffix [Default: '']")
    parser_clustering.add_argument("--cluster_prefix_zfill", type=int, default=0, help="Prefix zfill [Default: 0]")
    parser_clustering.add_argument("--cluster_label_mode", type=str, default="md5", choices=["numeric", "random", "pseudo-random", "md5", "nodes"], help="Label mode [Default: md5]")
    parser_clustering.add_argument("--no_singletons", action="store_true", help="Exclude singletons")
    parser_clustering.add_argument("--identifiers", type=str, help="Identifiers file")
    
    # Set the function to call
    parser.set_defaults(func=run)
    
    return parser

def run(args):
    """Execute cluster-proteins command"""
    
    if args.n_threads == -1:
        args.n_threads = cpu_count()
    
    # Setup directories with command-specific subdirectory
    directories = setup_directories(args.output_directory, subdirectory="protein_clustering")
    
    # Create additional output subdirectories
    os.makedirs(os.path.join(directories["output"], "serialization"), exist_ok=True)
    os.makedirs(os.path.join(directories["output"], "representatives"), exist_ok=True)
    
    # Setup logger
    setup_logger(directories["log"], "cluster_proteins.log")
    
    # Print info
    logger.info("="*80)
    logger.info("pangenomium cluster-proteins")
    logger.info("="*80)
    print_header(
        version=__version__,
        n_jobs=args.n_threads,
        additional_info={
            "Algorithm": args.protein_clustering_algorithm,
            "Identity threshold": f"{args.minimum_identity_threshold}%",
            "Coverage threshold": args.minimum_coverage_threshold,
        }
    )
    
    # Parse input
    logger.info("-"*80)
    logger.info("Parsing input")
    logger.info("-"*80)
    input_source = "stdin" if args.input in ["stdin", "-"] else args.input
    logger.info(f"Input source: {input_source}")
    
    protein_fasta = parse_input(args.input, directories)
    logger.info(f"Protein file: {protein_fasta}")
    logger.info("")
    
    # ====================
    # Step 1: Run MMseqs2
    # ====================
    logger.info("="*80)
    logger.info("Step 1: Running MMseqs2")
    logger.info("="*80)
    
    mmseqs_prefix = os.path.join(directories["intermediate"], "mmseqs2")
    protein_edgelist = os.path.join(directories["intermediate"], "protein_edgelist.tsv")
    
    algorithm = "easy-cluster" if args.protein_clustering_algorithm == "mmseqs-cluster" else "easy-linclust"
    
    cmd = [
        "mmseqs", algorithm,
        protein_fasta,
        mmseqs_prefix,
        directories["tmp"],
        "--threads", str(args.n_threads),
        "--min-seq-id", str(args.minimum_identity_threshold / 100),
        "-c", str(args.minimum_coverage_threshold),
        "--cov-mode", "1",
    ]
    
    if args.mmseqs2_options:
        cmd.append(args.mmseqs2_options)
    
    cmd.extend([
        "&&",
        "mv", f"{mmseqs_prefix}_cluster.tsv", protein_edgelist,
        "&&",
        "rm", "-rf",
        f"{mmseqs_prefix}_all_seqs.fasta",
        f"{mmseqs_prefix}_rep_seq.fasta",
    ])
    
    # Execute
    step = RunShellCommand(
        command=cmd,
        name="mmseqs2",
        validate_output_filepaths=[protein_edgelist]
    ).run()
    step.check_status()
    logger.info("")
    
    # ========================
    # Step 2: Compile clusters
    # ========================
    logger.info("="*80)
    logger.info("Step 2: Compiling protein clusters")
    logger.info("="*80)
    
    protein_clusters = os.path.join(directories["output"], "protein_clusters.tsv.gz")
    
    cmd = [
        "edgelist-to-clusters.py",
        "-i", protein_edgelist,
        "-o", protein_clusters,
        "--cluster_prefix", args.cluster_prefix,
        "--cluster_prefix_zfill", str(args.cluster_prefix_zfill),
        "--cluster_label_mode", args.cluster_label_mode,
        "-g", os.path.join(directories["output"], "serialization", "protein_clusters.graph.pkl.gz"),
        "-d", os.path.join(directories["output"], "serialization", "protein_clusters.dict.pkl.gz"),
        "-r", os.path.join(directories["output"], "representatives", "protein_representatives.tsv.gz"),
    ]
    
    # Only add cluster_suffix if non-empty
    if args.cluster_suffix:
        cmd.extend(["--cluster_suffix", args.cluster_suffix])
    
    if args.no_singletons:
        cmd.append("--no_singletons")
    
    if args.identifiers:
        cmd.extend(["--identifiers", args.identifiers])
    
    # Execute
    step = RunShellCommand(
        command=cmd,
        name="compile",
        validate_output_filepaths=[protein_clusters]
    ).run()
    step.check_status()
    logger.info("")

    # ====================================
    # Step 3: Generate pangenome prevalence table
    # ====================================
    if args.proteins_to_genomes:
        import pandas as pd

        logger.info("="*80)
        logger.info("Step 3: Generating pangenome prevalence table")
        logger.info("="*80)

        logger.info(f"Loading protein-to-genome mapping: {args.proteins_to_genomes}")
        df_mapping = pd.read_csv(args.proteins_to_genomes, sep="\t", header=None, names=["id_protein", "id_genome"])
        logger.info(f"  Proteins with genome mapping: {len(df_mapping):,}")
        logger.info(f"  Genomes: {df_mapping['id_genome'].nunique():,}")

        logger.info(f"Loading protein clusters: {protein_clusters}")
        df_clusters = pd.read_csv(protein_clusters, sep="\t", header=None, names=["id_protein", "id_protein_cluster"])
        logger.info(f"  Proteins with cluster assignment: {len(df_clusters):,}")
        logger.info(f"  Protein clusters: {df_clusters['id_protein_cluster'].nunique():,}")

        ids_in_fasta = set(df_clusters["id_protein"])
        ids_in_mapping = set(df_mapping["id_protein"])
        ids_all = sorted(ids_in_fasta | ids_in_mapping)

        df_protein_status = pd.DataFrame({
            "id_protein": ids_all,
            "in_fasta": [id_ in ids_in_fasta for id_ in ids_all],
            "in_genome_mapping": [id_ in ids_in_mapping for id_ in ids_all],
            "in_both": [id_ in ids_in_fasta and id_ in ids_in_mapping for id_ in ids_all],
        })

        protein_status_file = os.path.join(directories["output"], "protein_status.tsv.gz")
        df_protein_status.to_csv(protein_status_file, sep="\t", index=False)

        n_in_both = df_protein_status["in_both"].sum()
        n_only_in_fasta = df_protein_status["in_fasta"].sum() - n_in_both
        n_only_in_mapping = df_protein_status["in_genome_mapping"].sum() - n_in_both

        logger.info(f"  Protein status written: {protein_status_file}")
        logger.info(f"  Total unique protein IDs: {len(ids_all):,}")
        logger.info(f"  In both FASTA and genome mapping: {n_in_both:,}")
        if n_only_in_mapping > 0:
            logger.warning(f"  {n_only_in_mapping:,} proteins in genome mapping but not in FASTA (excluded from prevalence table)")
        if n_only_in_fasta > 0:
            logger.warning(f"  {n_only_in_fasta:,} proteins in FASTA but not in genome mapping (excluded from prevalence table)")

        if n_in_both == 0:
            logger.error("  No protein IDs overlap between genome mapping and clustered FASTA. Cannot build prevalence table.")
            return 1

        df_merged = pd.merge(df_mapping, df_clusters, on="id_protein", how="inner")

        df_prevalence = get_protein_cluster_prevalence(df_merged[["id_genome", "id_protein", "id_protein_cluster"]])
        df_prevalence_boolean = df_prevalence > 0

        pangenome_prevalence_table = os.path.join(directories["output"], "pangenome_prevalence_table.tsv.gz")
        df_prevalence_boolean.to_csv(pangenome_prevalence_table, sep="\t")
        logger.info(f"  Pangenome prevalence table written: {pangenome_prevalence_table}")
        logger.info(f"  Shape: {df_prevalence_boolean.shape[0]} genomes × {df_prevalence_boolean.shape[1]} protein clusters")

        df_protein_cluster_sets = get_protein_cluster_sets(df_prevalence)
        protein_cluster_sets_file = os.path.join(directories["output"], "protein_cluster_sets.tsv.gz")
        df_protein_cluster_sets.to_csv(protein_cluster_sets_file, sep="\t")
        logger.info(f"  Protein cluster sets written: {protein_cluster_sets_file}")
        logger.info(f"  Genome sets: {len(df_protein_cluster_sets)}")

        if args.generate_upsetplots:
            upsetplots_dir = os.path.join(directories["output"], "pangenome_upsetplots")
            os.makedirs(upsetplots_dir, exist_ok=True)
            upsetplot_filepath = os.path.join(upsetplots_dir, f"pangenome_prevalence_table.{args.upsetplot_format}")
            result = generate_upsetplot(df_prevalence, upsetplot_filepath)
            if result:
                logger.info(f"  UpSet plot written: {upsetplot_filepath}")

        logger.info("")

    # Cleanup intermediate files
    if not args.keep_temporary:
        concatenated_fasta = os.path.join(directories["intermediate"], "concatenated_proteins.faa")
        if os.path.exists(concatenated_fasta):
            logger.info(f"Removing intermediate file: {concatenated_fasta}")
            os.remove(concatenated_fasta)

        if os.path.exists(protein_edgelist):
            logger.info(f"Gzipping intermediate file: {protein_edgelist}")
            with open(protein_edgelist, 'rb') as f_in:
                with gzip.open(protein_edgelist + '.gz', 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
            os.remove(protein_edgelist)

    # Cleanup temporary directories
    if not args.keep_temporary and os.path.exists(directories["tmp"]):
        logger.info("Removing temporary directory: {}".format(directories["tmp"]))
        shutil.rmtree(directories["tmp"], ignore_errors=True)

    logger.info("="*80)
    logger.info("Complete")
    logger.info("="*80)
    return 0
