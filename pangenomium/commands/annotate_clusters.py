"""Annotate protein clusters with functional enrichment analysis"""
from __future__ import print_function, division
import os
import argparse
from collections import Counter
import pandas as pd
import numpy as np
from scipy.stats import hypergeom
from loguru import logger
from tqdm import tqdm
from .. import __version__
from ..utils import (
    setup_directories,
    setup_logger,
    print_header,
    get_protein_cluster_prevalence,
    get_protein_cluster_sets,
)


def register_parser(subparsers):
    parser = subparsers.add_parser(
        "annotate-clusters",
        help="Enrichment analysis of annotations in protein clusters and genome sets",
        description=(
            "Test for over-representation of functional annotations at two levels:\n\n"
            "Protein-cluster level (unit = protein):\n"
            "  Tests whether a cluster's member proteins carry a term more often\n"
            "  than background proteins. Most informative for context annotations\n"
            "  (BGC membership, plasmid, genomic island) rather than homology-based\n"
            "  databases (KEGG, Pfam, COG), where clusters and annotations share\n"
            "  the same similarity signal and p-values reflect cluster size.\n"
            "  Read fraction_in_set_with_annotation and fold_enrichment instead.\n\n"
            "Genome-set level (unit = protein cluster):\n"
            "  Tests whether clusters in a genome-membership pattern carry a term\n"
            "  more often than background clusters. Uses majority-vote cluster\n"
            "  annotations. Avoids pseudoreplication from multi-genome families.\n\n"
            "Both levels use the one-sided hypergeometric test with Benjamini-Hochberg\n"
            "FDR correction applied per database. See guides/annotate-clusters.md for details.\n\n"
            "Input annotation table format (headerless, tab-separated):\n"
            "  <id_protein>\\t<database_name>\\t<annotation>"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )

    parser_io = parser.add_argument_group("I/O arguments")
    parser_io.add_argument(
        "-a", "--annotations",
        type=str,
        required=True,
        help="Annotation table: headerless 3-column TSV [id_protein, database_name, annotation]",
    )
    parser_io.add_argument(
        "-c", "--protein_clusters",
        type=str,
        required=True,
        help="Protein-to-cluster mapping: headerless 2-column TSV [id_protein, id_protein_cluster]",
    )
    parser_io.add_argument(
        "-p", "--proteins_to_genomes",
        type=str,
        default=None,
        help="Protein-to-genome mapping: headerless 2-column TSV [id_protein, id_genome].\n"
             "Required when --level is genome_set or both. [Default: None]",
    )
    parser_io.add_argument(
        "-o", "--output_directory",
        type=str,
        default="pangenomium_output/annotate_clusters",
        help="Output directory [Default: pangenomium_output/annotate_clusters]",
    )

    parser_analysis = parser.add_argument_group("Analysis arguments")
    parser_analysis.add_argument(
        "--level",
        type=str,
        default="both",
        choices=["protein_cluster", "genome_set", "both"],
        help="Enrichment level [Default: both]",
    )
    parser_analysis.add_argument(
        "--background",
        type=str,
        default="annotated",
        choices=["annotated", "all", "custom"],
        help="Background universe definition (built per database):\n"
             "  annotated: units with >=1 annotation in each database (default).\n"
             "    Use for homology-based databases where missing annotation\n"
             "    is missing data, not a negative.\n"
             "  all: every unit in the clustering.\n"
             "    Use for context annotations (plasmid, BGC) where absence\n"
             "    is a real negative.\n"
             "  custom: user-specified protein list (requires --background_proteins).\n"
             "    At genome-set level, background clusters are those with >=1\n"
             "    listed member.\n"
             "[Default: annotated]",
    )
    parser_analysis.add_argument(
        "--background_proteins",
        type=str,
        default=None,
        help="Custom background protein list (one ID per line).\n"
             "Required when --background custom. [Default: None]",
    )
    parser_analysis.add_argument(
        "--cluster_annotation_threshold",
        type=float,
        default=0.5,
        help="Fraction of a cluster's members required to carry a term for the\n"
             "cluster to count as having it (genome-set level only). The fraction\n"
             "is over all members, annotated or not. [Default: 0.5]",
    )
    parser_analysis.add_argument(
        "--minimum_cluster_size",
        type=int,
        default=3,
        help="Minimum background proteins per cluster for protein-cluster level\n"
             "testing [Default: 3]",
    )
    parser_analysis.add_argument(
        "--minimum_genome_set_size",
        type=int,
        default=5,
        help="Minimum background clusters per genome set for genome-set level\n"
             "testing [Default: 5]",
    )
    parser_analysis.add_argument(
        "--fdr_threshold",
        type=float,
        default=0.05,
        help="FDR significance threshold (also used as Tarone filter cutoff)\n"
             "[Default: 0.05]",
    )
    parser_analysis.add_argument(
        "--significant_only",
        action="store_true",
        help="Only output results with FDR <= threshold",
    )
    parser_analysis.add_argument(
        "--genome_set_delimiter",
        type=str,
        default=";",
        help="Delimiter for genome IDs in genome set labels [Default: ;]",
    )
    parser_analysis.add_argument(
        "--genome_set_format",
        type=str,
        default="delimited",
        choices=["delimited", "frozenset"],
        help="Format for genome set IDs in output:\n"
             "  delimited: sorted IDs joined by --genome_set_delimiter (default)\n"
             "  frozenset: Python frozenset representation for easy loading\n"
             "[Default: delimited]",
    )

    parser.set_defaults(func=run)
    return parser


def _load_inputs(args):
    logger.info("Loading annotation table: {}".format(args.annotations))
    df_annotations = pd.read_csv(
        args.annotations, sep="\t", header=None,
        names=["id_protein", "database_name", "annotation"],
    ).drop_duplicates()
    logger.info("  Annotations: {:,}".format(len(df_annotations)))
    logger.info("  Proteins with annotations: {:,}".format(df_annotations["id_protein"].nunique()))
    logger.info("  Databases: {}".format(", ".join(sorted(df_annotations["database_name"].unique()))))

    logger.info("Loading protein-to-cluster mapping: {}".format(args.protein_clusters))
    df_clusters = pd.read_csv(
        args.protein_clusters, sep="\t", header=None,
        names=["id_protein", "id_protein_cluster"],
    )
    logger.info("  Proteins: {:,}".format(len(df_clusters)))
    logger.info("  Protein clusters: {:,}".format(df_clusters["id_protein_cluster"].nunique()))

    ann_proteins = set(df_annotations["id_protein"])
    cluster_proteins = set(df_clusters["id_protein"])
    only_in_ann = ann_proteins - cluster_proteins
    if only_in_ann:
        logger.warning("  {:,} annotated proteins have no cluster assignment (dropped)".format(len(only_in_ann)))
        df_annotations = df_annotations[df_annotations["id_protein"].isin(cluster_proteins)]

    df_proteins_to_genomes = None
    if args.proteins_to_genomes:
        logger.info("Loading protein-to-genome mapping: {}".format(args.proteins_to_genomes))
        df_proteins_to_genomes = pd.read_csv(
            args.proteins_to_genomes, sep="\t", header=None,
            names=["id_protein", "id_genome"],
        )
        logger.info("  Proteins with genome mapping: {:,}".format(len(df_proteins_to_genomes)))
        logger.info("  Genomes: {:,}".format(df_proteins_to_genomes["id_genome"].nunique()))
        only_in_p2g = set(df_proteins_to_genomes["id_protein"]) - cluster_proteins
        if only_in_p2g:
            logger.warning("  {:,} genome-mapped proteins have no cluster assignment".format(len(only_in_p2g)))

    custom_background = None
    if args.background == "custom":
        custom_background = set(pd.read_csv(args.background_proteins, header=None).iloc[:, 0])
        logger.info("Custom background: {:,} proteins".format(len(custom_background)))

    return df_annotations, df_clusters, df_proteins_to_genomes, custom_background


def _label_clusters(df_annotations_db, df_clusters, threshold):
    """Majority-vote cluster annotations for one database.

    A cluster has a term if >= threshold of its members carry the term.
    The fraction is over ALL members (annotated or not).

    Returns DataFrame with columns [id_protein_cluster, annotation].
    """
    df = pd.merge(
        df_annotations_db[["id_protein", "annotation"]],
        df_clusters, on="id_protein", how="inner",
    )
    cluster_sizes = df_clusters.groupby("id_protein_cluster")["id_protein"].nunique()

    counts = (
        df.groupby(["id_protein_cluster", "annotation"])["id_protein"]
        .nunique()
        .reset_index(name="n_with")
    )
    counts["n_total"] = counts["id_protein_cluster"].map(cluster_sizes)
    counts["fraction"] = counts["n_with"] / counts["n_total"]

    return counts[counts["fraction"] >= threshold][["id_protein_cluster", "annotation"]].copy()


def _get_testable_pairs(set_sizes, term_counts, N, alpha):
    """Minimum-p filter: find testable (n, K) pairs and total test count m.

    Returns:
        m: total testable pairs including unobserved (a=0) pairs
        testable_nK: set of (n, K) tuples that pass the filter
    """
    n_values, n_counts = np.unique(set_sizes, return_counts=True)
    K_values, K_counts = np.unique(term_counts, return_counts=True)

    n_grid, K_grid = np.meshgrid(n_values, K_values, indexing="ij")
    p_min = hypergeom.sf(np.minimum(n_grid, K_grid) - 1, N, K_grid, n_grid)
    testable = p_min <= alpha

    m = int((np.outer(n_counts, K_counts) * testable).sum())

    testable_nK = set()
    for i, nv in enumerate(n_values):
        for j, Kv in enumerate(K_values):
            if testable[i, j]:
                testable_nK.add((int(nv), int(Kv)))

    return m, testable_nK


def _benjamini_hochberg(p_values, m):
    """BH FDR correction with explicit total test count.

    Unobserved pairs (a=0) have p=1 and rank after all observed pairs.
    Running BH on observed p-values with the full m gives the same
    result as padding with ones to length m.
    """
    p_values = np.asarray(p_values, dtype=float)
    if p_values.size == 0:
        return p_values
    order = np.argsort(p_values)
    ranks = np.arange(1, p_values.size + 1)
    adjusted = p_values[order] * m / ranks
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    fdr = np.empty_like(adjusted)
    fdr[order] = np.minimum(adjusted, 1.0)
    return fdr


def _compute_enrichment(df_unit_term, unit_to_set, background, min_set_size, fdr_threshold, unit_label):
    """Shared enrichment computation for one database.

    Args:
        df_unit_term: DataFrame with columns [unit_id, annotation].
        unit_to_set: dict mapping unit_id -> set_id.
        background: set of unit_ids in the background.
        min_set_size: minimum n to test a set.
        fdr_threshold: FDR and Tarone filter threshold.
        unit_label: "protein" or "protein_cluster".

    Returns:
        (DataFrame of results, m) or (empty DataFrame, 0).
    """
    df = df_unit_term[df_unit_term["unit_id"].isin(background)].copy()

    N = len(background)
    if N < 2:
        return pd.DataFrame(), 0

    # n per set: count ALL background units per set (including unannotated)
    set_sizes_all = Counter(unit_to_set[u] for u in background if u in unit_to_set)

    valid_sets = {s for s, n in set_sizes_all.items() if n >= min_set_size}
    if not valid_sets:
        return pd.DataFrame(), 0

    set_n = {s: set_sizes_all[s] for s in valid_sets}

    # K per term: background units with this term
    term_K = df.groupby("annotation")["unit_id"].nunique()
    if len(term_K) == 0:
        return pd.DataFrame(), 0

    # a per (set, term)
    df["set_id"] = df["unit_id"].map(unit_to_set)
    df_in_sets = df[df["set_id"].isin(valid_sets)]
    if len(df_in_sets) == 0:
        return pd.DataFrame(), 0

    a_counts = (
        df_in_sets.groupby(["set_id", "annotation"])["unit_id"]
        .nunique()
        .reset_index(name="a")
    )
    a_counts["n"] = a_counts["set_id"].map(set_n).astype(int)
    a_counts["K"] = a_counts["annotation"].map(term_K).astype(int)

    # Tarone filter
    set_sizes_arr = np.array(list(set_n.values()))
    term_counts_arr = term_K.values

    m, testable_nK = _get_testable_pairs(set_sizes_arr, term_counts_arr, N, fdr_threshold)
    if m == 0:
        return pd.DataFrame(), 0

    is_testable = np.array([
        (n, K) in testable_nK
        for n, K in zip(a_counts["n"].values, a_counts["K"].values)
    ])
    a_counts = a_counts[is_testable].copy()
    if len(a_counts) == 0:
        return pd.DataFrame(), m

    # Vectorized p-values
    a_arr = a_counts["a"].values.astype(float)
    K_arr = a_counts["K"].values.astype(float)
    n_arr = a_counts["n"].values.astype(float)

    p_values = hypergeom.sf(a_arr - 1, N, K_arr, n_arr)

    fdr_values = _benjamini_hochberg(p_values, m)

    a_counts["unit"] = unit_label
    a_counts["N"] = N
    a_counts["fraction_in_set_with_annotation"] = a_arr / n_arr
    a_counts["fraction_in_background_with_annotation"] = K_arr / N
    a_counts["fold_enrichment"] = (a_arr / n_arr) / (K_arr / N)
    a_counts["p_value"] = p_values
    a_counts["fdr"] = fdr_values
    a_counts["significant"] = fdr_values <= fdr_threshold

    a_counts = a_counts.rename(columns={
        "set_id": "id_test_set",
        "a": "n_in_set_with_annotation",
        "K": "n_in_background_with_annotation",
        "n": "n_in_set",
        "N": "n_in_background",
    })

    return a_counts, m


def run(args):
    if args.level in ("genome_set", "both") and args.proteins_to_genomes is None:
        logger.error("--proteins_to_genomes is required for genome-set level enrichment")
        return 1
    if args.background == "custom" and args.background_proteins is None:
        logger.error("--background_proteins is required when --background custom")
        return 1

    directories = setup_directories(args.output_directory, subdirectory="annotate_clusters")
    setup_logger(directories["log"], "annotate_clusters.log")

    logger.info("=" * 80)
    logger.info("pangenomium annotate-clusters")
    logger.info("=" * 80)
    print_header(
        version=__version__,
        n_jobs=1,
        additional_info={
            "Level": args.level,
            "Background": args.background,
            "Cluster annotation threshold": args.cluster_annotation_threshold,
            "Minimum cluster size": args.minimum_cluster_size,
            "Minimum genome set size": args.minimum_genome_set_size,
            "FDR threshold": args.fdr_threshold,
        },
    )

    # Step 1: Load inputs
    logger.info("-" * 80)
    logger.info("Loading inputs")
    logger.info("-" * 80)
    df_annotations, df_clusters, df_p2g, custom_bg = _load_inputs(args)
    logger.info("")

    all_proteins = set(df_clusters["id_protein"])
    all_cluster_ids = set(df_clusters["id_protein_cluster"])
    protein_to_cluster = df_clusters.set_index("id_protein")["id_protein_cluster"].to_dict()

    databases = sorted(df_annotations["database_name"].unique())

    # Step 2: Build genome sets (if needed)
    cluster_to_genome_set = None
    if args.level in ("genome_set", "both"):
        logger.info("=" * 80)
        logger.info("Building genome sets")
        logger.info("=" * 80)
        df_merged = pd.merge(df_p2g, df_clusters, on="id_protein", how="inner")
        df_prevalence = get_protein_cluster_prevalence(
            df_merged[["id_genome", "id_protein", "id_protein_cluster"]]
        )
        df_genome_sets = get_protein_cluster_sets(df_prevalence)
        logger.info("  Genomes: {:,}".format(df_prevalence.shape[0]))
        logger.info("  Genome sets: {:,}".format(len(df_genome_sets)))

        cluster_to_genome_set = {}
        for genome_set, row in df_genome_sets.iterrows():
            if args.genome_set_format == "frozenset":
                label = repr(genome_set)
            else:
                label = args.genome_set_delimiter.join(sorted(genome_set))
            for pc in row["protein_clusters"]:
                cluster_to_genome_set[pc] = label
        logger.info("")

    # Step 3: Protein-cluster level
    if args.level in ("protein_cluster", "both"):
        logger.info("=" * 80)
        logger.info("Protein-cluster level enrichment (unit = protein)")
        logger.info("=" * 80)

        pc_results = []
        for db_name in tqdm(databases, desc="Databases (protein-cluster)", unit="db"):
            df_db = df_annotations[df_annotations["database_name"] == db_name]

            if args.background == "annotated":
                bg = set(df_db["id_protein"]) & all_proteins
            elif args.background == "all":
                bg = all_proteins
            else:
                bg = custom_bg & all_proteins

            if len(bg) < 2:
                logger.warning("  {} — background too small ({:,}), skipping".format(db_name, len(bg)))
                continue

            # Check for K=N saturation
            term_K = df_db[df_db["id_protein"].isin(bg)].groupby("annotation")["id_protein"].nunique()
            n_saturated = (term_K == len(bg)).sum()
            if n_saturated > 0:
                logger.warning(
                    "  {} — {:,} term(s) carried by every protein in the background (K = N); "
                    "these can never be enriched. If absence is a true negative for this database, "
                    "consider using --background all.".format(db_name, n_saturated)
                )

            df_unit_term = df_db[["id_protein", "annotation"]].rename(
                columns={"id_protein": "unit_id"},
            )

            df_result, m = _compute_enrichment(
                df_unit_term, protein_to_cluster, bg,
                args.minimum_cluster_size, args.fdr_threshold, "protein",
            )
            if len(df_result) > 0:
                df_result["database_name"] = db_name
                n_sig = df_result["significant"].sum()
                n_sets = df_result["id_test_set"].nunique()
                logger.info("  {} — N={:,}, test sets={:,}, m={:,}, significant={:,}".format(
                    db_name, len(bg), n_sets, m, n_sig))
                pc_results.append(df_result)
            elif m > 0:
                logger.info("  {} — N={:,}, m={:,}, no observed enrichment".format(db_name, len(bg), m))
            else:
                logger.warning(
                    "  {} — no testable (set, term) pairs after minimum-p filtering; "
                    "output for this database will be empty.".format(db_name)
                )

        if pc_results:
            df_pc = pd.concat(pc_results, ignore_index=True)
            col_order = [
                "id_test_set", "database_name", "annotation", "unit",
                "n_in_set_with_annotation", "n_in_background_with_annotation",
                "n_in_set", "n_in_background",
                "fraction_in_set_with_annotation", "fraction_in_background_with_annotation",
                "fold_enrichment", "p_value", "fdr", "significant",
            ]
            df_pc = df_pc[col_order].sort_values(["database_name", "fdr", "p_value"])
            if args.significant_only:
                df_pc = df_pc[df_pc["significant"]]
            output_path = os.path.join(directories["output"], "enrichment.protein_clusters.tsv.gz")
            df_pc.to_csv(output_path, sep="\t", index=False)
            logger.info("  Results written: {}".format(output_path))
            logger.info("  Total rows: {:,}".format(len(df_pc)))
        else:
            logger.warning("  No enrichment tests performed at protein-cluster level")
        logger.info("")

    # Step 4: Genome-set level
    if args.level in ("genome_set", "both"):
        logger.info("=" * 80)
        logger.info("Genome-set level enrichment (unit = protein cluster)")
        logger.info("=" * 80)

        gs_results = []
        for db_name in tqdm(databases, desc="Databases (genome-set)", unit="db"):
            df_db = df_annotations[df_annotations["database_name"] == db_name]

            df_labels = _label_clusters(df_db, df_clusters, args.cluster_annotation_threshold)
            if len(df_labels) == 0:
                continue

            if args.background == "annotated":
                bg = set(df_labels["id_protein_cluster"])
            elif args.background == "all":
                bg = all_cluster_ids
            else:
                clusters_with_custom = set(
                    df_clusters[df_clusters["id_protein"].isin(custom_bg)]["id_protein_cluster"]
                )
                bg = clusters_with_custom

            if len(bg) < 2:
                logger.warning("  {} — background too small ({:,}), skipping".format(db_name, len(bg)))
                continue

            # Check for K=N saturation
            term_K = df_labels[df_labels["id_protein_cluster"].isin(bg)].groupby("annotation")["id_protein_cluster"].nunique()
            n_saturated = (term_K == len(bg)).sum()
            if n_saturated > 0:
                logger.warning(
                    "  {} — {:,} term(s) carried by every cluster in the background (K = N); "
                    "these can never be enriched. If absence is a true negative for this database, "
                    "consider using --background all.".format(db_name, n_saturated)
                )

            df_unit_term = df_labels[["id_protein_cluster", "annotation"]].rename(
                columns={"id_protein_cluster": "unit_id"},
            )

            df_result, m = _compute_enrichment(
                df_unit_term, cluster_to_genome_set, bg,
                args.minimum_genome_set_size, args.fdr_threshold, "protein_cluster",
            )
            if len(df_result) > 0:
                df_result["database_name"] = db_name
                n_sig = df_result["significant"].sum()
                n_sets = df_result["id_test_set"].nunique()
                logger.info("  {} — N={:,}, test sets={:,}, m={:,}, significant={:,}".format(
                    db_name, len(bg), n_sets, m, n_sig))
                gs_results.append(df_result)
            elif m > 0:
                logger.info("  {} — N={:,}, m={:,}, no observed enrichment".format(db_name, len(bg), m))
            else:
                logger.warning(
                    "  {} — no testable (set, term) pairs after minimum-p filtering; "
                    "output for this database will be empty.".format(db_name)
                )

        if gs_results:
            df_gs = pd.concat(gs_results, ignore_index=True)
            col_order = [
                "id_test_set", "database_name", "annotation", "unit",
                "n_in_set_with_annotation", "n_in_background_with_annotation",
                "n_in_set", "n_in_background",
                "fraction_in_set_with_annotation", "fraction_in_background_with_annotation",
                "fold_enrichment", "p_value", "fdr", "significant",
            ]
            df_gs = df_gs[col_order].sort_values(["database_name", "fdr", "p_value"])
            if args.significant_only:
                df_gs = df_gs[df_gs["significant"]]
            output_path = os.path.join(directories["output"], "enrichment.genome_sets.tsv.gz")
            df_gs.to_csv(output_path, sep="\t", index=False)
            logger.info("  Results written: {}".format(output_path))
            logger.info("  Total rows: {:,}".format(len(df_gs)))
        else:
            logger.warning("  No enrichment tests performed at genome-set level")
        logger.info("")

    logger.info("=" * 80)
    logger.info("Complete")
    logger.info("=" * 80)
    return 0
