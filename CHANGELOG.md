# CHANGELOG
* [2026.12.4] - Added protein cluster sets output (`protein_cluster_sets.tsv.gz` / `protein_cluster_sets/{id}.tsv.gz`) to `cluster-proteins`, `cluster-proteins-from-pangenomes`, and `end-to-end`; each table groups protein clusters by their genome membership pattern (frozenset of genomes as index, with count and set of protein cluster IDs); generated unconditionally alongside prevalence tables [issue #34](https://github.com/jolespin/pangenomium/issues/34)
* [2026.11.30] - Added `--generate_upsetplots` and `--upsetplot_format` (default: pdf) to `cluster-proteins`, `cluster-proteins-from-pangenomes`, and `end-to-end` for generating UpSet plots from pangenome prevalence tables; plots are written to `output/pangenome_upsetplots/`; includes a compatibility patch for `upsetplot` 0.9.0 with pandas ≥3.0 Copy-on-Write [issue #31](https://github.com/jolespin/pangenomium/issues/31)
* [2026.11.30] - Added `--n_concurrent_prevalence_tasks` to `end-to-end` for parallel pangenome prevalence table generation in Step 5; extracted `_analyze_pangenome()` function and added `ProcessPoolExecutor`-based dispatch to bypass the GIL for CPU-bound pandas work
* [2026.11.30] - Renamed `pangenome_tables/` directory to `pangenome_prevalence_tables/` and `pangenome_table.tsv.gz` to `pangenome_prevalence_table.tsv.gz` for consistent terminology across code, logs, and documentation
* [2026.11.30] - Added `--proteins_to_genomes` option to `cluster-proteins`: accepts a headerless 2-column TSV mapping protein IDs to genome IDs and generates a boolean pangenome prevalence table (`pangenome_prevalence_table.tsv.gz`) with genomes as rows and protein clusters as columns; also added automatic cleanup of intermediate files (`concatenated_proteins.faa` removed, `protein_edgelist.tsv` gzipped) when `--keep_temporary` is not set; consolidated `get_protein_cluster_prevalence` into shared `utils.py`
* [2026.11.30] - Renamed `-a`/`--algorithm` to `-P`/`--protein_clustering_algorithm` and added `-G` short flag for `--genome_clustering_algorithm` for consistent naming across genome and protein clustering commands
* [2026.11.30] - Added gzipped ANI edge list with header (`ani_edgelist.tsv.gz`) to output directory of `cluster-genomes` and `end-to-end`; standardized column names to `id_reference`, `id_query`, `ANI`, `AF_reference`, `AF_query` across both skani and nucmer backends; edge list is decompressed and piped through `gzip -d -c | tail -n +2` to strip the header before passing to `edgelist-to-clusters.py`
* [2026.9.15] - Added `nucmer` (MUMmer4) as alternative genome clustering backend via `--genome_clustering_algorithm nucmer` in `cluster-genomes` and `end-to-end`; includes parallel pairwise execution via `--n_concurrent_nucmer_tasks`, dnadiff-based ANI/AF extraction, optional dot plot generation via `--generate_dotplots` (nucmer backend only, default format changed to interactive HTML via gnuplot canvas terminal; also supports PDF, PNG, PS, SVG), and automatic archiving of nucmer intermediate files and dot plot auxiliary files (`.gp`, `.fplot`, `.rplot`) by type (`.tar.gz`) with removal of originals; added `--keep_temporary` to `cluster-genomes`, `cluster-proteins`, and `cluster-proteins-from-pangenomes` (temporary files removed by default); nucmer/dnadiff per-pair logs are written to the log file instead of the console; renamed `--n_threads_skani` to `--n_threads_ani` in `end-to-end`
* [2026.9.14] - Fixed column mismatch in `cluster-genomes` when parsing 5-column batch manifests (`[organism_type, id_genome, genome, proteins, cds]`); the `>=5` column branch incorrectly treated batch format as VEBA format, shifting column indices so genome IDs were set to genome filepaths and protein filepaths (`.faa`) were used in place of genome filepaths (`.fa`), causing `end-to-end` to fail during symlink creation
* [2026.5.19] - Fixed genome ID truncation when filenames contain `.` characters in the ID (e.g., `B02P4-2019_bin.13.fa.gz`) during auto-detection in `cluster-genomes` [issue #14](https://github.com/jolespin/pangenomium/issues/14)
* [2026.4.2] - Added support for genome IDs different than filenames via symlink-based remapping in `cluster-genomes` [issue #10](https://github.com/jolespin/pangenomium/issues/10)
* [2026.3.24] - Changed `ani_edgelist.tsv` to `skani-triangle_results.tsv` which is now kept
* [2026.2.13] - Fixed issue where `organism_type` wasn't be autodetected from manifest when `-m veba`
* [2026.2.13] - Changed default output directories to `pangenomium_output/[module]` with the exception of `end-to-end` which is just `pangenomium_output/`
* [2026.2.13] - Added `--separator` and set default to `_`  [issue #6](https://github.com/jolespin/pangenomium/issues/6)
* [2026.2.13] - Changed `--protein_cluster_prefix` default to `SSPC-`
* [2026.2.13] - Changed `--genome_cluster_prefix` default to `SLC-`
* [2026.2.13] - Fixed slight clustering inconsistency between `VEBA` and `Pangenomium` [issue #4](https://github.com/jolespin/pangenomium/issues/4)
* [2026.2.12] - Added test genomic assets
* [2025.12.29] - Initial release

### Pending
* Export CDS for orthologs if provided
* Add module for collating annotations
* `Anvi'o` support
