# Pangenomium

Scalable pangenomics toolkit for clustering genomes and proteins across large datasets

> [!CAUTION]
> This project is in developmental stages and designed to reproduce the outputs of [VEBA's clustering module](https://github.com/jolespin/veba/blob/main/bin/cluster.py).
> Documentation on GitHub may not be up-to-date during development.

## Installation

```bash
mamba create -n pangenomium -c conda-forge -c bioconda skani mmseqs2 mummer4 gnuplot setuptools 'python>=3.9' -y
mamba activate pangenomium
pip install pangenomium
```

## Dependencies
* [skani](https://github.com/bluenote-1577/skani)
* [mmseqs2](https://github.com/soedinglab/MMseqs2)
* [mummer4](https://github.com/mummer4/mummer)
* [gnuplot](http://www.gnuplot.info/) (required by mummerplot for dot plot rendering)

## Citations
The methodology used for dereplicating genomes into pangenomes and proteins into orthologs was initially published in [VEBA 2.0](https://academic.oup.com/nar/article/52/14/e63/7697622) which uses [skani](https://www.nature.com/articles/s41592-023-02018-3) for pairwise ANI and [MMseqs2](https://www.nature.com/articles/nbt.3988) for protein clustering.

* Espinoza JL, Phillips A, Prentice MB, Tan GS, Kamath PL, Lloyd KG, Dupont CL. Unveiling the microbial realm with VEBA 2.0: a modular bioinformatics suite for end-to-end genome-resolved prokaryotic, (micro)eukaryotic and viral multi-omics from either short- or long-read sequencing. Nucleic Acids Res. 2024 Aug 12;52(14):e63. doi: 10.1093/nar/gkae528. 

* Shaw J, Yu YW. Fast and robust metagenomic sequence comparison through sparse chaining with skani. Nat Methods. 2023 Nov;20(11):1661-1665. doi: 10.1038/s41592-023-02018-3.

* Steinegger, M., Söding, J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nat Biotechnol 35, 1026–1028 (2017). https://doi.org/10.1038/nbt.3988

* Marçais G, Delcher AL, Phillippy AM, Coston R, Salzberg SL, Zimin A. MUMmer4: A fast and versatile genome alignment system. PLoS computational biology. 2018 Jan 26;14(1):e1005944.

## Quick Start
> [!NOTE]
> Recommended approach is to use `-G skani` (default) for larger datasets and `-G nucmer` for smaller datasets where precision matters

```bash
# End-to-end workflow
pangenomium end-to-end \
  -i genomes_table.tsv \
  --mode veba \
  -o output_directory \
  --n_threads_ani 8 \
  --n_concurrent_mmseqs_tasks 4

# Or run individual steps
pangenomium cluster-genomes -i genome_list.txt -o genome_clustering
pangenomium cluster-proteins-from-pangenomes \
  -g genomes_table.tsv \
  -c genome_clustering/output/genomes_to_pangenomes.tsv.gz \
  -o protein_clustering
```

## Commands

### cluster-genomes

Cluster genomes by ANI using skani (default) or nucmer.

```bash
# Using skani (default, fast)
pangenomium cluster-genomes \
  -i INPUT \
  -o OUTPUT_DIR \
  --n_threads 8 \
  --ani_threshold 95.0

# Using nucmer (pairwise, with dot plots)
pangenomium cluster-genomes \
  -i INPUT \
  -o OUTPUT_DIR \
  -G nucmer \
  --n_threads 2 \
  --n_concurrent_nucmer_tasks 4 \
  --ani_threshold 95.0 \
  --generate_dotplots
```

**Input formats:**
- Simple list: One genome path per line
- Batch format: TSV with columns `[organism_type, id_genome, genome_filepath, protein_filepath]`
- VEBA format: TSV with columns `[organism_type, id_sample, id_genome, genome_filepath, protein_filepath, cds_filepath, gff_filepath]`

**Outputs:**
- `genomes_to_pangenomes.tsv.gz` - Genome to pangenome cluster assignments
- `ani_edgelist.tsv.gz` - ANI edge list with header (`id_reference`, `id_query`, `ANI`, `AF_reference`, `AF_query`)
- `serialization/genome_clusters.graph.pkl.gz` - NetworkX graph of genome relationships
- `serialization/genome_clusters.dict.pkl.gz` - Dictionary mapping genomes to clusters
- `representatives/genome_representatives.tsv.gz` - Representative genome for each cluster
- `dotplots/` - Dot plot images (only when `--generate_dotplots` is used; auxiliary files archived as `dotplot_auxiliary_files.tar.gz`)

Temporary files (decompressed genomes, symlinks) in `tmp/` are removed by default after completion. Use `--keep_temporary` to retain them.

**Intermediate files** (in `intermediate/genome_clustering/`):

The ANI edge list (`ani_edgelist_processed.tsv.gz`) is a gzipped 5-column TSV with header, also copied to `output/ani_edgelist.tsv.gz`:

| Column | Description |
|--------|-------------|
| `id_reference` | Reference genome (filepath for skani, genome ID for nucmer) |
| `id_query` | Query genome (filepath for skani, genome ID for nucmer) |
| `ANI` | Average Nucleotide Identity (%) |
| `AF_reference` | Alignment fraction of reference genome (%) |
| `AF_query` | Alignment fraction of query genome (%) |

For skani, this is derived from `skani-triangle_results.tsv` (first 5 columns with standardized header). For nucmer, values are extracted from dnadiff reports: ANI from `AvgIdentity` (1-to-1 or M-to-M) and alignment fractions from `AlignedBases` percentages. The file is decompressed and the header stripped via `gzip -d -c | tail -n +2` when piping to `edgelist-to-clusters.py`.

When using the nucmer backend, per-pair intermediate files are automatically archived by type in `intermediate/genome_clustering/archives/`:

| Archive | Contents |
|---------|----------|
| `nucmer_results.delta.tar.gz` | `.delta` — raw nucmer alignments |
| `nucmer_results.filtered_delta.tar.gz` | `.1delta`, `.mdelta` — filtered alignments |
| `nucmer_results.reports.tar.gz` | `.report` — dnadiff summary stats |
| `nucmer_results.coords.tar.gz` | `.1coords`, `.mcoords` — alignment coordinates |
| `nucmer_results.snps.tar.gz` | `.snps` — SNP calls |
| `nucmer_results.diff.tar.gz` | `.rdiff`, `.qdiff`, `.unref`, `.unqry` — breakpoints and unaligned regions |

When dot plots are generated, mummerplot auxiliary files are archived in `output/dotplots/`:

| Archive | Contents |
|---------|----------|
| `dotplot_auxiliary_files.tar.gz` | `.gp`, `.fplot`, `.rplot` — gnuplot scripts and plot data files |

### cluster-proteins

Cluster all proteins using MMseqs2.

```bash
pangenomium cluster-proteins \
  -i proteins.faa \
  -o OUTPUT_DIR \
  --n_threads 8 \
  --minimum_identity_threshold 50.0
```

When `--proteins_to_genomes` is provided, a boolean prevalence table is generated. Add `--generate_upsetplots` to also produce an UpSet plot:

```bash
pangenomium cluster-proteins \
  -i proteins.faa \
  -o OUTPUT_DIR \
  --proteins_to_genomes proteins_to_genomes.tsv \
  --generate_upsetplots \
  --upsetplot_format pdf
```

**Outputs:**
- `protein_clusters.tsv.gz` - Protein to orthogroup assignments
- `serialization/protein_clusters.graph.pkl.gz` - NetworkX graph
- `serialization/protein_clusters.dict.pkl.gz` - Dictionary mapping
- `representatives/protein_representatives.tsv.gz` - Representative sequences
- `pangenome_prevalence_table.tsv.gz` - Boolean prevalence matrix (only with `--proteins_to_genomes`)
- `pangenome_upsetplots/` - UpSet plots (only with `--generate_upsetplots`)

### cluster-proteins-from-pangenomes

Cluster proteins within each pangenome independently using MMseqs2.

```bash
pangenomium cluster-proteins-from-pangenomes \
  -g genomes_table.tsv \
  -c genomes_to_pangenomes.tsv.gz \
  -o OUTPUT_DIR \
  --n_threads_per_task 2 \
  --n_concurrent_tasks 4
```

**Alternative input:** Direct pangenome manifest with `-i` instead of `-g` and `-c`.

Add `--generate_upsetplots` to produce UpSet plots for each pangenome:

```bash
pangenomium cluster-proteins-from-pangenomes \
  -g genomes_table.tsv \
  -c genomes_to_pangenomes.tsv.gz \
  -o OUTPUT_DIR \
  --generate_upsetplots \
  --upsetplot_format pdf
```

**Outputs:**
- `output/proteins_to_orthologs.tsv.gz` - All protein to orthogroup assignments
- `output/pangenome_prevalence_tables/` - Per-pangenome prevalence matrices (genome × orthogroup)
- `output/pangenome_upsetplots/` - Per-pangenome UpSet plots (only with `--generate_upsetplots`)

### end-to-end

Complete workflow: genome clustering, protein clustering, and comprehensive output generation.

```bash
pangenomium end-to-end \
  -i genomes_table.tsv \
  --mode veba \
  -o OUTPUT_DIR \
  --n_threads_ani 8 \
  --n_concurrent_mmseqs_tasks 4
```

**Modes:**

`batch` — 3, 4, or 5 columns (headerless TSV):

| Columns | Format |
|---------|--------|
| 3 | `organism_type, id_genome, genome_filepath` (genome clustering only, no protein clustering) |
| 4 | `organism_type, id_genome, genome_filepath, protein_filepath` |
| 5 | `organism_type, id_genome, genome_filepath, protein_filepath, cds_filepath` |

`veba` — 6+ columns (headerless TSV):

| Column | Description |
|--------|-------------|
| 1 | `organism_type` |
| 2 | `id_sample` |
| 3 | `id_genome` |
| 4 | `genome_filepath` |
| 5 | `protein_filepath` |
| 6 | `cds_filepath` |
| 7+ | ignored |

**Outputs:**

Genome clustering results:
- `genome_clustering/output/genomes_to_pangenomes.tsv.gz`
- `genome_clustering/output/serialization/` - Graph and dictionary objects
- `genome_clustering/output/representatives/` - Representative genomes

Protein clustering results:
- `protein_clustering/output/proteins_to_orthologs.tsv.gz`
- `protein_clustering/output/pangenome_prevalence_tables/` - Per-pangenome prevalence tables

Comprehensive outputs in `output/`:
- `ani_edgelist.tsv.gz` - ANI edge list with header (`id_reference`, `id_query`, `ANI`, `AF_reference`, `AF_query`)
- `genome_clusters.tsv.gz` - Genome metadata with cluster assignments
- `protein_clusters.tsv.gz` - Protein metadata with orthogroup assignments
- `identifiers.tsv.gz` - All identifier mappings
- `pangenome_prevalence_tables/` - Prevalence matrices for each pangenome
- `pangenome_upsetplots/` - UpSet plots for each pangenome (only with `--generate_upsetplots`)
- `representatives.faa` - Representative protein sequences
- `core_pangenomes/` - Core pangenome sequences per cluster
- `serialization/` - Graph and dictionary objects

### compile-pangenomes-table

Utility to create pangenome manifest from genome manifest and cluster assignments.

```bash
pangenomium compile-pangenomes-table \
  -i genomes_table.tsv \
  -c genomes_to_pangenomes.tsv.gz \
  -o pangenomes_manifest.tsv
```

## Input Format Examples

### Simple genome list
```
/path/to/genome_001.fasta
/path/to/genome_002.fasta
/path/to/genome_003.fasta
```

### Batch manifest (4 columns)
```
prokaryote	genome_001	/path/to/genome_001.fasta	/path/to/proteins_001.faa
prokaryote	genome_002	/path/to/genome_002.fasta	/path/to/proteins_002.faa
eukaryote	genome_003	/path/to/genome_003.fasta	/path/to/proteins_003.faa
```

### VEBA manifest (7 columns)
```
prokaryote	sample_A	genome_001	/path/to/genome_001.fasta	/path/to/proteins_001.faa	/path/to/cds_001.ffn	/path/to/annotation_001.gff
prokaryote	sample_A	genome_002	/path/to/genome_002.fasta	/path/to/proteins_002.faa	/path/to/cds_002.ffn	/path/to/annotation_002.gff
prokaryote	sample_B	genome_003	/path/to/genome_003.fasta	/path/to/proteins_003.faa	/path/to/cds_003.ffn	/path/to/annotation_003.gff
```

### Pangenome manifest (3 columns)
```
genome_001	PanG-abc123	/path/to/proteins_001.faa
genome_002	PanG-abc123	/path/to/proteins_002.faa
genome_003	PanG-def456	/path/to/proteins_003.faa
```

## Output File Descriptions

### Cluster assignment files
- **genomes_to_pangenomes.tsv.gz** - Two columns: `[id_genome, id_pangenome]`
- **proteins_to_orthologs.tsv.gz** - Two columns: `[id_protein, id_orthogroup]`

### Comprehensive output tables
- **genome_clusters.tsv.gz** - Genome metadata: ID, organism type, cluster, paths, contig count, total length
- **protein_clusters.tsv.gz** - Protein metadata: ID, genome, contig, cluster, length, product
- **identifiers.tsv.gz** - All identifier mappings: genome, sample, pangenome, contig, protein, orthogroup

### Pangenome prevalence tables
Per-pangenome matrices in `pangenome_prevalence_tables/`:
- Rows: Genomes
- Columns: Orthogroups
- Values: Number of proteins from genome in orthogroup

### Representative sequences
- **representatives.faa** - Representative protein for each orthogroup
- **core_pangenomes/*.faa** - Core proteins for each pangenome cluster

### Serialization objects
- **genome_clusters.graph.pkl.gz** - NetworkX graph of genome ANI relationships
- **genome_clusters.dict.pkl.gz** - Dictionary: genome → pangenome cluster
- **protein_clusters.graph.pkl.gz** - NetworkX graph of protein similarity
- **protein_clusters.dict.pkl.gz** - Dictionary: protein → orthogroup

## Algorithm Details

**Genome clustering:**
- Two backends available via `-G`/`--genome_clustering_algorithm`:
  - `skani` (default): Fast all-vs-all ANI via `skani triangle`. Best for large datasets.
  - `nucmer`: Pairwise ANI via MUMmer4 `nucmer` + `dnadiff`. Better precision for smaller datasets; enables dot plot visualization.
- Both backends produce the same 5-column ANI edge list (`id_reference`, `id_query`, `ANI`, `AF_reference`, `AF_query`) and feed it into the same downstream clustering step
- Clusters with `edgelist-to-clusters.py` using connected components (single-linkage)
- Default thresholds: 95% ANI, 50% alignment fraction (relaxed mode: max of ref/query AF must pass)
- Dot plots (`--generate_dotplots`): Only available with nucmer backend (default format: interactive HTML via gnuplot canvas terminal). Auxiliary files (`.gp`, `.fplot`, `.rplot`) are archived automatically.

**How each backend computes ANI and alignment fraction:**

Both backends populate the same three metrics — ANI, AF_reference, and AF_query — but they derive them differently:

| Metric | skani | nucmer |
|--------|-------|--------|
| **ANI** | Estimated from k-mer sparse chaining — matching k-mers between genomes are chained into approximate alignments and their aggregate identity is estimated without full base-level alignment | Exact nucleotide-level identity from `dnadiff` `AvgIdentity`, computed over aligned regions. By default uses the **1-to-1** mapping (best bidirectional non-overlapping alignments, more conservative). The alternative **M-to-M** (many-to-many, allows overlapping alignments, more permissive) can be selected with `--nucmer_identity_type M-to-M` |
| **AF_reference** | Fraction of the reference genome covered by matched k-mer chains | Fraction of the reference genome's total bases covered by nucmer alignments, from the `AlignedBases` percentage in dnadiff's `[Bases]` section |
| **AF_query** | Fraction of the query genome covered by matched k-mer chains | Fraction of the query genome's total bases covered by nucmer alignments, from the `AlignedBases` percentage in dnadiff's `[Bases]` section |

**Pipeline stages per backend:**

*skani backend* (`-G skani`, default):
1. `skani triangle` — computes all-vs-all ANI in a single multi-threaded operation, outputting ANI and alignment fractions directly
2. Post-processing — extracts the first 5 columns and converts filepaths to genome IDs

*nucmer backend* (`-G nucmer`):
1. `nucmer` — aligns each genome pair using maximal unique matches (MUMs) to produce a `.delta` alignment file
2. `dnadiff` — processes each `.delta` file to compute summary statistics (`.report`), including `AvgIdentity` and `AlignedBases`
3. Report parsing — extracts ANI from `AvgIdentity` (1-to-1 or M-to-M section) and alignment fractions from `AlignedBases` (top-level `[Bases]` section)

After either backend produces the ANI edge list, the downstream steps are identical: threshold filtering and connected-component clustering via `edgelist-to-clusters.py`.

**Protein clustering:**
- Two algorithms available via `-P`/`--protein_clustering_algorithm`:
  - `mmseqs-cluster` (default): MMseqs2 easy-cluster
  - `mmseqs-linclust`: MMseqs2 easy-linclust (faster, less sensitive)
- Per-pangenome clustering prevents inflation of orthogroup sizes
- Default: 50% identity, 80% coverage (bidirectional)

**Parallelization:**
- Genome clustering (skani): Multi-threaded via `--n_threads`
- Genome clustering (nucmer): Concurrent pairwise comparisons via `--n_concurrent_nucmer_tasks`, each using `--n_threads` threads
- Protein clustering: Multiple concurrent MMseqs2 jobs, each multi-threaded
- Prevalence tables: Concurrent pangenome analysis via `--n_concurrent_prevalence_tasks` in `end-to-end`

## Common Workflows

### From VEBA output
```bash
pangenomium end-to-end \
  -i veba_output/genomes_table.tsv \
  --mode veba \
  -o pangenome_analysis \
  --n_threads_ani 16 \
  --n_concurrent_mmseqs_tasks 8 \
  --n_threads_mmseqs_per_task 4 \
  --n_concurrent_prevalence_tasks 8
```

### Manual two-step workflow
```bash
# Step 1: Cluster genomes
pangenomium cluster-genomes \
  -i genomes_table.tsv \
  -o step1_genomes \
  --n_threads 16

# Step 2: Cluster proteins per pangenome
pangenomium cluster-proteins-from-pangenomes \
  -g genomes_table.tsv \
  -c step1_genomes/output/genomes_to_pangenomes.tsv.gz \
  -o step2_proteins \
  --n_concurrent_tasks 8 \
  --n_threads_per_task 4
```

### Protein clustering without genome context
```bash
# Concatenate all proteins
cat proteins/*.faa > all_proteins.faa

# Cluster all proteins together
pangenomium cluster-proteins \
  -i all_proteins.faa \
  -o protein_clusters \
  --n_threads 16
```
