# Annotate Clusters — Statistical Methodology

This document describes the statistical methods behind `pangenomium annotate-clusters`. It explains why the analysis is split into two levels with different units, how the hypergeometric test is set up, and the reasoning behind the background, filtering, correction, and effect-size choices.

## 1. Two levels, two units

Pangenomium's enrichment analysis operates at two levels. Each uses a different counting unit because the same unit does not give a valid test at both levels.

### Protein-cluster level (unit = protein)

Each protein cluster is a set of proteins grouped by sequence similarity. The test asks: *are the proteins in this cluster more likely to carry annotation X than proteins in the background?*

This test is statistically meaningful when the annotation is **not derived from sequence similarity** — for example:

- BGC (biosynthetic gene cluster) region membership
- Plasmid vs. chromosome location
- Prophage or genomic island context
- Mobile-element neighborhood
- Proteomics or ribosome-profiling detection

For **homology-based annotations** (KEGG, Pfam, COG, eggNOG), the test is largely circular. Protein clusters are built from sequence similarity, and those same databases assign annotations by sequence similarity. Proteins placed in one cluster almost always share the same functional labels. A 10-protein cluster where all 10 carry `PF00005` will return a p-value far below 10⁻¹⁰, but that result only confirms that similar proteins get the same label — a fact already known from how both the clustering and the annotation were produced. In practice, nearly every cluster will appear "significantly enriched" for its own annotations, and the FDR column will rank by cluster size rather than by biological signal.

When running the protein-cluster level on homology-based databases, read `fraction_in_set_with_annotation` and `fold_enrichment` instead of the p-value. Those columns describe how consistently a cluster's members carry a term — a cluster where only 60% of members share an annotation may indicate chimeric clustering or a gene family that spans functional boundaries.

### Genome-set level (unit = protein cluster)

A genome set is a unique pattern of genome membership: the set of genomes in which a particular group of protein clusters is found. For example, one genome set might contain all protein clusters found in genomes A, B, and C but not D — these are the protein clusters shared by exactly that combination.

The test asks: *among the protein clusters assigned to this genome set, are clusters carrying annotation X more common than in the background?*

The unit is the protein cluster, not the protein, for two reasons:

1. **Pseudoreplication.** A core protein cluster present in 50 genomes contains (at least) 50 proteins, but it represents a single gene family observed 50 times. Counting each protein as an independent observation inflates the sample size for genome sets that span many genomes — especially the core genome — and makes tiny differences appear highly significant. By counting clusters, a gene family is one observation regardless of how many genomes carry it.

2. **Copy-number bias.** Families with many paralogs (transposases, ABC transporters, regulators) contribute their copy count when proteins are the unit. A transposase family with 30 copies in one genome counts 30 times as much as a single-copy ribosomal protein. Using clusters as the unit removes this weight.

Each protein cluster belongs to exactly one genome set (defined by its genome-membership pattern), so genome sets partition the cluster universe cleanly. There is no double-counting.

## 2. The hypergeometric test

Each individual enrichment test is a one-sided hypergeometric test for over-representation. It is equivalent to Fisher's exact test on a 2×2 contingency table with `alternative='greater'`.

### Setup

For a given test set (a protein cluster or a genome set), a given database, and a given annotation term:

| | In test set | Not in test set | Total |
|---|---|---|---|
| **Has term** | a | K − a | K |
| **Lacks term** | n − a | N − K − n + a | N − K |
| **Total** | n | N − n | N |

Where:

- **N** = total units in the background (per database — see section 3)
- **K** = units in the background carrying this term
- **n** = units in this test set (within the background)
- **a** = units in this test set carrying this term

At the **protein-cluster level**, units are proteins. At the **genome-set level**, units are protein clusters.

### P-value

The p-value is the probability of observing `a` or more units with the term in a random draw of `n` units from a population of size `N` containing `K` units with the term:

```
p = P(X ≥ a),  where X ~ Hypergeometric(N, K, n)
```

Computed as `scipy.stats.hypergeom.sf(a - 1, N, K, n)`. This operates on whole arrays, so there is no per-row loop.

This is mathematically identical to `scipy.stats.fisher_exact([[a, K-a], [n-a, N-K-n+a]], alternative='greater')` but faster because it avoids constructing a 2×2 matrix for each test.

Only over-representation is tested. Depletion (under-representation) would require scoring every unobserved (test set, term) pair — every test set and every term it does *not* contain — which is computationally expensive and statistically less well-motivated in the pangenomics context.

## 3. Background selection

The background defines the universe of units against which enrichment is measured. It determines N, K, and n (since test sets are restricted to the background before counting).

The background is built **separately for each database**. This is essential: a protein annotated in COG but lacking any Pfam domain is uninformative about Pfam enrichment. Including it in the Pfam background would dilute the denominator and inflate enrichment scores for every Pfam term.

### Options (`--background`)

**`annotated` (default)** — the background contains all units with at least one annotation in the database being tested.

This is the appropriate choice for homology-based annotation databases (KEGG, Pfam, COG, eggNOG). In these databases, the absence of an annotation typically means the protein was not detected by the annotation pipeline — it is missing data, not a true negative. A hypothetical protein with no Pfam hit should not count as "lacking PF00005" in the same way that a well-characterized protein with a different domain does. Including unannotated proteins in the background dilutes K/N for every term and makes core genes (which tend to be well-annotated) look enriched for almost any term, while accessory genes (which tend to be poorly annotated) look depleted. That effect reflects annotation coverage, not biology.

**`all`** — the background contains every unit in the clustering, whether annotated or not.

This is appropriate for context annotations where absence is a genuine negative: if a protein is not in a BGC, it is truly not in a BGC. Similarly, plasmid vs. chromosome assignment, prophage detection, and proteomics detection produce annotations where the absence of a label means the condition was checked and not met.

**`custom`** — the background is a user-supplied list of protein IDs (one per line, via `--background_proteins`). At the protein-cluster level, only listed proteins are in the background. At the genome-set level, the background is all clusters with at least one member in the custom list.

This is useful when the annotation table covers only a subset of proteins (for example, proteins from a specific sample, or proteins that passed a quality filter), and you want the background to match.

### Per-database N, K, and n

Because the background is built per database:

- N varies across databases. If 8,000 clusters have Pfam annotations but only 5,000 have KEGG annotations, N = 8,000 for Pfam and N = 5,000 for KEGG.
- n (the test-set size within the background) also varies. A genome set of 100 clusters might have 80 annotated in Pfam and 60 in KEGG.
- K is inherently per-database since terms belong to one database.

## 4. Majority-vote cluster annotation (genome-set level)

At the genome-set level, the unit is the protein cluster, so each cluster must be labeled as either carrying or not carrying a given term. This label is derived from the protein-level annotations via a majority-vote rule.

### Why not "any member has it"

The simplest approach — a cluster has a term if any one of its members carries it — introduces a systematic size bias. Larger clusters are more likely to contain at least one protein with any given annotation, even by chance. A cluster of 50 proteins is far more likely to include a stray `PF00005` hit than a cluster of 3. This bias makes large clusters look enriched for many terms and small clusters look depleted, regardless of biology.

### How majority vote works

A cluster is labeled as carrying a term if the fraction of its members with that term meets or exceeds the threshold set by `--cluster_annotation_threshold` (default: 0.5):

```
fraction = (members with term) / (total members in cluster)
cluster has term  ⟺  fraction ≥ threshold
```

The denominator is *all* members of the cluster, including unannotated ones. This means the threshold measures genuine agreement within the cluster, not just agreement among annotated members.

### What to expect

- **Well-defined clusters** (all members from the same gene family): fractions near 1.0 for the family's characteristic terms. The majority-vote label matches the intuitive annotation.
- **Mixed or chimeric clusters** (members from different families merged by overly permissive clustering): lower fractions, possibly no term reaching the threshold. These clusters will not receive a label for that term and will not contribute to the genome-set test for it.
- **A cluster can carry multiple terms.** If 70% of members have PF00001 and 80% have PF00002, the cluster is labeled with both. Terms are not mutually exclusive.

A threshold of 0.5 is a reasonable default. Raising it (e.g., to 0.8) makes labels more conservative and reduces false annotation of clusters, at the cost of leaving more clusters unlabeled. Lowering it increases sensitivity but reintroduces some of the size bias that majority voting is meant to avoid.

## 5. Minimum attainable p-value filtering

Before computing p-values, (test set, term) pairs that cannot reach significance under any outcome are removed. The filter uses only the margins (n, K, N), which are fixed before the data are observed, so it does not bias the multiple-testing correction. This is related to Tarone's method for discrete tests but uses the simpler threshold p_min ≤ α rather than Tarone's iterative α/k threshold, so it removes fewer tests.

### Why not filter on observed a

It is tempting to skip tests where `a = 0` (the term is not observed in the test set) or where `a < some threshold`. This is wrong: filtering on the test statistic itself changes the null distribution. The remaining tests are a biased subset, and the multiple-testing correction applied to them is no longer valid.

Concretely, if you remove all tests with `a = 0` and then apply BH correction to the remaining p-values, you are correcting for fewer tests than were actually possible. The adjusted p-values will be too small, and the false discovery rate will exceed the nominal level.

### Margin-based filtering

Tarone's method filters on the **margins** (n, K, N), which are fixed before the data are observed. For each (n, K) pair, the smallest achievable p-value is:

```
p_min = P(X ≥ min(K, n)),  where X ~ Hypergeometric(N, K, n)
      = hypergeom.sf(min(K, n) - 1, N, K, n)
```

This is the p-value when the overlap is as large as it can possibly be — when every unit in the test set that could have the term does have it, or every unit in the background with the term is in the test set, whichever is smaller.

If `p_min > α` (the FDR threshold, `--fdr_threshold`), then no outcome for this (test set, term) pair can ever be significant, and including it in the multiple-testing correction only reduces power. These pairs are removed from both the output and the test count.

### Implementation

Rather than evaluating `p_min` for every (test set, term) pair individually, the implementation works on the grid of unique (n, K) values. Each unique set size n and each unique term count K define a cell in the grid; the minimum p-value for that cell is computed once. The total number of testable pairs, `m`, is the sum over all cells of (number of sets with that n) × (number of terms with that K) for cells where `p_min ≤ α`.

This keeps the computation efficient even when there are thousands of test sets and thousands of terms.

## 6. Benjamini-Hochberg correction with explicit m

The Benjamini-Hochberg (BH) procedure controls the false discovery rate: the expected proportion of rejected null hypotheses that are truly null.

### Why m must include unobserved pairs

The standard BH procedure ranks p-values from smallest to largest and rejects hypotheses where:

```
p_(i) ≤ (i / m) × α
```

where `m` is the total number of tests. If only observed pairs (a ≥ 1) are included in `m`, the correction is too lenient, because there are additional (test set, term) pairs where a = 0. Those pairs have p = 1 and would never be rejected, but they are real hypotheses and must count toward `m`.

Equivalently, you can think of it as padding the observed p-values with p = 1 for every unobserved pair and running BH on the full list. The result is the same: unobserved pairs contribute only to the denominator, pushing adjusted p-values upward, as they should.

The implementation uses a custom `_benjamini_hochberg(p_values, m)` function that takes `m` as an explicit argument. This avoids materializing the full list of m p-values (which can be very large) while producing identical results.

### Per-database correction

BH is applied separately within each database and each level. The two levels (protein-cluster and genome-set) are never pooled, and different databases (Pfam vs. KEGG) are never pooled. This is correct because:

- Different databases define different annotation spaces with different numbers of terms, different sparsity patterns, and different background sizes.
- Pooling across databases would let a database with many terms (e.g., GO with tens of thousands of terms) dominate the correction and penalize databases with fewer terms (e.g., a custom BGC annotation with a handful of categories).
- The two levels use different units (proteins vs. clusters), so their p-values are not comparable and should not be corrected together.

## 7. Effect sizes

### Fold enrichment

The primary effect size is fold enrichment:

```
fold_enrichment = (a / n) / (K / N)
```

This is the ratio of the observed fraction of annotated units in the test set to the expected fraction under the null (random sampling from the background). A fold enrichment of 2.0 means the term is twice as common in the test set as in the background.

Fold enrichment is always finite when a ≥ 1 (the output only contains rows with a ≥ 1) and when K > 0 and N > 0 (guaranteed by the background definition). Fold enrichment is bounded above by N / max(K, n). A term carried by half the background can never exceed 2-fold, while a rare term can reach much higher values. Compare fold enrichment within a term, and read it alongside `a`, FDR, and the fraction columns.

### Why not the odds ratio

The sample odds ratio, `(a × d) / (b × c)`, is the natural companion to Fisher's exact test. However, it is infinite whenever `c = 0` — that is, whenever every unit in the test set carries the term. This is a common situation at the protein-cluster level, where a well-defined cluster's members typically all share the same annotations. An output column full of `inf` values is not useful for ranking or comparison.

Fold enrichment and the odds ratio are close when the term is rare and the test set is a small part of the background, but they can diverge substantially otherwise. Fold enrichment is reported because it is always finite in this output.

### Fraction columns

Two fraction columns provide additional context:

- `fraction_in_set_with_annotation` = a / n — the raw agreement rate within the test set.
- `fraction_in_background_with_annotation` = K / N — the base rate in the background.

These are especially useful at the protein-cluster level with homology-based annotations, where the p-value is not informative but the fraction tells you how consistently a cluster's members carry a given term.

## 8. Interpreting results

### Protein-cluster level with homology-based annotations

When running the protein-cluster level on KEGG, Pfam, COG, or similar databases, expect **near-universal significance**. Almost every cluster will be significantly enriched for its own annotations, because the test is confirming that similar proteins get similar labels.

In this scenario:

- **Do not** interpret the p-value or FDR as evidence of a biological finding.
- **Do** read `fraction_in_set_with_annotation` to assess annotation consistency. A cluster where 100% of members carry a term is well-defined. A cluster where only 40% carry the top term may be chimeric or span a functional boundary.
- **Do** read `fold_enrichment` to gauge how specific the annotation is to this cluster vs. the background.

### Protein-cluster level with context annotations

For annotations not derived from sequence similarity (BGC membership, plasmid/chromosome, detection data), the p-value is meaningful. A cluster significantly enriched for "plasmid-borne" genuinely suggests that its member proteins are found on plasmids more often than expected.

### Genome-set level

This is where the enrichment analysis provides the most biologically interpretable results. Typical questions it can answer:

- **Core genome enrichment:** are housekeeping functions (translation, DNA replication, central metabolism) enriched in the core genome set (the set shared by all genomes)?
- **Accessory genome enrichment:** are defense functions, mobile elements, or secondary metabolism enriched in accessory genome sets (shared by subsets of genomes)?
- **Strain-specific genes:** are particular functions enriched in genome sets unique to one genome?

Because the unit is the protein cluster and the background is built per database, the results are not confounded by annotation rate or copy number.

## 9. Caveats

### Shared ancestry

Units within a test set are not fully independent. At the genome-set level, protein clusters assigned to the same genome set share the same genome-membership pattern, and the genomes themselves share evolutionary history. At the protein-cluster level, proteins within a cluster share sequence similarity. The hypergeometric test assumes independent draws, and this assumption is violated to varying degrees.

As a consequence, **p-values are optimistic** — the true false-positive rate is higher than the nominal level. The degree of inflation depends on how correlated the units are, which varies by dataset.

### Treat FDR as a screen

Because of the non-independence issue, significant results from `annotate-clusters` should be treated as a **screen for follow-up**, not as a definitive statistical conclusion. Use the results to identify candidate annotations and genome sets for further investigation, biological validation, or more sophisticated modeling (e.g., phylogenetically aware methods).

### Annotation quality

The analysis is only as good as the input annotations. Errors in annotation databases propagate directly into enrichment results. Majority-vote cluster annotation (`--cluster_annotation_threshold`) mitigates the effect of individual mislabeled proteins, but systematic annotation biases (e.g., well-studied organisms having more annotations) affect background rates and can produce spurious enrichments, particularly when using `--background all`.

### Multiple databases

When testing annotations from multiple databases simultaneously, the per-database BH correction means that the overall false discovery rate across all databases may exceed the nominal threshold. If strict cross-database control is needed, apply a secondary correction to the per-database results.
