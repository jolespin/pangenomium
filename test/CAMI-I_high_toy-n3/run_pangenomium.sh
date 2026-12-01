#pangenomium end-to-end -m veba -G skani -i genomes_table.with_new_genome_ids.tsv -o test_outputs/end-to-end_skani --n_threads_ani 12 --n_threads_mmseqs_per_task 12 --prepend_organism_code
#pangenomium end-to-end -m veba -G nucmer -i genomes_table.with_new_genome_ids.tsv -o test_outputs/end-to-end_nucmer  --n_threads_ani 1 --n_concurrent_nucmer_tasks 12  --n_threads_mmseqs_per_task 12 --prepend_organism_code
ls genomes/*.faa.gz | pangenomium cluster-proteins --proteins_to_genomes proteins_to_genomes.tsv.gz --n_threads 12 -o test_outputs/cluster-proteins
