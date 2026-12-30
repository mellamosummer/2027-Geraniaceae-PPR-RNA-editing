# 2027-Geraniaceae-PPR-RNA-editing
Scripts, data, and results for Geraniaceae genome analysis.

Organelle Genome analysis

The main script is Code/Organellar_genome_assembly_annotation/organelle_annotation_pipeline.jl
It requires Julia, and the registered Julia packages BioSequences, FASTX, Serialization, CSV, DataFrames, HypothesisTests, MultipleTesting

It also requires the following unregistered packages to be installed from GitHub:
ChloeInput: https://github.com/ian-small/ChloeInput.jl

Chloe2M: https://github.com/ian-small/Chloe2M.jl

Chloe2M_models: https://github.com/ian-small/Chloe2M_models

Chloe2P: https://github.com/ian-small/Chloe2P.jl

Chloe2_models: https://github.com/ian-small/Chloe2_models

Chloe annotations are saved as serialized Julia (binary) files. They can be read, visualized and converted to various text formats (e.g. GFF, GAF) using ChloeOutput(https://github.com/ian-small/ChloeOutput.jl).


The script assumes the following programs are in the $PATH:
prefetch and fasterq-dump (from the NCBI SRA Toolkit: https://github.com/ncbi/sra-tools)

bbduk, bbmerge and bbmap from the BBMap package (https://bbmap.org); the global variable BBMAP_DIR in organelle_annotation_pipeline.jl must be set to the directory containing the bbmap script files and the bbmap resources directory.

samtools (https://github.com/samtools)

The steps in the pipeline are:
1. Download RNAseq reads from the SRA
2. Trim and merge RNAseq reads using bbduk then bbmerge
3. Prepare the reference sequences for mapping (generate an assembly graph and linear sequence paths covering the entire genome using ChloeInput)
4. Combine the organelle reference sequences for each species in a single file
5. Map RNAseq reads to the organelle references with bbmap
6. Count mapped nucleotides with pyrimid
7. Call editing sites based on nucleotide counts
8. Apply edits to the genome sequences and run Chloe on the edited genomes
9. Apply manual corrections to Chloe annotations
10. Extract spliced CDS feature sequences and generate multiple sequence alignments with MAFFT
11. Identify orthologous editing sites
12. Generate Tables and Figures
...


