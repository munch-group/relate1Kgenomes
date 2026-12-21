# data

Small input files the project commits: sample tables, configuration
tables, region lists. Large data (sequencing reads, VCFs, alignments) stays
outside the repository, on the cluster's project folders, and analyses.yml
refers to it by path; or a module downloads it, with checksums.
