# GTDB marker profiles — licence and attribution

The profiles in this folder are the marker protein sets of the
Genome Taxonomy Database (GTDB), release R232 (232.0), shipped as one
file per marker model:

- `bac120/` — the 120 bacterial marker profiles (GTDB bac120).
- `ar53/` — the 53 archaeal marker profiles (GTDB ar53).

They were taken from the GTDB-Tk reference data distributed by the GTDB
project at https://data.gtdb.ecogenomic.org (release232, GTDB-Tk package).
Each file is one of the individual marker models in that reference data,
named by its accession; the accompanying `*_msa_marker_info_r232.tsv`
files list the markers in order, and GLIMPS assembles a set's files into
a single search file, in that order, when a marker run starts. Those
models are the stock profile HMMs of Pfam (release
33.1) and TIGRFAMs (release 15.0) that GTDB selected as its markers; the
marker definitions (accession, name, description) are in the two `.tsv`
files, which are GTDB's own marker metadata for R232. One format note:
the TIGRFAMs models are distributed in the legacy HMMER3/b format, which
current HMMER (3.4) cannot read, so those files were passed
through `hmmconvert` (HMMER 3.4) into the HMMER3/f format. That changes
the file format only — the model parameters are unchanged.

## Licence

GTDB data are licensed under the Creative Commons Attribution-ShareAlike
4.0 International licence (CC BY-SA 4.0). These profiles are redistributed
here under those terms: attribution (below) and share-alike — if you
distribute a modified version of these marker files, it must be under the
same licence. The underlying Pfam models are dedicated to the public
domain (CC0 1.0); the TIGRFAMs models are distributed under CC BY-SA 4.0
terms. GLIMPS itself is GPL-3.0; that licence covers the GLIMPS code, not
these data files, which keep the terms stated here.

## Attribution

Please cite the GTDB when you use these markers:

- Parks, D.H., et al. (2022). "GTDB: an ongoing census of bacterial and
  archaeal diversity through a phylogenetically consistent, rank
  normalized and complete genome-based taxonomy." *Nucleic Acids
  Research*, 50, D785–D794. https://doi.org/10.1093/nar/gkab776
- Chaumeil, P.-A., et al. (2020). "GTDB-Tk: a toolkit to classify
  genomes with the Genome Taxonomy Database." *Bioinformatics*, 36,
  1925–1927. https://doi.org/10.1093/bioinformatics/btz848

Marker sets: bac120 — Parks, D.H., et al. (2018), *Nature Biotechnology*,
36, 996–1000; ar53 — Dombrowski, N., et al. (2020), *FEMS Microbiology
Letters*, 367, fnaa096.
