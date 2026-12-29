[![Crates.io](https://img.shields.io/crates/v/fastdedup?color=orange&label=cargo)](https://crates.io/crates/fastdedup)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/fdedup?label=bioconda&color=brightgreen)](https://anaconda.org/bioconda/fdedup)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19113937.svg)](https://doi.org/10.5281/zenodo.19113937)

# FastDedup

> **Work in progress.** Version 1.4.0 works and is tested, but it has not been released and its options can still change. Bioconda and crates.io still have version 1.2.2.

Removes PCR duplicates from FASTQ and FASTA files, for single reads and for pairs. Two reads are copies when all their letters are the same, and two pairs when that is so for both reads. The first copy is kept, and the reads stay in their order.

It keeps a fingerprint of each read in memory, not the read itself, so it is fast and needs little memory. The method and the comparison with other tools are in the [paper](https://www.biorxiv.org/content/10.64898/2026.04.29.721745v1).

![Time and memory of six tools for up to 300 million pairs](imgs/PE.svg)

*Pairs from plain files to plain files, from the paper, measured with version 1.0.0. `h64` and `h128` are the two sizes of the fingerprint. Memory is in MB.*

Part of [FastSuite](https://github.com/RaphaelRibes/FastSuite).

## Install

Bioconda and crates.io have version 1.2.2. Its command is `fdedup`, and its options are in the [README of that version](https://github.com/RaphaelRibes/FastDedup/blob/v1.2.2/README.md).

```bash
pixi global install -c conda-forge -c bioconda fdedup      # or the same with conda install
cargo install fastdedup
```

The version described here has to be built from source. You need [pixi](https://pixi.sh), which brings the right compiler:

```bash
pixi run build        # the program is target/release/fastdedup
```

## Use

```bash
# pairs, with four threads for the compression
fastdedup -1 R1.fastq.gz -2 R2.fastq.gz -o kept_R1.fastq.gz -p kept_R2.fastq.gz -j 4

# how many copies are there? Nothing is written
fastdedup -1 R1.fastq.gz -2 R2.fastq.gz --dry-run

# in a pipe
zcat reads.fastq.gz | fastdedup -1 - -o - | gzip > kept.fastq.gz

# keep one of each, and write how many there were into its name
fastdedup -1 reads.fastq.gz -o kept.fasta --abundance
```

The endings of the names decide what is written: FASTQ or FASTA, plain or `.gz`. For a pipe, choose with `--out-format` and `--out-compression`. `--json FILE` writes a report for programs, and `fastdedup --help` lists every option.

## Good to know

- **One reading error makes two copies different**, and then both stay. Tools that place the reads on a genome first find more copies.
- **A plain output that already exists is continued, not replaced.** Its reads count as seen, a last read that was cut off is removed, and only new reads are added. So a run that was stopped can go on. `--force` starts again. A gzipped output cannot be continued.
- **Fingerprints have 64 bits**, until the chance that two different reads share one is above the limit of `--threshold`. Then they have 128. Choose yourself with `--hash`.
- **When memory is short**, `--pre-count` reads the input once more and reserves exactly what is needed.

## What `-j` does

One thread reads, compares and writes. The others only compress. So `-j` makes a
gzipped output faster, and changes nothing for a plain one. `-j N` is a limit: a run
never has more than N threads.

Seconds for five million pairs from gzipped files, on a Ryzen 7 5800X3D with 8 cores
and 16 threads (median of three runs, 28 December 2026):

| output | `-j 1` | `-j 2` | `-j 4` | `-j 8` | `-j 16` | size of the output | memory at `-j 16` |
|---|---:|---:|---:|---:|---:|---:|---:|
| plain | 4.94 | 4.92 | 4.93 | 4.93 | 4.93 | 3,038 MB | 76 MB |
| gzip, `--gz-level 1` | 12.1 | 6.44 | 5.06 | 5.12 | 4.70 | 1,453 MB | 96 MB |
| gzip, `--gz-level 6` (default) | 84.6 | 42.8 | 21.4 | 11.5 | 7.32 | 780 MB | 106 MB |

If time matters more than size, change the level before you add threads. On one thread
`--gz-level 1` is 7.0 times faster than the default, for files 1.86 times as large.

From `-j 2` on, the output is compressed in blocks of 256 KiB, side by side. Each block
knows the 32 KiB before it, so the file is hardly larger: by 0.03 % over 102 real
libraries, and by 0.09 % in the worst of them. It is one ordinary gzip file.

The reads are the same at every `-j`. A plain output is the same file, byte for byte. A
gzipped output has the same bytes from `-j 2` on, and other bytes at `-j 1`, which
compresses in one piece.

## Coming from 1.2.2

- The command is now `fastdedup`. The options keep their old names too.
- `-o` is required. Without it, 1.2.2 wrote `output_R1.fastq.gz`.
- Everything that is new is in the [CHANGELOG](CHANGELOG.md).

## Tests

```bash
pixi run test
```

## Citation

If you use FastDedup in your work, please cite:

> Ribes R., Mandier C., Baniel A. FastDedup: a fast and memory-efficient tool for read deduplication. *bioRxiv* 2026.04.29.721745 (2026). doi:[10.64898/2026.04.29.721745](https://www.biorxiv.org/content/10.64898/2026.04.29.721745v1)

To cite the exact version of the program, take its DOI from [Zenodo](https://doi.org/10.5281/zenodo.19113937).

## Licence

MIT, see [LICENSE](LICENSE).

## Authors

[Raphaël Ribes](https://www.raphaelrib.es) - ISDM, Univ Montpellier, CIRAD, INSERM, Montpellier, France (coding and design)

[Céline Mandier](https://gitlab.in2p3.fr/celine.mandier1) - ISDM, Univ Montpellier, CIRAD, INSERM, Montpellier, France (design)

[Alice Baniel](mailto:alice.baniel@umontpellier.fr) - ISEM, Univ Montpellier, CNRS, IRD, Montpellier, France (funding)

## Acknowledgements

Computations were performed on the ISDM-MESO HPC platform, funded in the framework of State-region planning contracts (Contrat de plan État-région – CPER) by the French Government, the Occitanie/Pyrénées-Méditerranée Region, Montpellier Méditerranée Métropole, and the University of Montpellier.

Funding came from a grant awarded to Alice Baniel by the University of Montpellier (I-SITE Excellence Programme 2022 - SOFIT).
