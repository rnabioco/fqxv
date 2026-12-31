# Benchmark results — 2026-12-31

Every fqxv mode and every field tool, on whole files, with v0.12.0 (commit `6e5302c`):
11 datasets × the platform's tool set. Short reads are
Illumina (MiSeq, NovaSeq 6000, NovaSeq X, GAIIx) and MGI/BGISEQ; long reads are ONT (MinION
and PromethION) and PacBio HiFi on Sequel II and Revio. For paired runs the input is R1 alone.

Mode names follow the current CLI, and `--order shuffle` was run with `-l 9`. In the harness's
`results.tsv` they are `fqxv-max`, `fqxv` and `fqxv-shuffle`.

Run with `submit_parallel.sh`, one Slurm job per dataset and tool, 16 threads bound to 16
CPUs, on the node's own disk, once each. The tools in the time tables had a whole node to
themselves, always one with Xeon Gold 6240R CPUs, so those times compare across rows as well.
The others shared nodes of other kinds, and only their ratios are given, which do not depend
on the machine. Every fqxv row round-tripped: the content digest of
the output matched, against binned input for `bin8`/`bin4`/`bin2`, on names and bases for
the `ont` and `hifi` tables, and without names for `--order shuffle`. Among the field
tools only `fqz_comp` failed it, on the four Illumina sets, `ecoli_hifi`, `ecoli_ont` and
`ecoli_promethion`.

## Short-read, lossless

| dataset | fqxv (default) | fqxv --fast | fqxv --order shuffle | fqxv --order any | spring | fqz_comp | fqzcomp5 | zstd19 | xz9 | gzip |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rnaseq_novaseq | 28.18 | 9.94 | **34.98** | 28.18 | 25.26 | 9.80 | 11.82 | 9.59 | 9.01 | 5.05 |
| ath_novaseqx | 21.69 | 11.94 | **27.99** | 21.69 | 16.14 | 12.47 | 12.33 | 9.02 | 9.21 | 6.19 |
| mgi_mirna_22bp | 10.23 | 10.17 | **15.14** | 10.90 | 12.22 | 12.94 | 10.48 | 6.38 | 7.57 | 4.70 |
| rnaseq_fullrange | 10.67 | 7.61 | **12.83** | 10.67 | 10.01 | 7.29 | 8.13 | 5.84 | 5.98 | 3.71 |
| ecoli_miseq | 7.59 | 4.92 | **7.90** | 7.59 | 7.31 | 4.73 | 5.78 | 5.24 | 5.13 | 2.94 |
| mgi_bgiseq_hard | 3.89 | 3.81 | 3.99 | 3.89 | **4.05** | 4.03 | 3.92 | 3.14 | 3.26 | 2.57 |

**The default is ahead of SPRING on the four Illumina sets while keeping read order**, by
4 to 34% in ratio, most on NovaSeq X. `--order shuffle`, which discards order and names, is the
smallest on all four and on miRNA. Both lose
to SPRING on the hard MGI case (BGISEQ-500, 137 bp), where there is
little to share between reads: `--order shuffle` by 1.4%, the default by 4%.

**On the 22 bp miRNA set the default is well behind**: SPRING (12.22) and fqz_comp (12.94) are
both smaller. The shared reference does not pay there. `--order any` gives 10.90, and
`--order shuffle` is smaller than all of them. On the other sets `--order any` writes what
the default does.

**The default and `--order shuffle` decompress faster than SPRING on all six sets, and
compress faster on five.** On NovaSeq 6000 the default takes as long as SPRING and shuffle
slightly longer. The default needs more memory than SPRING, and so does `--order shuffle`
except on GAIIx and MiSeq.

Compress time / decompress time / peak compress memory:

| dataset | fqxv (default) | fqxv --fast | fqxv --order shuffle | spring |
|---|---:|---:|---:|---:|
| rnaseq_novaseq | 66 s / 7 s / 9.0 GB | 10 s / 17 s / 5.9 GB | 69 s / 7 s / 8.4 GB | 66 s / 21 s / 5.7 GB |
| ath_novaseqx | 106 s / 13 s / 15.6 GB | 12 s / 17 s / 8.2 GB | 106 s / 11 s / 13.7 GB | 194 s / 29 s / 5.8 GB |
| mgi_mirna_22bp | 9 s / 7 s / 5.2 GB | 3 s / 4 s / 2.2 GB | 25 s / 8 s / 8.6 GB | 31 s / 11 s / 2.0 GB |
| rnaseq_fullrange | 18 s / 4 s / 4.9 GB | 5 s / 6 s / 3.1 GB | 21 s / 5 s / 3.5 GB | 26 s / 10 s / 4.0 GB |
| ecoli_miseq | 13 s / 4 s / 4.5 GB | 7 s / 11 s / 2.1 GB | 16 s / 4 s / 3.5 GB | 22 s / 9 s / 4.4 GB |
| mgi_bgiseq_hard | 5 s / 3 s / 2.0 GB | 2 s / 4 s / 0.4 GB | 5 s / 4 s / 3.3 GB | 16 s / 7 s / 1.1 GB |

## Long-read, lossless

| dataset | fqxv (default) | fqxv --fast | fqxv -l 9 | colord | colord -p ratio | zstd19 | xz9 | gzip |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| hifi_revio_wgs | **38.46** | 23.00 | 23.01 | 26.17 | 31.75 | 12.97 | 12.75 | 9.25 |
| hifi_revio_amplicon | 23.88 | 23.88 | **23.90** | 20.08 | 21.48 | 15.12 | 14.45 | 8.96 |
| ecoli_hifi | **5.07** | 5.04 | 5.05 | 4.69 | 4.71 | 3.83 | 3.84 | 2.27 |
| ecoli_ont | 3.41 | 3.08 | **3.43** | 3.05 | 3.15 | 2.38 | 2.49 | 1.94 |
| ecoli_promethion | 6.61 | 6.10 | **6.66** | 5.80 | 6.03 | 4.78 | 4.70 | 2.64 |

**The fqxv default is smaller than CoLoRd on all five sets**: by 17% of the archive on Revio
WGS, 8% on ONT (MinION) and 9% on PromethION, against `-p ratio`. `colord` is its default
priority (`-p memory`); both use `-q org` and the
platform's subcommand. `-p balanced` was not run again; on 2026-12-24 it gave 3.09×
(`ecoli_ont`), 4.69× (`ecoli_hifi`), 28.68× (`hifi_revio_wgs`) and 20.17×
(`hifi_revio_amplicon`).

Streams of the default:

| dataset | seq (b/base) | seq (bytes) | quality (bytes) | quality share | CoLoRd -p ratio seq / quality (bytes) |
|---|---:|---:|---:|---:|---:|
| hifi_revio_wgs | 0.173 | 29,156,971 | 40,479,545 | 57% | 31,323,733 / 53,249,551 |
| hifi_revio_amplicon | 0.063 | 4,753,259 | 45,772,956 | 86% | 3,789,209 / 52,015,881 |
| ecoli_hifi | 0.053 | 10,188,315 | 601,372,396 | 98% | 8,968,646 / 648,989,181 |
| ecoli_ont | 0.538 | 20,244,187 | 156,840,180 | 89% | 28,219,116 / 163,280,824 |
| ecoli_promethion | 0.128 | 21,589,808 | 385,343,983 | 94% | 27,407,015 / 418,976,559 |

Compress time / decompress time / peak compress memory:

| dataset | fqxv (default) | fqxv --fast | fqxv -l 9 | colord -p ratio |
|---|---:|---:|---:|---:|
| hifi_revio_wgs | 111 s / 24 s / 14.4 GB | 75 s / 24 s / 10.8 GB | 87 s / 33 s / 10.5 GB | 93 s / 63 s / 4.2 GB |
| hifi_revio_amplicon | 91 s / 16 s / 5.9 GB | 57 s / 16 s / 5.0 GB | 70 s / 30 s / 5.2 GB | 167 s / 32 s / 2.9 GB |
| ecoli_hifi | 140 s / 88 s / 10.5 GB | 98 s / 69 s / 15.4 GB | 129 s / 118 s / 11.3 GB | 301 s / 126 s / 3.7 GB |
| ecoli_ont | 63 s / 55 s / 7.0 GB | 21 s / 18 s / 6.7 GB | 161 s / 158 s / 4.9 GB | 48 s / 32 s / 3.2 GB |
| ecoli_promethion | 143 s / 131 s / 12.3 GB | 92 s / 60 s / 13.0 GB | 406 s / 522 s / 8.0 GB | 429 s / 94 s / 5.3 GB |

**`--fast` compresses faster than `colord -p ratio` on every set, and the default on
`ecoli_hifi`, `ecoli_promethion` and the amplicon set.** CoLoRd needs less memory throughout.

**Nanopore archives of the default and `-l 9` are slow to decompress**, because of the [k-mer
graph coder](../docs/design/longread.md#the-k-mer-graph-coder): 55 s for the MinION run and
131 s for the PromethION run by default, against 32 s and 94 s for `colord -p ratio`.

**On `ecoli_hifi` the default takes 1.4 times as long as `--fast` for 0.5% of the archive**,
and on the amplicon set 1.6 times as long for the same archive: grouping reads is tried there and
gains nothing. On Revio WGS it is worth 40% of the archive.

## Lossy quality (fqxv binning)

Short reads. `bin8`, `bin4` and `bin2` are with `--fast`:

| dataset | bin8 | bin4 | bin2 | --order any + bin8 | --order any + bin2 | spring ill_bin | spring binary |
|---|---:|---:|---:|---:|---:|---:|---:|
| rnaseq_novaseq | 9.94 | 9.94 | 11.37 | 28.18 | 42.37 | 25.26 | 36.92 |
| ath_novaseqx | 11.94 | 11.94 | 12.25 | 21.69 | 22.68 | 16.14 | 16.73 |
| mgi_mirna_22bp | 14.29 | 16.47 | 17.67 | 15.87 | 24.11 | 18.64 | 25.05 |
| rnaseq_fullrange | 10.85 | 14.52 | 15.41 | 18.41 | 37.39 | 16.49 | 31.37 |
| ecoli_miseq | 7.58 | 9.12 | 9.71 | 16.63 | 36.61 | 15.75 | 29.89 |
| mgi_bgiseq_hard | 5.82 | 7.45 | 7.20 | 6.03 | 8.71 | 6.22 | 7.89 |

Long reads, `--quality-bin ont` or `hifi`, with `--fast` (from the matrix) and in default
mode (measured apart, with the binary of this run), against CoLoRd's default lossy
quality. The tools do not keep the same detail, so read the mean error beside the ratio:

| dataset | fqxv table, --fast | fqxv table, default | mean \|Δ\| | colord default | mean \|Δ\| |
|---|---:|---:|---:|---:|---:|
| hifi_revio_wgs | 28.49 | 56.72 | 4.83 | 40.35 | 0.41 |
| hifi_revio_amplicon | 48.47 | 48.47 | 4.56 | 43.67 | 1.05 |
| ecoli_hifi | 28.94 | 29.87 | 14.33 | 23.46 | 6.27 |
| ecoli_ont | 7.33 | 9.45 | 3.35 | 7.87 | 2.64 |
| ecoli_promethion | 30.09 | 47.72 | 10.18 | 37.17 | 4.46 |

## fqxv archive vs native NCBI `.sra` (lossless, default mode)

`fqxv/.sra` < 1 means the lossless default archive is smaller than the native `.sra` the
run ships in; it is on every platform (`sra_compare.sh`, both mates, `.sra` sizes from
`sracha info`).

| accession | platform | fqxv / .sra |
|---|---|---:|
| DRR174812 | NovaSeq6000 | 0.261 |
| ERR13510779 | NovaSeqX | 0.372 |
| SRR453566 | GAIIx | 0.466 |
| SRR2627175 | MiSeq | 0.523 |
| DRR205413 | ONT-MinION | 0.648 |

fqxv is ~2.3× smaller than the `.sra` on average (geomean 0.43). A grouped size chart of
this table is on the [Benchmarks](../docs/benchmarks.md) page.
