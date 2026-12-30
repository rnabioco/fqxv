# Benchmark results — 2026-12-29

Every fqxv mode and every field tool, on whole files, at commit `166f3af` (after v0.9.0,
unreleased; `v0.9.0-46-g166f3af`): 9 datasets × the platform's tool set. Short reads are
Illumina (MiSeq, NovaSeq 6000, GAIIx) and MGI/BGISEQ; long reads are ONT (MinION) and
PacBio HiFi on Sequel II and Revio. For paired runs the input is R1 alone. Input sizes match
the previous matrix byte for byte.

Mode names follow the current CLI. `fqxv` with no flag is what used to be `--max`,
`--fast` is the old default, and `--order shuffle` was run with `-l 9`. In the harness's
`results.tsv` they are `fqxv-max`, `fqxv` and `fqxv-shuffle`.

Run with `submit_parallel.sh`, one Slurm job per dataset and tool, 16 threads bound to 16
CPUs, on the node's own disk, once each. The tools in the time tables had a whole node to
themselves, always one with Xeon Gold 6240R CPUs, so those times compare across rows as well.
The others shared nodes of other kinds, and only their ratios are given, which do not depend
on the machine. Every fqxv row round-tripped: the content digest of
the output matched, against binned input for `bin8`/`bin4`/`bin2`, on names and bases for
the `ont` and `hifi` tables, and without names for `--order shuffle`. Among the field
tools only `fqz_comp` failed it, on the three Illumina sets, `ecoli_hifi` and `ecoli_ont`.

## Short-read, lossless

| dataset | fqxv (default) | fqxv --fast | fqxv --order shuffle | fqxv --order any | spring | fqz_comp | fqzcomp5 | zstd19 | xz9 | gzip |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rnaseq_novaseq | 27.76 | 9.94 | **34.47** | 27.76 | 25.27 | 9.80 | 11.82 | 9.59 | 9.01 | 5.05 |
| mgi_mirna_22bp | 10.23 | 10.17 | **15.14** | 10.90 | 12.22 | 12.94 | 10.48 | 6.38 | 7.57 | 4.70 |
| rnaseq_fullrange | 10.53 | 7.61 | **12.65** | 10.53 | 10.01 | 7.29 | 8.13 | 5.84 | 5.98 | 3.71 |
| ecoli_miseq | 7.58 | 4.92 | **7.87** | 7.58 | 7.31 | 4.73 | 5.78 | 5.24 | 5.13 | 2.94 |
| mgi_bgiseq_hard | 3.89 | 3.81 | 3.99 | 3.89 | **4.05** | 4.03 | 3.92 | 3.14 | 3.26 | 2.57 |

**The default is ahead of SPRING on the three Illumina sets while keeping read order**, by
4 to 10% in ratio. `--order shuffle`, which discards order and names, is the smallest on all
three and on miRNA. Both lose
to SPRING on the hard MGI case (BGISEQ-500, 137 bp), where there is
little to share between reads: `--order shuffle` by 1.4%, the default by 4%.

**On the 22 bp miRNA set the default is well behind**: SPRING (12.22) and fqz_comp (12.94) are
both smaller. The shared reference does not pay there. `--order any` gives 10.90, and
`--order shuffle` is smaller than all of them. On the other sets `--order any` now writes what
the default does.

Against the previous matrix (`31aa27f`), the default and `--order any` went from 27.46 to 27.76 on
NovaSeq, where qualities are now coded beside matches to the shared reference (#445). Every
other lossless short-read ratio is the same to two decimals.

**The default and `--order shuffle` both compress and decompress faster than SPRING on all five
sets**. The default needs more memory than SPRING, and so does `--order shuffle` except on GAIIx
and MiSeq.

Compress time / decompress time / peak compress memory:

| dataset | fqxv (default) | fqxv --fast | fqxv --order shuffle | spring |
|---|---:|---:|---:|---:|
| rnaseq_novaseq | 42 s / 7 s / 9.5 GB | 10 s / 17 s / 6.7 GB | 43 s / 7 s / 8.1 GB | 65 s / 21 s / 5.6 GB |
| mgi_mirna_22bp | 9 s / 7 s / 5.6 GB | 4 s / 5 s / 2.1 GB | 25 s / 7 s / 8.6 GB | 31 s / 11 s / 2.0 GB |
| rnaseq_fullrange | 10 s / 4 s / 4.8 GB | 5 s / 6 s / 2.9 GB | 13 s / 5 s / 3.4 GB | 26 s / 10 s / 4.0 GB |
| ecoli_miseq | 7 s / 4 s / 5.1 GB | 7 s / 11 s / 2.1 GB | 10 s / 4 s / 3.3 GB | 22 s / 9 s / 4.3 GB |
| mgi_bgiseq_hard | 5 s / 3 s / 2.0 GB | 2 s / 4 s / 0.4 GB | 5 s / 4 s / 3.2 GB | 16 s / 7 s / 1.1 GB |

## Long-read, lossless

| dataset | fqxv (default) | fqxv --fast | fqxv -l 9 | colord | colord -p ratio | zstd19 | xz9 | gzip |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| hifi_revio_wgs | **38.46** | 23.01 | 23.01 | 26.17 | 31.75 | 12.97 | 12.75 | 9.25 |
| hifi_revio_amplicon | 23.89 | 23.89 | **23.90** | 20.08 | 21.48 | 15.12 | 14.45 | 8.96 |
| ecoli_hifi | **5.07** | 5.04 | 5.05 | 4.69 | 4.71 | 3.83 | 3.84 | 2.27 |
| ecoli_ont | 3.14 | 3.08 | **3.19** | 3.05 | 3.15 | 2.38 | 2.49 | 1.94 |

**fqxv is smaller than CoLoRd on all three HiFi sets**, by 17% of the archive on Revio
WGS. On ONT only `-l 9` is; the default keeps the parallel layout and is 0.3% larger than
`colord -p ratio`. `colord` is its default priority (`-p memory`); both use `-q org` and the
platform's subcommand. `-p balanced` was not run again; on 2026-12-24 it gave 3.09×
(`ecoli_ont`), 4.69× (`ecoli_hifi`), 28.68× (`hifi_revio_wgs`) and 20.17×
(`hifi_revio_amplicon`).

Streams of the default:

| dataset | seq (b/base) | seq (bytes) | quality (bytes) | quality share | CoLoRd -p ratio seq / quality (bytes)[^cs] |
|---|---:|---:|---:|---:|---:|
| hifi_revio_wgs | 0.173 | 29,156,971 | 40,479,545 | 57% | 31,323,733 / 53,249,552 |
| hifi_revio_amplicon | 0.063 | 4,753,259 | 45,759,105 | 86% | 3,789,209 / 52,015,881 |
| ecoli_hifi | 0.053 | 10,188,315 | 601,372,396 | 98% | 8,968,647 / 648,989,181 |
| ecoli_ont | 0.915 | 34,434,880 | 157,631,914 | 82% | 28,219,120 / 163,280,824 |

[^cs]: CoLoRd's stream sizes are from 2026-12-26. Its archives came out the same size, to
    within 0.01%, in this run.

Compress time / decompress time / peak compress memory:

| dataset | fqxv (default) | fqxv --fast | fqxv -l 9 | colord -p ratio |
|---|---:|---:|---:|---:|
| hifi_revio_wgs | 110 s / 24 s / 14.7 GB | 75 s / 24 s / 10.8 GB | 86 s / 32 s / 10.6 GB | 94 s / 63 s / 4.1 GB |
| hifi_revio_amplicon | 89 s / 16 s / 5.9 GB | 57 s / 16 s / 5.0 GB | 68 s / 29 s / 5.2 GB | 167 s / 32 s / 2.9 GB |
| ecoli_hifi | 137 s / 85 s / 14.9 GB | 98 s / 73 s / 20.1 GB | 122 s / 112 s / 12.6 GB | 301 s / 126 s / 3.7 GB |
| ecoli_ont | 57 s / 19 s / 11.9 GB | 21 s / 18 s / 11.6 GB | 86 s / 110 s / 4.2 GB | 48 s / 32 s / 3.2 GB |

**`--fast` compresses faster than `colord -p ratio` on every set, and the default on
`ecoli_hifi` and the amplicon set.** CoLoRd needs less memory throughout.

**Since the previous matrix the default decompresses HiFi 25 to 47% faster and compresses it 15 to
32% faster**, and uses about 40% more memory to compress. It now splits PacBio quality for parallel decoding (#429)
and codes its two layouts at once (#428). The split costs 0.03% of the archive on Revio WGS, 0.05%
on the amplicon set and 0.15% on `ecoli_hifi`; `-l 9` does not split.

**On `ecoli_hifi` the default takes 1.4 times as long as `--fast` for 0.4% of the archive**,
and on the amplicon set 1.6 times as long for the same archive: grouping reads is tried there and
gains nothing. On Revio WGS it is worth 40% of the archive.

A comparison with v0.8.1 is in [Benchmarks](../docs/benchmarks.md#long-read-speed).

## Lossy quality (fqxv binning)

Short reads. `bin8`, `bin4` and `bin2` are with `--fast`:

| dataset | bin8 | bin4 | bin2 | --order any + bin8 | --order any + bin2 | spring ill_bin | spring binary |
|---|---:|---:|---:|---:|---:|---:|---:|
| rnaseq_novaseq | 9.94 | 9.94 | 11.37 | 27.76 | 41.44 | 25.26 | 36.92 |
| mgi_mirna_22bp | 14.29 | 16.47 | 17.67 | 15.87 | 24.11 | 18.65 | 25.06 |
| rnaseq_fullrange | 10.85 | 14.52 | 15.41 | 17.98 | 35.66 | 16.49 | 31.37 |
| ecoli_miseq | 7.58 | 9.12 | 9.71 | 16.57 | 36.29 | 15.75 | 29.90 |
| mgi_bgiseq_hard | 5.82 | 7.45 | 7.20 | 6.03 | 8.71 | 6.22 | 7.89 |

Long reads, `--quality-bin ont` or `hifi` with `--fast`, against CoLoRd's default lossy
quality. The two do not keep the same detail, so read the mean error beside the ratio:

| dataset | fqxv platform table | mean \|Δ\| | colord default | mean \|Δ\| |
|---|---:|---:|---:|---:|
| hifi_revio_wgs | 28.49 | 4.83 | 40.35 | 0.41 |
| hifi_revio_amplicon | 48.48 | 4.56 | 43.67 | 1.05 |
| ecoli_hifi | 28.94 | 14.33 | 23.46 | 6.27 |
| ecoli_ont | 7.33 | 3.35 | 7.87 | 2.64 |

## fqxv archive vs native NCBI `.sra` (lossless, default mode)

`fqxv/.sra` < 1 means the lossless default archive is smaller than the native `.sra` the
run ships in; it is on every platform (`sra_compare.sh`, both mates, `.sra` sizes from
`sracha info`).

| accession | platform | fqxv / .sra |
|---|---|---:|
| DRR174812 | NovaSeq6000 | 0.268 |
| SRR453566 | GAIIx | 0.481 |
| SRR2627175 | MiSeq | 0.525 |
| DRR205413 | ONT-MinION | 0.703 |

fqxv is ~2× smaller than the `.sra` on average (geomean 0.47). A grouped size chart of
this table is on the [Benchmarks](../docs/benchmarks.md) page.
