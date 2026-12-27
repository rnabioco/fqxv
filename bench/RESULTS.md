# Benchmark results — 2026-12-26

Every fqxv mode and every field tool, on whole files, at commit `9fdda26` (after v0.8.1,
unreleased; `v0.8.1-51-g9fdda26`): 9 datasets × the platform's tool set. Short reads are
Illumina (MiSeq, NovaSeq 6000, GAIIx) and MGI/BGISEQ; long reads are ONT (MinION) and
PacBio HiFi on Sequel II and Revio. For paired runs the input is R1 alone. Input sizes match
the previous matrix byte for byte.

Mode names follow the current CLI. `fqxv` with no flag is what used to be `--max`,
`--fast` is the old default, and `--order shuffle` was run with `-l 9`. In the harness's
`results.tsv` they are `fqxv-max`, `fqxv` and `fqxv-shuffle`.

Each dataset had an otherwise idle Bodhi `rna` node to itself, with one tool running at a
time, bound to 16 CPUs, on the node's own disk (`run_bench.sh`, one dataset per job, in
place of `submit_parallel.sh`, whose cells share nodes and use the shared filesystem).
Ratios do not depend on the machine. Every fqxv row round-tripped: the content digest of
the output matched, against binned input for `bin8`/`bin4`/`bin2`, on names and bases for
the `ont` and `hifi` tables, and without names for `--order shuffle`. Among the field
tools only `fqz_comp` failed it, on the three Illumina sets, `ecoli_hifi` and `ecoli_ont`.

## Short-read, lossless

| dataset | fqxv (default) | fqxv --fast | fqxv --order shuffle | fqxv --order any | spring | fqz_comp | fqzcomp5 | zstd19 | xz9 | gzip |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rnaseq_novaseq | 26.33 | 9.94 | **29.16** | 23.80 | 25.26 | 9.80 | 11.82 | 9.59 | 9.01 | 5.05 |
| mgi_mirna_22bp | 10.25 | 10.14 | **15.14** | 10.84 | 12.22 | 12.94 | 10.48 | 6.38 | 7.57 | 4.70 |
| rnaseq_fullrange | 10.51 | 7.60 | **11.62** | 10.20 | 10.01 | 7.29 | 8.13 | 5.84 | 5.98 | 3.71 |
| ecoli_miseq | **7.54** | 4.92 | 7.35 | 7.41 | 7.31 | 4.73 | 5.78 | 5.24 | 5.13 | 2.94 |
| mgi_bgiseq_hard | 3.80 | 3.80 | 3.89 | 3.80 | **4.05** | 4.03 | 3.92 | 3.14 | 3.26 | 2.57 |

**The default is ahead of SPRING on the three Illumina sets while keeping read order**, by
3 to 5% in ratio. `--order shuffle`, which discards order and names, is smaller still on
NovaSeq, GAIIx and miRNA, but not on MiSeq, where the default is now the smallest. Both lose
to SPRING on the hard MGI case (BGISEQ-500, 137 bp), where there is
little to share between reads.

**The default is worse than the old `--max` on the 22 bp miRNA set**: 10.25 against 10.84.
The shared reference does not pay there, and the default no longer tries reordering;
`--order any` still gives 10.84. SPRING (12.22) and fqz_comp (12.94) are both smaller
than either, and `--order shuffle` smaller than all of them.

`--fast`, `-l 9`, `--order any` and `--order shuffle` wrote short-read archives of exactly
the size they had in the 2026-08-12 matrix. Against the old `--max`, the default moved from
23.80 to 26.33 on NovaSeq, 10.20 to 10.51 on GAIIx and 7.41 to 7.54 on MiSeq.

Compress time / decompress time / peak compress memory. Machines differ between rows, so
compare along a row:

| dataset | fqxv (default) | fqxv --fast | fqxv --order shuffle | spring |
|---|---:|---:|---:|---:|
| rnaseq_novaseq | 62 s / 13 s / 10.7 GB | 12 s / 21 s / 4.2 GB | 120 s / 25 s / 18.7 GB | 75 s / 23 s / 5.7 GB |
| mgi_mirna_22bp | 12 s / 6 s / 4.5 GB | 4 s / 5 s / 1.5 GB | 38 s / 8 s / 7.0 GB | 31 s / 11 s / 2.0 GB |
| rnaseq_fullrange | 23 s / 12 s / 3.7 GB | 4 s / 7 s / 2.5 GB | 31 s / 6 s / 5.8 GB | 27 s / 10 s / 4.0 GB |
| ecoli_miseq | 25 s / 13 s / 3.5 GB | 9 s / 12 s / 1.7 GB | 26 s / 6 s / 4.9 GB | 24 s / 10 s / 4.2 GB |
| mgi_bgiseq_hard | 10 s / 4 s / 1.4 GB | 3 s / 4 s / 0.3 GB | 18 s / 5 s / 4.1 GB | 18 s / 7 s / 1.1 GB |

## Long-read, lossless

| dataset | fqxv (default) | fqxv --fast | fqxv -l 9 | colord | colord -p ratio | zstd19 | xz9 | gzip |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| hifi_revio_wgs | **38.47** | 23.01 | 23.01 | 26.17 | 31.75 | 12.97 | 12.75 | 9.25 |
| hifi_revio_amplicon | **23.90** | 23.89 | **23.90** | 20.08 | 21.48 | 15.12 | 14.45 | 8.96 |
| ecoli_hifi | **5.07** | 5.04 | 5.05 | 4.69 | 4.71 | 3.83 | 3.84 | 2.27 |
| ecoli_ont | 3.14 | 3.08 | **3.19** | 3.05 | 3.15 | 2.38 | 2.49 | 1.94 |

**fqxv is smaller than CoLoRd on all three HiFi sets**, by 17% of the archive on Revio
WGS. On ONT only `-l 9` is; the default keeps the parallel layout and is 0.3% larger than
`colord -p ratio`. `colord` is its default priority (`-p memory`); both use `-q org` and the
platform's subcommand. `-p balanced` was not run again; on 2026-12-24 it gave 3.09×
(`ecoli_ont`), 4.69× (`ecoli_hifi`), 28.68× (`hifi_revio_wgs`) and 20.17×
(`hifi_revio_amplicon`).

Streams of the default:

| dataset | seq (b/base) | seq (bytes) | quality (bytes) | quality share | CoLoRd -p ratio seq / quality (bytes) |
|---|---:|---:|---:|---:|---:|
| hifi_revio_wgs | 0.173 | 29,156,971 | 40,455,404 | 57% | 31,323,733 / 53,249,552 |
| hifi_revio_amplicon | 0.063 | 4,753,259 | 45,731,580 | 86% | 3,789,209 / 52,015,881 |
| ecoli_hifi | 0.053 | 10,188,315 | 600,466,891 | 98% | 8,968,647 / 648,989,181 |
| ecoli_ont | 0.915 | 34,434,880 | 157,631,914 | 82% | 28,219,120 / 163,280,824 |

Compress time / decompress time / peak compress memory. Compare along a row:

| dataset | fqxv (default) | fqxv --fast | fqxv -l 9 | colord -p ratio |
|---|---:|---:|---:|---:|
| hifi_revio_wgs | 679 s / 30 s / 12.2 GB | 297 s / 26 s / 11.3 GB | 360 s / 34 s / 11.5 GB | 91 s / 57 s / 4.1 GB |
| hifi_revio_amplicon | 1,108 s / 31 s / 16.4 GB | 557 s / 17 s / 16.0 GB | 613 s / 31 s / 16.4 GB | 173 s / 33 s / 2.9 GB |
| ecoli_hifi | 2,979 s / 147 s / 13.5 GB | 907 s / 85 s / 20.4 GB | 1,038 s / 131 s / 12.1 GB | 354 s / 147 s / 3.7 GB |
| ecoli_ont | 274 s / 22 s / 12.2 GB | 58 s / 21 s / 10.5 GB | 173 s / 120 s / 3.5 GB | 50 s / 35 s / 3.2 GB |

**CoLoRd compresses 5 to 8 times as fast as the default, in about a third of the memory or
less.**
**On `ecoli_hifi` the default takes 3.3 times as long as `--fast` for 0.6% of the archive**,
and on the amplicon set twice as long for 0.05%: grouping reads is tried there and gains
almost nothing. On Revio WGS it is worth 40% of the archive.

Against v0.8.1 on the same Xeon Gold 6240R nodes, HiFi compression is slower: `ecoli_hifi`
took 381 s by default then and 1,011 s with `--fast` now, for a 5.5% smaller archive, and
476 s with `--max` then against 3,381 s by default now, for 5.9%. The full comparison is in
[Benchmarks](../docs/benchmarks.md#long-read-speed).

## Lossy quality (fqxv binning)

Short reads. `bin8`, `bin4` and `bin2` are with `--fast`:

| dataset | bin8 | bin4 | bin2 | --order any + bin8 | --order any + bin2 | spring ill_bin | spring binary |
|---|---:|---:|---:|---:|---:|---:|---:|
| rnaseq_novaseq | 9.94 | 9.94 | 11.37 | 23.77 | 33.98 | 25.26 | 36.92 |
| mgi_mirna_22bp | 14.23 | 16.38 | 17.57 | 15.75 | 19.97 | 18.64 | 25.06 |
| rnaseq_fullrange | 10.84 | 14.49 | 15.37 | 17.09 | 31.95 | 16.49 | 31.37 |
| ecoli_miseq | 7.58 | 9.12 | 9.71 | 15.77 | 29.04 | 15.75 | 29.90 |
| mgi_bgiseq_hard | 5.82 | 7.44 | 7.19 | 5.82 | 7.19 | 6.22 | 7.89 |

Long reads, `--quality-bin ont` or `hifi` with `--fast`, against CoLoRd's default lossy
quality. The two do not keep the same detail, so read the mean error beside the ratio:

| dataset | fqxv platform table | mean \|Δ\| | colord default | mean \|Δ\| |
|---|---:|---:|---:|---:|
| hifi_revio_wgs | 28.49 | 4.83 | 40.35 | 0.41 |
| hifi_revio_amplicon | 48.48 | 4.56 | 43.67 | 1.05 |
| ecoli_hifi | 28.89 | 14.33 | 23.46 | 6.27 |
| ecoli_ont | 7.33 | 3.35 | 7.87 | 2.64 |

## fqxv archive vs native NCBI `.sra` (lossless, default mode)

`fqxv/.sra` < 1 means the lossless default archive is smaller than the native `.sra` the
run ships in; it is on every platform (`sra_compare.sh`, both mates, `.sra` sizes from
`sracha info`).

| accession | platform | fqxv / .sra |
|---|---|---:|
| DRR174812 | NovaSeq6000 | 0.284 |
| SRR453566 | GAIIx | 0.481 |
| SRR2627175 | MiSeq | 0.528 |
| DRR205413 | ONT-MinION | 0.703 |

fqxv is ~2× smaller than the `.sra` on average (geomean 0.47). A grouped size chart of
this table is on the [Benchmarks](../docs/benchmarks.md) page.
