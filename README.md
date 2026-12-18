# ProfileMetaNanni 1.3.0 benchmark

This repository provides the measurement scripts and run records for the study of local taxonomic profiling of shotgun metagenomes with [ProfileMetaNanni 1.3.0](https://github.com/GiampieroFederici/profilemetananni/tree/4919b2e65134921787332e0bdb28bb771148d2de). The software link identifies the exact revision tested. The paper's supplementary workbook presents the results in Tables S1–S14. This deposit supports an independent check of the historical benchmark.

## What to inspect

- [Historical scripts](Technical/Benchmark/historical/) record the benchmark procedures for Colab and WSL2. [The external monitor](Technical/Benchmark/watch_group.py) sampled the local Linux control group.
- [Run records](Technical/Benchmark/runs/) contain the original run IDs used in Tables S5 and S6. For example, [H01 A](Technical/Benchmark/runs/F2_H01_A_T02/) and [H01 B](Technical/Benchmark/runs/F2_H01_B_T01/) form one pair. Use the full ID including the attempt number.
- [Excluded runs](Technical/Benchmark/excluded/) document two preflight failures and one interrupted diagnostic. These do not contribute to the 17 completed runs.
- [Reference records](Technical/Benchmark/reference/) and [the measurement archive](Technical/Telemetry.zip) include database identifiers, reference checksums, sample metadata, filter counts, time series and the comparison tables used for verification.

## Study design

Seven Colab Enterprise pairs compared the command-line workflow (A) with ProfileMetaNanni (B). Three further runs used B alone on a laptop under WSL2. H01–H03 are technical repeats of one input. The three subsequent functional checks reported in the supplement are separate from these timings.

| Colab | ENA run | Material | Corresponding local run |
| --- | --- | --- | --- |
| H01–H03 | [SRR4875279](https://www.ebi.ac.uk/ena/browser/view/SRR4875279) | Salami, day 7 | W01 (paired with H01 B for comparison) |
| H04 | [SRR4875292](https://www.ebi.ac.uk/ena/browser/view/SRR4875292) | Salami, day 40 | W02 |
| H05 | [ERR4757815](https://www.ebi.ac.uk/ena/browser/view/ERR4757815) | Milk kefir FS12 | W03 |
| H06 | [ERR4757841](https://www.ebi.ac.uk/ena/browser/view/ERR4757841) | Milk kefir FS43 | — |
| H07 | [ERR2984773](https://www.ebi.ac.uk/ena/browser/view/ERR2984773) | Mock community | — |

## Verify the archived measurements offline

Download or clone this repository into a fresh directory. From its root, use Python 3.11 and the standard library. The following commands unpack the 81 tab-separated inputs under their original relative paths and run the [measurement check](Technical/Benchmark/audit_runs.py).

```sh
cd Technical
python -m zipfile -e Telemetry.zip .
python -B Benchmark/audit_runs.py
```

Expected output

```text
17 historical runs, 5 inputs and 34 stage rows verified against telemetry.
```

The check reconstructs Stage_Memory.tsv, Benchmark/filters.tsv and Benchmark/run_diagnostics.tsv and compares them with the archived values. To export the recalculated tables, supply `--write NEW_DIRECTORY` to the same script. A checksum list for the distributed files is available in [SHA256SUMS.txt](SHA256SUMS.txt).

## Reading the evidence

The files retain their original field names, including Italian labels. `misura.json` and `eventi_cronometro.jsonl` define the measurement intervals. `memoria.tsv` records process-tree proportional set size (PSS). The Linux control group has a different scope. The 8 GiB limit applied to that process group on a laptop with 32 GiB of physical RAM and NVMe storage. The records do not establish minimum hardware requirements.

Machine-specific prefixes were replaced by placeholders, node identifiers removed and boot groups recoded. The fastp JSON files retain their summary sections. Sampled argument vectors can miss short processes. The historical records did not capture the database-loading variable. The historical scripts describe the test environments and require their original dependencies. Use the offline check above to audit measurements without running the profilers.

The deposit contains no sequencing reads or reference databases. The original data and software remain subject to their respective terms. For profile comparisons, retained marker assignments, synthetic tests and later checks, see the supplementary material accompanying the study.
