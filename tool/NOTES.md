# Estuary Strand 0.1.0

Estuary Strand assembles DNA from paired Illumina, Oxford Nanopore, and PacBio HiFi FASTQ inputs. It uses the CPU for all stages.

## Algorithm

### Illumina

The short-read assembler uses a bidirected de Bruijn graph with canonical 29-mers and read-observed one-base transitions. An 11-mer minimizer assigns each k-mer to a partition. Consecutive windows in a partition share a packed record. A radix count retains k-mers observed at least twice and records their flanking bases. An external merge handles partitions that exceed the in-memory sort window. The graph stores the key residue, depth, and adjacency in one 64-bit word per hash slot.

The parser clips poor-quality sequence at read ends. If a sample of the library has enough overlapping pairs, the assembler compares the two base calls in those overlaps and corrects the call with clearly lower Phred quality. Read-local depth suppresses weak k-mers seen only in much deeper contexts. A read or merged pair can restore a missing path between solid dead ends. For gaps longer than a k-mer, the uncovered interior must pass a Phred-based filter. An exact 28-base overlap can connect two otherwise open graph ends when both sides have a single compatible k-mer. The graph compacts nonbranching paths and removes weak tips and small, similar reconverging paths.

A second graph over the cleaned segments tests joins with sampled exact 23-mer anchors and verified read placements. Single reads and overlapping mates can spell sequence missing from the first graph. For other pairs, the assembler estimates the insert-length distribution from mates placed on the same segment. It tests sequence paths, exact end overlaps, and overlapping read extensions against this distribution. Multiple observations can vote on intervening bases. The final walk uses reciprocally preferred joins and stops at unresolved branches. It emits contigs without estimated-length gaps.

### HiFi and Nanopore

The long-read assembler stores reads in two bits per base and builds an index of hash-sampled seeds from read ends. It probes that index with seeds across each read. HiFi uses 21-mers at about one seed per 30 bases. Nanopore uses homopolymer-compressed 15-mers at about one seed per 10 compressed bases. Shared seeds nominate oriented read pairs and approximate offsets. The assembler validates them across the proposed overlap using position-constrained exact matches. It ignores very frequent seeds and records supported containments and dovetails.

The layout stage removes redundant overlap edges when intermediate placements explain them. It retains reciprocal joins and uses the positions of reads in existing paths to resolve additional terminal joins with collinear evidence. It cuts a layout at unresolved branches. Drafts splice reads at verified alignment anchors. The consensus stage maps supporting reads to draft tiles, anchors on exact k-mers, and aligns the spaces between anchors with a unit-cost edit wavefront. It votes on substitutions and short indels. Nanopore receives a second consensus pass and uses read observations of run lengths to correct homopolymers.

If the first Nanopore overlap pass supports too little of the library, a denser index of homopolymer-compressed 13-mers provides a second candidate graph. For inputs up to 10 Gbp with that fallback active, verified overlaps can also correct individual reads before rebuilding the regular overlap graph. The assembler adopts the rebuilt graph only when it retains sufficient read overlap coverage.

## Workflow

1. `build.sh` compiles the standalone C++20 executable. `run.sh <manifest.tsv> <out.fa> <threads>` runs it with the supplied thread limit.
2. `main.cpp` dispatches samples independently by technology. `io.cpp` resolves FASTQ paths relative to the manifest and reads plain or gzip-compressed files. It uses the zlib runtime when present and the system gzip decoder as a fallback. `common.hpp` defines shared encoding, concurrency, and I/O interfaces.
3. `short_reads.cpp` and `short_reads.hpp` handle overlapping mates and the packed paired-read cache. `short.cpp` counts k-mers, filters and compacts the graph, and cleans the intermediate segments. `short_link.cpp` and `short_link.hpp` place reads at segment ends and spell the supported joins.
4. `long.cpp` stores and sketches reads, validates overlaps, and constructs layouts. `long.hpp` defines long-read storage and indexing interfaces. `polish.cpp` computes the read-correction and draft-consensus votes.
5. `io.cpp` writes contigs in FASTA with sample identifiers. Temporary files use a working-directory subdirectory. The sample sequence files are the only biological inputs used by the executable.

## References

- Pevzner, Tang, and Waterman, 2001. *An Eulerian path approach to DNA fragment assembly*. Background for de Bruijn assembly and using read paths across branches. [PNAS](https://pmc.ncbi.nlm.nih.gov/articles/PMC55524/)
- Myers, 2005. *The fragment assembly string graph*. Background for contained reads and transitive overlap reduction. [Bioinformatics](https://doi.org/10.1093/bioinformatics/bti1114)
- Li, 2018. *Minimap2: pairwise alignment for nucleotide sequences*. Background for homopolymer-compressed seeding. [Bioinformatics](https://doi.org/10.1093/bioinformatics/bty191)
- Marco-Sola, Moure, Moreto, and Espinosa, 2021. *Fast gap-affine pairwise alignment using the wavefront algorithm*. Background for score-indexed wavefronts. Estuary Strand implements a unit-cost recurrence. [Bioinformatics](https://doi.org/10.1093/bioinformatics/btaa777)

## Development results

The supplied Illumina library has 199,855,446 read bases. Its references total 30,996,159 bases. Additional tests used simulated reads generated only from those same development references. The development scripts and their temporary files are outside the submission directory. The HiFi-like and two Nanopore-like tests measure behavior on the stated simulation, since native long-read inputs were unavailable in the development mount.

The local checker uses globally unique sampled 21-mer anchors, collinear matching blocks, and edit alignments in the spaces between anchors. Reference recovery is the union of the resulting reference intervals. Duplication is their total span divided by that union. Capped contiguity uses those blocks and the benchmark length cap. These are development estimates. The official corrected blocks, misassembly counts, read mapping, scores, and peer-tool timings were not measured because the harness scorer and comparison tools are unavailable here.

All timed preflight runs used 8 CPU threads and the same source-only copy. Wall time and peak resident memory come from GNU time. Contig counts and N50 include only sequences of at least 500 bases.

| Library | Read bases | Wall seconds | Peak MiB | Contigs | N50 (bp) | Reference recovery | Duplication | Edits per 100 kbp | Capped block factor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Supplied mini Illumina | 199,855,446 | 10.59 | 619.9 | 18,405 | 1,293 | 67.87% | 1.0018 | 11.8 | 0.0205 |
| Derived Illumina | 447,326,400 | 16.30 | 640.4 | 4,298 | 20,909 | 94.09% | 1.0004 | 5.6 | 0.5079 |
| Derived HiFi | 232,721,598 | 2.54 | 109.3 | 80 | 720,682 | 97.14% | 1.0016 | 228.3 | 0.9714 |
| Derived Nanopore | 230,538,514 | 6.54 | 209.1 | 126 | 543,879 | 98.83% | 1.0049 | 2,228.0 | 0.9776 |
| Derived higher-error Nanopore | 159,937,560 | 22.25 | 232.6 | 616 | 66,853 | 89.05% | 1.0773 | 6,025.3 | 0.8044 |

The graph-only development run on the supplied mini library took 8.43 seconds and recovered 35.34% with an N50 of 784 bp. Lowering the minimum segment length for Illumina end anchoring from 73 to 57 bases increased the supported link candidates from 43,293 to 141,029 in a separate run and reduced recovery to 66.10% and N50 to 1,221 bp. On the higher-error Nanopore simulation, adding read correction before layout increased N50 from 23,816 to 66,853 bp and reduced estimated duplication from 1.3620 to 1.0773. Runtime increased from 10.17 to 22.25 seconds and estimated recovery decreased from 89.99% to 89.05%.

The derived Illumina library used 2 x 150 bp fragments with nominal depths of 6x to 33x. The HiFi and Nanopore simulations used nominal depths of 4.5x to 12x, mean read lengths of 14.5 kb and 12 kb respectively, and random substitution, insertion, and deletion rates totaling 0.5% and 6.5%. The higher-error Nanopore test used 0.7 times the nominal depth and 1.9 times the latter error rate.

### Development commands

The development programs `mini_check.cpp`, `simulate_mini_short.py`, and `simulate_mini_long.py` reside outside `assemble/`. Commands ran from the working directory.

```sh
g++ -O3 -std=c++20 mini_check.cpp -o mini_check
python3 simulate_mini_short.py ../dev/mini/refs mini.sim > mini.sim-short.log
python3 simulate_mini_long.py ../dev/mini/refs mini.sim hifi > mini.sim-hifi.log
python3 simulate_mini_long.py ../dev/mini/refs mini.sim ont > mini.sim-ont.log
python3 simulate_mini_long.py ../dev/mini/refs mini.rough ont --scale 0.7 --error-scale 1.9 > mini.rough-sim.log
./assemble/build.sh
/usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv mini.baseline.fa 8 >mini.baseline.stdout 2>mini.baseline.log
./mini_check ../dev/mini/refs mini.baseline.fa >mini.baseline.finalcheck
```

The last three commands refer to the early graph-only build and its output. The final build used a fresh copy of the source, with the executable excluded.

```sh
python3 - <<'PY'
import shutil
shutil.copytree('assemble', 'mini.preflight', ignore=shutil.ignore_patterns('estuary'))
PY
./mini.preflight/build.sh
/usr/bin/time -v ./mini.preflight/run.sh ../dev/mini/manifest.tsv mini.final-short.fa 8 >mini.final-short.stdout 2>mini.final-short.log
./mini_check ../dev/mini/refs mini.final-short.fa >mini.final-short.check
/usr/bin/time -v ./mini.preflight/run.sh mini.sim/manifest.short.tsv mini.final-pe.fa 8 >mini.final-pe.stdout 2>mini.final-pe.log
./mini_check ../dev/mini/refs mini.final-pe.fa >mini.final-pe.check
/usr/bin/time -v ./mini.preflight/run.sh mini.sim/manifest.hifi.tsv mini.final-hifi.fa 8 >mini.final-hifi.stdout 2>mini.final-hifi.log
./mini_check ../dev/mini/refs mini.final-hifi.fa >mini.final-hifi.check
/usr/bin/time -v ./mini.preflight/run.sh mini.sim/manifest.ont.tsv mini.final-ont.fa 8 >mini.final-ont.stdout 2>mini.final-ont.log
./mini_check ../dev/mini/refs mini.final-ont.fa >mini.final-ont.check
/usr/bin/time -v ./mini.preflight/run.sh mini.rough/manifest.ont.tsv mini.final-rough.fa 8 >mini.final-rough.stdout 2>mini.final-rough.log
./mini_check ../dev/mini/refs mini.final-rough.fa >mini.final-rough.check
```

A copy with its k-mer run threshold lowered to 65,000 occurrences and its unitig spill threshold lowered to 5,000 solid k-mers exercised both disk-backed stages on the supplied library. It retained the same 28,209,183 solid k-mers and gave 67.87% recovery and a 1,293 bp N50.

```sh
python3 - <<'PY'
from pathlib import Path
import shutil
shutil.copytree('assemble', 'mini.spill-source', ignore=shutil.ignore_patterns('estuary'))
p = Path('mini.spill-source/short.cpp')
s = p.read_text()
p.write_text(s.replace('20 * 1024 * 1024', '65000')
              .replace('solid > 1200000000ULL', 'solid > 5000ULL'))
PY
./mini.spill-source/build.sh
/usr/bin/time -v ./mini.spill-source/run.sh ../dev/mini/manifest.tsv mini.spill.fa 8 >mini.spill.stdout 2>mini.spill.log
./mini_check ../dev/mini/refs mini.spill.fa >mini.spill.check
```

The anchor-length test used a separate source copy with `anchor_min` set to 57 in `short_link.cpp`. The one-thread smoke manifest used the first 400 records of each derived long-read library as plain FASTQ. The smoke run emitted 101 HiFi and 83 Nanopore contigs.

```sh
./mini.anchor57/build.sh
/usr/bin/time -v ./mini.anchor57/run.sh ../dev/mini/manifest.tsv mini.anchor57.fa 8 >mini.anchor57.stdout 2>mini.anchor57.log
./mini_check ../dev/mini/refs mini.anchor57.fa >mini.anchor57.check
./mini.preflight/run.sh mini.smoke/manifest.tsv mini.smoke.fa 1 >mini.smoke.stdout 2>mini.smoke.log
```

AddressSanitizer and UndefinedBehaviorSanitizer builds completed the supplied Illumina and derived Nanopore runs without diagnostics.

```sh
g++ -std=c++20 -O1 -g -pthread -fsanitize=address,undefined -fno-omit-frame-pointer assemble/main.cpp assemble/io.cpp assemble/short.cpp assemble/short_reads.cpp assemble/short_link.cpp assemble/long.cpp assemble/polish.cpp -ldl -o estuary.asan
ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1 ./estuary.asan ../dev/mini/manifest.tsv mini.asan-short.fa 8 >mini.asan-short.stdout 2>mini.asan-short.log
ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1 ./estuary.asan mini.sim/manifest.ont.tsv mini.asan-ont.fa 8 >mini.asan-ont.stdout 2>mini.asan-ont.log
```

## Limits

Very low coverage can leave breaks where the available reads cannot spell a connecting sequence. Repeats beyond the span of the available evidence and closely related strains can leave fragmented or collapsed paths. Singleton HiFi layouts can retain read errors. Noisy Nanopore layouts can retain substantial indel error and duplicate sequence, especially at low depth. Circular sequences are emitted as linear paths with a read-derived break point.

The graph counter and unitig compactor can spill data to the working filesystem. If the initial short-read graph exceeds the memory budget, the assembler raises the abundance cutoff and may skip singleton restoration. This can reduce recovery of low-abundance members. Peak memory and runtime for the 40 and 80 Gbp libraries were not measured because those datasets are unavailable during development.
