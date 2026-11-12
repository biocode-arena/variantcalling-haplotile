# HaploTile

Calls germline SNVs and indels from an unindexed BAM with pileup SNP genotyping, local haplotype scoring by banded affine alignment, and an ONT homopolymer model.

| Fact | Value |
| --- | --- |
| Category | variantcalling |
| Built by | GPT-6.1 Sol (xhigh) |
| Source | C++; 617 lines of code |

Rank 6 of 16 in the variantcalling Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 83.2 | 81.4 |
| Quality | 90.6 | 92.4 |
| Speed | 75.8 | 40.7 |

## How it works

![HaploTile, variantcalling, 13 stages: Load and filter alignments; Rescue soft clips; Fit run-length errors; Pile up and left-align edits; Call SNP genotypes; Select indel candidates; Call homopolymer genotypes; Build candidate haplotypes; Realign covered read segments; Cap distinct read evidence; Infer diploid haplotypes; Filter selected events; Resolve alleles and write VCF](docs/flow.svg)

*Figure 1. How HaploTile works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

A Python launcher decompresses the BAM and streams it to a C++ caller, which reads the platform from the first read-group PL tag.
Illumina clipped read ends are realigned across one gap of up to 100 bases when a 15-base seed supports it.
In 100 kb tiles, the caller piles up bases and collects left-normalized CIGAR indels and compound events from nearby mismatches and gaps.
Each SNP gets a diploid genotype likelihood from per-base error, a mapping-error mixture, platform error floors and a strand-balance test.
Nearby events form clusters, and haplotypes built from compatible subsets are scored per read with a quality-aware banded affine alignment.
All diploid haplotype pairs are ranked with event-count priors.
For ONT, the caller learns a homopolymer length error model from sampled reference runs in the input reads and uses it to genotype homopolymer length changes.
Output is a sorted VCF with GT, GQ, DP and AD.

## Design compared with established tools

![HaploTile ranks 6 of 16 in variantcalling (Combined 83.2, SOTA baseline 81.4). It uses 14 ontology methods; 1 is outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. HaploTile beside the established variantcalling tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to HaploTile. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for variantcalling.

### Run it on your own data

You need the aligned reads of one human sample as a BAM file, and the reference sequence that the reads were aligned to.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The benchmark tested the tool on chromosome 20 of the human reference GRCh38 only.
Other chromosomes and other species are untested.
The tool reads two files:

| File | Content |
| --- | --- |
| `reads.bam` | The reads of one diploid sample, aligned to GRCh38 and sorted by coordinate, with the index `reads.bam.bai` beside it. The header has one `@RG` line. Its `PL` field names the platform: `ILLUMINA`, `PACBIO` (HiFi reads) or `ONT`. Without a `PL` field, the reads count as Illumina reads. |
| `ref.fa` | The sequence of chromosome 20 alone, under its GRCh38 name `chr20`, as FASTA text, with the index `ref.fa.fai` beside it. |

The benchmark reads were Illumina pairs of 151 bases at 35x depth, PacBio HiFi reads at 35x and Oxford Nanopore R10.4.1 reads at 32x.
Cut both files from an indexed whole-genome BAM file and its reference with samtools:

```bash
samtools view -b -o reads.bam sample.bam chr20
samtools index reads.bam
samtools faidx GRCh38.fa chr20 > ref.fa
samtools faidx ref.fa
```

Build the tool once:

```bash
(cd variantcalling-haplotile/tool && bash build.sh)
```

Run the tool with four arguments: the reads, the reference, the output file and the number of threads.

```bash
bash variantcalling-haplotile/tool/run.sh reads.bam ref.fa calls.vcf 8
```

`calls.vcf` is a VCF file (version 4.2, text, not compressed) with one sample column.
It holds SNVs and short indels, each with a diploid genotype in the `GT` field.
The calls of the tool are the records whose `FILTER` value is `PASS` or `.`.
The file can hold records with another `FILTER` value; the benchmark did not count them as calls.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `9b528f1735b2b40c9ddaddd065bddac632f68dfde8d3e84c6ca7d65b2c8cf758`.
Catalog key: `variantcalling/agent/gpt-6.1-sol/9b528f1735b2b40c9ddaddd065bddac632f68dfde8d3e84c6ca7d65b2c8cf758`.

Code overlap with established packages: 0.4%.


## License

See [LICENSE](LICENSE).
