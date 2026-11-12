# Germline small-variant caller

## Build and run

```sh
variantcaller/build.sh
variantcaller/run.sh reads.bam ref.fa out.vcf 8
```

The submission contains source and build instructions, with no prebuilt executable. `build.sh` compiles the original C++17 implementation using GCC and OpenMP and writes its output beside the source. `run.sh` builds if needed. Python 3's standard library supplies gzip/BGZF decoding and process orchestration. No packages, external bioinformatics programs, pretrained models, downloads, or GPU are used.

The launcher bounds CPU affinity and OpenMP to the requested thread count. Decompression overlaps parsing; calling begins after the BAM stream ends. The BAM is read once. Reference and alignments remain in memory. Sequences retain BAM's lossless four-bit encoding, and qualities and CIGARs are retained. Optional `CG:B:I` long-CIGAR arrays are supported. Neither index is required.

## Algorithm

**Platform and read selection.** The first read-group line carrying PL selects Illumina, HiFi, or ONT; missing PL defaults to Illumina. Unmapped, secondary, QC-failed, and duplicate alignments are removed. Long-read supplementary alignments with mapping quality at least 10 are accepted. Mapping-quality-zero reads are removed unless rescued by a properly paired, well-mapped Illumina mate at the declared mate coordinate. Names identify molecules and mates only. Overlapping mates and supplementary pieces contribute at most one observation per molecule at a site.

**Soft clips.** Illumina read ends can be extended across one insertion or deletion of at most 100 bases. This requires a proper pair, sufficient mapping and base quality, a 15-base exact seed containing at least three distinct bases, at least 15 bases after the gap, and a strong improvement over ungapped alignment. Only short clips are considered. The validated extension changes the in-memory CIGAR before candidate generation. Long-read clips are masked instead.

**Candidates.** Overlapping 100 kb tiles collect quality-filtered A/C/G/T observations and CIGAR gaps up to 100 bases. Illumina base observations require quality 13; long reads require 10. Aligned ends and sequence beside large clips are trimmed. Indels are trimmed and shifted left against the reference, collecting support across inconsistent repeat placements. Illumina mismatches and gaps separated by at most six matching bases also form observed compound allele candidates. This provides short local read assemblies. Compound alleles receive a larger event prior than primitive alleles.

**SNP genotypes.** All diploid genotypes over supported alleles are evaluated with individual base-error probabilities and mapping-error mixtures. Platform-specific error floors, non-reference priors, and a small homozygous-alternate reference-read tail provide calibration. Improper pairs and extensive clips reduce Illumina mapping evidence. The quality cutoff rises from 10 to 15 with depth. Two independent molecules can establish a low-depth call. Strong orientation imbalance is rejected.

**Indels and haplotypes.** Nearby SNP and indel candidates form local clusters. Compatible subsets define haplotypes; sequence-identical hypotheses collapse, preferring primitive descriptions. A bounded hypothesis set and quality-aware, banded affine-gap dynamic program score extracted read segments. All diploid haplotype pairs are evaluated by mixing read likelihoods and adding event-count priors. Per-event alternatives supply variant and genotype quality. Overlapping selected alleles become multiallelic records. Reads must span the repeat and anchors to inform repeat length. Partial compound alleles are censored consistently with component alleles. Reliable SNP pileups can resolve uncertain cluster genotypes. Long-read indel genotypes also check direct gap-versus-ungapped evidence, treating other gap alleles as missing observations.

**ONT homopolymers.** Input reads calibrate a homopolymer-length confusion model. Sampled reference runs of length 3-70 supply observed lengths from their CIGARs. Training excludes low-mapping-quality reads, supplementary pieces, poorly covered runs, and runs inconsistent with the modal reference cohort. Empirical length-error distributions are smoothed across neighboring lengths and with insertion/deletion Poisson priors. Prior rates are estimated from input-read moments. Homopolymer candidates are genotyped using these learned distributions and mapping-error mixtures. This distinguishes recurring sequencing length errors from germline length changes without truth or known-variant resources.

**Output and scope.** Output is sorted plain VCF v4.2 on chr20, with one sample and diploid GT first. REF strings come from the FASTA. GT, GQ, DP, and informative allelic depths are emitted. A reference-only record preserves the nonempty-output contract when there are no calls. Structural variants are outside scope. Finite haplotype beams, the 100-base gap limit, and the need for spanning repeat evidence limit difficult-region recall. Alignment uses local windows, including for reads hundreds of kilobases long.

## Development results

Only the supplied development truth was consulted. Test generators, subsamples, self-scores, and validation helpers stayed outside this directory and are not used by the caller. No research sources or competing implementations were consulted.

The final exact normalized allele/dosage proxy on the mini slice gave SNP F1 **0.99926** and indel F1 **0.99602**. Compound representation accounts for the remaining exact-key differences: a separate local diploid haplotype enumerator found all **1,447** confident-region clusters equivalent to the development truth. This is a development proxy, not official hap.py evaluation.

A pair-preserving approximately 10x subsample gave exact proxy SNP F1 **0.96193** and indel F1 **0.90188**. Six additional independently seeded approximately 10x subsamples gave pooled proxy F1 **0.95567** for SNPs and **0.89675** for indels. Genotype errors count in these results.

An original projected-haplotype simulator exercised all three platforms. The final HiFi simulation matched all 187 SNP and 162 indel truth alleles. The ONT simulation gave SNP F1 **1.0** and indel F1 **0.97484**. These are simulations, not real long-read benchmark measurements. In an Illumina clipping stress test, clip rescue raised indel proxy F1 from **0.90169** to **0.99690**, with no extra calls.

A fresh-directory mini run took **1.22 seconds**, with **180,604 KiB** peak RSS. An 8 Mb replicated dev-data scaling test took **3.78 seconds**, with **802,600 KiB** peak RSS, at eight threads. Whole-chromosome runtime was not measured. Warning-enabled compilation was clean. ASan and UBSan passed on clipped-read and long-read/long-CIGAR tests. Other checks covered 500 kb reads, long hard and soft clips, overlapping supplementary records, more than 65,535 CIGAR operations, absent PL, empty input, one-thread execution, allele-depth consistency, and the supplied VCF validator.

## Commands executed

Commands were run from the writable work directory. Development helper scripts are outside the copied submission. Earlier output names refer to earlier source iterations. The initial dynamic C++ runtime ABI failure was fixed using static libstdc++ and libgcc linkage in build.sh.

```sh
variantcaller/build.sh
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa baseline.vcf 8 > baseline.log 2>&1
python dev_eval.py baseline.vcf
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa realign1.vcf 8 > realign1.log 2>&1
python dev_eval.py realign1.vcf
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa hap1.vcf 8 > hap1.log 2>&1
python dev_eval.py hap1.vcf
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa hap2.vcf 8 > hap2.log 2>&1
python dev_eval.py hap2.vcf
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa hap3.vcf 8 > hap3.log 2>&1
python dev_eval.py hap3.vcf
python dev_make_inputs.py
variantcaller/run.sh dev10.bam ../dev/mini/ref.fa dev10.vcf 8 > dev10.log 2>&1
python dev_eval.py dev10.vcf
variantcaller/run.sh dev5.bam ../dev/mini/ref.fa dev5.vcf 8 > dev5.log 2>&1
python dev_eval.py dev5.vcf
variantcaller/run.sh dev_hifi.bam ../dev/mini/ref.fa dev_hifi.vcf 8 > dev_hifi.log 2>&1
python dev_eval.py dev_hifi.vcf
variantcaller/run.sh dev_ont.bam ../dev/mini/ref.fa dev_ont.vcf 8 > dev_ont.log 2>&1
python dev_eval.py dev_ont.vcf
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa tune1.vcf 8 > tune1.log 2>&1
python dev_eval.py tune1.vcf
variantcaller/run.sh dev10.bam ../dev/mini/ref.fa tune1_10.vcf 8 > tune1_10.log 2>&1
python dev_eval.py tune1_10.vcf
variantcaller/run.sh dev5.bam ../dev/mini/ref.fa tune1_5.vcf 8 > tune1_5.log 2>&1
python dev_eval.py tune1_5.vcf
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa mate.vcf 8 > mate.log 2>&1
python dev_eval.py mate.vcf
variantcaller/run.sh dev10.bam ../dev/mini/ref.fa mate10.vcf 8 > mate10.log 2>&1
python dev_eval.py mate10.vcf

python synthetic.py
variantcaller/run.sh synthetic/ILLUMINA.bam synthetic/ref.fa synthetic/ILLUMINA.vcf 8 > synthetic/ILLUMINA.log 2>&1
python dev_eval.py synthetic/ILLUMINA.vcf synthetic
variantcaller/run.sh synthetic/PACBIO.bam synthetic/ref.fa synthetic/PACBIO.vcf 8 > synthetic/PACBIO.log 2>&1
python dev_eval.py synthetic/PACBIO.vcf synthetic
variantcaller/run.sh synthetic/ONT.bam synthetic/ref.fa synthetic/ONT.vcf 8 > synthetic/ONT.log 2>&1
python dev_eval.py synthetic/ONT.vcf synthetic
/usr/bin/time -v variantcaller/run.sh synthetic/ONT.bam synthetic/ref.fa synthetic/ONT_hp.vcf 8 > synthetic/ONT_hp.log 2>&1
python dev_eval.py synthetic/ONT_hp.vcf synthetic
/usr/bin/time -v variantcaller/run.sh synthetic/ONT.bam synthetic/ref.fa synthetic/ONT_hp2.vcf 8 > synthetic/ONT_hp2.log 2>&1
python dev_eval.py synthetic/ONT_hp2.vcf synthetic
/usr/bin/time -v variantcaller/run.sh synthetic/ONT.bam synthetic/ref.fa synthetic/ONT_hp3.vcf 8 > synthetic/ONT_hp3.log 2>&1
python dev_eval.py synthetic/ONT_hp3.vcf synthetic
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa clean.vcf 8 > clean.log 2>&1
python dev_eval.py clean.vcf
variantcaller/run.sh dev10.bam ../dev/mini/ref.fa clean10.vcf 8 > clean10.log 2>&1
python dev_eval.py clean10.vcf
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa assembly.vcf 8 > assembly.log 2>&1
python dev_eval.py assembly.vcf
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa assembly2.vcf 8 > assembly2.log 2>&1
python dev_hapcompare.py clean.vcf assembly2.vcf
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa assembly3.vcf 8 > assembly3.log 2>&1
python dev_eval.py assembly3.vcf
python dev_hapcompare.py clean.vcf assembly3.vcf
variantcaller/run.sh dev10.bam ../dev/mini/ref.fa assembly3_10.vcf 8 > assembly3_10.log 2>&1
python dev_eval.py assembly3_10.vcf
python dev_hapcompare.py clean10.vcf assembly3_10.vcf
python dev_scale.py
/usr/bin/time -v variantcaller/run.sh scale8/reads.bam scale8/ref.fa scale8/out.vcf 8 > scale8/run.log 2>&1
python edge_tests.py
variantcaller/run.sh edges/PACBIO.bam edges/ref.fa edges/PACBIO.vcf 8 > edges/PACBIO.log 2>&1
python dev_eval.py edges/PACBIO.vcf edges
variantcaller/run.sh edges/ONT.bam edges/ref.fa edges/ONT.vcf 8 > edges/ONT.log 2>&1
python dev_eval.py edges/ONT.vcf edges
variantcaller/run.sh edges/noPL.bam ../dev/mini/ref.fa edges/noPL.vcf 1 > edges/noPL.log 2>&1
cmp assembly3.vcf edges/noPL.vcf
variantcaller/run.sh edges/empty.bam edges/ref.fa edges/empty.vcf 1 > edges/empty.log 2>&1
/usr/bin/time -v variantcaller/run.sh scale8/reads.bam scale8/ref.fa scale8/packed.vcf 8 > scale8/packed.log 2>&1
cmp scale8/out.vcf scale8/packed.vcf
python dev_replicates.py > replicates.log 2>&1
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa clips.vcf 8 > clips.log 2>&1
python dev_eval.py clips.vcf
python dev_hapcompare.py ../dev/mini/truth.vcf.gz clips.vcf
variantcaller/run.sh dev10.bam ../dev/mini/ref.fa clips10.vcf 8 > clips10.log 2>&1
python dev_eval.py clips10.vcf
python softclip_test.py
VC_NO_CLIP_RESCUE=1 variantcaller/run.sh synthetic/clipped.bam synthetic/ref.fa synthetic/clipped_before.vcf 8 > synthetic/clipped_before.log 2>&1
python dev_eval.py synthetic/clipped_before.vcf synthetic
variantcaller/run.sh synthetic/clipped.bam synthetic/ref.fa synthetic/clipped_after.vcf 8 > synthetic/clipped_after.log 2>&1
python dev_eval.py synthetic/clipped_after.vcf synthetic
"fresh build/variantcaller/build.sh"
/usr/bin/time -v "fresh build/variantcaller/run.sh" ../dev/mini/reads.bam ../dev/mini/ref.fa final_mini.vcf 8 > final_mini.log 2>&1
python dev_eval.py final_mini.vcf
python dev_hapcompare.py ../dev/mini/truth.vcf.gz final_mini.vcf
"fresh build/variantcaller/run.sh" dev10.bam ../dev/mini/ref.fa final_mini10.vcf 8 > final_mini10.log 2>&1
python dev_eval.py final_mini10.vcf
/usr/bin/time -v "fresh build/variantcaller/run.sh" synthetic/ONT.bam synthetic/ref.fa final_ont.vcf 8 > final_ont.log 2>&1
python dev_eval.py final_ont.vcf synthetic
/usr/bin/time -v "fresh build/variantcaller/run.sh" scale8/reads.bam scale8/ref.fa scale8/final.vcf 8 > scale8/final.log 2>&1
g++ -O0 -g0 -std=c++17 -fopenmp -pthread -static-libstdc++ -static-libgcc -Wall -Wextra -Wpedantic -fsanitize=address,undefined -fno-omit-frame-pointer variantcaller/caller.cpp -o caller_sanitize_final 2> final_warnings.log
cp variantcaller/caller.cpp "fresh build/variantcaller/caller.cpp"
"fresh build/variantcaller/build.sh"
"fresh build/variantcaller/run.sh" ../dev/mini/reads.bam ../dev/mini/ref.fa verified_mini.vcf 8 > verified_mini.log 2>&1
python dev_eval.py verified_mini.vcf
python dev_hapcompare.py ../dev/mini/truth.vcf.gz verified_mini.vcf
"fresh build/variantcaller/run.sh" synthetic/PACBIO.bam synthetic/ref.fa verified_hifi.vcf 8 > verified_hifi.log 2>&1
python dev_eval.py verified_hifi.vcf synthetic
"fresh build/variantcaller/run.sh" edges/empty.bam edges/ref.fa verified_empty.vcf 1 > verified_empty.log 2>&1
```

Additional commands inspected BAM headers and records, diffed outputs, and invoked the supplied validator directly. Development sweeps used temporary VC_* overrides that were removed from the final caller. Sanitizer runs streamed synthetic/clipped.bam and edges/PACBIO.bam into caller_sanitize_final with LD_LIBRARY_PATH pointing to GCC's sanitizer runtime, ASAN_OPTIONS=detect_leaks=0, and UBSAN_OPTIONS=halt_on_error=1; both exited zero.
