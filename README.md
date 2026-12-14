# Distributed Genome Sequence Alignment

A Parallel and Distributed Computing project that aligns real human DNA reads against the human reference genome using a master-worker design in MPI, then finds the mutations and checks them against a published answer key.

Group: Amna Mubarik (232518), Abdullah Jamil (232425), Irza Masood (232377)
Submitted to: Sir Saeed Akbar

## What it does

1. The master (process 0) builds an index of the reference and broadcasts it to every worker once.
2. **Phase 1:** the reads are cut into chunks and put in a task queue. Idle workers pull the next chunk, align it, and send it back (dynamic load balancing).
3. A failure monitor re-queues the chunk of any worker that stops responding.
4. The master merges the aligned reads in position order.
5. **Phase 2:** the reference is split into overlapping regions, and workers find the mutations in each one.
6. The mutation report is checked against the GIAB benchmark variants.

## Data

All public. Uses a 1 Mb region of chromosome 20 (chr20:10,000,000-11,000,000) so it runs on a laptop.

- Reads: Genome in a Bottle sample HG001 (NA12878), Illumina, sampled to about 30x
- Reference: GRCh38 chr20 from UCSC
- Answer key: GIAB v4.2.1 benchmark variants for GRCh38

## Setup (macOS)

```bash
brew install open-mpi samtools bcftools
python3 -m venv venv
source venv/bin/activate
pip install mpi4py matplotlib
```

## Download the data

```bash
mkdir -p data results && cd data

curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr20.fa.gz
gunzip chr20.fa.gz
samtools faidx chr20.fa chr20:10000000-11000000 > ref.fa
rm chr20.fa chr20.fa.fai

samtools view -b -s 0.1 \
  https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/NIST_NA12878_HG001_HiSeq_300x/NHGRI_Illumina300X_novoalign_bams/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam \
  chr20:10000000-11000000 > region.bam
samtools fastq region.bam > reads.fq
rm region.bam *.bai

bcftools view -r chr20:10000000-11000000 \
  https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  -o truth.vcf
rm -f *.tbi
cd ..
```

## Run

```bash
mpiexec -n 1 python main.py     # baseline
mpiexec -n 2 python main.py
mpiexec -n 4 python main.py
mpiexec -n 8 python main.py

mpiexec -n 4 python main.py --kill-worker 2   # fault tolerance test

python plot.py                  # saves results/speedup.png
```

## Results

197,651 reads, Apple Silicon Mac with 8 cores.

| Processes | Time (s) | Speedup | Efficiency |
| --- | --- | --- | --- |
| 1 | 4.97 | 1.00 | 1.00 |
| 2 | 5.34 | 0.93 | 0.47 |
| 4 | 2.02 | 2.45 | 0.61 |
| 8 | 1.51 | 3.30 | 0.41 |

Every run found the same 1,352 mutations. Against GIAB: 1,183 correct, 169 extra, 40 missed (precision 0.875, recall 0.967).

With worker 2 made to fail, the master re-queued its chunk and the run still found the same 1,352 mutations.

![Speedup graph](results/speedup.png)

Speedup is below N because the master does no aligning, broadcasting the index costs more with more workers, and the Mac's cores are not all equally fast.

## Files

- `main.py`: the master, workers, aligner and mutation finder
- `plot.py`: draws run time, speedup and efficiency from `results/timings.csv`
- `results/`: mutation reports, timings and the graph
