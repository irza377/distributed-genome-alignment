"""
Distributed Genome Sequence Alignment (master-worker, MPI)

Run:
    mpiexec -n 1 python main.py          # baseline, one process does everything
    mpiexec -n 4 python main.py          # 1 master + 3 workers
    mpiexec -n 4 python main.py --kill-worker 2   # fault tolerance test

Phase 1: workers align chunks of reads against the reference.
Phase 2: workers look for mutations (SNPs) region by region.
The master only coordinates: it splits, queues, watches for failures, merges.
"""

import argparse
import bisect
import csv
import operator
import os
import time
from collections import deque

from mpi4py import MPI

# ---------------------------------------------------------------- settings
K = 20             # seed (k-mer) length
INDEX_STEP = 4     # index every 4th reference position (keeps the index small)
SEED_STEP = 1      # take a seed at every letter of the read (thorough, slower)
MAX_HITS = 8       # ignore seeds that occur in too many places (repeats)
MAX_MISMATCH = 6   # a read may differ from the reference in at most 6 letters
MIN_DEPTH = 8      # need at least 8 reads covering a position to call it
MIN_ALT = 3        # need at least 3 reads showing the changed letter
MIN_FRAC = 0.2     # ...and they must be at least 20% of the reads there

TAG_TASK, TAG_RESULT, TAG_STOP = 1, 2, 3

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


# ---------------------------------------------------------------- file reading
def load_reference(path):
    """Returns (chromosome name, genome position of first letter, sequence)."""
    with open(path) as f:
        header = f.readline().strip()[1:]          # e.g. chr20:10000000-11000000
        seq = "".join(line.strip() for line in f).upper()
    if ":" in header:
        chrom, span = header.split(":")
        start = int(span.split("-")[0])
    else:
        chrom, start = header.split()[0], 1
    return chrom, start, seq


def load_reads(path, limit=None):
    reads = []
    with open(path) as f:
        for i, line in enumerate(f):
            if i % 4 == 1:                          # line 2 of every 4 is the DNA
                seq = line.strip().upper()
                if len(seq) >= 2 * K:
                    reads.append(seq)
                    if limit and len(reads) >= limit:
                        break
    return reads


def load_truth(path, chrom):
    """Known SNPs from the GIAB benchmark, as a set of (position, new letter)."""
    truth = set()
    if not os.path.exists(path):
        return None
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c, pos, _, ref, alt = line.split("\t")[:5]
            if c != chrom or len(ref) != 1:
                continue
            for a in alt.split(","):
                if len(a) == 1 and a in "ACGT":
                    truth.add((int(pos), a))
    return truth


# ---------------------------------------------------------------- the index
def build_index(ref):
    """Lookup table: 20-letter piece of the reference -> where it occurs."""
    index = {}
    for i in range(0, len(ref) - K + 1, INDEX_STEP):
        kmer = ref[i:i + K]
        if "N" in kmer:
            continue
        old = index.get(kmer)
        if old is None:
            index[kmer] = i
        elif isinstance(old, int):
            index[kmer] = (old, i)
        elif len(old) <= MAX_HITS:
            index[kmer] = old + (i,)
    return index


# ---------------------------------------------------------------- phase 1 work
def align_read(seq, ref, index):
    """Seed and extend. Returns (start position in ref, read as it sits on ref)."""
    best = None
    for s in (seq, seq.translate(COMPLEMENT)[::-1]):   # try both DNA strands
        votes = {}
        for off in range(0, len(s) - K + 1, SEED_STEP):
            hit = index.get(s[off:off + K])
            if hit is None:
                continue
            if isinstance(hit, int):
                votes[hit - off] = votes.get(hit - off, 0) + 1
            elif len(hit) <= MAX_HITS:
                for h in hit:
                    votes[h - off] = votes.get(h - off, 0) + 1
        if not votes:
            continue
        start = max(votes, key=votes.get)              # place most seeds agree on
        if start < 0 or start + len(s) > len(ref):
            continue
        mismatches = sum(map(operator.ne, s, ref[start:start + len(s)]))
        if mismatches <= MAX_MISMATCH and (best is None or mismatches < best[0]):
            best = (mismatches, start, s)
    return None if best is None else (best[1], best[2])


def align_chunk(chunk, ref, index):
    out = []
    for seq in chunk:
        hit = align_read(seq, ref, index)
        if hit is not None:
            out.append(hit)
    return out


# ---------------------------------------------------------------- phase 2 work
def call_region(task, ref):
    """Compare the aligned reads in one region with the reference."""
    lo, hi, alignments = task
    depth_change = [0] * (hi - lo + 1)
    alt_counts = {}
    for start, seq in alignments:
        end = start + len(seq)
        a, b = max(start, lo), min(end, hi)
        if a >= b:
            continue
        depth_change[a - lo] += 1
        depth_change[b - lo] -= 1
        window = ref[start:end]
        if seq == window:
            continue
        for i, (x, y) in enumerate(zip(seq, window)):
            if x != y and x != "N" and lo <= start + i < hi:
                key = (start + i, x)
                alt_counts[key] = alt_counts.get(key, 0) + 1
    depth, running = [], 0
    for d in depth_change[:-1]:
        running += d
        depth.append(running)
    variants = []
    for (pos, alt), n in alt_counts.items():
        d = depth[pos - lo]
        if d >= MIN_DEPTH and n >= MIN_ALT and n / d >= MIN_FRAC:
            variants.append((pos, ref[pos], alt, d, n))
    return variants


def do_task(kind, payload, ref, index):
    if kind == "align":
        return align_chunk(payload, ref, index)
    return call_region(payload, ref)


# ---------------------------------------------------------------- worker
def worker(comm, args):
    rank = comm.Get_rank()
    ref, index = comm.bcast(None, root=0)      # reference index arrives once
    status = MPI.Status()
    tasks_seen = 0
    while True:
        msg = comm.recv(source=0, tag=MPI.ANY_TAG, status=status)
        if status.Get_tag() == TAG_STOP:
            break
        kind, task_id, payload = msg
        tasks_seen += 1
        if rank == args.kill_worker and tasks_seen == args.kill_after:
            print(f"[worker {rank}] simulating a crash while holding "
                  f"{kind} task {task_id}", flush=True)
            comm.recv(source=0, tag=TAG_STOP)  # goes silent until the run ends
            break
        result = do_task(kind, payload, ref, index)
        comm.send((task_id, result), dest=0, tag=TAG_RESULT)


# ---------------------------------------------------------------- master
def farm(comm, kind, payloads, timeout, dead):
    """Task queue + load balancing + failure monitor.
    Idle workers get the next task. A task that takes too long is put back
    in the queue and its worker is marked as lost."""
    queue = deque(range(len(payloads)))
    results = [None] * len(payloads)
    running = {}                                # worker -> (task id, start time)
    idle = [w for w in range(1, comm.Get_size()) if w not in dead]
    done, requeued = 0, 0
    status = MPI.Status()
    while done < len(payloads):
        while idle and queue:
            w, tid = idle.pop(), queue.popleft()
            comm.send((kind, tid, payloads[tid]), dest=w, tag=TAG_TASK)
            running[w] = (tid, MPI.Wtime())
        if comm.Iprobe(source=MPI.ANY_SOURCE, tag=TAG_RESULT, status=status):
            w = status.Get_source()
            tid, res = comm.recv(source=w, tag=TAG_RESULT)
            if w in dead:
                continue                        # late answer from a lost worker
            running.pop(w, None)
            if results[tid] is None:
                results[tid] = res
                done += 1
            idle.append(w)
        else:
            now = MPI.Wtime()
            for w, (tid, t0) in list(running.items()):
                if now - t0 > timeout:
                    print(f"[master] worker {w} stopped responding, "
                          f"{kind} task {tid} goes back in the queue", flush=True)
                    dead.add(w)
                    del running[w]
                    queue.appendleft(tid)
                    requeued += 1
            if not running and not idle and queue:
                raise RuntimeError("all workers are lost")
            time.sleep(0.0005)
    return results, requeued


def master(comm, args):
    size = comm.Get_size()
    t_start = MPI.Wtime()

    chrom, ref_start, ref = load_reference(args.ref)
    reads = load_reads(args.reads, args.max_reads)
    t_loaded = MPI.Wtime()

    index = build_index(ref)
    t_indexed = MPI.Wtime()

    if size > 1:
        comm.bcast((ref, index), root=0)        # one broadcast to all workers
    t_bcast = MPI.Wtime()

    dead, requeued = set(), 0

    # ---- phase 1: align reads, chunk by chunk
    chunks = [reads[i:i + args.chunk] for i in range(0, len(reads), args.chunk)]
    if size == 1:
        chunk_results = [align_chunk(c, ref, index) for c in chunks]
    else:
        chunk_results, n = farm(comm, "align", chunks, args.timeout, dead)
        requeued += n
    t_aligned = MPI.Wtime()

    # ---- merge: put everything in position order
    alignments = [a for chunk in chunk_results for a in chunk]
    alignments.sort(key=operator.itemgetter(0))
    starts = [a[0] for a in alignments]
    max_len = max((len(a[1]) for a in alignments), default=0)
    t_merged = MPI.Wtime()

    # ---- phase 2: call mutations region by region.
    # Each region also gets the reads that start up to one read length
    # before it, so reads lying across a cut line are not lost.
    n_regions = args.regions
    step = len(ref) // n_regions + 1
    region_tasks = []
    for lo in range(0, len(ref), step):
        hi = min(lo + step, len(ref))
        i = bisect.bisect_left(starts, lo - max_len)
        j = bisect.bisect_left(starts, hi)
        region_tasks.append((lo, hi, alignments[i:j]))
    if size == 1:
        region_results = [call_region(t, ref) for t in region_tasks]
    else:
        region_results, n = farm(comm, "call", region_tasks, args.timeout, dead)
        requeued += n
    variants = sorted(v for region in region_results for v in region)
    t_called = MPI.Wtime()

    for w in range(1, size):
        comm.send(None, dest=w, tag=TAG_STOP)

    # ---- write the mutation report (genome coordinates)
    os.makedirs(args.out, exist_ok=True)
    report = os.path.join(args.out, f"mutations_n{size}.tsv")
    with open(report, "w") as f:
        f.write("chrom\tpos\tref\talt\tdepth\talt_reads\n")
        for pos, r, a, d, n in variants:
            f.write(f"{chrom}\t{pos + ref_start}\t{r}\t{a}\t{d}\t{n}\n")
    t_end = MPI.Wtime()

    # ---- check against the GIAB answer key (SNPs only)
    found = {(pos + ref_start, a) for pos, r, a, d, n in variants}
    truth = load_truth(args.truth, chrom)
    tp = fp = fn = 0
    if truth is not None:
        tp, fp, fn = len(found & truth), len(found - truth), len(truth - found)

    total = t_end - t_start
    print(f"\nprocesses {size}  (workers {max(size - 1, 1) - len(dead)} alive, "
          f"{len(dead)} lost, {requeued} tasks re-queued)")
    print(f"reads {len(reads)}   aligned {len(alignments)} "
          f"({100 * len(alignments) / max(len(reads), 1):.1f}%)   chunks {len(chunks)}")
    print(f"  load files      {t_loaded - t_start:7.2f} s")
    print(f"  build index     {t_indexed - t_loaded:7.2f} s")
    print(f"  broadcast index {t_bcast - t_indexed:7.2f} s")
    print(f"  align (phase 1) {t_aligned - t_bcast:7.2f} s")
    print(f"  merge           {t_merged - t_aligned:7.2f} s")
    print(f"  call  (phase 2) {t_called - t_merged:7.2f} s")
    print(f"  TOTAL           {total:7.2f} s")
    print(f"mutations found {len(variants)}  ->  {report}")
    if truth is not None:
        print(f"vs GIAB SNPs: correct {tp}, extra {fp}, missed {fn}   "
              f"precision {tp / max(tp + fp, 1):.3f}  recall {tp / max(tp + fn, 1):.3f}")

    log = os.path.join(args.out, "timings.csv")
    new = not os.path.exists(log)
    with open(log, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["processes", "reads", "aligned", "t_load", "t_index",
                        "t_broadcast", "t_align", "t_merge", "t_call", "t_total",
                        "variants", "correct", "extra", "missed", "lost_workers"])
        w.writerow([size, len(reads), len(alignments),
                    round(t_loaded - t_start, 3), round(t_indexed - t_loaded, 3),
                    round(t_bcast - t_indexed, 3), round(t_aligned - t_bcast, 3),
                    round(t_merged - t_aligned, 3), round(t_called - t_merged, 3),
                    round(total, 3), len(variants), tp, fp, fn, len(dead)])


# ---------------------------------------------------------------- entry point
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--ref", default="data/ref.fa")
    p.add_argument("--reads", default="data/reads.fq")
    p.add_argument("--truth", default="data/truth.vcf")
    p.add_argument("--out", default="results")
    p.add_argument("--chunk", type=int, default=2000, help="reads per chunk")
    p.add_argument("--regions", type=int, default=32, help="regions in phase 2")
    p.add_argument("--max-reads", type=int, default=None)
    p.add_argument("--timeout", type=float, default=10.0,
                   help="seconds before a silent worker is treated as lost")
    p.add_argument("--kill-worker", type=int, default=-1,
                   help="rank of a worker that should fail on purpose")
    p.add_argument("--kill-after", type=int, default=3,
                   help="the task number on which that worker fails")
    p.add_argument("--seed-step", type=int, default=SEED_STEP,
                   help="1 = most thorough; larger = faster but less careful")
    args = p.parse_args()
    globals()["SEED_STEP"] = args.seed_step

    comm = MPI.COMM_WORLD
    if comm.Get_rank() == 0:
        master(comm, args)
    else:
        worker(comm, args)


if __name__ == "__main__":
    main()
