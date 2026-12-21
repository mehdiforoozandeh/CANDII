"""Find the 3' adapter of a single-end FASTQ whose adapter fastp did not detect (second pass of fastq_align.sbatch).

    python3 detect_adapter.py <reads.fq> [n_reads]    -> prints the adapter sequence, or nothing

Over the first n reads (default 200,000): the most frequent 12-mer K must occur in at least 30% of reads (else
nothing is printed). For the reads that hold K at position p, the adapter is the column consensus of the read
from p to the end, extended to the left while one base holds at least 90% of a column (at most 10 bases).
Standard library only (python3 of the node).
"""
import sys
from collections import Counter

K = 12


def main():
    path = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
    reads = []
    with open(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                reads.append(line.strip())
                if len(reads) >= n:
                    break
    c = Counter()
    for r in reads:
        c.update({r[k:k + K] for k in range(len(r) - K + 1)})
    kmer, cnt = c.most_common(1)[0]
    if cnt < 0.3 * len(reads) or kmer.count(kmer[0]) == K:
        return
    hits = [(r, r.find(kmer)) for r in reads if kmer in r]
    right = []
    for j in range(max(len(r) - p for r, p in hits)):
        col = Counter(r[p + j] for r, p in hits if p + j < len(r))
        b, m = col.most_common(1)[0]
        if m < 0.9 * sum(col.values()) or sum(col.values()) < 0.1 * len(hits):
            break
        right.append(b)
    left = []
    for j in range(1, 11):
        col = Counter(r[p - j] for r, p in hits if p - j >= 0)
        if not col:
            break
        b, m = col.most_common(1)[0]
        if m < 0.9 * sum(col.values()):
            break
        left.insert(0, b)
    print("".join(left + right))


if __name__ == "__main__":
    main()
