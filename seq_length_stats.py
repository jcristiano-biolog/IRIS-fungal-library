import sys
from collections import Counter
import statistics

fasta = r"./data/ITS2_biolog.fasta"
long_seq_threshold = 700
long_seqs_out = "./data/long_seqs_over700.txt"

records = []
current_header = None
current_len = 0

with open(fasta) as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if current_header is not None:
                records.append((current_header, current_len))
            current_header = line[1:]
            current_len = 0
        else:
            current_len += len(line)
    if current_header is not None:
        records.append((current_header, current_len))

lengths = sorted(r[1] for r in records)
n = len(lengths)

print(f"Count:   {n}")
print(f"Min:     {lengths[0]}")
print(f"Max:     {lengths[-1]}")
print(f"Mean:    {statistics.mean(lengths):.1f}")
print(f"Median:  {statistics.median(lengths):.1f}")
print(f"Stdev:   {statistics.stdev(lengths):.1f}")
print(f"Q1:      {lengths[n // 4]}")
print(f"Q3:      {lengths[3 * n // 4]}")

buckets = [0, 100, 150, 200, 250, 300, 350, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, float("inf")]
labels = ["<100", "100-149", "150-199", "200-249", "250-299", "300-349", "350-399", "400-499", "500-599",
          "600-699", "700-799", "800-899", "900-999", "1000-1099", "1100-1199", "1200+"]
counts = Counter()
for l in lengths:
    for i in range(len(buckets) - 1):
        if buckets[i] <= l < buckets[i + 1]:
            counts[labels[i]] += 1
            break

print("\nLength distribution:")
for label in labels:
    bar = "#" * (counts[label] * 50 // n)
    print(f"  {label:>10}  {counts[label]:>6}  {bar}")

long_seqs = [(h, l) for h, l in records if l > long_seq_threshold]
with open(long_seqs_out, "w") as f:
    for header, length in sorted(long_seqs, key=lambda x: x[1], reverse=True):
        f.write(f"{header}\t{length}\n")

print(f"\n{len(long_seqs)} sequences >{long_seq_threshold}bp written to {long_seqs_out}")
