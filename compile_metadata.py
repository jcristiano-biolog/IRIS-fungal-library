import csv

FASTA = r"./data/ITS2_biolog.fasta"
OUT   = r"./data/ITS2_biolog_metadata.csv"



# ITS_RefSeq_Fungi build date is embedded in the binary .nin header.
# To retrieve it, run: blastdbcmd -db data/ITS_RefSeq_Fungi/ITS_RefSeq_Fungi -info
# The build date appears on the "Date" line of the output.
# Without blastdbcmd, read the first ~500 bytes of the .nin file as ASCII;
# the date string (e.g. "Jan 28, 2026  5:36 AM") appears near the DB title text.
REFSEQ_VERSION = "ITS_RefSeq_Fungi BLAST DB build 2026-01-28"

# UNITE DB version is taken from the release filename at https://unite.ut.ee/repository.php
# File used: UNITE_public_all_10.0_2025-02-19.fasta.gz (general release, all eukaryotes)
UNITE_VERSION  = "UNITE DB version 10 general release 2025-02-19"

records = []
current_accession = None
current_len = 0

with open(FASTA) as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if current_accession is not None:
                records.append((current_accession, current_len, current_genus, current_species))
            current_accession = line[1:].split()[0]
            current_genus = line[1:].split()[1] if len(line[1:].split()) > 1 else None
            current_species = line[1:].split()[2] if len(line[1:].split()) > 2 else None
            current_len = 0
        else:
            current_len += len(line)
    if current_accession is not None:
        records.append((current_accession, current_len, current_genus, current_species))

with open(OUT, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["source_version", "sequence_length", "accession_number", "genus", "species"])
    for accession, length, genus, species in records:
        source = REFSEQ_VERSION if accession.startswith("NR_") else UNITE_VERSION
        writer.writerow([source, length, accession, genus, species])

print(f"Wrote {len(records)} records to {OUT}")
