"""Generate accession-level taxonomy release notes from a FASTA file and a taxid-changelog CSV."""

import argparse
import csv
from pathlib import Path
from typing import Optional
from tqdm import tqdm

from id_pipeline.pipeline import accession_to_taxid


def parse_fasta_accessions(path: Path) -> list[str]:
    """Return deduplicated list of accessions (first token after '>') from a FASTA file."""
    accessions: list[str] = []
    seen: set[str] = set()
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                acc = line[1:].strip()
                if acc and acc not in seen:
                    accessions.append(acc)
                    seen.add(acc)
    return accessions


def load_changes(path: Path) -> dict[int, list[dict]]:
    """Load a taxid-changelog CSV and return rows grouped by integer taxid."""
    changes: dict[int, list[dict]] = {}
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            cleaned = {k: v.strip() for k, v in row.items()}
            try:
                taxid = int(cleaned["taxid"])
            except (KeyError, ValueError):
                continue
            changes.setdefault(taxid, []).append(cleaned)
    return changes


def build_note_for_taxon(accession: str, taxid: int, rows: list[dict]) -> str:
    """Build a concise human-readable note for one accession/taxid given its changelog rows.

    Returns an empty string if no meaningful note can be constructed.
    """
    change_types: set[str] = {r.get("change", "") for r in rows}

    def _latest_row_for(*changes: str) -> Optional[dict]:
        """Return the last row matching any of the given change types."""
        matches = [r for r in rows if r.get("change") in changes]
        return matches[-1] if matches else None

    clauses: list[str] = []

    # ------------------------------------------------------------------ #
    # Priority 1 – name / rank changes                                    #
    # ------------------------------------------------------------------ #
    if "CHANGE_NAME" in change_types:
        clauses.append(
            f"scientific name for the associated taxon has changed"
        )

    if "CHANGE_RANK" in change_types:
        clauses.append(
            f"rank of the associated taxon has changed"
        )

    # ------------------------------------------------------------------ #
    # Priority 2 – lineage changes                                        #
    # ------------------------------------------------------------------ #
    if "CHANGE_LIN_TAX" in change_types:
        clauses.append(
            f"associated taxon has been reclassified to a different position "
            f"in the taxonomy (lineage taxids changed)"
        )

    if "CHANGE_LIN_LIN" in change_types:
        clauses.append(
            f"lineage names for the associated taxon have been updated while "
            f"its hierarchical position remains similar"
        )

    if "CHANGE_LIN_LEN" in change_types:
        clauses.append(
            f"lineage depth for the associated taxon has changed "
            f"(intermediate ranks added or removed)"
        )

    # ------------------------------------------------------------------ #
    # Priority 3 – structural changes                                     #
    # ------------------------------------------------------------------ #
    reuse_types = {"REUSE_DEL", "REUSE_MER"}
    if change_types & reuse_types:
        row = _latest_row_for("REUSE_DEL", "REUSE_MER")
        name = row.get("name", "") if row else ""
        rank = row.get("rank", "") if row else ""
        lineage = row.get("lineage", "") if row else ""
        parts = [f"associated taxon was previously removed but is now reused"]
        if rank and name:
            parts.append(f"for {rank} {name}")
        if lineage:
            parts.append(f"under lineage: {lineage}")
        clauses.append(" ".join(parts))

    elif "NEW" in change_types:
        row = _latest_row_for("NEW")
        if row:
            name = row.get("name", "")
            rank = row.get("rank", "")
            lineage = row.get("lineage", "")
            parts = [f"new {rank} {name} added".strip()]
            if lineage:
                parts.append(f"under lineage: {lineage}")
            clauses.append(" ".join(parts))

    if "DELETE" in change_types and not (change_types & reuse_types):
        clauses.append(
            f"associated taxon was deleted from the latest taxonomy snapshot"
        )

    if "MERGE" in change_types and not (change_types & reuse_types):
        clauses.append(
            f"associated taxon has been merged into another taxon in the "
            f"latest taxonomy snapshot"
        )

    if "ABSORB" in change_types:
        row = _latest_row_for("ABSORB")
        name = row.get("name", "") if row else ""
        if name:
            clauses.append(
                f"associated taxon ({name}) has absorbed one or more related "
                f"taxa in the latest taxonomy snapshot"
            )
        else:
            clauses.append(
                f"associated taxon has absorbed one or more related taxa in "
                f"the latest taxonomy snapshot"
            )

    if not clauses:
        return ""

    prefix = f"Accession {accession}: "
    if len(clauses) == 1:
        return prefix + clauses[0].capitalize() + "."

    # Capitalise only the first clause; join the rest with "; " continuation.
    first = clauses[0][0].upper() + clauses[0][1:]
    rest = [c[0].lower() + c[1:] for c in clauses[1:]]
    joined = "; ".join([first] + rest)

    # Split into at most two sentences at the natural mid-point if long.
    if len(clauses) > 2:
        mid = len(clauses) // 2
        sent1_clauses = clauses[:mid]
        sent2_clauses = clauses[mid:]
        s1 = sent1_clauses[0][0].upper() + sent1_clauses[0][1:]
        if len(sent1_clauses) > 1:
            s1 = s1 + "; " + "; ".join(
                c[0].lower() + c[1:] for c in sent1_clauses[1:]
            )
        s2 = sent2_clauses[0][0].upper() + sent2_clauses[0][1:]
        if len(sent2_clauses) > 1:
            s2 = s2 + "; " + "; ".join(
                c[0].lower() + c[1:] for c in sent2_clauses[1:]
            )
        return prefix + s1 + ". " + s2 + "."

    return prefix + joined + "."


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate taxonomy release notes for FASTA accessions."
    )
    parser.add_argument("--fasta", required=True, type=Path,
                        help="Input FASTA file.")
    parser.add_argument("--changes", required=True, type=Path,
                        help="Taxonomy changes CSV (taxid-changelog format).")
    parser.add_argument("--output", required=True, type=Path,
                        help="Output CSV (accession, taxid, note).")
    args = parser.parse_args()

    accessions = parse_fasta_accessions(args.fasta)
    changes_by_taxid = load_changes(args.changes)


    with args.output.open("w", newline="") as out_fh:
        writer = csv.writer(out_fh)
        writer.writerow(["accession", "taxid", "note"])

        for acc in tqdm(accessions, desc="Processing accessions"):
            try:
                taxid: Optional[int] = accession_to_taxid(acc.split()[0])
                # print(f"Accession {acc} maps to taxid {taxid}")
            except Exception:
                taxid = None

            if taxid is None:
                continue

            rows = changes_by_taxid.get(int(taxid))
            # print(f"  Found {len(rows) if rows else 0} change rows for taxid {taxid}")
            if not rows:
                continue

            note = build_note_for_taxon(acc, taxid, rows)
            # print(f"  Generated note for {acc}: {note}")
            if note.strip():
                writer.writerow([acc, taxid, note])


if __name__ == "__main__":
    main()
