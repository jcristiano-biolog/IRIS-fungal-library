"""
IRIS Fungal ID Pipeline — shared logic
Used by id_pipeline/run.py, benchmark/benchmark.py, and lib_prep/train_model.py
"""

import json
import os
import numpy as np
import joblib
from Bio import Entrez, Align, Phylo
from Bio.Blast import NCBIXML

Entrez.email = os.environ.get("ENTREZ_EMAIL", "your_email@example.com")

# ---------------------------------------------------------------------------
# Accession / taxonomy helpers
# ---------------------------------------------------------------------------

def accession_to_taxid(accession_number, cache_file="accession_cache.txt", db="nucleotide"):
    """Query NCBI for a taxonomy ID, with local file cache."""
    def _load(path):
        if not os.path.exists(path):
            return {}
        with open(path) as f:
            return {line.split()[0]: line.split()[1] for line in f if line.strip()}
 
    def _save(cache, path):
        with open(path, "w") as f:
            for acc, tid in cache.items():
                f.write(f"{acc} {tid}\n")

    cache = _load(cache_file)
    if accession_number in cache:
        return cache[accession_number]

    try:
        handle = Entrez.esearch(db=db, term=accession_number)
        record = Entrez.read(handle)
        if not record["IdList"]:
            return None
        gi = record["IdList"][0]
        handle = Entrez.esummary(db=db, id=gi, retmode="json")
        result = json.load(handle)["result"]
        taxid = str(result[gi]["taxid"])
        cache[accession_number] = taxid
        _save(cache, cache_file)
        return taxid
    except Exception as e:
        print(f"NCBI lookup failed for {accession_number}: {e}")
        return None


def get_accession_number(data_title, query_or_hit):
    """Extract bare accession from a BLAST query/hit title string."""
    try:
        if query_or_hit == "query":
            return data_title.split()[0]
        else:
            if "|" not in data_title:
                return data_title.split()[0]
            parts = data_title.split("|")
            if len(parts) >= 4:
                # Remote NCBI format: gi|ID|db|ACC|description
                return parts[3].split()[0]
            # Local database format: gnl|BL_ORD_ID|N description  or  lcl|N description
            # Hit_id is prepended to Hit_def, so last |-part is "N accession species..."
            last = parts[-1].strip()
            tokens = last.split()
            if tokens and tokens[0].isdigit():
                return tokens[1] if len(tokens) > 1 else tokens[0]
            return tokens[0] if tokens else data_title
    except Exception:
        return data_title


def name_parsing(hit_title, query_or_hit):
    """Parse genus and species from a BLAST hit/query title."""
    try:
        parts = hit_title.split()
        if query_or_hit == "query":
            genus   = parts[1] if len(parts) > 1 else "Unknown"
            species = parts[2] if len(parts) > 2 else "sp."
        else:
            if len(hit_title.split("|")) >= 4:
                # NCBI gi format: "gi|ID|db|ACC| Genus species description"
                genus   = parts[1] if len(parts) > 1 else "Unknown"
                species = parts[2] if len(parts) > 2 else "sp."
            else:
                # Local DB format: "gnl|BL_ORD_ID|N ACC Genus species"
                genus   = parts[2] if len(parts) > 2 else "Unknown"
                species = parts[3] if len(parts) > 3 else "sp."
        return genus, species
    except Exception:
        return "Unknown", "sp."


def find_tax_note(tax_notes_df, taxid):
    """Return a taxonomy-change note string for a given taxid, or 'No Notes'."""
    latest = tax_notes_df[tax_notes_df["version"] == "latest"]
    # print(f"Looking for tax note for taxid {taxid} in {len(latest)} latest notes ...")
    try:
        taxid = int(taxid)
    except (TypeError, ValueError):
        # print(f"Invalid taxid: {taxid}")
        return "No Notes"
    if taxid in latest["taxid"].values:
        row = latest[latest["taxid"] == taxid].iloc[0]
        # print(f"Found tax note for taxid {taxid}: {row['change']}; {row['name']}")
        return f"{row['change']};{row['name']}"
    return "No Notes"



def biolog_confidence_level(hit_list, debug=False):
    """
    Biolog 7-rule confidence system.
    Input: list of (pct_identity, genus, species) tuples, sorted descending.
    Returns: 'species', 'species_closely_related', 'genus', or 'no_id'.

    Thresholds: 99.4 (high-confidence species), 98.8 (species/genus boundary), 95 (genus floor).
    Gap logic uses error distance: err = 100 - pct_identity.
    """
    if not hit_list:
        return "no_id"

    pcts   = [h[0] for h in hit_list]
    genera = [h[1] for h in hit_list]
    spp    = [h[2] for h in hit_list]
    errs   = [100 - p for p in pcts]

    top_pct, top_genus, top_spp, err0 = pcts[0], genera[0], spp[0], errs[0]

    # Second-hit values; default to "infinitely far" if absent
    pct1 = pcts[1]   if len(pcts)   > 1 else 0.0
    err1 = errs[1]   if len(errs)   > 1 else 100.0
    gen1 = genera[1] if len(genera) > 1 else ""
    spe1 = spp[1]    if len(spp)    > 1 else ""

    # Rule 4a — below genus floor: no call possible
    if top_pct < 95:
        return "no_id"

    # Rule 1a — top ≥ 99.4%: unambiguous species
    if top_pct >= 99.4:
        return "species"

    # ── top in [98.8, 99.4) ──────────────────────────────────────────────────

    if top_pct >= 98.8:

        # Rule 1b-i: same genus, diff species, gap large enough (err1 ≥ 2×err0) → species
        if gen1 == top_genus and spe1 != top_spp and err1 >= 2 * err0:
            return "species"

        # Rule 3b: same genus, diff species, gap insufficient → genus
        # Must be checked before 1b-ii so the insufficient-gap case isn't swallowed by
        # the "all same genus" check.
        if gen1 == top_genus and spe1 != top_spp and err1 < 2 * err0:
            for i in range(2, len(hit_list)):
                if genera[i] != top_genus:
                    if errs[i] > err0 + 2:   # competing genus clearly worse → still genus
                        return "genus"
                    break                     # competing genus too close → fall through to no_id
            else:
                return "genus"               # no competing genus found (includes empty loop)

        # Rule 1b-ii: no competing genus anywhere in the list → species
        if all(genera[i] == top_genus for i in range(1, len(hit_list))):
            return "species"

        # Rule 2: second hit drops below 98.8%, same genus diff species
        # → species_closely_related
        if gen1 == top_genus and spe1 != top_spp and pct1 <= 98.8:
            return "species_closely_related"

        # Competing genus at 2nd position in high-identity zone → no_id
        return "no_id"

    # ── top in [95, 98.8) ───────────────────────────────────────────────────

    # Rule 3a: competing genus ≥ 2% worse → genus
    # Rule 4b: competing genus within 2% → no_id
    for i in range(1, len(hit_list)):
        if genera[i] != top_genus:
            return "genus" if pcts[i] <= top_pct - 2 else "no_id"
    return "genus"  # no competing genus found


# ---------------------------------------------------------------------------
# Phylogenetic distance
# ---------------------------------------------------------------------------

def calculate_average_distance_directly(tree, target_accessions, reference_accession):
    """
    Compute 6 phylogenetic distance features for the close-clade LR model.

    Returns a dict with keys:
        average_distance, std_distance, min_distance, max_distance,
        distance_to_mrca, distance_mrca_to_root,
        distances (raw list), n_distances_calculated
    """
    print(f"Calculating distances from reference {reference_accession} to {len(target_accessions)} targets: {target_accessions}")

    terminal_dict = {t.name: t for t in tree.get_terminals()}

    target_accessions = [a for a in target_accessions if a in terminal_dict]
    if reference_accession not in terminal_dict:
        raise ValueError(f"Reference accession {reference_accession} not found in tree")

    ref_terminal  = terminal_dict[reference_accession]
    all_terminals = [reference_accession] + target_accessions
    all_terminals = [a for a in all_terminals if a in terminal_dict]

    mrca = tree.common_ancestor(*[terminal_dict[a] for a in all_terminals])
    distance_to_mrca      = tree.distance(ref_terminal, mrca)
    distance_mrca_to_root = tree.distance(mrca, tree.root)

    distances = [
        tree.distance(ref_terminal, terminal_dict[a])
        for a in target_accessions
        if a != reference_accession
    ]

    if distances:
        avg = np.mean(distances)
        std = np.std(distances)
        mn  = np.min(distances)
        mx  = np.max(distances)
    else:
        avg = std = mn = mx = 0.0

    return {
        "average_distance":      avg,
        "std_distance":          std,
        "min_distance":          mn,
        "max_distance":          mx,
        "distances":             distances,
        "n_distances_calculated": len(distances),
        "distance_to_mrca":      distance_to_mrca,
        "distance_mrca_to_root": distance_mrca_to_root,
    }


# ---------------------------------------------------------------------------
# Close-clade LR model
# ---------------------------------------------------------------------------

FEATURE_COLS = [
    "average_distance", "std_distance", "min_distance", "max_distance",
    "distance_mrca_to_root", "distance_to_mrca",
]


def load_close_clade_model(models_dir="./models"):
    model  = joblib.load(os.path.join(models_dir, "logistic_regression_model.pkl"))
    scaler = joblib.load(os.path.join(models_dir, "logistic_regression_scaler.pkl"))
    return model, scaler


def predict_close_clade(dist_dict, model, scaler):
    """
    Predict whether an ITS2 call is a close-clade situation.

    Args:
        dist_dict: dict returned by calculate_average_distance_directly
        model, scaler: from load_close_clade_model()

    Returns:
        dict with 'prediction' ('correct'/'incorrect') and 'probability_correct'
    """
    feature_cols = [
        "average_distance", "std_distance", "min_distance", "max_distance",
        "distance_mrca_to_root", "distance_to_mrca",
    ]
    features = pd.DataFrame(
        [[dist_dict[c] for c in feature_cols]],
        columns=feature_cols,
    )
    scaled      = scaler.transform(features)
    prediction  = model.predict(scaled)[0]
    probability = model.predict_proba(scaled)[0][1]
    return {
        "prediction":        "correct" if prediction == 1 else "incorrect",
        "probability_correct": float(probability),
    }


# ---------------------------------------------------------------------------
# BLAST XML parsing
# ---------------------------------------------------------------------------
from Bio import Align
def parse_blast_xml(xml_path, min_query_coverage=0.8):
    """
    Parse a BLAST XML output file.

    Returns a list of dicts, one per query, with keys:
        query_accession, query_name, query_length,
        hits: list of {accession, title, pct_identity, query_coverage, alignment_length}
    """
    records = []
    with open(xml_path) as f:
        blast_records = NCBIXML.parse(f)
        for blast_record in blast_records:
            q_len = blast_record.query_length
            hits  = []
            # Restrictive pairwise alignments should be inserted here
            # setup of alignment algorithm parameters to match biologs ID algo
            aligner = Align.PairwiseAligner()
            aligner.mode = 'local'
            aligner.match_score = 4
            aligner.mismatch_score = -6
            aligner.open_internal_insertion_score = -10
            aligner.open_internal_deletion_score = -10
            aligner.open_left_deletion_score = -10
            aligner.open_right_deletion_score = -10
            aligner.open_left_insertion_score = -10
            aligner.open_right_insertion_score = 0
            aligner.extend_internal_deletion_score = -10
            aligner.extend_internal_insertion_score = -10
            aligner.extend_left_deletion_score = -10
            aligner.extend_right_deletion_score = -10
            aligner.extend_left_insertion_score = -10
            aligner.extend_right_insertion_score = 0
            sorted_alignments = sorted(blast_record.alignments, 
                                  key=lambda x: max(aligner.score(hsp.query, hsp.sbjct) for hsp in x.hsps), 
                                  reverse=True)
            
            for alignment in sorted_alignments:
                for hsp in alignment.hsps:
                    coverage = hsp.align_length / q_len if q_len else 0
                    if coverage < min_query_coverage:
                        continue
                    pct_id = hsp.identities / hsp.align_length * 100
                    hits.append({
                        "accession":        get_accession_number(alignment.title, "hit"),
                        "title":            alignment.title,
                        "pct_identity":     round(pct_id, 4),
                        "query_coverage":   round(coverage, 4),
                        "alignment_length": hsp.align_length,
                    })
                    break  # one hsp per alignment is enough
            records.append({
                "query_accession": get_accession_number(blast_record.query, "query"),
                "query_name":      blast_record.query,
                "query_length":    q_len,
                "hits":            hits,
            })
    return records