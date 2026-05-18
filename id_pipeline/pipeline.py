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
            # print(f"Extracting accession from: {data_title}")
            return data_title.split("|")[3] if "|" in data_title else data_title.split()[0]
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
            genus   = parts[1] if len(parts) > 2 else "Unknown"
            species = parts[2] if len(parts) > 3 else "sp."
        return genus, species
    except Exception:
        return "Unknown", "sp."


def find_tax_note(tax_notes_df, taxid):
    """Return a taxonomy-change note string for a given taxid, or 'No Notes'."""
    latest = tax_notes_df[tax_notes_df["version"] == "latest"]
    try:
        taxid = int(taxid)
    except (TypeError, ValueError):
        return "No Notes"
    if taxid in latest["taxid"].values:
        row = latest[latest["taxid"] == taxid].iloc[0]
        return f"{row['change']};{row['name']}"
    return "No Notes"


# ---------------------------------------------------------------------------
# Confidence rules  (Biolog 4-rule system)
# ---------------------------------------------------------------------------

def biolog_confidence_level(hit_list, debug=False):
    """
    Apply Biolog confidence rules to a sorted list of (percent_identity, genus, species) tuples.
    Returns a confidence string: 'species', 'species_closely_related', 'genus', or 'no_id'.
    """
    if not hit_list:
        return "no_id"

    top_pct, top_genus, top_species = hit_list[0]

    # Rule 1a: single high-confidence species hit
    if top_pct >= 99.0:
        same_species = [h for h in hit_list if h[2] == top_species and h[1] == top_genus]
        diff_genus   = [h for h in hit_list if h[1] != top_genus]
        if not diff_genus:
            return "species"

    # Rule 1b: species closely related
    if top_pct >= 97.0:
        same_genus  = [h for h in hit_list if h[1] == top_genus]
        diff_genus  = [h for h in hit_list if h[1] != top_genus]
        if same_genus and not diff_genus:
            return "species_closely_related"

    # Rule 2: genus-level call
    if top_pct >= 95.0:
        same_genus = [h for h in hit_list if h[1] == top_genus]
        if same_genus:
            return "genus"

    # Rule 3 / 4: no reliable ID
    return "no_id"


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
    features = np.array([[
        dist_dict["average_distance"],
        dist_dict["std_distance"],
        dist_dict["min_distance"],
        dist_dict["max_distance"],
        dist_dict["distance_mrca_to_root"],
        dist_dict["distance_to_mrca"],
    ]])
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
            for alignment in blast_record.alignments:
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
