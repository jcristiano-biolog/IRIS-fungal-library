"""
IRIS Fungal ID Pipeline — command-line runner
Called by run.sh; processes a trimmed FASTA through BLAST and analysis.

Usage:
    python run.py --blast_xml <path> --tree <path> --models <dir>
                  --taxonomy_notes <path> [--output <path>]
"""

import argparse
import os
import sys
import pandas as pd
from Bio import Phylo

# Allow running from repo root or id_pipeline/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import (
    parse_blast_xml,
    name_parsing,
    biolog_confidence_level,
    calculate_average_distance_directly,
    load_close_clade_model,
    predict_close_clade,
    find_tax_note,
    accession_to_taxid,
    get_accession_number
)


def load_taxonomy_notes(path):
    if not os.path.exists(path):
        return pd.DataFrame(columns=["version", "taxid", "change", "name"])
    return pd.read_csv(path, sep=",")


def run_pipeline(blast_xml, tree_path, models_dir, taxonomy_notes_path, output_path, cache_file):
    print(f"Loading tree from {tree_path} ...")
    tree = Phylo.read(tree_path, "newick")

    print("Loading close-clade model ...")
    model, scaler = load_close_clade_model(models_dir)

    print("Loading taxonomy notes ...")
    tax_notes = load_taxonomy_notes(taxonomy_notes_path)

    print(f"Parsing BLAST results from {blast_xml} ...")
    blast_results = parse_blast_xml(blast_xml)

    rows = []
    for i, query in enumerate(blast_results):
        if (i + 1) % 50 == 0:
            print(f"  Processing query {i+1}/{len(blast_results)} ...")

        q_acc  = query["query_accession"]
        q_name = query["query_name"]
        hits   = query["hits"]

        if not hits:
            rows.append({
                "query_accession": q_acc,
                "query_name":      q_name,
                "confidence":      "no_id",
                "top_hit":         None,
                "pct_identity":    None,
                "tax_note":        "No Notes",
                "close_clade":     False,
                "lr_probability":  None,
                "report_note":     "No BLAST hits above coverage threshold.",
            })
            continue

        # Build hit list for confidence scoring: (pct_id, genus, species)
        hit_tuples = []
        for h in hits:
            genus, species = name_parsing(h["title"], "hit")
            hit_tuples.append((h["pct_identity"], genus, species))

        confidence   = biolog_confidence_level(hit_tuples)
        top_hit      = hits[0]
        # top_acc      = top_hit["accession"]
        top_acc = get_accession_number(top_hit['title'], 'hit')
        top_pct      = top_hit["pct_identity"]
        top_genus, top_species = name_parsing(top_hit["title"], "hit")

        # Taxonomy note
        top_taxid  = accession_to_taxid(top_acc, cache_file=cache_file)
        # print(f"Top taxid for {top_acc} is {top_taxid}")
        tax_note   = find_tax_note(tax_notes, top_taxid) if top_taxid else "No Notes"
        # print(f"Tax note for taxid {top_taxid}: {tax_note}")
        # Phylogenetic distances + close-clade detection
        # other_accessions = [h["accession"] for h in hits[1:]]
        other_accessions = [get_accession_number(h["title"], 'hit') for h in hits[1:]]
        close_clade      = False
        lr_prob          = None
        report_note      = ""

        if other_accessions:
            try:
                dist = calculate_average_distance_directly(tree, other_accessions, top_acc)
                lr   = predict_close_clade(dist, model, scaler)
                lr_prob     = lr["probability_correct"]
                close_clade = lr["prediction"] == "incorrect"
                if close_clade:
                    report_note = (
                        f"Close-clade relationship detected between {top_genus} {top_species} "
                        f"and related taxa (LR confidence: {lr_prob:.2f}). "
                        "Identification may be ambiguous at species level."
                    )
            except Exception as e:
                report_note = f"Phylogenetic analysis unavailable: {e}"

        rows.append({
            "query_accession": q_acc,
            "query_name":      q_name,
            "confidence":      confidence,
            "top_hit":         f"{top_genus} {top_species}",
            "pct_identity":    top_pct,
            "tax_note":        tax_note,
            "close_clade":     close_clade,
            "lr_probability":  lr_prob,
            "report_note":     report_note,
        })

    df = pd.DataFrame(rows)

    if output_path:
        df.to_csv(output_path, index=False)
        print(f"\nResults written to {output_path}")
    else:
        print("\n" + "=" * 70)
        print("IRIS IDENTIFICATION RESULTS")
        print("=" * 70)
        print(df.to_string(index=False))

    return df


def main():
    parser = argparse.ArgumentParser(description="IRIS Fungal ID Pipeline")
    parser.add_argument("--blast_xml",        required=True,  help="BLAST XML output file")
    parser.add_argument("--tree",             required=True,  help="FastTree Newick file")
    parser.add_argument("--models",           default="./models", help="Directory with .pkl model files")
    parser.add_argument("--taxonomy_notes",   default="./data/taxonomy_changes.my_taxids.txt")
    parser.add_argument("--cache",            default="./data/accession_cache.txt")
    parser.add_argument("--output",           default=None,   help="Output CSV path (omit to print)")
    args = parser.parse_args()

    run_pipeline(
        blast_xml=args.blast_xml,
        tree_path=args.tree,
        models_dir=args.models,
        taxonomy_notes_path=args.taxonomy_notes,
        output_path=args.output,
        cache_file=args.cache,
    )


if __name__ == "__main__":
    main()
