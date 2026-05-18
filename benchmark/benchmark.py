"""
IRIS Benchmark — runs the ID pipeline against the labeled ITS2 test dataset.

Ground-truth labels are embedded in the FASTA headers as:
    >accession genus species [...]

After running, calls evaluate.py to score the results by confidence-level rules.
"""

import argparse
import os
import sys
import pandas as pd
from Bio import Phylo, SeqIO

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "id_pipeline"))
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


def parse_ground_truth(fasta_path):
    """
    Parse the labeled benchmark FASTA.
    Returns a dict: accession -> {'genus': ..., 'species': ...}
    """
    gt = {}
    for record in SeqIO.parse(fasta_path, "fasta"):
        parts = record.description.split()
        acc     = parts[0]
        genus   = parts[1] if len(parts) > 1 else "Unknown"
        species = parts[2] if len(parts) > 2 else "sp."
        gt[acc] = {"genus": genus, "species": species}
    return gt


def run_benchmark(blast_xml, fasta_path, tree_path, models_dir,
                  taxonomy_notes_path, cache_file, output_path):

    print("Loading ground truth ...")
    ground_truth = parse_ground_truth(fasta_path)

    print(f"Loading tree from {tree_path} ...")
    tree = Phylo.read(tree_path, "newick")

    print("Loading close-clade model ...")
    model, scaler = load_close_clade_model(models_dir)

    print("Loading taxonomy notes ...")
    if os.path.exists(taxonomy_notes_path):
        tax_notes = pd.read_csv(taxonomy_notes_path)
    else:
        tax_notes = pd.DataFrame(columns=["version", "taxid", "change", "name"])

    print(f"Parsing BLAST XML: {blast_xml} ...")
    blast_results = parse_blast_xml(blast_xml)

    rows = []
    for i, query in enumerate(blast_results):
        if (i + 1) % 50 == 0:
            print(f"  {i+1}/{len(blast_results)} queries processed ...")

        q_acc = query["query_accession"]
        hits  = query["hits"]
        gt    = ground_truth.get(q_acc, {"genus": "Unknown", "species": "sp."})

        if not hits:
            rows.append({
                "query_accession":  q_acc,
                "true_genus":       gt["genus"],
                "true_species":     gt["species"],
                "confidence":       "no_id",
                "top_hit_genus":    None,
                "top_hit_species":  None,
                "pct_identity":     None,
                "tax_note":         "No Notes",
                "close_clade":      False,
                "lr_probability":   None,
                "other_hits_accession": "",
                "top_hit_accession": None,
            })
            continue

        hit_tuples = []
        for h in hits:
            g, s = name_parsing(h["title"], "hit")
            hit_tuples.append((h["pct_identity"], g, s))

        confidence   = biolog_confidence_level(hit_tuples)
        top_hit      = hits[0]
        # top_acc      = top_hit["accession"]
        top_acc = get_accession_number(top_hit['title'], 'hit')
        top_pct      = top_hit["pct_identity"]
        top_genus, top_species = name_parsing(top_hit["title"], "hit")

        top_taxid = accession_to_taxid(top_acc, cache_file=cache_file)
        tax_note  = find_tax_note(tax_notes, top_taxid) if top_taxid else "No Notes"

        other_accessions = [get_accession_number(h["title"], 'hit') for h in hits[1:]]
        close_clade = False
        lr_prob     = None

        if other_accessions:
            try:
                dist = calculate_average_distance_directly(tree, other_accessions, top_acc)
                lr   = predict_close_clade(dist, model, scaler)
                lr_prob     = lr["probability_correct"]
                close_clade = lr["prediction"] == "incorrect"
            except Exception as e:
                print(f"  Phylo error for {q_acc}: {e}")
        rows.append({
            "query_accession":       q_acc,
            "true_genus":            gt["genus"],
            "true_species":          gt["species"],
            "confidence":            confidence,
            "top_hit_genus":         top_genus,
            "top_hit_species":       top_species,
            "pct_identity":          top_pct,
            "tax_note":              tax_note,
            "close_clade":           close_clade,
            "lr_probability":        lr_prob,
            "other_hits_accession":  ";".join(other_accessions),
            "top_hit_accession":     top_acc,
        })

    df = pd.DataFrame(rows)
    df.to_csv(output_path, index=False)
    print(f"\nBenchmark results written to {output_path}")
    return df


def main():
    parser = argparse.ArgumentParser(description="IRIS Benchmark Runner")
    parser.add_argument("--blast_xml",      required=True)
    parser.add_argument("--fasta",          required=True,  help="Labeled benchmark FASTA")
    parser.add_argument("--tree",           required=True)
    parser.add_argument("--models",         default="../models")
    parser.add_argument("--taxonomy_notes", default="../data/taxonomy_changes.my_taxids.txt")
    parser.add_argument("--cache",          default="../data/accession_cache.txt")
    parser.add_argument("--output",         default="benchmark_results.csv")
    args = parser.parse_args()

    run_benchmark(
        blast_xml=args.blast_xml,
        fasta_path=args.fasta,
        tree_path=args.tree,
        models_dir=args.models,
        taxonomy_notes_path=args.taxonomy_notes,
        cache_file=args.cache,
        output_path=args.output,
    )


if __name__ == "__main__":
    main()
