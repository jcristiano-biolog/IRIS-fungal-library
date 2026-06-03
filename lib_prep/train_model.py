"""
IRIS Library Prep — Step 7: Train close-clade logistic regression model.

Reads the reciprocal BLAST XML + phylogenetic tree, computes 6 distance
features for every query, and trains a LogisticRegression classifier that
predicts whether an ITS2 identification is reliable (not close-clade).

Saves:
    models/logistic_regression_model.pkl
    models/logistic_regression_scaler.pkl
"""

import argparse
import os
import sys
import numpy as np
import pandas as pd
import joblib
from Bio import Phylo
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import classification_report, accuracy_score

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "id_pipeline"))
from pipeline import (
    parse_blast_xml,
    name_parsing,
    biolog_confidence_level,
    calculate_average_distance_directly,
)

FEATURE_COLS = [
    "average_distance", "std_distance", "min_distance", "max_distance",
    "distance_mrca_to_root", "distance_to_mrca",
]


def build_training_data(blast_xml, tree, limit=None):
    """
    Process the reciprocal BLAST XML and compute distance features.
    Labels: 1 = identification would be correct, 0 = close-clade / unreliable.
    """
    print(f"Parsing reciprocal BLAST: {blast_xml} ...")
    records = parse_blast_xml(blast_xml)

    rows = []
    skip_no_hits = 0
    skip_no_others = 0
    skip_dist_error = 0
    for i, query in enumerate(records[:limit] if limit else records):
        if (i + 1) % 500 == 0:
            print(f"  {i+1}/{len(records)} queries ...")

        q_acc = query["query_accession"]
        hits  = query["hits"]
        if not hits:
            skip_no_hits += 1
            continue

        # Parse ground truth from the query header
        true_genus, true_species = name_parsing(query["query_name"], "query")

        # Top-hit name
        top_hit  = hits[0]
        top_genus, top_species = name_parsing(top_hit["title"], "hit")

        # Label: does the top hit match the query organism at species level?
        correct = int(top_genus == true_genus and top_species == true_species)

        other_accessions = [h["accession"] for h in hits[1:]]
        if not other_accessions:
            skip_no_others += 1
            continue

        try:
            dist = calculate_average_distance_directly(tree, other_accessions, top_hit["accession"])
        except Exception as e:
            if skip_dist_error < 5:
                print(f"  [distance error #{skip_dist_error+1}] query={q_acc} ref={top_hit['accession']}: {e}")
            skip_dist_error += 1
            continue

        rows.append({
            "query_accession":   q_acc,
            "correct":           correct,
            **{k: dist[k] for k in FEATURE_COLS},
        })

    processed = len(records[:limit] if limit else records)
    print(f"\nRecords processed: {processed}")
    print(f"  Skipped (no hits):           {skip_no_hits}")
    print(f"  Skipped (no other hits):     {skip_no_others}")
    print(f"  Skipped (distance error):    {skip_dist_error}")
    print(f"  Valid training samples:      {len(rows)}")

    return pd.DataFrame(rows)


def train(df, models_dir):
    df_clean = df.dropna(subset=FEATURE_COLS + ["correct"])
    X = df_clean[FEATURE_COLS].values
    y = df_clean["correct"].values

    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.3, random_state=42, stratify=y
    )

    scaler  = StandardScaler()
    X_train = scaler.fit_transform(X_train)
    X_test  = scaler.transform(X_test)

    model = LogisticRegression(random_state=42, max_iter=1000, class_weight="balanced")
    model.fit(X_train, y_train)

    y_pred = model.predict(X_test)
    print(f"\nTest accuracy: {accuracy_score(y_test, y_pred):.4f}")
    print(classification_report(y_test, y_pred, target_names=["Unreliable", "Correct"]))

    os.makedirs(models_dir, exist_ok=True)
    joblib.dump(model,  os.path.join(models_dir, "logistic_regression_model.pkl"))
    joblib.dump(scaler, os.path.join(models_dir, "logistic_regression_scaler.pkl"))
    print(f"Model saved to {models_dir}/")
    return model, scaler


def main():
    parser = argparse.ArgumentParser(description="Train IRIS close-clade LR model")
    parser.add_argument("--blast_xml", required=True)
    parser.add_argument("--tree",      required=True)
    parser.add_argument("--models",    default="../models")
    parser.add_argument("--limit",     type=int, default=None,
                        help="Process only the first N queries (for testing)")
    args = parser.parse_args()

    print(f"Loading tree from {args.tree} ...")
    tree = Phylo.read(args.tree, "newick")

    # Validate tree has terminals
    terminals = tree.get_terminals()
    if len(terminals) == 0:
        print(f"\nERROR: Tree loaded from {args.tree} has 0 leaf nodes (terminals).")
        print("  The tree file may be empty or invalid. Check your Newick file.")
        print(f"  File size hint: {os.path.getsize(args.tree)} bytes")
        sys.exit(1)
    print(f"Tree loaded: {len(terminals)} terminal nodes, "
          f"first few tips: {[t.name for t in terminals[:5]]} ...")

    df = build_training_data(args.blast_xml, tree, limit=args.limit)
    if len(df) == 0:
        print("\nERROR: No valid training samples could be built. Check the skip counts above.")
        print("Common causes:")
        print("  - Accession names in the BLAST XML don't match tip labels in the tree.")
        print("  - The reciprocal BLAST returned too few hits per query.")
        sys.exit(1)
    print(f"\nTraining set: {len(df)} samples  "
          f"({df['correct'].sum()} correct, {(df['correct']==0).sum()} unreliable)")
    train(df, args.models)


if __name__ == "__main__":
    main()
