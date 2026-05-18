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


def build_training_data(blast_xml, tree):
    """
    Process the reciprocal BLAST XML and compute distance features.
    Labels: 1 = identification would be correct, 0 = close-clade / unreliable.
    """
    print(f"Parsing reciprocal BLAST: {blast_xml} ...")
    records = parse_blast_xml(blast_xml)

    rows = []
    for i, query in enumerate(records):
        if (i + 1) % 500 == 0:
            print(f"  {i+1}/{len(records)} queries ...")

        q_acc = query["query_accession"]
        hits  = query["hits"]
        if not hits:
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
            continue

        try:
            dist = calculate_average_distance_directly(tree, other_accessions, top_hit["accession"])
        except Exception:
            continue

        rows.append({
            "query_accession":   q_acc,
            "correct":           correct,
            **{k: dist[k] for k in FEATURE_COLS},
        })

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
    args = parser.parse_args()

    print(f"Loading tree from {args.tree} ...")
    tree = Phylo.read(args.tree, "newick")

    df = build_training_data(args.blast_xml, tree)
    print(f"\nTraining set: {len(df)} samples  "
          f"({df['correct'].sum()} correct, {(df['correct']==0).sum()} unreliable)")
    train(df, args.models)


if __name__ == "__main__":
    main()
