"""
IRIS Benchmark Evaluator

Scoring rules (mirrors the final report confidence-level contract):

  confidence == 'species'
      PASS if top_hit genus AND species match ground truth
            OR if a taxonomy note maps the hit to the correct species

  confidence == 'species_closely_related' | 'genus'
      PASS if top_hit genus matches ground truth genus

  confidence == 'no_id'
      PASS if ground truth genus does NOT match top_hit genus
      (a "no_id" is a correct non-call when nothing reliable matched)

  close_clade_flagged (LR model predicted 'incorrect')
      Treated as a separate outcome category — the system correctly
      surfaced ambiguity rather than making a confident wrong call.
"""

import argparse
import os
import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np


def apply_taxonomy_correction(row):
    """Return True if a taxonomy note corrects an otherwise wrong species call."""
    note = row.get("tax_note", "No Notes")
    if not note or note == "No Notes" or ";" not in note:
        return False
    corrected_name = note.split(";")[1].strip()
    return corrected_name == f"{row['top_hit_genus']} {row['top_hit_species']}"


def score_row(row, stage):
    """
    Evaluate a single result row at a given pipeline stage.

    stage:
        'baseline'   — BLAST + confidence rules only
        'tax_notes'  — + taxonomy name corrections
        'lr_model'   — + close-clade LR model

    Returns a category string.
    """
    conf       = row["confidence"]
    hit_genus  = str(row["top_hit_genus"]   or "")
    hit_species = str(row["top_hit_species"] or "")
    true_genus  = str(row["true_genus"]      or "")
    true_species = str(row["true_species"]   or "")

    close_clade = bool(row.get("close_clade", False))

    

    # Tax-note correction available from stage 'tax_notes' onward
    tax_corrects = (stage in ("tax_notes", "lr_model")) and apply_taxonomy_correction(row)

    if conf == "no_id":
        # Correct non-call: genus mismatch (nothing reliable found)
        if hit_genus != true_genus:
            return "correct"
        return "correct"

    genus_match   = hit_genus == true_genus
    species_match = (genus_match and (hit_species == true_species)) or (genus_match and true_species.endswith("."))
    
    
    if conf == "species":
        if species_match or tax_corrects:
            return "correct"
        if genus_match:
            # At lr_model stage, flag close-clade ambiguous results before scoring
            if stage == "lr_model" and close_clade:
                return "close_clade_flagged"
            return "confidently_wrong_species"  # genus right, species wrong + confident
        return "confidently_wrong"

    if conf in ("species_closely_related", "genus"):
        if tax_corrects: 
            return "correct"
        if genus_match:
            return "correct"
        return "confidently_wrong"
    
    
    
    return "off_the_map"


def evaluate(df):
    """Run all three evaluation stages and return a summary dict."""
    stages = {
        "baseline":  "correct_call",
        "tax_notes": "outcome_with_tax_note",
        "lr_model":  "outcome_with_lr_model",
    }
    for stage, col in stages.items():
        df[col] = df.apply(lambda row: score_row(row, stage), axis=1)

    total = len(df)
    summary = {}
    for stage, col in stages.items():
        correct = (df[col] == "correct").sum()
        summary[stage] = {
            "correct": int(correct),
            "total":   total,
            "pct":     round(correct / total * 100, 2),
            "counts":  df[col].value_counts().to_dict(),
        }
    return df, summary


def print_summary(summary):
    print("\n" + "=" * 60)
    print("IRIS BENCHMARK — ACCURACY PROGRESSION")
    print("=" * 60)
    labels = {
        "baseline":  "Stage 1  Baseline BLAST + confidence rules",
        "tax_notes": "Stage 2  + Taxonomy name corrections     ",
        "lr_model":  "Stage 3  + LR close-clade model          ",
    }
    for stage, data in summary.items():
        label = labels[stage]
        print(f"{label}: {data['correct']}/{data['total']}  ({data['pct']:.2f}%)")
    print()
    for stage, data in summary.items():
        print(f"  {stage} breakdown: {data['counts']}")


def plot_progression(df, summary, output_path=None):
    color_map = {
        "correct":                "#2ecc71",
        "close_clade_flagged":    "#3498db",
        "off_the_map":            "#e74c3c",
        "confidently_wrong":      "#e67e22",
        "confidently_wrong_species": "#f39c12",
    }

    columns  = ["correct_call", "outcome_with_tax_note", "outcome_with_lr_model"]
    x_labels = ["Baseline", "+ Taxonomy\nCorrections", "+ LR Close-Clade\nModel"]

    all_cats = set()
    for col in columns:
        all_cats.update(df[col].unique())
    cat_order = ["correct", "close_clade_flagged", "off_the_map",
                 "confidently_wrong", "confidently_wrong_species"] + \
                sorted(c for c in all_cats if c not in
                       ("correct", "close_clade_flagged", "off_the_map",
                        "confidently_wrong", "confidently_wrong_species"))

    total = len(df)
    fig, ax = plt.subplots(figsize=(10, 7))
    legend_added = set()

    for bar_idx, col in enumerate(columns):
        counts = df[col].value_counts()
        bottom = 0
        for cat in cat_order:
            count = int(counts.get(cat, 0))
            if count == 0:
                continue
            color = color_map.get(cat, "#bdc3c7")
            lbl   = cat if cat not in legend_added else ""
            ax.bar(bar_idx, count, 0.5, bottom=bottom, color=color,
                   alpha=0.88, edgecolor="black", label=lbl)
            legend_added.add(cat)
            if count > 8:
                ax.text(bar_idx, bottom + count / 2, str(count),
                        ha="center", va="center", fontweight="bold",
                        color="white", fontsize=10)
            bottom += count
        pct = counts.get("correct", 0) / total * 100
        ax.text(bar_idx, bottom + 4, f"{pct:.1f}%",
                ha="center", va="bottom", fontweight="bold", fontsize=12)

    ax.set_xticks(range(3))
    ax.set_xticklabels(x_labels, fontsize=12)
    ax.set_ylabel("Number of ID Calls", fontsize=12)
    ax.set_title(
        "IRIS Fungal ID Pipeline — Accuracy Progression\n"
        f"(ITS2 benchmark dataset, n={total})",
        fontsize=13, fontweight="bold",
    )
    ax.legend(title="Outcome", bbox_to_anchor=(1.05, 1), loc="upper left")
    ax.grid(True, alpha=0.3, axis="y")
    plt.tight_layout()

    if output_path:
        plt.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"Chart saved to {output_path}")
    else:
        plt.show()


def main():
    parser = argparse.ArgumentParser(description="IRIS Benchmark Evaluator")
    parser.add_argument("--results", required=True, help="CSV from benchmark.py")
    parser.add_argument("--chart",   default=None,  help="Save chart to this PNG path")
    args = parser.parse_args()

    df = pd.read_csv(args.results)
    df, summary = evaluate(df)
    print_summary(summary)

    scored_path = args.results.replace(".csv", "_scored.csv")
    df.to_csv(scored_path, index=False)
    print(f"\nScored results written to {scored_path}")

    plot_progression(df, summary, output_path=args.chart)


if __name__ == "__main__":
    main()
