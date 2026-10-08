"""Run from the repository root: python -m src.cli --help."""
import argparse
from pathlib import Path

from src.data import environment, fresh_directory, load_predictions, sha256, write_json


def uncertainty(args):
    from src.uncertainty.metrics import analyze
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    frame, y, p = load_predictions(args.predictions)
    output = fresh_directory(args.output)
    groups = frame.patient_id.to_numpy() if "patient_id" in frame else None
    summary, comparison, budgets, curves, rel = analyze(y, p, groups, args.bootstrap, args.seed)
    summary.update({"provenance": args.provenance, "prediction_sha256": sha256(args.predictions),
                    "environment": environment(),
                    "probability_roundoff": "row normalization only after sum-to-one check with absolute tolerance 1e-6",
                    "review_budget_scope": "descriptive cohort ranking; not a locked deployment threshold",
                    "calibration": "uncalibrated diagnostics only"})
    write_json(output / "metrics.json", summary)
    for name, table in [("uncertainty_comparison", comparison), ("review_budgets", budgets),
                        ("risk_coverage", curves), ("reliability", rel)]:
        table.to_csv(output / f"{name}.csv", index=False)
    fig, ax = plt.subplots(figsize=(6, 4))
    for name, group in curves.groupby("score"):
        ax.plot(group.coverage, group.risk, label=name)
    ax.axhline(summary["error_prevalence"], color="gray", linestyle="--", label="all-sample error rate")
    ax.set(xlabel="Retained coverage", ylabel="Retained error rate", title=f"Risk–coverage ({args.provenance})")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output / "risk_coverage.png", dpi=180)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(5, 4))
    nonempty = rel.loc[rel.n > 0]
    ax.plot([0, 1], [0, 1], "--", color="gray")
    ax.plot(nonempty.confidence, nonempty.accuracy, "o-")
    ax.set(xlabel="Mean top-class confidence", ylabel="Accuracy", xlim=(0, 1), ylim=(0, 1),
           title=f"Reliability ({args.provenance})")
    fig.tight_layout()
    fig.savefig(output / "reliability.png", dpi=180)
    plt.close(fig)
    print(comparison.to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    audit_parser = sub.add_parser("audit", help="Snapshot and audit local historical artifacts")
    audit_parser.add_argument("--output", required=True)
    audit_parser.add_argument("--root", default=".")
    cv = sub.add_parser("cv", help="Retrospective sensitivity benchmark; no external input")
    cv.add_argument("--data", default="data/GSE98320.csv")
    cv.add_argument("--output", required=True)
    cv.add_argument("--config", default="configs/evaluation.json")
    cv.add_argument("--models", nargs="+", default=["ridge"])
    uq = sub.add_parser("uncertainty", help="Analyze saved class probabilities")
    uq.add_argument("--predictions", required=True)
    uq.add_argument("--output", required=True)
    uq.add_argument("--provenance", required=True, choices=["historical", "transductive_sensitivity", "synthetic_test"])
    uq.add_argument("--bootstrap", type=int, default=2000)
    uq.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.command == "audit":
        from src.audit import audit
        print(audit(args.root, args.output))
    elif args.command == "cv":
        from src.evaluation.benchmark import run_benchmark
        print(run_benchmark(args.data, args.output, args.config, args.models))
    else:
        uncertainty(args)


if __name__ == "__main__":
    main()
