"""Generate a synthetic forest-model evaluation figure and summary."""
import argparse
import json
from dataclasses import asdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from forest_analysis import evaluate_model, paired_samples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("demo_output"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(42)
    observed = rng.uniform(20, 300, (12, 10))
    modeled = observed + rng.normal(5, 15, observed.shape)
    observed[0, 0] = np.nan
    modeled[1, 1] = np.nan
    x, y = paired_samples(observed, modeled)
    scores = asdict(evaluate_model(x,y))
    fig, ax = plt.subplots(figsize=(6,5))
    ax.scatter(x,y,s=16,alpha=.65)
    bounds = [min(x.min(),y.min()), max(x.max(),y.max())]
    ax.plot(bounds,bounds,linestyle="--")
    ax.set(xlabel="Synthetic observed wood volume", ylabel="Synthetic modeled wood volume",
           title="Synthetic model evaluation (not research results)")
    fig.tight_layout()
    fig.savefig(args.output/"model_evaluation.png",dpi=150)
    plt.close(fig)
    (args.output/"metrics.json").write_text(json.dumps(scores,indent=2,allow_nan=False)+"\n")
    print(json.dumps(scores))


if __name__ == "__main__":
    main()
