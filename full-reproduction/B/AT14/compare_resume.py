"""Compare independently produced continuous and resumed diagnostic outputs."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch


def same(a, b):
    if isinstance(a, torch.Tensor):
        return torch.equal(a, b)
    if isinstance(a, np.ndarray):
        return np.array_equal(a, b)
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, (tuple, list)):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    return a == b


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("resumed", type=Path)
    args = p.parse_args()
    paths = [args.run / "first", args.resumed, args.run / "continuous"]
    first, resumed, continuous = [pd.read_csv(path / "elbo.tsv", sep="\t").elbo_train.to_numpy()
                                  for path in paths]
    assert len(first) == len(resumed) == 5 and len(continuous) == 10
    ref, trial = [torch.load(path / "checkpoints/last.ckpt", map_location="cpu", weights_only=False)
                  for path in (paths[2], paths[1])]
    a, b = ref["at14_pyro_state"], trial["at14_pyro_state"]
    q_ref, q_trial = [pd.read_csv(path / "q05.tsv", sep="\t", index_col=0)
                      for path in (paths[2], paths[1])]
    assert q_ref.index.equals(q_trial.index) and q_ref.columns.equals(q_trial.columns)
    common = a["optimizer"].keys() & b["optimizer"].keys()
    stats = dict(
        first_five_elbo_exact=bool(np.array_equal(first, continuous[:5])),
        last_five_elbo_exact=bool(np.array_equal(resumed, continuous[5:])),
        last_five_elbo_max_abs=float(np.abs(resumed-continuous[5:]).max()),
        q05_exact=bool(q_ref.equals(q_trial)),
        q05_max_abs=float(np.abs(q_ref.to_numpy()-q_trial.to_numpy()).max()),
        optimizer_parameter_names_match=len(common)==len(a["optimizer"])==len(b["optimizer"]),
        optimizer_parameters_exact=sum(same(a["optimizer"][k], b["optimizer"][k]) for k in common),
        optimizer_parameters_reference=len(a["optimizer"]),
        pyro_parameters_exact=same(a["params"]["params"], b["params"]["params"]),
        torch_rng_exact=same(a["torch"], b["torch"]),
        numpy_rng_exact=same(a["numpy"], b["numpy"]),
        python_rng_exact=same(a["python"], b["python"]),
        optimizer_global_steps=[ref["global_step"], trial["global_step"]],
    )
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()
