"""Export the exact keyed raw values used by the hypoxia maps."""
import argparse
from pathlib import Path

import pandas as pd

from compare import read_layers, s05


def main(short, formal, out):
    sections = read_layers(short, formal)
    tables = []
    for section, (pub, layers) in sections.items():
        data = pub[[*s05.KEYS, "x_px", "y_px"]].rename_axis("spot_id").copy()
        for label, frame in layers.items():
            for state in s05.FOCUS:
                data[f"{label}:{state}"] = frame[state]
        tables.append(data.reset_index())
    merged = pd.concat(tables, ignore_index=True)
    assert len(merged) == 13387 and merged.spot_id.is_unique
    with out.open("xb") as handle:
        merged.to_csv(handle, sep="\t", index=False, compression={"method":"gzip","mtime":0})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("short", "formal", "out"):
        p.add_argument(name, type=Path)
    main(**vars(p.parse_args()))
