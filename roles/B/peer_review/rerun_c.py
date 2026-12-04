"""用 B 冻结数据和临时输出目录直接运行丙封存的空间函数。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import runpy
import sys
import types

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "handoff/incoming/C-sealed"


def main():
    with TemporaryDirectory(prefix="sciforge-b-review-") as directory:
        runtime = types.ModuleType("analyze")
        runtime.CACHE = ROOT / "data/cache"
        runtime.CONFIG = yaml.safe_load((ROOT / "config/analysis.yaml").read_text())
        runtime.DICTIONARY = ROOT / "roles/B/inputs/A-state-dictionary-v1.tsv"
        runtime.OUT = runtime.FIG = Path(directory)

        def read(path, **kwargs):
            return pd.read_csv(path, sep="\t", **kwargs)

        def save(table, name):
            table.to_csv(runtime.OUT / (name + ".tsv"), sep="\t", index=False)

        runtime.read, runtime.save = read, save
        sys.modules["analyze"] = runtime
        spatial = runpy.run_path(str(SOURCE / "spatial.py"))
        spatial["summarize"](spatial["section_tables"](spatial["state_columns"]()))
        sealed_tables = sorted((SOURCE / "tables").glob("spatial_*.tsv"))
        if not sealed_tables:
            raise ValueError("No sealed spatial tables to compare")
        for sealed in sealed_tables:
            observed = read(runtime.OUT / sealed.name)
            original = read(sealed)
            pd.testing.assert_frame_equal(observed, original, check_dtype=False, rtol=1e-8, atol=1e-11)
            print(f"复算与丙封存一致 {sealed.name}")


if __name__ == "__main__":
    main()
