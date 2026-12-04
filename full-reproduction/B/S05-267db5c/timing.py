"""Summarize measured S05 stage durations and clearly labeled linear scenarios."""
import argparse
import csv
import re
import statistics
from pathlib import Path


def main(root,out):
    log = (root / "launcher.log").read_text()
    with out.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("stage","observed_epochs","epoch_seconds_sum","process_seconds_including_export",
                         "sampled_epochs","median_seconds","min_seconds","max_seconds",
                         "scenario_epochs","linear_scenario_hours"))
        for stage, epochs, skip, target in (("reference-3",3,1,400), ("joint-3",3,1,None),
                                             ("joint-35",35,4,6000)):
            with (root / stage / "epoch_wallclock.tsv").open() as file:
                data = list(csv.DictReader(file, delimiter="\t"))
            assert [int(row["epoch"]) for row in data] == list(range(1,epochs+1))
            values = [float(row["wall_seconds"]) for row in data]
            sampled = values[skip:]
            median = statistics.median(sampled)
            match = re.search(rf"完成 {stage}: ([\d.]+) s", log)
            assert match
            writer.writerow((stage, epochs, f"{sum(values):.6f}", match.group(1), f"{skip+1}-{epochs}",
                             f"{median:.6f}", f"{min(sampled):.6f}", f"{max(sampled):.6f}",
                             target or "NA", f"{median * target / 3600:.6f}" if target else "NA"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    main(**vars(parser.parse_args()))
