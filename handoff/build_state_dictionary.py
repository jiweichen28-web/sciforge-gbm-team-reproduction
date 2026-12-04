"""从冻结门户切片表和补表定义生成版本化数据字典。"""
import csv
import gzip
from collections import Counter
from pathlib import Path

PREFIX = "Cell state abundances::"
with Path("data/paper_state_dictionary.tsv").open() as handle:
    definitions = list(csv.DictReader(handle, delimiter="\t"))
columns = {PREFIX + row["visium_label"] for row in definitions}
sections = {}
extras = Counter()
with Path("data/frozen_inputs.tsv").open() as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        path = Path(row["cache_path"])
        if path.parent.as_posix() != "prepared/visium" or not path.name.endswith(".tsv.gz"):
            continue
        section = path.name.removesuffix(".tsv.gz")
        with gzip.open(Path("data/cache") / path, "rt") as spots:
            reader = csv.DictReader(spots, delimiter="\t")
            present = {name for name in reader.fieldnames if name.startswith(PREFIX)}
            extras.update(present - columns)
            missing = Counter()
            count = 0
            for spot in reader:
                count += 1
                for name in present:
                    if spot[name] in {"", "NA", "NaN", "nan"}:
                        missing[name] += 1
        sections[section] = present, missing, count
assert sections and not extras, extras
with Path("handoff/state-dictionary-v1.tsv").open("w") as handle:
    fields = ["version", "cell_status", "coarse", "fine", "visium_column",
              "sections_total", "sections_present", "sections_absent", "absent_section_ids",
              "spots_in_present_sections", "missing_values_in_present_sections",
              "spots_in_absent_sections", "definition_source"]
    writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for definition in definitions:
        name = PREFIX + definition["visium_label"]
        present = [item for item in sections.values() if name in item[0]]
        absent = [key for key, item in sections.items() if name not in item[0]]
        assert len(present) == int(definition["visium_sections_with_model_feature"])
        writer.writerow(dict(version="v1", cell_status=definition["cell_status"],
                             coarse=definition["coarse"], fine=definition["fine"], visium_column=name,
                             sections_total=len(sections), sections_present=len(present),
                             sections_absent=len(absent), absent_section_ids=" | ".join(absent),
                             spots_in_present_sections=sum(item[2] for item in present),
                             missing_values_in_present_sections=sum(item[1][name] for item in present),
                             spots_in_absent_sections=sum(sections[key][2] for key in absent),
                             definition_source=definition["definition_source"]))
