"""Exercise the new reference gate with frozen small-model artifacts and negative cases."""
import argparse
import json
from pathlib import Path
import shutil

from s06_reference import FORMAL, protect, validate


def main(source, out):
    out.mkdir()
    ref = out / "reference"
    shutil.copytree(source / "ref", ref)
    shutil.copyfile(source / "ref-export/signature_first32.tsv", ref / "signature.tsv")
    config = dict(FORMAL, reference_epochs=10, spatial_epochs=1)
    config_file = out / "config.json"
    config_file.write_text(json.dumps(config))
    (ref / "COMPLETE").touch()
    bound = out / "official32"
    protect(ref, bound, diagnostic=True)
    validate(bound, ref, diagnostic=True)
    print("PASS: unique keys and byte-identical 32-draw gate on the isolated small model")

    def rejects(name, operation):
        try:
            operation()
        except ValueError:
            print(f"PASS rejected: {name}")
        else:
            raise AssertionError(name)

    for key, value in (("reference_epochs", 3), ("reference_samples", 10000), ("spatial_epochs", 35)):
        config_file.write_text(json.dumps(config | {key: value}))
        rejects(f"{key}={value}", lambda: validate(bound, ref, diagnostic=True))
    config_file.write_text(json.dumps(config))
    (ref / "COMPLETE").unlink()
    rejects("missing reference marker", lambda: validate(bound, ref, diagnostic=True))
    (ref / "COMPLETE").touch()
    sealed = bound / "signature.tsv"
    original = sealed.read_bytes()
    sealed.write_bytes((source / "ref-export/signature.tsv").read_bytes())
    rejects("10,000 draw signature substituted for 32", lambda: validate(bound, ref, diagnostic=True))
    sealed.write_bytes(original + b"\n")
    rejects("signature hash mismatch", lambda: validate(bound, ref, diagnostic=True))
    sealed.write_bytes(original)
    model = ref / "model/model.pt"
    original_model = model.read_bytes()
    model.write_bytes(original_model + b"\n")
    rejects("model hash mismatch", lambda: validate(bound, ref, diagnostic=True))
    model.write_bytes(original_model)
    rejects("diagnostic source in formal gate", lambda: validate(bound, ref))
    validate(bound, ref, diagnostic=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("out", type=Path)
    main(**vars(p.parse_args()))
