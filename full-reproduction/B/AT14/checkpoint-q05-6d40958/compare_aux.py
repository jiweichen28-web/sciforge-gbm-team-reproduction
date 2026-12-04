"""Run the frozen 300 comparison statistics with separately labeled auxiliary layers."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "compare-300-03e4b0f"))
from compare import read_layers, pair_stats, s05, verify_hashes


def main(aux, short, umi, out, formal=None):
    sections = read_layers(short, formal)
    for epoch in (40,310):
        root = aux / f"checkpoint-{epoch}"
        assert (root/"COMPLETE").is_file()
        verify_hashes(root,root/"files.sha256")
        metadata=json.loads((root/"provenance.json").read_text())
        assert metadata["source_epoch"]==epoch and metadata["comparison_only"]
        assert metadata["reference_epochs"]==400 and metadata["reference_draws"]==32
        for name,(pub,layers) in sections.items():
            folder=root/name
            keys=pd.read_csv(folder/"keys.tsv",sep="\t",index_col="spot_id")
            post=pd.read_csv(folder/"posterior_q05.tsv.gz",sep="\t",index_col=0)
            assert keys.index.is_unique and post.index.equals(keys.index)
            assert set(keys.index)==set(pub.index)
            pd.testing.assert_frame_equal(keys.loc[pub.index,s05.KEYS],pub[s05.KEYS],
                                          check_dtype=False,check_names=False)
            prefix="q05cell_abundance_w_sf_"
            assert post.columns.str.startswith(prefix).all() and np.isfinite(post).all().all()
            post.columns=post.columns.str.removeprefix(prefix)
            order=layers["joint-35"].columns
            assert post.columns.is_unique and set(post)==set(order)
            layers[f"checkpoint-{epoch}"]=post.loc[pub.index,order]
    out.mkdir(parents=True)
    q=pair_stats(sections,umi,out)
    assert len(q)==4*89*(10 if formal else 6)
    # Preserve the distinction between an identical comparison implementation and a different endpoint.
    (out/"scope.txt").write_text("Auxiliary checkpoint q05 only. Neither layer constitutes the exact-300 endpoint.\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("aux","short","umi","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument('--formal',type=Path)
    main(**vars(parser.parse_args()))
