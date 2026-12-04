"""Verify K04 completion artifacts and bind their hashes to the corrected input."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


config = json.loads((HERE/"done.json").read_text())
assert config["scvi_epochs"] == 8 and config["gat_epochs"] == 30
assert "`Trainer.fit` stopped: `max_epochs=8` reached." in (HERE/"resume.log").read_text()
epochs = pd.read_csv(HERE/"epochs.tsv", sep="\t")
assert epochs.epoch.tolist() == list(range(1,31))
assert np.isfinite(epochs[["train_loss","holdout_loss","holdout_accuracy"]]).all().all()
scores = pd.read_csv(HERE/"spot_predictions.tsv", sep="\t", index_col=0)
assert len(scores) == config["spots"] and scores.index.is_unique
assert sorted(scores.columns) == sorted(config["labels"])
assert np.isfinite(scores).all().all() and scores.ge(0).all().all()
np.testing.assert_allclose(scores.sum(axis=1), 1, atol=1e-6)
latent = pd.read_csv(HERE/"latent.tsv", sep="\t", index_col=0)
assert latent.index.is_unique and latent.shape == (config["rna"]+config["spots"],30)
assert scores.index.isin(latent.index).all()
ground = pd.read_csv(HERE.parent/"special/K04_published_spot_grounding.tsv",sep="\t")
assert ground.key_portal.is_unique
matched = scores.index.isin(ground.key_portal)
prediction = scores.loc[matched].idxmax(axis=1)
columns = list(scores.columns.intersection(ground.columns))
assert columns
ground_label = ground.set_index("key_portal").loc[prediction.index,columns].idxmax(axis=1)
keys = ["done.json","public_counts.h5ad","resume.log","epochs.tsv","spot_predictions.tsv",
        "graph.tsv.gz","latent.tsv","gat-checkpoint.pt","scvi-checkpoint/model.pt"]
receipt = dict(scvi_epochs=8, gat_epochs=30, rna=config["rna"], spots=len(scores),
               graph_edges=config["edges"], heldout_last_accuracy=float(epochs.holdout_accuracy.iloc[-1]),
               published_spot_key_overlap=int(matched.sum()),
               published_top_label_agreement=int(prediction.eq(ground_label).sum()),
               input_projection_receipt=sha(HERE/"K04-after.json"),
               sha256={key: sha(HERE/key) for key in keys})
(HERE/"K04-training-verification.json").write_text(json.dumps(receipt,indent=2)+"\n")
print(json.dumps(receipt,indent=2))
