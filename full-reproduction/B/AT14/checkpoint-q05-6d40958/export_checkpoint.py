"""Read-only q05 extraction from locally produced Lightning checkpoints."""
import argparse
import gc
import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pyro
import scvi
import torch

AT14 = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(AT14))
from train import PUBLISHER, Cell2location, ad, check_counts, fit, section
from s06_reference import SECTIONS, digest, validate

ROOT = AT14.parents[2]
RUN = ROOT / "data/cache/b-full-runs"
SEED = RUN / "AT14/seed-0"
CURRENT = SEED / "joint-spatial-300-03e4b0f"
REFERENCE = SEED / "reference-official32-v3"
KEYS = ["sample", "portal_section", "array_row", "array_col"]
SOURCES = {
    40: (SEED / "joint-spatial-300-matched-checkpoints/epoch=39-step=160.ckpt",
         "e06b1f1f30dcdf2ebbaeede7ed0de44a65423670060ed550b7bc617fc4c38497"),
    310: (SEED / "joint-spatial-early-protected/epoch=309-step=1240.ckpt",
          "627b123d8af272450d796a2cc653b430b135e3729b878ab57d15fc87880ac5bb"),
}


def read_checkpoint(path, sha, epoch):
    if digest(path) != sha:
        raise ValueError("Checkpoint SHA mismatch")
    obj = torch.load(path, map_location="cpu", weights_only=False)
    if obj["epoch"] + 1 != epoch or obj["global_step"] != 4 * epoch:
        raise ValueError("Checkpoint epoch or global step mismatch")
    raw = obj["state_dict"]
    if set(raw) - {key for key in raw if key.startswith("module.")} != {"_dummy_param"}:
        raise ValueError("Unexpected non-module checkpoint key")
    return {key.removeprefix("module."): value for key, value in raw.items() if key.startswith("module.")}


def build(signature, tiny):
    frames = {}
    for path in sorted((PUBLISHER / "visium/anndata").glob("AT14-*.h5ad")):
        frame = section(path)
        frames[path.stem] = frame[:12, frame.var_names.intersection(signature.index)].copy() if tiny else frame
    assert set(frames) == set(SECTIONS)
    data = ad.concat(frames, label="portal_section", join="inner", index_unique=None)
    common = signature.index.intersection(data.var_names)
    data = data[:, common].copy()
    check_counts(data)
    expected = dict.fromkeys(SECTIONS,12) if tiny else SECTIONS
    assert data.obs.portal_section.value_counts().to_dict() == expected and data.obs_names.is_unique
    if not tiny:
        assert data.shape == (13387,12338) and signature.shape[1] == 89
        pd.testing.assert_frame_equal(pd.read_csv(CURRENT/"input-spot-keys.tsv",sep="\t",index_col=0),
                                      data.obs[KEYS],check_dtype=False,check_index_type=False,
                                      check_categorical=False,check_names=False)
        assert pd.read_csv(CURRENT/"input-gene-keys.tsv",sep="\t").gene.tolist()==list(common)
        assert pd.read_csv(CURRENT/"input-state-keys.tsv",sep="\t").state.tolist()==list(signature)
    return data


def make_model(data, signature):
    pyro.clear_param_store()
    pyro.set_rng_seed(0)
    adata = data.copy()
    Cell2location.setup_anndata(adata, batch_key="sample")
    return Cell2location(adata, cell_state_df=signature.loc[data.var_names],
                         N_cells_per_location=30, detection_alpha=200)


def load_weights(model, state, batch):
    data = next(iter(model._make_data_loader(adata=model.adata, batch_size=batch, shuffle=False)))
    args, kwargs = model.module._get_fn_args_from_batch(data)
    model.module.guide(*args, **kwargs)
    current = model.module.state_dict()
    if set(state) != set(current) or any(state[k].shape!=current[k].shape for k in current):
        raise ValueError("Incomplete or incompatible module parameter keys")
    for key in current:
        if key.startswith("_model.") and not torch.equal(current[key],state[key]):
            raise ValueError(f"Input/model buffer differs: {key}")
    model.module.load_state_dict(state,strict=True)
    assert all(torch.equal(state[k],v) for k,v in model.module.state_dict().items())
    model.is_trained_ = True


def q05(model, batch):
    pyro.set_rng_seed(0)
    result = model.export_posterior(model.adata, use_quantiles=True, add_to_obsm=["q05"],
                sample_kwargs={"batch_size":batch,"accelerator":"cpu"}).obsm["q05_cell_abundance_w_sf"]
    assert result.index.equals(model.adata.obs_names) and np.isfinite(result).all().all() and result.ge(0).all().all()
    return result


def write(out, data, post, info):
    for name in SECTIONS:
        folder = out/name
        folder.mkdir()
        select = data.obs.portal_section.eq(name)
        data.obs.loc[select,KEYS].to_csv(folder/"keys.tsv",sep="\t",index_label="spot_id")
        post.loc[select].to_csv(folder/"posterior_q05.tsv.gz",sep="\t",
                              compression={"method":"gzip","mtime":0})
    info.update(sections=data.obs.portal_section.value_counts().to_dict(), genes=data.n_vars,
                states=post.shape[1], fit_device="cpu", q05_device="cpu", q05_batch_size=1024,
                N_cells_per_location=30, detection_alpha=200, batch_key="sample", spatial_resumed=False)
    (out/"provenance.json").write_text(json.dumps(info,indent=2)+"\n")
    files = sorted(p for p in out.rglob("*") if p.is_file())
    (out/"files.sha256").write_text("".join(f"{digest(p)}  {p.relative_to(out)}\n" for p in files))
    (out/"COMPLETE").touch()


def probe(out, small):
    signature = pd.read_csv(small,sep="\t",index_col=0)
    data = build(signature,True)
    model = make_model(data,signature)
    work = out/"isolated-train"
    work.mkdir()
    fit(model, work, 1, 12, .002)
    direct = q05(model,1024)
    path = work/"checkpoints/last.ckpt"
    sha = digest(path)
    captured = read_checkpoint(path,sha,1)
    restored = make_model(data,signature)
    load_weights(restored,captured,12)
    reopened = q05(restored,1024)
    pd.testing.assert_index_equal(direct.index,reopened.index)
    pd.testing.assert_index_equal(direct.columns,reopened.columns)
    pd.testing.assert_frame_equal(model.adata.obs[KEYS],restored.adata.obs[KEYS])
    np.testing.assert_allclose(direct,reopened,rtol=1e-7,atol=1e-8)
    err = float(np.max(np.abs(direct.to_numpy()-reopened.to_numpy())))
    failures = {}
    for label, action in (("missing_file",lambda:read_checkpoint(out/"absent.ckpt",sha,1)),
                          ("bad_sha",lambda:read_checkpoint(path,"0"*64,1)),
                          ("wrong_epoch",lambda:read_checkpoint(path,sha,2)),
                          ("missing_parameter",lambda:load_weights(restored,
                           {k:v for i,(k,v) in enumerate(captured.items()) if i},12))):
        try:
            action()
        except (ValueError,FileNotFoundError) as exc:
            failures[label] = str(exc)
        else:
            raise AssertionError(label)
    assert digest(path) == sha
    direct.to_csv(out/"direct.tsv",sep="\t")
    reopened.to_csv(out/"restored.tsv",sep="\t")
    write(out,data,reopened,dict(diagnostic=True,epoch=1,checkpoint_sha256=sha,
          module_tensor_count=len(captured),max_abs=err,rtol=1e-7,atol=1e-8,rejected=failures))
    print("Small direct/reloaded q05 max abs:",err,flush=True)


def production(out, probe_path):
    result = json.loads((probe_path/"provenance.json").read_text())
    assert (probe_path/"COMPLETE").is_file() and result["diagnostic"] is True
    assert result["max_abs"] <= result["atol"] and len(result["rejected"]) == 4
    if not all(digest(probe_path / line.split("  ",1)[1]) == line.split()[0]
               for line in (probe_path/"files.sha256").read_text().splitlines()):
        raise ValueError("Small diagnostic seal changed")
    record = validate(REFERENCE,SEED/"reference")
    for line in (CURRENT/"input.sha256").read_text().splitlines():
        sha,path = line.split("  ",1)
        assert digest(Path(path)) == sha
    signature = pd.read_csv(REFERENCE/"signature.tsv",sep="\t",index_col=0)
    data = build(signature,False)
    for epoch, (path, sha) in SOURCES.items():
        state = read_checkpoint(path,sha,epoch)
        model = make_model(data,signature)
        load_weights(model,state,math.ceil(data.n_obs/4))
        post = q05(model,1024)
        assert post.columns.tolist()==["q05cell_abundance_w_sf_"+s for s in signature]
        folder = out/f"checkpoint-{epoch}"
        folder.mkdir()
        assert digest(path) == sha
        write(folder,data,post,dict(diagnostic=False,source_epoch=epoch,checkpoint=str(path),
              checkpoint_sha256=sha,reference_sha256=record["signature_sha256"],
              reference_draws=32,reference_epochs=400,module_tensor_count=len(state),
              spot_input_sha256=digest(CURRENT/"input-spot-keys.tsv"),
              gene_input_sha256=digest(CURRENT/"input-gene-keys.tsv"),
              state_input_sha256=digest(CURRENT/"input-state-keys.tsv"),comparison_only=True))
        del model,post,state
        pyro.clear_param_store()
        gc.collect()
        print(f"Finished independent checkpoint-{epoch} q05",flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    modes=p.add_mutually_exclusive_group(required=True)
    modes.add_argument("--small-signature",type=Path)
    modes.add_argument("--verified-probe",type=Path)
    args=p.parse_args()
    args.out.mkdir(parents=True)
    torch.set_num_threads(1)
    scvi.settings.seed=0
    if args.small_signature:
        probe(args.out,args.small_signature)
    else:
        production(args.out,args.verified_probe)
