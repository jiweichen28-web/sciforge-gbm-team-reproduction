"""在 CPU epoch 边界保存和恢复 scVI 1.3.3 的真实 Pyro 状态。"""
from functools import partial
import os
from pathlib import Path
import random
import tempfile

from lightning.pytorch.callbacks import ModelCheckpoint
from lightning.pytorch.plugins.io import TorchCheckpointIO
import numpy as np
import pyro
from pyro.optim import PyroOptim
from scvi.model.base._pyromixin import PyroJitGuideWarmup
from scvi.train import Trainer
from scvi.train._trainrunner import TrainRunner
import torch


def get_optimizer(plan):
    optim = plan.optim
    if not isinstance(optim, PyroOptim) or plan.svi.optim is not optim:
        raise TypeError("训练计划的 SVI 优化器不符合已验证版本")
    return optim


class AtomicIO(TorchCheckpointIO):
    def save_checkpoint(self, checkpoint, path, storage_options=None):
        path = Path(path)
        with tempfile.NamedTemporaryFile(dir=path.parent, prefix=".checkpoint-", delete=False) as f:
            temp = Path(f.name)
        try:
            super().save_checkpoint(checkpoint, temp, storage_options)
            with temp.open("rb") as f:
                os.fsync(f.fileno())
            os.replace(temp, path)
        finally:
            temp.unlink(missing_ok=True)

    def load_checkpoint(self, path, map_location=None, weights_only=None):
        # 仅用于本次运行自己写入的文件，内容包含 RNG 和 Pyro 约束对象。
        return super().load_checkpoint(path, map_location=map_location, weights_only=False)


class PyroCheckpoint(ModelCheckpoint):
    def on_save_checkpoint(self, trainer, plan, checkpoint):
        optimizer = get_optimizer(plan).get_state()
        if not optimizer or None in optimizer:
            raise ValueError("Pyro 优化器未产生可按参数名恢复的状态")
        checkpoint["at14_pyro_state"] = dict(
            optimizer=optimizer, params=pyro.get_param_store().get_state(),
            torch=torch.get_rng_state(), numpy=np.random.get_state(), python=random.getstate())

    def on_load_checkpoint(self, trainer, plan, checkpoint):
        state = checkpoint["at14_pyro_state"]
        store = pyro.get_param_store()
        live = dict(store.named_parameters())
        with torch.no_grad():
            for name, saved in state["params"]["params"].items():
                live[name].copy_(saved)
        get_optimizer(plan).set_state(state["optimizer"])
        self.resume_rng = state

    def restore_rng(self):
        if hasattr(self, "resume_rng"):
            s = self.resume_rng
            torch.set_rng_state(s["torch"])
            np.random.set_state(s["numpy"])
            random.setstate(s["python"])
            del self.resume_rng


class WarmupThenRNG(PyroJitGuideWarmup):
    def on_train_start(self, trainer, plan):
        super().on_train_start(trainer, plan)
        target, = (c for c in trainer.callbacks if isinstance(c, PyroCheckpoint))
        target.restore_rng()


class ResumeTrainer(Trainer):
    def __init__(self, *args, checkpoint_path=None, **kwargs):
        self.checkpoint_path = checkpoint_path
        super().__init__(*args, **kwargs)
        if checkpoint_path:
            self.callbacks = [WarmupThenRNG() if type(c) is PyroJitGuideWarmup else c for c in self.callbacks]

    def fit(self, *args, **kwargs):
        if self.checkpoint_path:
            kwargs["ckpt_path"] = str(self.checkpoint_path)
        return super().fit(*args, **kwargs)


class ResumeRunner(TrainRunner):
    def __init__(self, *args, checkpoint_path=None, **kwargs):
        self._trainer_cls = partial(ResumeTrainer, checkpoint_path=checkpoint_path)
        super().__init__(*args, **kwargs)


def checkpoint_args(model, out, every, resume=None, *, batch_size):
    out.mkdir(parents=True, exist_ok=True)
    if resume:
        # Lightning 先恢复 module，再回调 on_load_checkpoint；预注册惰性 guide。
        cpu, numpy_state, python_state = torch.get_rng_state(), np.random.get_state(), random.getstate()
        try:
            batch = next(iter(model._make_data_loader(adata=model.adata, batch_size=batch_size, shuffle=False)))
            args, kwargs = model.module._get_fn_args_from_batch(batch)
            model.module.guide(*args, **kwargs)
        finally:
            torch.set_rng_state(cpu)
            np.random.set_state(numpy_state)
            random.setstate(python_state)
    model._train_runner_cls = partial(ResumeRunner, checkpoint_path=resume)
    callback = PyroCheckpoint(dirpath=out, save_last=True, save_top_k=0,
                              every_n_epochs=every, save_on_train_epoch_end=True)
    return {"callbacks": [callback], "plugins": [AtomicIO()], "enable_checkpointing": True}
