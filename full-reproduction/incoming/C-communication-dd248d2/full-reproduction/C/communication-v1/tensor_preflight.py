"""Read-only reproduction of the production tensor input and memory estimate."""
import json
from pathlib import Path
import resource
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run_tensor import DONORS, load, li, np, psutil, threadpool_limits

with threadpool_limits(limits=1):
    route = sys.argv[1]
    free_before = psutil.virtual_memory().available
    data, receipt = load(route)
    obj = li.multi.to_tensor_c2c(
        liana_res=data, inverse_fun=lambda x: 1 - x, context_order=DONORS,
        sample_key="donor_id", source_key="source", target_key="target",
        ligand_key="ligand_complex", receptor_key="receptor_complex",
        score_key="magnitude_rank", how="outer", outer_fraction=1/3)
    values, mask = obj.tensor, obj.mask
    print(json.dumps(dict(route=route, shape=values.shape, dtype=str(values.dtype),
        tensor_bytes=values.nbytes, mask_dtype=str(mask.dtype), mask_bytes=mask.nbytes,
        observed=int(mask.sum()), entries=values.size, edges=len(data),
        fit_gate_bytes=max(2 * 1024**3, values.size * 8 * 16),
        peak_rss_macos_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        available_before_bytes=free_before, available_after_bytes=psutil.virtual_memory().available,
        liana_config_sha=receipt["config_sha"]), indent=2))
