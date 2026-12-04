"""Experimental NumPy/CPU equivalent of TensorLy 0.8.1 masked NNCP updates."""
import numpy as np
from numba import njit
from tensorly.cp_tensor import CPTensor, cp_norm, validate_cp_rank
from tensorly.decomposition._cp import initialize_cp


@njit
def correction(coords, values, weights, factors, mode):
    """Aggregate the masked residual contraction without materializing a CP tensor."""
    result = np.zeros_like(factors[mode])
    products = np.empty_like(weights)
    for point in range(values.size):
        reconstruction = 0.0
        for r in range(weights.size):
            value = weights[r]
            for axis in range(len(factors)):
                if axis != mode:
                    value *= factors[axis][coords[point, axis], r]
            products[r] = value
            reconstruction += value * factors[mode][coords[point, mode], r]
        row = coords[point, mode]
        residual = values[point] - reconstruction
        for r in range(weights.size):
            result[row, r] += residual * products[r]
    return result


def observed(tensor, mask):
    rows = np.nonzero(mask)
    return np.ascontiguousarray(np.column_stack(rows)), tensor[rows]


def fit(tensor, mask, rank, seed, iterations, tol, entries=None):
    """Fixed production subset: random init, no fixed modes, no renormalization."""
    rank = validate_cp_rank(tensor.shape, rank)
    weights, factors = initialize_cp(tensor, rank, init="random", svd="numpy_svd",
                                     non_negative=True, mask=mask, random_state=seed)
    coords, values = observed(tensor, mask) if entries is None else entries
    epsilon = np.finfo(tensor.dtype).eps
    # TensorLy uses the entire initial tensor norm, including masked-out values.
    norm_squared = np.linalg.norm(tensor.ravel()) ** 2
    norm = np.sqrt(norm_squared)
    errors = []
    for _ in range(iterations):
        for mode, factor in enumerate(factors):
            grams = [f.T @ f for i, f in enumerate(factors) if i != mode]
            gram = grams[0]
            for other in grams[1:]:
                gram *= other
            gram = weights[:, None] * gram * weights[None, :]
            denominator = factor @ gram
            mttkrp = denominator + correction(coords, values, weights, tuple(factors), mode)
            updated = factor * np.maximum(mttkrp, epsilon) / np.maximum(denominator, epsilon)
            factors[mode] = updated
        iprod = np.sum(np.sum(mttkrp * updated, axis=0))
        error = np.sqrt(abs(norm_squared + cp_norm((weights, factors)) ** 2 - 2 * iprod)) / norm
        errors.append(error)
        if len(errors) >= 2 and abs(errors[-2] - errors[-1]) < tol:
            break
    return CPTensor((weights, factors)), np.asarray(errors)
