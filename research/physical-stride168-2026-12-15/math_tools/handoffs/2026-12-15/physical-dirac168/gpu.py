"""Optional float64 replay of the 4 x 10 dimensional optimization on a GPU.

Only train-set Gram matrices are used. No batch of lattice fields is needed.
"""
import os
import sys
os.environ['CUDA_MODULE_LOADING'] = 'LAZY'
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import torch

from probe import HERE, CHAINS, D, HALF, read_moments, pool, fit


def main(device):
    torch.set_num_threads(1)
    if device == 'cuda':
        if not torch.cuda.is_available():
            raise RuntimeError('No visible CUDA device')
        cap = 32*2**20
        torch.cuda.set_per_process_memory_fraction(cap/torch.cuda.get_device_properties(0).total_memory, 0)
    data = read_moments(HERE/'moments.csv.gz')
    matrices, target = [], []
    for i, group in enumerate(data):
        _, cov, grad, _ = pool(group, slice(0, CHAINS//2))
        L = 6+2*(i//2)
        wall = cov[D:D+HALF, D:D+HALF]
        cross = cov[D:D+HALF, :D]
        gram = cov[:D, :D]
        B = np.linalg.inv(np.linalg.cholesky(gram))
        A = L**2*grad+gram-cross.T @ np.linalg.solve(wall, cross)
        matrices.append(B @ A @ B.T)
        target.append(fit(group, L)[4][0])
    A = torch.tensor(np.array(matrices), dtype=torch.float64, device=device)
    # Repeated projected gradient steps. Avoid any dense solver workspace.
    tau = A.abs().sum(2).amax(1)[:, None]
    x = torch.arange(1, D+1, dtype=torch.float64, device=device)[None, :]
    for _ in range(720):
        x = x - (A*x[:, None, :]).sum(2)/tau
        x = x/(x*x).sum(1, keepdim=True).sqrt()
    ax = (A*x[:, None, :]).sum(2)
    q = (ax*x).sum(1)
    residual = (ax-q[:, None]*x).abs().max().item()
    err = np.max(abs(q.cpu().numpy()-np.array(target)))
    print(f'{device} q_train', *[f'{v:.9f}' for v in q.tolist()])
    print(f'max_abs_error={err:.4g} max_residual={residual:.4g}')
    if device == 'cuda':
        print('peak_reserved_bytes', torch.cuda.max_memory_reserved(0))
        assert torch.cuda.max_memory_reserved(0) <= cap
    assert residual < 1e-8 and err < 1e-9


if __name__ == '__main__':
    main('cpu' if '--cpu' in sys.argv else 'cuda')
