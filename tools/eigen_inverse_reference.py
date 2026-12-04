#!/usr/bin/env python3
"""Caller-supplied real sparse pencil: ARPACK with certified LIS inverse actions."""
import argparse
import json
import pathlib
import subprocess
import tempfile
import time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigs, LinearOperator, ArpackNoConvergence


def load_upper(path, n):
    t = np.loadtxt(path, ndmin=2)
    if t.shape[1] != 3 or not np.isfinite(t).all():
        raise ValueError('expected finite upper-triangle coordinate triples')
    if not ((t[:, :2] == np.floor(t[:, :2])).all() and
            (t[:, 0] >= 1).all() and (t[:, 1] <= n).all() and
            (t[:, 0] <= t[:, 1]).all()):
        raise ValueError('invalid one-based upper-triangle indices')
    i, j = (t[:, k].astype(np.int32) - 1 for k in (0, 1))
    A = sp.coo_matrix((t[:, 2], (i, j)), shape=(n, n)).tocsr()
    A = (A + A.T - sp.diags(A.diagonal())).tocsr()
    A.eliminate_zeros()
    A.sort_indices()
    return A


def run(args):
    n, k = args.n, args.nev
    if not (1 <= k < n - 1 and n < 2**31 - 1):
        raise ValueError('invalid dimension or nev')
    K, B = load_upper(args.stiffness, n), load_upper(args.second, n)
    sigma = 0.0 if args.reciprocal else args.shift
    A = (K - sigma * B).tocsr()
    A.eliminate_zeros()
    A.sort_indices()
    if not 0 < A.nnz < 2**31 or not np.isfinite(A.data).all():
        raise ValueError('invalid shifted CSR')
    with tempfile.TemporaryDirectory() as tmp:
        mat = pathlib.Path(tmp) / 'matrix.bin'
        with mat.open('wb') as f:
            np.array([n, A.nnz], dtype=np.int32).tofile(f)
            A.indptr.astype(np.int32).tofile(f)
            A.indices.astype(np.int32).tofile(f)
            A.data.astype(np.float64).tofile(f)
        del A
        with open(args.worker_log, 'w') as log:
            worker = subprocess.Popen([str(pathlib.Path(args.worker).resolve()), str(mat)],
                                      stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log)
            try:
                def mv(x):
                    worker.stdin.write(np.asarray(args.scale * (B @ x), dtype=np.float64).tobytes())
                    worker.stdin.flush()
                    data = worker.stdout.read(n * 8)
                    if len(data) != n * 8:
                        raise RuntimeError('LIS inverse worker failed; inspect worker log')
                    return np.frombuffer(data, dtype=np.float64).copy()
                op = LinearOperator((n, n), matvec=mv, dtype=np.float64)
                start = time.monotonic()
                try:
                    mu, U = eigs(op, k=k, which='LM',
                                 v0=np.random.default_rng(args.seed).standard_normal(n),
                                 tol=args.tol, maxiter=args.maxiter,
                                 ncv=min(n, max(20, 2 * k + 1)))
                    converged = True
                except ArpackNoConvergence as exc:
                    mu, U = exc.eigenvalues, exc.eigenvectors
                    converged = False
                results = []
                for i in np.argsort(-np.abs(mu)):
                    u = U[:, i]
                    lam = sigma + args.scale / mu[i]
                    a, b = K @ u, B @ u
                    denominator = np.linalg.norm(a) + abs(lam) * np.linalg.norm(b)
                    res = np.linalg.norm(a - lam * b) / denominator if denominator else np.inf
                    results.append(dict(lambda_real=float(lam.real), lambda_imag=float(lam.imag),
                                        residual=float(res), accepted=bool(np.isfinite(res) and res <= args.physical_tol)))
                report = dict(arpack_converged=converged, elapsed_s=time.monotonic() - start,
                              eigenpairs=results, shift=sigma, scale=args.scale)
            finally:
                worker.stdin.close()
                worker.stdout.close()
                rc = worker.wait(timeout=10)
            report['worker_exit'] = rc
            print(json.dumps(report, indent=2, allow_nan=False))
            return 0 if rc == 0 and converged and len(results) == k and all(r['accepted'] for r in results) else 1


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('worker')
    p.add_argument('stiffness')
    p.add_argument('second')
    p.add_argument('--n', type=int, required=True)
    p.add_argument('--nev', type=int, default=4)
    p.add_argument('--shift', type=float, default=0.0)
    p.add_argument('--reciprocal', action='store_true')
    p.add_argument('--scale', type=float, default=1.0)
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--tol', type=float, default=1e-10)
    p.add_argument('--physical-tol', type=float, default=1e-8)
    p.add_argument('--maxiter', type=int, default=300)
    p.add_argument('--worker-log', default='inverse_worker.log')
    a = p.parse_args()
    if not np.isfinite(a.scale) or a.scale == 0 or not np.isfinite(a.shift):
        p.error('invalid scale or shift')
    raise SystemExit(run(a))
