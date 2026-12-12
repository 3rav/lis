"""Offline regression tests for the locality qualification pilot."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tools"))
import benchmark_opencl_locality as locality


def matrix(path):
    with path.open() as f:
        n, count, symmetric, records = locality.entries(f, 1000, 10000)
        data = {}
        for i, j, v in records:
            data[i,j] = float(v)
            if symmetric and i != j:
                data[j,i] = float(v)
        return n, count, symmetric, data


class LocalityTests(unittest.TestCase):
    def test_synthetic_permutation(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            src, duplicate, dst, perm = (root/name for name in ("src", "duplicate", "dst", "map"))
            locality.synthetic(src, 41, 5, 37)
            locality.synthetic(duplicate, 41, 5, 37)
            self.assertEqual(src.read_bytes(), duplicate.read_bytes())
            stats = locality.reorder(src, dst, perm, 1000, 10000)
            n, count, sym, old = matrix(src)
            n2, count2, sym2, new = matrix(dst)
            self.assertEqual((n, count, sym), (n2, count2, sym2))
            mapping = {int(i)-1: int(j)-1 for i,j in
                       (line.split(",") for line in perm.read_text().splitlines()[1:])}
            self.assertEqual(set(mapping), set(range(n)))
            self.assertEqual(set(mapping.values()), set(range(n)))
            self.assertEqual({(mapping[i], mapping[j]): v for (i,j),v in old.items()}, new)
            self.assertEqual(stats["expanded_entries"], len(old))
            self.assertLess(stats["bandwidth_after"], stats["bandwidth_before"])
            self.assertEqual(stats["source_sha256"], locality.digest(src))
            # Verify P A P^T action on a nonconstant vector, not just ones.
            x = [float(i%7-3) for i in range(n)]
            px = [0.0]*n
            for i,j in mapping.items():
                px[j] = x[i]
            y, py = [0.0]*n, [0.0]*n
            for (i,j),v in old.items():
                y[i] += v*x[j]
            for (i,j),v in new.items():
                py[i] += v*px[j]
            self.assertEqual([y[i] for i in range(n)], [py[mapping[i]] for i in range(n)])

    def test_general_disconnected(self):
        with tempfile.TemporaryDirectory() as d:
            src, dst, perm = (Path(d)/name for name in ("src", "dst", "map"))
            src.write_text("%%MatrixMarket matrix coordinate real general\n5 5 4\n1 1 4\n2 5 -2\n5 2 3\n3 3 2\n")
            stats = locality.reorder(src, dst, perm, 5, 4)
            self.assertEqual(stats["expanded_entries"], 4)
            mapping = {int(i)-1: int(j)-1 for i,j in
                       (line.split(",") for line in perm.read_text().splitlines()[1:])}
            self.assertEqual(len(set(mapping.values())), 5)
            self.assertEqual({(mapping[i],mapping[j]):v for (i,j),v in matrix(src)[3].items()}, matrix(dst)[3])

    def test_reject_invalid(self):
        import io
        head = "%%MatrixMarket matrix coordinate real symmetric\n"
        for body in ("3 2 1\n1 1 1\n", "3 3 1\n1 2 1\n", "3 3 1\n3 3 nan\n",
                     "3 3 2\n1 1 1\n", "3 3 1\n1 1 1\n2 2 2\n", "4 4 1\n1 1 1\n",
                     "3 3 1\n0 0 1\n"):
            with self.subTest(body=body), self.assertRaises(ValueError):
                list(locality.entries(io.StringIO(head+body), 3, 5)[3])


if __name__ == "__main__":
    unittest.main()
