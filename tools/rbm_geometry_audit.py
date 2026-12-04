#!/usr/bin/env python3
"""Check whether supplied CalculiX node sections cover the active equation map."""
import argparse
import csv
import json
import math
from pathlib import Path


def audit(dofs, meshes):
    coords = {}
    duplicates = 0
    for mesh in meshes:
        active = False
        for line in Path(mesh).read_text().splitlines():
            line = line.strip()
            if not line or line.startswith('**'):
                continue
            if line.startswith('*'):
                active = line.split(',')[0].strip().upper() == '*NODE'
                continue
            if active:
                p = [x.strip() for x in line.split(',')]
                if len(p) != 4:
                    raise ValueError('expected node,x,y,z')
                node, xyz = int(p[0]), tuple(map(float, p[1:]))
                if not all(map(math.isfinite, xyz)):
                    raise ValueError('nonfinite node coordinate')
                if node in coords:
                    duplicates += 1
                    if coords[node] != xyz:
                        raise ValueError('conflicting duplicate node ID')
                coords[node] = xyz
    eqs, nodes, covered = set(), set(), 0
    bodies = set()
    with open(dofs, newline='') as f:
        for row in csv.DictReader(f):
            eq, node, dof = int(row['eq']), int(row['node'].removeprefix('N')), int(row['dof'].removeprefix('D'))
            if eq < 0 or eq in eqs or not 1 <= dof <= 3:
                raise ValueError('invalid or duplicate active equation')
            eqs.add(eq)
            nodes.add(node)
            covered += node in coords
            bodies.add(row.get('body', '').strip())
    if not eqs or min(eqs) != 0 or max(eqs) != len(eqs) - 1:
        raise ValueError('noncontiguous active equations')
    report = dict(active_dofs=len(eqs), active_nodes=len(nodes), supplied_nodes=len(coords),
                  covered_nodes=len(nodes & coords.keys()), covered_dofs=covered,
                  coverage=covered / len(eqs), duplicate_geometry_ids=duplicates,
                  complete_coordinate_coverage=covered == len(eqs), body_labels_complete='' not in bodies)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dofs')
    p.add_argument('meshes', nargs='+')
    a = p.parse_args()
    report = audit(a.dofs, a.meshes)
    print(json.dumps(report, indent=2))
    # Full RBM construction additionally requires physical constraint/DOF mapping verification.
    raise SystemExit(0 if report['complete_coordinate_coverage'] else 2)
