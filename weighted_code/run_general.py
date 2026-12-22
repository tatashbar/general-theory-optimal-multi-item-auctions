"""Read a small rational instance from JSON and print an exact result as JSON."""
import argparse
from fractions import Fraction
from itertools import product
import json
from general_scores import Grid, histogram_masses, linear_masses
from general_lift import certificate, evaluate, linear_tv, realize


def run(cfg, detail=False):
    lo, hi = cfg['lo'], cfg['hi']
    n, m = len(lo), len(lo[0])
    b = cfg['b']
    J = cfg.get('J', b)
    if 'slopes' in cfg:
        slopes = cfg['slopes']
        if 'boxes' in cfg or len(slopes) != n or any(len(row) != m for row in slopes):
            raise ValueError("Supply exactly one slope matrix conformable to lo and hi.")
        raw = linear_masses(J, slopes)
        labels = tuple(product(range(J), repeat=m))
        boxes = {tuple(t for s in v for t in labels[s]): p for v, p in raw.items()}
        tv = linear_tv(slopes, J)
    else:
        boxes = dict(zip(product(range(J), repeat=n*m), cfg['boxes'], strict=True))
        tv = cfg['tv']
    masses = histogram_masses(b, n, m, J, boxes)
    G = Grid(lo, hi, b, masses, cfg['tau'], cfg.get('matching', False))
    if G.matching and any(min(row) < 0 for row in G.lo):
        raise ValueError("Use nonnegative values for the unit-demand example.")
    result = G.solve(cfg['delta'])
    out = {k: result[k] for k in ('rounds', 'D', 'g', 'eta', 'rev', 'value')}
    out['tv'] = tv
    out['bounds'] = certificate(result, J, cfg['L'], tv)
    if 'profile' in cfg:
        profile = cfg['profile']
        out['expected'] = evaluate(result, profile, cfg['L'])
        out['lottery'] = realize(profile, out['expected'], G.matching)
    if detail:
        out['grid'] = [dict(labels=v, mass=G.pi[v], values=[G.V[v, i] for i in range(n)],
                            **{k: [result[k][v, i] for i in range(n)]
                               for k in ('S', 'X', 'Y', 'U')}) for v in G.profiles]
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=argparse.FileType('r'))
    parser.add_argument('--detail', action='store_true')
    args = parser.parse_args()
    result = run(json.load(args.input, parse_float=Fraction), args.detail)
    print(json.dumps(result, indent=2, default=str))
