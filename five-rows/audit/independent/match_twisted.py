"""Check equality of both enumerations of the seven-label multisets.
Run with Python 3.10 or later and assertions enabled. No files are written.
"""
from hashlib import sha256
from pathlib import Path
from runpy import run_path


def swap_tips(mask):
    return (mask & ~3) | ((mask & 1) << 1) | ((mask & 2) >> 1)


def compare():
    if not __debug__:
        raise SystemExit("Run without -O to keep all assertions active")
    here = Path(__file__).resolve().parent
    first = run_path(str(here.parents[1] / "proofs/geom/advance2/twisted.py"))
    second = run_path(str(here.parent / "adversarial/twist_check.py"))
    canonical = set()
    total_spheres = nodes = leaves = 0
    for _, sphere, colors in first["spheres"]():
        entries, n, k = first["enumerate_balls"](sphere, colors)
        canonical.update(entries)
        total_spheres += 1
        nodes += n
        leaves += k
    assert (total_spheres, nodes, leaves) == (135, 23531, 1084)
    assert len(canonical) == 291
    reflected = {
        tuple(sorted(swap_tips(x) for x in row)) for row in canonical
    }
    assert len(canonical & reflected) == 24
    both = canonical | reflected
    # Preserve repeated terms within every multiset. The second search
    # uses sorted tuples of labels, with no quotient by the tip exchange.
    rows = second["audit"](float("inf"))
    raw = {
        tuple(sorted(sum(1 << x for x in subset) for subset in row))
        for row in rows
    }
    assert len(raw) == len(rows) == 558
    print("joint-only", len(both - raw), "separate-only", len(raw - both))
    assert both == raw
    opposite = {
        tuple(sorted(first["exchange"](x, False) for x in row))
        for row in both
    }
    assert not both & opposite
    serialized = "".join(
        ",".join(map(str, row)) + "\n" for row in sorted(both)
    ).encode("ascii")
    print("multiset SHA-256", sha256(serialized).hexdigest())
    print("OK identical sets of 558 multisets and no common multiset after swapping pairs")
    return both


if __name__ == "__main__":
    compare()

