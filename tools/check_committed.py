"""Compare a regenerated results file with the committed one, number by number.

`git status` is the right check on the machine the file was written on, and it is what the README
says to run. On another machine the last digits of a floating-point table can move without anything
being wrong: the same code, the same numpy, a different CPU, and a sum that is associated in another
order. This compares the two files instead of their bytes - the keys and the strings have to match
exactly, the numbers have to agree to a relative tolerance - and prints the largest difference it
found, so a real change in the physics cannot hide behind the tolerance.

    python tools/check_committed.py results/bench.json /tmp/regenerated.json --rtol 1e-9
"""
import argparse
import json
import sys


def compare(committed, regenerated, path, rtol, worst, problems):
    where = "/".join(path) or "root"
    if isinstance(committed, dict):
        if not isinstance(regenerated, dict):
            problems.append("%s: committed is an object, regenerated is %s" % (where, type(regenerated).__name__))
            return
        if set(committed) != set(regenerated):
            missing = sorted(set(committed) - set(regenerated))
            extra = sorted(set(regenerated) - set(committed))
            problems.append("%s: keys differ (missing %s, extra %s)" % (where, missing[:5], extra[:5]))
            return
        for key in committed:
            compare(committed[key], regenerated[key], path + [str(key)], rtol, worst, problems)
        return
    if isinstance(committed, list):
        if not isinstance(regenerated, list) or len(committed) != len(regenerated):
            problems.append("%s: list length or type differs" % where)
            return
        for i, (a, b) in enumerate(zip(committed, regenerated)):
            compare(a, b, path + [str(i)], rtol, worst, problems)
        return
    if isinstance(committed, bool) or isinstance(regenerated, bool) or \
            isinstance(committed, str) or isinstance(regenerated, str) or \
            committed is None or regenerated is None:
        if committed != regenerated:
            problems.append("%s: %r != %r" % (where, committed, regenerated))
        return
    if not isinstance(committed, (int, float)) or not isinstance(regenerated, (int, float)):
        problems.append("%s: not a number (%r, %r)" % (where, committed, regenerated))
        return
    if committed == regenerated:
        return
    scale = max(abs(committed), abs(regenerated))
    rel = abs(committed - regenerated) / scale if scale else abs(committed - regenerated)
    if rel > worst[0]:
        worst[0] = rel
        worst[1] = where
        worst[2] = (committed, regenerated)
    if rel > rtol:
        problems.append("%s: %.17g != %.17g (relative %.3e, tolerance %.1e)"
                        % (where, committed, regenerated, rel, rtol))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("committed")
    ap.add_argument("regenerated")
    ap.add_argument("--rtol", type=float, default=1e-9)
    args = ap.parse_args()
    with open(args.committed) as f:
        a = json.load(f)
    with open(args.regenerated) as f:
        b = json.load(f)
    worst = [0.0, "", None]
    problems = []
    compare(a, b, [], args.rtol, worst, problems)
    if worst[1]:
        print("largest relative difference: %.3e at %s (committed %.17g, regenerated %.17g)"
              % (worst[0], worst[1], worst[2][0], worst[2][1]))
    else:
        print("the regenerated file matches the committed one exactly")
    if problems:
        print("%d difference(s) outside the tolerance:" % len(problems))
        for line in problems[:20]:
            print("  " + line)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
