"""Replay the three constructions and the bounded-family certificates."""
import argparse
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--catalog', type=Path, help='OBK 144_4.txt')
    parser.add_argument('--reference', type=Path, help='MIT recordpackings.toml')
    args = parser.parse_args()
    base = Path(__file__).resolve().parent
    for script in ('slabs11', 'locked11', 'compact13', 'compact14',
                   'gram_check', 'glides', 'masks', 'triangles'):
        cmd = [sys.executable, '-B', str(base/(script+'.py'))]
        if script == 'compact14' and args.catalog:
            cmd.extend(['--catalog', str(args.catalog.resolve())])
        subprocess.run(cmd, check=True)
    if args.reference:
        from gram_check import run, check
        import tomllib
        text = args.reference.read_text()
        # Read just the three entries. Unrelated dimensions can have
        # algebraic data and use different normalizations.
        for key, low, high in [('11.2', 20, 558), ('13.1', 874, 1130),
                               ('14.2', 1358, 1620)]:
            data = text.split('[dimension_'+key+']')[1].split('[dimension_')[0]
            record = tomllib.loads('[data]'+data)['data']
            result = run(record, 4)
            check((min(result), max(result)) == (low, high))
            print(f"PASS MIT reference {key}. Contact range {low}--{high}.",
                  flush=True)
    print("All requested checks passed.")


if __name__ == '__main__':
    main()
