"""Run A. Kovaľ's unmodified verify_srg.py on graph6 files (set KOVAL_VERIFY_SRG to its path).
Usage: python koval_check.py file1.g6 file2.g6 ...   (prints one JSON line per graph)"""
from concurrent.futures import ProcessPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import json, os, sys
SOURCE = Path(os.environ.get('KOVAL_VERIFY_SRG', Path(__file__).resolve().parents[3]/'koval/new_srgs_twoorbit_data/verify_srg.py'))
spec = spec_from_file_location('koval_verify', SOURCE); verifier = module_from_spec(spec); spec.loader.exec_module(verifier)
def one(f):
    n, adj = verifier.decode(Path(f).read_text())
    return dict(file=Path(f).name, report=verifier.check(n, adj))
if __name__ == '__main__':
    with ProcessPoolExecutor(max_workers=int(os.environ.get('WORKERS', '6'))) as pool:
        for r in pool.map(one, sys.argv[1:]): print(json.dumps(r), flush=True)
