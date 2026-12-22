"""Validate a delivery directory without changing the files under review."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from omicsflow.package_contract import check_readmes


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('package', type=Path)
    args = parser.parse_args()
    result = check_readmes(args.package)
    print(json.dumps(result, ensure_ascii=False,indent=2))
    sys.exit(int(not result['passed']))
