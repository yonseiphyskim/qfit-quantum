"""Fetch and verify the exact upstream strainfilter revision used in our runs."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import urllib.request

MANIFEST = json.loads(Path(__file__).with_name('upstream.json').read_text())
ATTRIBUTION = ('This software uses the Torsion Library jointly developed by '
               'the University of Hamburg, Center for Bioinformatics, Hamburg, '
               'Germany and F. Hoffmann-La-Roche Ltd., Basel, Switzerland.')


def verify(directory):
    directory = Path(directory).resolve()
    for name, expected in MANIFEST['files'].items():
        if hashlib.sha256((directory/name).read_bytes()).hexdigest() != expected:
            raise ValueError(f'Upstream checksum mismatch: {name}')
    return directory


def install(directory):
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    for name, expected in MANIFEST['files'].items():
        path = directory/name
        if path.exists():
            if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError(f'Refusing to overwrite different upstream file: {name}')
            continue
        url = ('https://raw.githubusercontent.com/docking-org/ChemInfTools/'
               f"{MANIFEST['commit']}/{MANIFEST['path']}/{name}")
        with urllib.request.urlopen(url, timeout=60) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f'Download checksum mismatch: {name}')
        with path.open('xb') as handle:
            handle.write(data)
    return verify(directory)


def load_lookup(directory):
    directory = verify(directory)
    spec = importlib.util.spec_from_file_location('qfit_pinned_torsion_library', directory/'TL_Functions.py')
    module = importlib.util.module_from_spec(spec)
    # Upstream reads its XML relative to cwd at import time. Preserve its source.
    previous = Path.cwd()
    try:
        os.chdir(directory)
        spec.loader.exec_module(module)
    finally:
        os.chdir(previous)
    return module.TL_lookup


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', required=True)
    args = parser.parse_args()
    print(ATTRIBUTION)
    print(install(args.directory))
