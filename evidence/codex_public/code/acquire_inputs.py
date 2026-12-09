"""Fetch checksum-pinned public mission files. The full set needs ~8 GB with FITS copies."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import urllib.request


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def fetch(record, raw, unpacked):
    p=raw/record['file']
    if not p.exists():
        tmp=p.with_name(p.name+'.partial')
        with urllib.request.urlopen(record['url'],timeout=60) as response,tmp.open('wb') as f:
            shutil.copyfileobj(response,f,2**20)
        if sha(tmp)!=record['sha256']:
            raise ValueError(f"Hash changed in archive for {p.name}")
        tmp.replace(p)
    if sha(p)!=record['sha256']:
        raise ValueError(f"Existing file has unexpected checksum: {p}")
    if p.name.endswith('.evt.gz') or ('EVLI' in p.name and p.name.endswith('.FTZ')):
        out=unpacked/(p.name.rsplit('.',1)[0]+'.fits')
        tmp=out.with_suffix('.partial')
        with gzip.open(p,'rb') as f,tmp.open('wb') as g:
            shutil.copyfileobj(f,g,2**20)
        tmp.replace(out)
    return p.name


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('manifest',type=Path)
    ap.add_argument('working_directory',type=Path)
    ap.add_argument('--workers',type=int,default=4)
    a=ap.parse_args()
    raw=a.working_directory/'raw'
    unpacked=a.working_directory/'unpacked'
    raw.mkdir(parents=True,exist_ok=True)
    unpacked.mkdir(parents=True,exist_ok=True)
    records=json.loads(a.manifest.read_text())
    assert all({'file','url','sha256'} <= set(r) for r in records)
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers) as pool:
        for p in pool.map(lambda r:fetch(r,raw,unpacked),records):
            print(p,flush=True)


if __name__=='__main__':
    main()
