#!/usr/bin/env python3
"""Create the two upload archives and compile the paper from the source archive."""
import argparse
import gzip
from hashlib import sha256
from io import BytesIO
import os
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile
import zipfile
import zlib

from exact80 import check as verify_table

ROOT = Path(__file__).resolve().parent
DEST = ROOT/'submission'
ARCHIVE = DEST/'arxiv-source.tar.gz'
TABLE = DEST/'table-upload.zip'
PDF = ROOT/'output/pdf/paper.pdf'
DIGESTS = DEST/'SHA256SUMS'
EPOCH = 1797076800

# Keep this explicit. Do not traverse work directories or user-provided downloads.
TEX = 'main parity orthants rounding erasures ten face16 displacement curve blocks numerical witness scores rigidity transition cells fivecaps repairs threepoint anglebounds retained'
PROGRAMS = ('algebraic archive_runs benchmark block_group blockers blocks build cells81 completion81 controls cube curve degrees erasures explore face16 fan find_bound '
            'followup frames global_bound gridcheck holes hyperplanes incidence layers materialize near_example orbit orthants '
            'polar polar_trials polish prefix printed references repair retained rigidity robust score symmetric symmetry81 ten threepoint thresholds transition trials tuned')
DATA = ('cube7-18 cube7-68 stars7-36 stars7-61 zero7-72 '
        'cells7-78 cells7-81 cells7-82 cells7-83 face7-49 face7-77 face7-safe49 face7-78 near7-62 '
        'belt2 belt3 belt2-repaired belt3-repaired blocked7-76 repair7-77 repair7-78 '
        'axes16 base6 base7 base8 candidate7-80 core16 cycle6 cycle7 cycle8 fixed7 '
        'insert7-80 layer-search7-80 layers80 layers81 orbit7-68 orbit7-78 orbit7-80 '
        'orbit7-81 released7-80 roots8 split6 split7 split8 triples16')
FANS = 'cells dec12-7-80 late-7-80 candidate7-80 live-7-79 live-7-80 orbit7-80 transition'
RESULTS = ('trials supplementary history 7-80-public 7-80-sobol 7-80-split 8-146-sobol '
           'reference-pairs followup followup-trace tuned tuned-trace '
           'polish/layers polish/public polish/polar polish/endpoint')
ENTRIES = {
    80: ('data/orbit7-80.csv',4525438091213157486003,(17,57)),
    81: ('data/cells7-81.csv',4529205371400785762120,(25,43)),
}


def raw(rel):
    p = ROOT/rel
    if p.is_symlink() or not p.is_file() or p.resolve()!=p:
        raise ValueError(f'not a regular release file: {rel}')
    return p.read_bytes()


def payload():
    contents = {n+'.tex':raw(f'paper/{n}.tex') for n in TEX.split()}
    contents['anc/README.txt'] = raw('submission/ancillary.txt')
    fixed = ['check.py','edits.py','quadratic.py','exact80.py','verify.py',
             'data/upper7-85.txt','results/upper-support85.txt','data/weights7.txt','src/boxes.cpp',
             'data/upper7-80.txt','results/upper-support80.txt',
             'data/upper7-81.txt','results/upper-support81.txt',
             'data/upper7.txt','results/upper-support.txt','tests/test_bound.py',
             'tests/test_checks.py','tests/test_cube.py','tests/test_face16.py','tests/test_retained.py','data/parameters.txt','data/parameters81.txt']
    fixed.extend(f'results/tuned/{d}-{i}.csv' for d in (7,8) for i in range(8))
    fixed.extend(f'results/followup/{a}-{i}.csv' for a in ('layers','polar') for i in range(8))
    fixed.extend(('results/followup/refresh-2.csv','results/followup/third-2.csv'))
    for group, prefix, suffix in ((PROGRAMS,'src/','.py'),(DATA,'data/','.csv'),
                                   (RESULTS,'results/','.csv')):
        fixed.extend(prefix+n+suffix for n in group.split())
    for arm, d, seeds in (('layers',7,range(8)),('public',7,[1]),
                          ('sobol',7,range(7)),('split',7,range(1,8)),
                          ('sobol',8,(0,1,3,4,5,6,7)),('split',8,[0])):
        fixed.extend(f'results/points/{d}-{arm}-{i}.csv' for i in seeds)
    for file in fixed:
        contents['anc/'+file] = raw(file)
    for n in FANS.split():
        name = f'data/fans/{n}'
        contents[f'anc/{name}.txt'] = gzip.decompress(raw(name+'.gz'))
    for name,data in contents.items():
        if b'\x00' in data or b'/Users/' in data or not data:
            raise ValueError(name)
        data.decode('utf-8')
    return dict(sorted(contents.items()))


def source(files):
    block = BytesIO()
    with tarfile.open(fileobj=block,mode='w',format=tarfile.USTAR_FORMAT) as tar:
        for name, data in files.items():
            entry = tarfile.TarInfo(name)
            entry.size, entry.mtime, entry.mode = len(data), EPOCH, 0o644
            tar.addfile(entry,BytesIO(data))
    out = BytesIO()
    with gzip.GzipFile(filename='',fileobj=out,mode='wb',mtime=0,compresslevel=9) as stream:
        stream.write(block.getvalue())
    return out.getvalue()


def coordinates():
    out = BytesIO()
    with zipfile.ZipFile(out,'w') as z:
        for size,(source_name,_,_) in ENTRIES.items():
            rows=raw(source_name)
            lines=rows.decode('ascii').splitlines()
            if len(lines)!=size or any(len(line.split(','))!=7 or
                    not all(re.fullmatch(r'-?\d\.\d{32}',v) for v in line.split(','))
                    for line in lines):
                raise ValueError('table input')
            info=zipfile.ZipInfo(f'7-{size}.txt',(2026,12,12,12,0,0))
            info.external_attr=0o100644 << 16
            info.create_system=3
            z.writestr(info,rows,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    return out.getvalue()


def unpack(files, directory):
    # Iterating tar members can stop before the gzip trailer is read.
    # The release format is one gzip member containing one complete tar.
    member = zlib.decompressobj(16 + zlib.MAX_WBITS)
    try:
        content = member.decompress(ARCHIVE.read_bytes())
    except zlib.error as e:
        raise ValueError('invalid gzip stream') from e
    if not member.eof or member.unused_data:
        raise ValueError('incomplete or extended gzip stream')
    with tarfile.open(fileobj=BytesIO(content),mode='r:') as tar:
        if tar.getnames()!=list(files):
            raise ValueError('source inventory')
        for entry in tar.getmembers():
            if not entry.isfile() or tar.extractfile(entry).read()!=files[entry.name]:
                raise ValueError(entry.name)
        trailer = content[tar.offset:]
        if len(content) % tarfile.BLOCKSIZE or len(trailer) < 2*tarfile.BLOCKSIZE or any(trailer):
            raise ValueError('incomplete or extended tar stream')
        for entry in tar.getmembers():
            path = directory/entry.name
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(tar.extractfile(entry).read())
    with zipfile.ZipFile(TABLE) as z:
        if z.namelist()!=[f'7-{n}.txt' for n in ENTRIES]:
            raise ValueError('table archive inventory')
        for size,(source_name,lower,pair) in ENTRIES.items():
            filename=f'7-{size}.txt'
            data=z.read(filename)
            if data!=files['anc/'+source_name]:
                raise ValueError('coordinate mismatch')
            path=directory/filename
            path.write_bytes(data)
            if verify_table(path,size)!=(lower,lower+1,pair):
                raise ValueError('uploaded score')


def compile_paper(directory):
    env = dict(os.environ, SOURCE_DATE_EPOCH=str(EPOCH), FORCE_SOURCE_DATE='1', TZ='UTC')
    for i in range(3):
        with (directory/f'pass-{i}.txt').open('wb') as out:
            subprocess.run(['pdflatex','-no-shell-escape','-file-line-error',
                            '-halt-on-error','-interaction=nonstopmode','main.tex'],
                           cwd=directory,env=env,stdout=out,stderr=subprocess.STDOUT,check=True)
    log = (directory/'main.log').read_text(errors='replace')
    issues = [s for s in log.splitlines() if re.search(
        r'Warning|Overfull|undefined|Missing character|Rerun to get',s)]
    if issues:
        raise ValueError(issues)
    print(next(s for s in log.splitlines() if 'Output written on' in s))
    data = (directory/'main.pdf').read_bytes()
    if not data.startswith(b'%PDF') or b'/Users/' in data:
        raise ValueError('bad PDF')
    return data


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true',help='audit release without modifying it')
    parser.add_argument('--rebuild',action='store_true',help='also compare compiled PDF in check mode')
    args=parser.parse_args()
    work=ROOT/'work'
    work.mkdir(exist_ok=True)
    directory=Path(tempfile.mkdtemp(prefix='source-',dir=work))
    print('Extraction directory',directory.relative_to(ROOT),flush=True)
    files=payload()
    if not args.check:
        ARCHIVE.write_bytes(source(files))
        TABLE.write_bytes(coordinates())
    unpack(files,directory)
    print(len(files),'source files verified',flush=True)
    if not args.check or args.rebuild:
        data=compile_paper(directory)
        if args.check:
            if data!=PDF.read_bytes():
                raise ValueError('rebuilt PDF differs, compare TeX environments')
        else:
            PDF.parent.mkdir(parents=True,exist_ok=True)
            PDF.write_bytes(data)
    targets=[PDF,ARCHIVE,TABLE,DEST/'reference.txt']+[ROOT/v[0] for v in ENTRIES.values()]
    manifest=''.join(sha256(f.read_bytes()).hexdigest()+'  '+str(f.relative_to(ROOT))+'\n'
                     for f in targets)
    if not args.check:
        DIGESTS.write_text(manifest,encoding='ascii')
    if manifest!=DIGESTS.read_text(encoding='ascii'):
        raise ValueError('release digest mismatch')
    print(manifest,end='')


if __name__=='__main__':
    main()
