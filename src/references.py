"""Recover and check the public coordinate snapshot without redistributing it."""
from argparse import ArgumentParser
from fractions import Fraction
import csv
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from check import inspect, enclosure, decimal

# SHA-256 after removing leading/trailing whitespace per row and writing one LF.
FILES={
 (6,46):'6f7e63ba10a592bc6d3a9de5a9223f155ba01e4899947eda233e97b360dc2c9a',
 (7,78):'afc9b413165b63d25b88758bd95e210c43ca4c353ecb10f54c458707cab0e6e2',
 (7,79):'9b63be48b500aca1864ec64e529f186fdd8a8a97fb962b230d67dc1ca45ab2b2',
 (7,80):'a0850f95deb3dfeec273487f7a16ccd4261bb8170d3f3713deb1cef2dcf77460',
 (7,81):'d5b631bb8d45639044127c386adbbde64dd490038e3294f8b73d3eeec8731cc8',
 (8,144):'341ce04e90fab8807f2bb8ff318e8857db12483a099df83e20c945d73e7161f6',
 (8,146):'24baf502b339cf5d218789242d4e97c46137bbad72c6493320968337fbd9684e',
 (16,1024):'28acddd23fc49aa0399b79bedddb9391a20f8715024080865415baeb470b1571',
}


def normalize(data):
    return b''.join(row.strip()+b'\n' for row in data.splitlines() if row.strip())


LATER = '10aa230cc564b09f98ca1b0e5ec68955c843d8b031f2b98dc51ea7c511263862'
THIRD = '2ba7e13badfe2e5a6de6c6805b988ae6f976e7099a38d2eed3d0a1dc4fc25a4d'
WITNESSES = {
    'live-7-80': (80,FILES[7,80],(58,59),'0.4526511531013477359859'),
    'late-7-80': (80,LATER,(35,67),'0.4526313466696964108069'),
    'dec12-7-80': (80,THIRD,(47,53),'0.4525888754528782964870'),
    'live-7-81': (81,FILES[7,81],(1,77),'0.4529374953062866657356')}
CANDIDATES = {80:'orbit7-80',81:'cells7-81'}


def scalar_checks():
    """Check the reported lower witnesses. Only a full audit ties them to a download."""
    with (ROOT/'results/reference-pairs.csv').open(encoding='ascii') as f:
        rows=list(csv.DictReader(f))
    if [r['input'] for r in rows]!=list(WITNESSES):
        raise ValueError('witness inventory')
    found={}
    for r in rows:
        name=r['input']
        n,sha,pair,lower=WITNESSES[name]
        a,b,dot,scale=[int(r[k]) for k in ('norm_i_squared','norm_j_squared','dot','scale')]
        if (dot<=0 or scale<=0 or r['sha256']!=sha or (int(r['i']),int(r['j']))!=pair or
                max(abs(a-scale**2),abs(b-scale**2))*10**14>scale**2):
            raise ValueError('reference scalar data')
        key=Fraction(dot*dot,a*b)
        core=inspect(ROOT/'data'/(CANDIDATES[n]+'.csv'),7,n,Fraction(1,10**28))[0]
        if not (decimal(enclosure(key)[0])==lower and core<key):
            raise ValueError('comparison')
        found[name]=key
    print('All four reported reference-pair lower bounds exceed the submitted maxima.')
    return found


def match_witness(name,raw):
    with (ROOT/'results/reference-pairs.csv').open(encoding='ascii') as f:
        row=next(r for r in csv.DictReader(f) if r['input']==name)
    # Each witness has a scale common to its two rows, not necessarily to the file.
    scale=int(row['scale'])
    lines=raw.decode('ascii').splitlines()
    u,v=([Fraction(t)*scale for t in lines[int(row[k])-1].split(',')] for k in ('i','j'))
    if not all(t.denominator==1 for t in u+v):
        raise ValueError('witness scale')
    for a,b,field in ((u,u,'norm_i_squared'),(v,v,'norm_j_squared'),(u,v,'dot')):
        if sum(x*y for x,y in zip(a,b))!=int(row[field]):
            raise ValueError('witness mismatch in '+field)


def table_copy(n,raw):
    """Identify a binary64 rendering of this release, in the published order."""
    def rows(data):
        return [tuple(map(float,line.split(b','))) for line in data.splitlines()]
    original=ROOT/'data'/(CANDIDATES[n]+'.csv')
    try:
        return rows(raw)==rows(original.read_bytes())
    except ValueError:
        return False


def local_files(folder,d,n):
    f=folder/f'live-{d}-{n}.csv'
    if d==7 and n in CANDIDATES:
        copies=[f]
        if n==80:
            copies.extend((folder/'late-7-80.csv',folder/'dec12-7-80.csv'))
        copies.append(folder/f'table-7-{n}.csv')
        paths=[path for path in copies if path.is_file()]
        if paths:
            return paths
    return [f]


def verify(folder,fetch=False,only80=False):
    keys=scalar_checks()
    verified={}
    for (d,n),sha in FILES.items():
        if only80 and (d,n)!=(7,80):
            continue
        url=f'https://spherical-codes.org/data/{d}/{n}'
        names={sha:f'live-{d}-{n}'}
        if (d,n)==(7,80):
            names[LATER]='late-7-80'
            names[THIRD]='dec12-7-80'
        def identify(raw):
            name=names.get(sha256(raw).hexdigest())
            if not name and d==7 and n in CANDIDATES and table_copy(n,raw):
                return f'table-7-{n}'
            return name

        if fetch:
            with urlopen(url,timeout=90) as stream:
                raw=normalize(stream.read(2000000))
            name=identify(raw)
            if not name:
                raise SystemExit(f'{url} changed or unavailable. No new file accepted.')
            folder.mkdir(exist_ok=True,parents=True)
            f=folder/(name+'.csv')
            if not f.exists():
                f.write_bytes(raw)
            elif normalize(f.read_bytes())!=raw:
                raise SystemExit(f'will not overwrite a different file at {f}')
        for f in local_files(folder,d,n):
            raw=normalize(f.read_bytes())
            digest=sha256(raw).hexdigest()
            name=identify(raw)
            if not name:
                raise SystemExit(f'{f} is not one of the pinned downloads for {url}')
            exact={(7,78):'base7',(16,1024):'core16'}.get((d,n))
            key,hits,pair=inspect(f,d,n,None if exact else Fraction(1,10**14))
            if exact:
                generated=ROOT/'data'/(exact+'.csv')
                if sorted(raw.splitlines())!=sorted(generated.read_bytes().splitlines()) or key!=Fraction(9,49):
                    raise ArithmeticError('formula and public file differ')
            print(name,*(decimal(q) for q in enclosure(key)),hits,pair,flush=True)
            if name==f'table-7-{n}':
                # The table rounds the coordinates. Check the resulting rational
                # rows separately and never count them as a competing input.
                upper={80:452543809122,81:452920537141}[n]
                if not key<Fraction(upper,10**12)**2:
                    raise ArithmeticError('table rendering exceeds stated bound')
                print('binary64 match to release',digest,flush=True)
            if name in keys:
                match_witness(name,raw)
                if key!=keys[name] or pair!=WITNESSES[name][2]:
                    raise ArithmeticError('download and stored witness differ')
                print('strict improvement confirmed against',digest,flush=True)
            verified[name]=f
    count=sum(k in verified for k,(n,*_) in WITNESSES.items() if n==80)
    print(f'Audited {count}/3 pinned 80-point downloads in full.')
    return verified


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--dir',type=Path,default=ROOT/'work/private')
    p.add_argument('--fetch',action='store_true')
    p.add_argument('--only80',action='store_true')
    args=p.parse_args()
    verify(args.dir,args.fetch,args.only80)
