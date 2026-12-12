"""Recover and check the public coordinate snapshot without redistributing it."""
from argparse import ArgumentParser
from fractions import Fraction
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


def verify(folder,fetch=False,only80=False):
    for (d,n),sha in FILES.items():
        if only80 and (d,n)!=(7,80):
            continue
        f=folder/f'live-{d}-{n}.csv'
        url=f'https://spherical-codes.org/data/{d}/{n}'
        if fetch:
            with urlopen(url, timeout=90) as stream:
                raw=normalize(stream.read(2000000))
        else:
            raw=normalize(f.read_bytes())
        if sha256(raw).hexdigest()!=sha:
            raise SystemExit(f'{url} changed or unavailable. Keep the pinned version separate.')
        if fetch:
            folder.mkdir(exist_ok=True,parents=True)
            if not f.exists():
                f.write_bytes(raw)
            elif normalize(f.read_bytes())!=raw:
                raise SystemExit(f'will not overwrite a different file at {f}')
        exact={(7,78):'base7',(16,1024):'core16'}.get((d,n))
        key,hits,pair=inspect(f,d,n,None if exact else Fraction(1,10**14))
        if exact:
            generated=ROOT/'data'/(exact+'.csv')
            if sorted(raw.splitlines())!=sorted(generated.read_bytes().splitlines()) or key!=Fraction(9,49):
                raise ArithmeticError('formula and public file differ')
        print(d,n,*(decimal(q) for q in enclosure(key)),hits,pair,flush=True)
        if (d,n)==(7,80):
            candidate=inspect(ROOT/'data/orbit7-80.csv',7,80,Fraction(1,10**14))[0]
            if not candidate<key:
                raise ArithmeticError('no strict improvement')
            print('strict improvement confirmed against',sha,flush=True)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--dir',type=Path,default=ROOT/'work/private')
    p.add_argument('--fetch',action='store_true')
    p.add_argument('--only80',action='store_true')
    args=p.parse_args()
    verify(args.dir,args.fetch,args.only80)
