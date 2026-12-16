"""Run offline, or use --refresh to query JPL Horizons for asteroid 276958."""
import csv
import sys
from pathlib import Path
from datetime import datetime
from math import radians, degrees, atan2, hypot, cos, sin
from urllib.parse import urlencode
from urllib.request import urlopen

def angle(a,b,c,d):
    a,b,c,d = map(radians,map(float,(a,b,c,d)))
    x = cos(d)*sin(c-a)
    y = cos(b)*sin(d)-sin(b)*cos(d)*cos(c-a)
    z = sin(b)*sin(d)+cos(b)*cos(d)*cos(c-a)
    return degrees(atan2(hypot(x,y),z))*3600

with Path(__file__).with_name('positions.csv').open() as f:
    rows = list(csv.DictReader(f,skipinitialspace=True))
assert len(rows)==len(set(r['utc'] for r in rows))==22
if '--refresh' in sys.argv:
    for site in ('T14','W84','X05'):
        group = [r for r in rows if r['site']==site]
        times = ','.join("'"+r['utc'].replace('T',' ')+"'" for r in group)
        params = dict(format='text',COMMAND="'276958;'",CENTER="'"+site+"@399'",
                      QUANTITIES="'1'",ANG_FORMAT='DEG',EXTRA_PREC='YES',
                      TLIST=times,CSV_FORMAT='YES')
        with urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urlencode(params),timeout=60) as f:
            s = f.read().decode()
        assert '276958 (2004 TY328)' in s
        data = s.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
        assert len(data)==len(group)
        for r,line in zip(group,data):
            fields=line.strip().split(',')
            assert datetime.strptime(fields[0],'%Y-%b-%d %H:%M:%S.%f')==datetime.fromisoformat(r['utc'])
            r['ty_ra'],r['ty_dec']=fields[3:5]

values=[]
for r in rows:
    sep=angle(r['ht_ra'],r['ht_dec'],r['ty_ra'],r['ty_dec'])
    values.append(sep)
    print(r['utc'],r['site'],f'{sep:.3f}', 'inside' if sep<1440 else '')
print('Minimum sampled separation (arcsec)',round(min(values),3))
print('Inside 0.4 degrees',sum(v<1440 for v in values))
