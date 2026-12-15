"""Bundle the raw grid outputs separately. Supply the raw directory as argument."""
from pathlib import Path
from zipfile import ZipFile,ZipInfo,ZIP_STORED
import json,hashlib,os,sys,gzip
root=Path(__file__).resolve().parents[1]
folder=Path(sys.argv[1])
record=(root/'experiment/referee/reports/run.json').read_bytes()
assert (folder/'log.json').read_bytes()==record
target=root/'stress-data.zip'
tmp=target.with_suffix('.zip.tmp')
with ZipFile(tmp,'w',compression=ZIP_STORED) as out:
    for name in ['log.json']+[r['file'] for r in json.loads(record)['runs']]:
        entry=ZipInfo('raw/'+name,(2026,12,15,0,0,0))
        entry.external_attr=0o100644<<16
        out.writestr(entry,(folder/name).read_bytes())
with ZipFile(tmp) as z:
    assert z.testzip() is None
    for r in json.loads(record)['runs']:
        assert hashlib.sha256(gzip.decompress(z.read('raw/'+r['file']))).hexdigest()==r['csv_sha256']
os.replace(tmp,target)
print('raw data supplement',target.stat().st_size,'bytes')
