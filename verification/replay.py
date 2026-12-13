"""Recompute each assigned order and compare all fields with boxes.log."""
import argparse, concurrent.futures, pathlib, subprocess
parser=argparse.ArgumentParser()
parser.add_argument('-j',type=int,default=1)
parser.add_argument('--exe',default='./boxes')
parser.add_argument('--output',default='rerun')
parser.add_argument('--resume',action='store_true')
parser.add_argument('--orders',nargs='*',type=int)
args=parser.parse_args()
out=pathlib.Path(args.output)
out.mkdir(exist_ok=True)
def test(row):
    v=row.split()
    if v[1]=='direct':
        key=v[0]
        par=['1','1','2','2','1','53',key]
    else:
        key=v[6]
        par=v[:7]
    dest=out/f'{key}.log'
    if args.resume and dest.exists() and dest.read_text().strip()==row:
        return
    z=subprocess.run([args.exe,*par],stdout=subprocess.PIPE,text=True)
    if z.returncode!=0 or z.stdout.strip()!=row:
        raise ValueError((key,row,z.returncode,z.stdout))
    dest.write_text(z.stdout)
def order(row):
    v=row.split()
    return int(v[0] if v[1]=='direct' else v[6])
rows=pathlib.Path('boxes.log').read_text().strip().splitlines()
if args.orders: rows=[s for s in rows if order(s) in args.orders]
with concurrent.futures.ThreadPoolExecutor(max_workers=args.j) as ex:
    pending=[ex.submit(test,row) for row in sorted(rows,key=order,reverse=True)]
    for f in concurrent.futures.as_completed(pending):f.result()
print(f'All {len(rows)} assigned orders matched boxes.log.')
