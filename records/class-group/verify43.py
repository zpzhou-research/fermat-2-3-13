import subprocess,os
from concurrent.futures import ThreadPoolExecutor
def actual(name, index=0):
  p=subprocess.run(['gp','-fq','-s','400M',name],text=True,capture_output=True,env=dict(os.environ,F13_CERT_LABEL=str(index)))
  if p.returncode or p.stderr.strip():
    raise RuntimeError((index,p.stderr,p.stdout))
  val=p.stdout.strip()
  if index:
    assert val == str(index)+' '+('[]' if index!=2 else '[2]')+' quotient certificate=1', val
  else:
    assert len(val.splitlines())==4, val
  print(val, flush=True)
with ThreadPoolExecutor(5) as t:
  jobs=[t.submit(actual,'fields.gp')]+[t.submit(actual,'certify7.gp',i) for i in range(1,5)]
  for j in jobs: j.result()
