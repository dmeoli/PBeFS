#!/usr/bin/env python3
# gf2 queue of the single build: runs the jobs (name|timeout|vmem-kB|args)
# of jobs.txt, or of the file $JOBS, through run1.sh from $ROOT/src, within
# 8 jobs and 16 GB of ulimit -v at any moment; a job that dies of memory is
# retried with twice the limit, up to 15.5 GB.
import subprocess, time, os
R=os.environ['ROOT']; RUNS=R+'/runs/gf2'; HERE=os.path.dirname(os.path.abspath(__file__))
SIM=R+'/build-gf2/gf2sim'; CAP=16000000; MAXJ=8; TOP=15500000
jobs=[l.rstrip('\n').split('|') for l in open(os.environ.get('JOBS',HERE+'/jobs.txt')) if l.strip()]
q=[(n,t,int(v),a) for n,t,v,a in jobs]
for d in ('sim15','out','out2'): os.makedirs(f'{RUNS}/{d}',exist_ok=True)
run=[]; log=open(R+'/build-gf2/sched.log','a')
def say(s): log.write(time.strftime('%FT%TZ ',time.gmtime())+s+'\n'); log.flush()
done=set(l.split(',')[0] for l in open(RUNS+'/runs.log')) if os.path.exists(RUNS+'/runs.log') else set()
q=[j for j in q if j[0] not in done]
# jobs left running by a previous scheduler: skipped, counted at 8 GB each
# until their line appears in runs.log
ext=[x for x in os.environ.get('RUNNING','').split(',') if x]
q=[j for j in q if j[0] not in ext]
def extused():
    if not ext: return 0, 0
    d=set(l.split(',')[0] for l in open(RUNS+'/runs.log'))
    return 8000000*sum(1 for x in ext if x not in d), sum(1 for x in ext if x not in d)
while q or run or extused()[1]:
    for p,j in list(run):
        rc=p.poll()
        if rc is None: continue
        run.remove((p,j)); n,t,v,a=j
        err=open(f'{RUNS}/{n}.err',errors='ignore').read()
        mem=('bad_alloc' in err or 'std::length_error' in err or 'Cannot allocate' in err)
        say(f'end {n} rc={rc} vm={v} mem={mem}')
        if rc!=0 and mem and v<TOP:
            q.insert(0,(n,t,min(2*v,TOP),a)); say(f'retry {n} vm={min(2*v,TOP)}')
    eu,en=extused(); used=sum(j[2] for _,j in run)+eu
    i=0
    while i<len(q) and len(run)+en<MAXJ:
        n,t,v,a=q[i]
        if used+v<=CAP:
            cmd=[HERE+'/../run1.sh','gf2',n,t,str(v),'/usr/bin/time','-f','maxrss_kB %M',SIM]+a.split()
            p=subprocess.Popen(cmd,cwd=R+'/src',stdin=subprocess.DEVNULL)
            run.append((p,q.pop(i))); used+=v; say(f'start {n} vm={v}')
        else: i+=1
    time.sleep(20)
say('ALL-DONE')
