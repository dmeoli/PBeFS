#!/usr/bin/env python3
"""cgsplit.py <incl.txt> <self.txt>: the Ir of the repair of an lpaworld run
(run_episodes - print_episode - DynamicGraph::perturb + start_thread, all
inclusive, the largest entry of each, i.e. the one of its own file) and the polls
(self of SPSCQueue::consume, ThreadPool::loop and its lambda,
WorkStealingDeque::steal, and _M_run of the threads of ThreadPool, into\nwhich -O3 inlines ThreadPool::loop, in any file)."""
import re, sys
def strip(fn):
    s=[];d=0
    for ch in fn:
        if ch in "<(": d+=1
        elif ch in ">)": d-=1
        elif d==0: s.append(ch)
    return "".join(s).strip()
def rows(p):
    for l in open(p):
        m=re.match(r"\s*([\d,]+) \([ \d.%]+\)\s+(.*)$",l)
        if not m: continue
        rest=m.group(2)
        if "PROGRAM TOTALS" in rest: yield "TOTAL","",int(m.group(1).replace(",","")); continue
        fil,fn=rest.split(":",1) if ":" in rest else ("",rest)
        fn=re.sub(r"\s*\[[^\]]*\]$","",fn)
        yield fil,fn,int(m.group(1).replace(",",""))
inc,sel=sys.argv[1:3]
S={"tot":0,"run":0,"print":0,"perturb":0,"thread":0}
for fil,fn,v in rows(inc):
    if fil=="TOTAL": S["tot"]=v; continue
    f=strip(fn)
    for k,c in (("run",f.endswith("run_episodes")),("print",f.endswith("print_episode")),("perturb",f.endswith("DynamicGraph::perturb")),("thread",fn=="start_thread" and "pthread_create.c" in fil)):
        if c: S[k]=max(S[k],v)
poll=0
for fil,fn,v in rows(sel):
    if fil=="TOTAL": continue
    f=strip(fn)
    if re.search(r"SPSCQueue::consume$|ThreadPool::loop$|ThreadPool::loop::\{lambda#1\}::operator const$|WorkStealingDeque::steal$",f) or (f.endswith("std::thread::_State_impl::_M_run") and "ThreadPool::ThreadPool" in fn): poll+=v
rep=S["run"]-S["print"]-S["perturb"]+S["thread"]
print(",".join(map(str,[S["tot"],S["run"],S["print"],S["perturb"],S["thread"],rep,poll])))
