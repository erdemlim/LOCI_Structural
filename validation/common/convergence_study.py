"""Outer-iteration study (Anderson depth, Poisson ratio, inner tolerance) -> 5_convergence/"""
import os,re,subprocess
V=os.path.realpath(os.path.join(os.path.dirname(__file__),'..')); O=V+'/5_convergence'; os.makedirs(O+'/runs',exist_ok=True)
SW=[]
for m in(0,2,5,10,20): SW.append((f'cant_L1_m{m}','2_cantilever','L1',dict(sldAndersonDepth=m)))
for m in(0,2,5,10,20): SW.append((f'ring_L2_m{m}','4_lame_ring','L2',dict(sldAndersonDepth=m,sldURelax=1.0 if m else 0.9)))  # m=0 stalls at 1.0
for nu in(0.0,.3,.4,.45,.49,.499):
    SW.append((f'cant_L2_nu{nu}','2_cantilever','L2',dict(sldNu=nu,sldURelax=.99)))
for t in('1e-1','1e-2','1e-4','1e-8'): SW.append((f'cant_L2_tol{t}','2_cantilever','L2',dict(tol=t)))
J=[]
for tag,c,l,o in SW:
    d=f'{O}/runs/{tag}'; subprocess.run(['rm','-rf',d]); os.makedirs(d); v=[f for f in os.listdir(f'{V}/{c}') if f.endswith('.vars')][0]; t=open(f'{V}/{c}/{v}').read()
    for k,x in o.items():
        if k=='tol': t=t.replace('ksp_rtol=1e-2',f'ksp_rtol={x}')
        else: t,n=re.subn(rf'(?m)^({k}:\s*)[\d.]+',rf'\g<1>{x}',t); assert n==1
    t=t.replace('stop_iter: 5000','stop_iter: 20000').replace('plot_freq:   100000','plot_freq:   1000000')
    open(f'{d}/{v}','w').write(t); os.symlink(f'../../../{c}/meshes/{l}.vog',f'{d}/{v[:-5]}.vog')
    J.append((tag,d,subprocess.Popen(f's=$(date +%s%N); timeout 420 ../../../../solid {v[:-5]} > log 2>&1; echo $? $(( ($(date +%s%N)-s)/1000000 )) > status',shell=True,cwd=d,env=dict(os.environ,OMP_NUM_THREADS='1'))))
for tag,d,p in J:
    p.wait(); L=re.findall(r'(?m)^\d+\t.*',open(d+'/log').read()); print(tag,len(L),L[-1] if L else '',open(d+'/status').read().strip(),flush=True)
