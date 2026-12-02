"""MotionGen PDF walking-leg screening. pip install pymupdf numpy scipy matplotlib"""
import argparse, re, csv
from pathlib import Path
import numpy as np
import pymupdf
from scipy.optimize import least_squares
import matplotlib.pyplot as plt

NUM=r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)'
def read_pdf(path):
    with pymupdf.open(path) as doc:
        text='\n'.join(p.get_text(sort=True) for p in doc)
    # PyMuPDF may put individual table cells on separate lines; whitespace is flexible.
    jsec=text.split('Joint Information:')[1].split('Link Information:')[0]
    lsec=text.split('Link Information:')[1].split('Actuator Information:')[0]
    asec=text.split('Actuator Information:')[1]
    joints={j:np.array([float(x),float(y)]) for j,x,y in re.findall(rf'\b(J\d+)\s+({NUM})\s+({NUM})',jsec)}
    edges=[(a,b,float(d)) for a,b,d,_ in re.findall(rf'(J\d+)\s*-\s*(J\d+)\s+({NUM})\s+({NUM})',lsec)]
    acts=re.findall(r'A\d+\s+(J\d+)\s+(J\d+)\s+(J\d+)',asec)
    unit=re.search(r'Length\s*\[([^]]+)\]',lsec)
    if not joints or not edges or len(acts)!=1 or not unit: raise ValueError('Unsupported PDF table format or actuator count.')
    scale={'in':25.4,'mm':1,'cm':10,'m':1000}.get(unit[1].lower())
    if scale is None: raise ValueError('Unknown length unit')
    return {j:p*scale for j,p in joints.items()},[(a,b,d*scale) for a,b,d in edges],acts[0]

def solve(joints,edges,act,n,direction):
    ref,pivot,driven=act
    if not any({a,b}=={ref,pivot} for a,b,d in edges): raise ValueError('Actuator reference is not connected to pivot; unsupported ground layout.')
    if not any({a,b}=={pivot,driven} for a,b,d in edges): raise ValueError('Crank edge missing.')
    # Reference-coordinate lengths preserve exact rigid geometry despite rounded PDF lengths.
    for a,b,d in edges:
        if abs(np.linalg.norm(joints[a]-joints[b])-d)>max(.1,.002*d): raise ValueError(f'Length mismatch {a}-{b}; check PDF.')
    fixed={ref,pivot,driven}; free=[j for j in joints if j not in fixed]
    constraints=[(a,b,np.linalg.norm(joints[a]-joints[b])) for a,b,d in edges if not {a,b}<=fixed]
    if len(constraints)<2*len(free): raise ValueError('Underconstrained mechanism.')
    v=joints[driven]-joints[pivot]; x=np.concatenate([joints[j] for j in free]); x0=x.copy()
    angles=np.linspace(0,2*np.pi,n+1); frames=[]
    for theta in angles:
        c,s=np.cos(direction*theta),np.sin(direction*theta)
        known={ref:joints[ref],pivot:joints[pivot],driven:joints[pivot]+np.array([[c,-s],[s,c]])@v}
        def positions(z): return {**known,**dict(zip(free,z.reshape(-1,2)))}
        def residual(z):
            p=positions(z); return np.array([np.linalg.norm(p[a]-p[b])-d for a,b,d in constraints])
        fit=least_squares(residual,x,ftol=1e-10,xtol=1e-10,gtol=1e-10,max_nfev=100)
        if not fit.success or np.max(np.abs(fit.fun))>1e-4 or np.linalg.matrix_rank(fit.jac)<len(x): raise ValueError(f'Cannot resolve full rotation at {np.degrees(theta):.2f} degrees; possible lockup/singularity.')
        x=fit.x; frames.append(positions(x))
    if np.max(np.abs(x-x0))>0.05: raise ValueError('Assembly branch does not close after one revolution.')
    return angles,frames

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('pdf',nargs='*'); p.add_argument('--foot'); p.add_argument('--tolerance',type=float,default=5,help='Ground band in mm'); p.add_argument('--rpm',type=float,default=10); p.add_argument('--samples',type=int,default=720); p.add_argument('--direction',type=int,choices=[1,-1],default=1); p.add_argument('--no-show',action='store_true'); args=p.parse_args()
    if not args.pdf:
        from tkinter import Tk,filedialog
        root=Tk(); root.withdraw(); args.pdf=filedialog.askopenfilenames(filetypes=[('PDF','*.pdf')]); root.destroy()
    if args.rpm<=0 or args.tolerance<=0 or args.samples<36: p.error('Positive RPM/tolerance and at least 36 samples required.')
    summary=[]
    for filename in args.pdf:
        try:
            joints,edges,act=read_pdf(filename); foot=args.foot or min(joints,key=lambda j:joints[j][1]); print('\n',filename,'\nGround:',act[:2],'Crank:',act[1:],'Foot:',foot,'(auto lowest initial joint)' if not args.foot else '')
            for j,xy in joints.items(): print(j,xy,'mm')
            for a,b,d in edges: print(a,b,round(d,3),'mm')
            angles,frames=solve(joints,edges,act,args.samples,args.direction); xy=np.array([f[foot] for f in frames]); floor=xy[:,1].min(); h=xy[:,1]-floor; stance=h[:-1]<=args.tolerance; duty=stance.mean(); period=60/args.rpm
            transitions=np.count_nonzero(stance!=np.roll(stance,1)); clearance=h.max(); error=abs(duty-.5)*100
            print(f'Stance {100*duty:.2f}% ({period*duty:.3f}s), swing {100*(1-duty):.2f}% ({period*(1-duty):.3f}s), target error {error:.2f} percentage points; clearance {clearance:.2f} mm; phase transitions {transitions}')
            if transitions!=2: print('WARNING: not one continuous stance and swing per cycle.')
            if clearance<=args.tolerance: print('WARNING: no meaningful swing clearance.')
            dx=np.diff(xy[:,0]); print('Stance horizontal travel (signed):',round(dx[stance].sum(),2),'mm; direction reversals during stance may cause slip.')
            out=Path(filename).with_suffix(''); out=out.parent/(out.name+'_duty')
            with open(str(out)+'.csv','w',newline='') as f:
                w=csv.writer(f); w.writerow(['crank_deg','time_s','foot_x_mm','foot_y_mm','height_mm','phase']); w.writerows(zip(np.degrees(angles[:-1]),angles[:-1]/(2*np.pi)*period,xy[:-1,0],xy[:-1,1],h[:-1],np.where(stance,'stance','swing')))
            fig,ax=plt.subplots(2,1,figsize=(8,7)); ax[0].plot(xy[:,0],xy[:,1],color='gray'); ax[0].scatter(xy[:-1,0][stance],xy[:-1,1][stance],s=8,label='Stance'); ax[0].scatter(xy[:-1,0][~stance],xy[:-1,1][~stance],s=8,label='Swing'); ax[0].axhline(floor,ls='--'); ax[0].axhline(floor+args.tolerance,ls=':'); ax[0].set(xlabel='x (mm)',ylabel='y (mm)',title=f'{foot}: stance {duty:.1%}, swing {1-duty:.1%}'); ax[0].axis('equal'); ax[0].legend(); ax[1].plot(np.degrees(angles),h); ax[1].axhline(args.tolerance,ls='--'); ax[1].set(xlabel='Crank angle (deg)',ylabel='Height above floor (mm)'); fig.tight_layout(); fig.savefig(str(out)+'.png',dpi=150); summary.append((error,filename,duty,clearance,transitions))
            if args.no_show: plt.close(fig)
        except Exception as e: print('FAILED:',filename,':',e)
    print('\nRanking by distance from 50% (not a stability ranking):')
    for error,name,duty,clearance,transitions in sorted(summary): print(f'{error:.2f} pp | {duty:.2%} stance | {clearance:.2f} mm clearance | {transitions} transitions | {name}')
    if not args.no_show: plt.show()
if __name__=='__main__': main()
