"""Drell-Yan events with four isolated leptons: where do the leptons come from? (genPartFlav 1: prompt, 15: tau, 22: photon conversion, 3/4/5: light/c/b, 0: unmatched)"""
import json, sys, uproot, awkward as ak, numpy as np, collections, itertools, time
from multiprocessing import Pool
S=json.load(open("config/samples_2018.json"))["samples"]; M={"e":0.000511,"m":0.10566}
B=["event","Muon_pt","Muon_eta","Muon_phi","Muon_charge","Muon_mediumId","Muon_pfRelIso04_all","Muon_dxy","Muon_dz","Muon_genPartFlav","Electron_pt","Electron_eta","Electron_phi","Electron_charge","Electron_mvaFall17V2Iso_WP90","Electron_genPartFlav"]
G=["GenPart_pt","GenPart_eta","GenPart_phi","GenPart_pdgId","GenPart_status","GenPart_statusFlags","GenPart_genPartIdxMother"]
def one(a):
    f,lo,hi=a
    for r in ("root://cmsxrootd.fnal.gov/","root://cms-xrd-global.cern.ch/"):
        try:
            T=uproot.open(r+f,timeout=60)["Events"]; t=T.arrays(B,entry_start=lo,entry_stop=hi); break
        except Exception as e: err=e
    else: return None
    m=(t.Muon_pt>3)&(abs(t.Muon_eta)<2.4)&t.Muon_mediumId&(t.Muon_pfRelIso04_all<.15)&(abs(t.Muon_dxy)<.05)&(abs(t.Muon_dz)<.1); e=(t.Electron_pt>5)&(abs(t.Electron_eta)<2.5)&t.Electron_mvaFall17V2Iso_WP90
    n=ak.to_numpy(ak.sum(m,1)+ak.sum(e,1)); out=[]
    for i in np.nonzero(n>=4)[0]:
        L=[(float(t[f"{k}_pt"][i][j]),float(t[f"{k}_eta"][i][j]),float(t[f"{k}_phi"][i][j]),M[c],int(t[f"{k}_charge"][i][j]),c,int(t[f"{k}_genPartFlav"][i][j])) for k,q,c in (("Muon",m,"m"),("Electron",e,"e")) for j in np.nonzero(ak.to_numpy(q[i]))[0]]
        L=sorted(L,reverse=True)[:4]
        if sum(l[4] for l in L) or sum(l[5]=="m" for l in L)%2: continue
        P=np.zeros(4)
        for p,h,f_,ms,*_ in L: P+=[np.sqrt((p*np.cosh(h))**2+ms**2),p*np.cos(f_),p*np.sin(f_),p*np.sinh(h)]
        g=T.arrays(G,entry_start=lo+int(i),entry_stop=lo+int(i)+1)[0]; fl=ak.to_numpy(g.GenPart_statusFlags); pd=ak.to_numpy(g.GenPart_pdgId); st=ak.to_numpy(g.GenPart_status); mo=ak.to_numpy(g.GenPart_genPartIdxMother); pt=ak.to_numpy(g.GenPart_pt)
        q=np.nonzero(((abs(pd)==11)|(abs(pd)==13))&(st==1)&((fl&1)==1)&(pt>2))[0]; fromph=0
        for j in q:
            k=mo[j]
            while k>=0 and abs(pd[k])==abs(pd[j]): k=mo[k]
            fromph+=int(k>=0 and pd[k]==22)
        he=ak.to_numpy(g.GenPart_eta); ph=ak.to_numpy(g.GenPart_phi); ma=lambda x,y: float(np.sqrt(max(0,2*pt[x]*pt[y]*(np.cosh(he[x]-he[y])-np.cos(ph[x]-ph[y])))))
        mm=[ma(x,y) for x,y in itertools.combinations(q,2) if pd[x]==-pd[y]]; mm=min(mm) if mm else -1.
        out.append((float(np.sqrt(max(P[0]**2-P[1]**2-P[2]**2-P[3]**2,0))),"".join(sorted(l[5] for l in L)),tuple(sorted(l[6] for l in L)),len(q),fromph,mm))
    return len(t),out
if __name__=="__main__":
    F=S[sys.argv[1]]["files"]; J=[(f["name"] if isinstance(f,dict) else f,i*200000,(i+1)*200000) for f in F[int(sys.argv[2]):int(sys.argv[3])] for i in range(6)]; t0=time.time()
    with Pool(5) as p: R=[r for r in p.imap_unordered(one,J) if r]
    A=[x for r in R for x in r[1]]; print("events",sum(r[0] for r in R),"pieces",len(R),"of",len(J),"four-lepton events",len(A),f"{time.time()-t0:.0f}s")
    for lo,hi in ((0,80),(80,100),(100,118),(118,128),(128,1e9)):
        a=[x for x in A if lo<=x[0]<hi]; print(f" m4l {lo}-{hi:g}: {len(a)}; by channel {dict(collections.Counter(x[1] for x in a))}; four prompt leptons in the generator {sum(x[3]>=4 for x in a)}, of them with a pair from a photon {sum(x[3]>=4 and x[4]>=2 for x in a)}; origins {collections.Counter(x[2] for x in a).most_common(5)}")
    json.dump(A,open(f".cache/fourl_{sys.argv[1][:12]}_{sys.argv[2]}.json","w"))
    for lo,hi in ((0,80),(80,100),(100,118),(118,128),(128,1e9)):
        x=np.array([a[5] for a in A if lo<=a[0]<hi and a[3]>=4]); n=sum(lo<=a[0]<hi for a in A); print(f" m4l {lo}-{hi:g}: {n} events, four prompt: {len(x)}; smallest generator mass of an opposite-sign pair: <1 GeV {(x<1).sum()}, 1-4 {((x>=1)&(x<4)).sum()}, 4-12 {((x>=4)&(x<12)).sum()}, >12 {(x>=12).sum()}")
