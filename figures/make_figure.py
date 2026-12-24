"""Explicit coupling ranges with a claimed proof of the 4D SU(3) lattice mass gap."""
import os, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D=[("Shen, Zhu, Zhu (refereed)",.1875),("Total-variation Dobrushin (preprint)",.2328),("Line gauge, proof by hand (preprint)",.52),("Line gauge + plaquette blocks, computer-assisted (preprint)",.77),("This repository, computer-assisted (no human review)",.90)]
ink,mut,blue,gray="#0b0b0b","#52514e","#2a78d6","#a3a29c"
f,a=plt.subplots(figsize=(9.6,3.5),facecolor="#fcfcfb"); a.set_facecolor("#fcfcfb")
for i,(n,v) in enumerate(D):
    c=blue if i==4 else gray; a.plot([0,v],[i,i],color=c,lw=2,solid_capstyle="round"); a.plot(v,i,"o",ms=9,color=c); a.text(v+.02,i,f"{v:g}" if i<4 else "0.90",va="center",color=ink,fontsize=11,weight="bold" if i==4 else None)
a.set_yticks(range(5),[n for n,_ in D],color=ink,fontsize=10); a.invert_yaxis(); a.set_xlim(0,1.05); a.set_xlabel("largest β covered (β = 6/g²)",color=mut); a.tick_params(length=0,colors=mut); a.tick_params(axis="y",labelcolor=ink)
for s in a.spines.values(): s.set_visible(False)
a.grid(axis="x",color="#e6e5e0",lw=.8); a.set_axisbelow(True)
f.suptitle("How far explicit SU(3) lattice gap claims reach",x=.02,ha="left",color=ink,fontsize=13,weight="bold")
f.text(.02,.01,"Simulations meet continuum behaviour near β = 6, about six times further right than this chart reaches. The continuum limit is β → ∞.",color=mut,fontsize=9.5)
f.tight_layout(rect=(0,.05,1,.98)); f.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)),"su3_reach.png"),dpi=170)
