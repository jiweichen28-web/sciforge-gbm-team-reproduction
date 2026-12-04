"""Audit published Visium myeloid abundance by section and pathology."""
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from rebuild import PUB, OUT, column, write

regions=[]
abundance=[]
for path in sorted((PUB/"unpacked/visium/anndata").glob("*.h5ad")):
    with h5py.File(path) as f:
        features=column(f["var/_index"])
        tags=column(f["var/feature_types"])
        markers=(tags=="Cell state abundances") & np.array([("TAMs" in s or s=="Monocytes" or s=="Dendritic cells") for s in features])
        hist=tags=="Histopath annotation overlap"
        valid=f["obs/in_tissue"][:]==1
        code=f["X"]
        x=csr_matrix((code["data"][:],code["indices"][:],code["indptr"][:]),shape=code.attrs["shape"])
        panel=pd.DataFrame(x[:,markers|hist].toarray(),columns=features[markers|hist]).loc[valid]
    patient=path.stem.split("-")[0]
    states=features[markers]
    for state in states:
        abundance.append((patient,path.stem,state,len(panel),panel[state].count(),panel[state].mean()))
    for label in features[hist]:
        known=panel[label].between(0,1+1e-12)
        use=known & panel[label].ge(.90)
        for state in states:
            s=panel.loc[use,state]
            regions.append((patient,path.stem,label,state,len(panel),known.sum(),int(use.sum()),s.count(),s.sum()))
write(pd.DataFrame(abundance,columns=["patient","section","state","tissue_points","valid_points","mean_abundance"]),
      "L01_myeloid_coverage.tsv")
cols=["patient","section","region","state","tissue_points","known_overlap","labelled_points","n","abundance_sum"]
details=pd.DataFrame(regions,columns=cols)
write(details,"L01_myeloid_pathology_sections.tsv")
pooled=details.groupby(["patient","region","state"])[["n","abundance_sum"]].sum().reset_index()
pooled["mean_abundance"]=pooled.abundance_sum/pooled.n.replace(0,np.nan)
write(pooled,"L01_myeloid_pathology_patients.tsv")
print(len({r[1] for r in abundance}),"sections",len(abundance),"state coverage rows",len(regions),"pathology rows")
