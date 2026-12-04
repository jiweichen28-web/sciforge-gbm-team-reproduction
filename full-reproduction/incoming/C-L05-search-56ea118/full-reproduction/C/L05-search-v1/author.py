"""Locate the author Gliosis rank and published method without reading model pickles."""
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import subprocess
import sys
from zipfile import ZipFile

cache=Path("data/cache/public_sources")
root=cache/"unpacked/author/GBM_space_paper-75049439e7ee24ab4c10e5a807a3cadb5bddade0"
archive=root/"data/EDFig10/GBM_CCI_analysis_files.zip"
script=root/"code/6.MYELOID_SIGNALLING/Analysis/6.1.sc_ccc_analysis_c2c_gliosis.py"
text=script.read_text().splitlines()
line=next(i for i,v in enumerate(text) if "c2c.analysis.run_tensor_cell2cell_pipeline(" in v)
assert all(x in "\n".join(text[line:line+12]) for x in
           ["rank=None","tf_optimization='robust'","upper_rank=15","random_state=0","tf_svd='numpy_svd'","device='cuda'"])
with ZipFile(archive) as z:
    prefix="GBM_CCI_analysis_files/Gliosis-VS-Gliosis/"
    pdf=prefix+"Supp Fig 21 - Tensor-Factorization_by_donor_id_Gliosis-hypoxia.pdf"
    data=z.read(pdf)
    labels=sorted(set(re.findall(r"\bFactor\s+(\d+)\b",
                  subprocess.check_output(["pdftotext","-layout","-","-"],input=data,text=False).decode())))
    assert labels==list("12345")
    names=[n for n in z.namelist() if n.startswith(prefix) and not n.endswith("/")]
    assert not any(re.search(r"elbow|search|knee",n,re.I) for n in names)
    other,= [n for n in z.namelist() if n.startswith("GBM_CCI_analysis_files/") and "/Supp Fig 20 - " in n]
    other_labels=sorted(set(re.findall(r"\bFactor\s+(\d+)\b",
        subprocess.check_output(["pdftotext","-layout","-","-"],input=z.read(other)).decode())),key=int)
paper=cache/"paper.pdf"
method=subprocess.check_output(["pdftotext","-f","20","-l","20","-layout",str(paper),"-"]).decode()
assert "using elbow analysis" in method and "upper_rank = 15" in method
result=dict(route="Gliosis-VS-Gliosis",rank=len(labels),archive=str(archive),figure_member=pdf,figure_sha256=sha256(data).hexdigest(),
            factor_labels=labels,author_script=str(script),author_script_lines=[line+1,line+11],
            methods_pdf=str(paper),methods_pdf_page=20,author_seed_losses=None,author_per_rank_means=None,
            other_figure_member=other,other_factor_count=len(other_labels))
Path(sys.argv[1],"author-rank.json").write_text(json.dumps(result,indent=2)+"\n")
