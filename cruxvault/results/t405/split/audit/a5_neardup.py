"""Check 5/8: held-out group-arm cell types with a close biological relative in train (hand-curated, auditor judgment).
near = same organ/cell kind under another ontology branch, or same tumour type; related = same lineage tier only."""
from load import *
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
df, ct, g = load()
live = df[df.final != "set_aside"]
trn = set(live[live.final == "train"].name)
NEAR = {
 # test_a
 "large intestine": ["colon", "transverse colon", "sigmoid colon", "ascending colon"],
 "mucosa of large intestine": ["colonic mucosa", "mucosa of descending colon"],
 "mucosa of rectum": ["colonic mucosa", "rectal smooth muscle tissue"],
 "lymphocyte of B lineage": ["B cell", "naive B cell", "memory B cell"],
 "plasma cell": ["memory B cell", "class switched memory B cell", "MM.1S"],
 "peripheral blood mononuclear cell": ["T-cell", "B cell", "venous blood"],
 "mononuclear cell": ["T-cell", "B cell", "venous blood"],
 "mononuclear cell of bone marrow": ["CD34-positive, CD38-negative hematopoietic stem cell", "segmented neutrophil of bone marrow"],
 "KMS-11": ["MM.1S"],
 "hematopoietic cell": ["CD34-positive, CD38-negative hematopoietic stem cell", "common myeloid progenitor, CD34-positive"],
 "OCI-LY3": ["OCI-LY1", "Karpas-422", "SU-DHL-6", "DOHH2"],
 "HepG2": ["hepatocyte", "liver", "right lobe of liver"],
 "HepaRG": ["hepatocyte", "liver", "right lobe of liver"],
 "184-hTERT": ["mammary epithelial cell", "MCF 10A", "breast epithelium"],
 "extravillous trophoblast": ["trophoblast cell", "trophoblast", "placenta", "placental basal plate"],
 "lymph node": ["spleen", "Peyer's patch", "tonsil germinal center B cell"],
 "mesenchymal stem cell": ["fibroblast of dermis", "IMR-90"],
 "mesenchymal stem cell of the bone marrow": ["fibroblast of dermis"],
 "endothelial cell of umbilical vein": ["adult endothelial progenitor cell"],
 "brain microvascular endothelial cell": ["adult endothelial progenitor cell"],
 "dendritic cell": ["macrophage", "inflammatory macrophage"],
 "conventional dendritic cell": ["macrophage"], "immature conventional dendritic cell": ["macrophage"], "mature conventional dendritic cell": ["macrophage"],
 "SK-N-SH": ["BE2C", "SK-N-MC"],
 "LNCaP clone FGC": ["RWPE2", "epithelial cell of prostate", "prostate gland"],
 "PC-3": ["RWPE2", "epithelial cell of prostate", "prostate gland"],
 "NT2/D1": ["H1", "H9"],
 "A549": ["lung", "bronchial epithelial cell"],
 "Caco-2": ["colon epithelial cell", "HCT116", "colonic mucosa"],
 "Panc1": ["pancreas", "body of pancreas"],
 # val_groups
 "monocyte": ["macrophage", "inflammatory macrophage"], "CD14-positive monocyte": ["macrophage", "inflammatory macrophage"],
 "CD14-positive, CD16-negative classical monocyte": ["macrophage"],
 "cardiac muscle cell": ["heart left ventricle", "heart", "right atrium auricular region"],
 "cardiac fibroblast": ["heart left ventricle", "fibroblast of lung"],
 "skeletal muscle myoblast": ["skeletal muscle satellite cell", "skeletal muscle tissue"],
 "stromal cell of endometrium": ["uterus", "epithelial cell of endometrial gland"],
 "germinal neuroepithelium": ["germinal matrix", "neuroepithelial stem cell"],
 "spinal cord": ["astrocyte of the spinal cord", "brain"],
 "chorion": ["chorionic villus", "placenta"], "chorion membrane": ["chorionic villus", "placenta"], "amnion": ["placenta"],
 "mononuclear cytotrophoblast cell": ["trophoblast cell", "trophoblast", "placenta"],
 "syncytiotrophoblast cell": ["trophoblast cell", "trophoblast", "placenta"],
 "duodenal mucosa": ["mucosa of stomach", "colonic mucosa"], "muscle layer of duodenum": ["stomach smooth muscle", "muscle layer of colon"],
 "subcutaneous abdominal adipose tissue": [], "adipocyte": [],
 "NCI-H929": ["MM.1S"], "OCI-LY7": ["OCI-LY1", "Karpas-422", "SU-DHL-6", "DOHH2"],
 "Calu3": ["lung", "bronchial epithelial cell"], "PC-9": ["lung", "bronchial epithelial cell"],
 "Ishikawa": ["uterus", "epithelial cell of endometrial gland"],
 "retinal pigment epithelial cell": [],
 "natural killer cell": ["T-cell"], "immature natural killer cell": ["T-cell"], "CD16-positive, CD56-dim natural killer cell, human": ["T-cell"],
 "HL-60": ["neutrophil", "common myeloid progenitor, CD34-positive"], "NB4": ["neutrophil", "common myeloid progenitor, CD34-positive"],
}
rows = []
for arm in ["test_a", "val_groups"]:
    A = live[live.final == arm]
    for n, x in A.groupby("name"):
        rel = [t for t in NEAR.get(n, []) if t in trn]
        rows.append(dict(arm=arm, name=n, n=len(x), near_in_train=";".join(rel), has=bool(rel)))
R = pd.DataFrame(rows)
R.to_csv(OUT + "neardup_groups.tsv", sep="\t", index=False)
missing = [t for v in NEAR.values() for t in v if t not in trn]
print("map targets not in train (check spelling):", sorted(set(missing)))
print(R.groupby("arm").apply(lambda d: f"{d[d.has].n.sum()} of {d.n.sum()} measurements ({d[d.has].n.sum()/d.n.sum():.0%}); cell types {d.has.sum()} of {len(d)}"))
print(R.sort_values(["arm", "n"], ascending=[True, False]).to_string(index=False))
