"""Manual annotation of the Leiden clusters (resolution 1.0) of the mouse lung snRNA-seq object.

Each assignment was made from (i) the top one-vs-rest marker genes and (ii) the fraction of nuclei
expressing canonical marker panels (code/markers.py); the evidence is the cluster report
results/cluster/report_leiden_1.0.txt of the run whose clustering is frozen (see below).
The key genes behind every call are listed next to the mapping.
"""

CLUSTER_KEY = "leiden_1.0"

# Cluster numbers refer to the frozen clustering shipped in code/frozen/cluster_assignments.tsv.gz
# (see 22_freeze_clustering.py for why the clustering is frozen).
CLUSTER_MAP = {
    "0": "AT2",                        # Lamp3, Slc34a2, Sftpb, Etv5, Abca3
    "1": "Ciliated",                   # Cfap299, Dnah12, Dnah5, Ccdc39, Foxj1
    "2": "Club",                       # Scgb1a1, Scgb3a2, Cyp2f2, Bpifa1, Cbr2 (secretory cells with cytoplasmic RNA)
    "3": "AT1",                        # Rtkn2, Col4a3, Hopx, Clic5, Ager
    "4": "Club",                       # Cyp2f2, Por, Fmo3, Aox3, Bmpr1b
    "5": "Hhip+ myofibroblast",        # Hhip, Aspn, Grem2, Enpp2 (peribronchial)
    "6": "DROP: multiplet",            # AT1 + AT2 + fibroblast markers together, median UMI 3-4x that of other clusters
    "7": "Alveolar fibroblast",        # Itga8, Angpt1, Nox4, Slit2, Col13a1 (shallower nuclei of the same type as cluster 9)
    "8": "Club",                       # Cyp2f2, Por, Fmo3, Aox3, Bmpr1b, Gna14 (club-cell subset)
    "9": "Alveolar fibroblast",        # Col13a1, Fgf10, Itga8, Angpt1, Inmt (Col14a1 negative)
    "10": "Adventitial fibroblast",    # Col14a1, Dcn, Dpt, Col1a1, Col3a1, Lama2
    "11": "DROP: ambient-high",        # EC + AT1 + fibroblast + haemoglobin + mito transcripts in the same droplets
    "12": "Cardiomyocyte (PV)",        # Myh6, Myl7, Myl4, Tnnt2, Sln: atrial-type myocardium of the pulmonary-vein sleeve
    "13": "Pericyte",                  # Trpc6, Pde5a, Gucy1a1, Cspg4, Higd1b
    "14": "Alveolar macrophage",       # Pparg, Mrc1, Chil3, Itgax, Atp6v0d2
    "15": "DROP: low-information",     # lowest median UMI, no cluster-specific gene, only ambient transcripts (Scgb1a1, Sftpc)
    "16": "aCap EC",                   # Car4, Ednrb, Kdr, Kitl, Apln
    "17": "gCap EC",                   # Kit, Gpihbp1, Cd93, Sema3c, Plvap
    "18": "Smooth muscle",             # Acta2, Myh11, Tagln, Cnn1, Des
    "19": "Lymphatic EC",              # Reln, Mmrn1, Prox1, Flt4, Ccl21a
    "20": "Venous EC",                 # Slc6a2, Vwf, Vegfc, Amigo2
    "21": "T/NK cell",                 # Skap1, Themis, Bcl11b, Cd247, Il7r
    "22": "B cell",                    # Bank1, Pax5, Ebf1, Cd79a/b
    "23": "Mesothelial",               # Muc16, Gpm6a, Bnc2, Pkhd1l1, Wt1
    "24": "Arterial EC",               # Bmx, Gja5, Efnb2, Dkk2, Vwf
    "25": "Myeloid (mono/neut/IM)",    # F13a1, Ccr2, Csf3r, Lyn, Fgr: monocytes, neutrophils, interstitial macrophages
    "26": "Neuroendocrine/neural",     # Calca, Ascl1, Nrxn1, Piezo2, Ptprn2
}
DROP_LABELS = [v for v in set(CLUSTER_MAP.values()) if v.startswith("DROP")]

LINEAGE = {
    "AT1": "Epithelial", "AT2": "Epithelial", "Club": "Epithelial", "Ciliated": "Epithelial", "Neuroendocrine/neural": "Epithelial",
    "gCap EC": "Endothelial", "aCap EC": "Endothelial", "Arterial EC": "Endothelial", "Venous EC": "Endothelial", "Lymphatic EC": "Endothelial",
    "Alveolar fibroblast": "Mesenchymal", "Adventitial fibroblast": "Mesenchymal", "Hhip+ myofibroblast": "Mesenchymal",
    "Pericyte": "Mesenchymal", "Smooth muscle": "Mesenchymal", "Mesothelial": "Mesenchymal", "Cardiomyocyte (PV)": "Mesenchymal",
    "Alveolar macrophage": "Immune", "Myeloid (mono/neut/IM)": "Immune", "T/NK cell": "Immune", "B cell": "Immune",
}
CELLTYPE_ORDER = list(LINEAGE)

CELLTYPE_COLORS = {
    "AT1": "#1b9e77", "AT2": "#66c2a5", "Club": "#a6d854", "Ciliated": "#4d9221", "Neuroendocrine/neural": "#01665e",
    "gCap EC": "#d73027", "aCap EC": "#f46d43", "Arterial EC": "#a50026", "Venous EC": "#fdae61", "Lymphatic EC": "#fee08b",
    "Alveolar fibroblast": "#4575b4", "Adventitial fibroblast": "#74add1", "Hhip+ myofibroblast": "#313695",
    "Pericyte": "#abd9e9", "Smooth muscle": "#8073ac", "Mesothelial": "#b2abd2", "Cardiomyocyte (PV)": "#542788",
    "Alveolar macrophage": "#8c510a", "Myeloid (mono/neut/IM)": "#bf812d", "T/NK cell": "#c51b7d", "B cell": "#f1b6da",
}

# Canonical marker genes cited as evidence for each label. 31_marker_evidence.py tests every one of them
# (one-vs-rest log2FC, adjusted p, detection inside / outside); the deck lists only those that pass.
EVIDENCE_GENES = {
    "AT1": ["Rtkn2", "Col4a3", "Hopx", "Clic5", "Ager"], "AT2": ["Lamp3", "Slc34a2", "Sftpb", "Etv5", "Abca3"],
    "Club": ["Cyp2f2", "Scgb1a1", "Scgb3a2", "Bpifa1"], "Ciliated": ["Cfap299", "Dnah12", "Dnah5", "Foxj1"],
    "Neuroendocrine/neural": ["Calca", "Ascl1", "Nrxn1", "Piezo2"], "gCap EC": ["Kit", "Gpihbp1", "Cd93", "Sema3c"],
    "aCap EC": ["Car4", "Ednrb", "Kdr", "Kitl"], "Arterial EC": ["Bmx", "Gja5", "Efnb2"], "Venous EC": ["Slc6a2", "Vwf", "Vegfc"],
    "Lymphatic EC": ["Reln", "Mmrn1", "Prox1", "Flt4"], "Alveolar fibroblast": ["Col13a1", "Fgf10", "Itga8", "Inmt"],
    "Adventitial fibroblast": ["Col14a1", "Dcn", "Dpt", "Col1a1"], "Hhip+ myofibroblast": ["Hhip", "Aspn", "Grem2"],
    "Pericyte": ["Trpc6", "Pde5a", "Gucy1a1", "Cspg4"], "Smooth muscle": ["Acta2", "Myh11", "Tagln", "Cnn1"],
    "Mesothelial": ["Muc16", "Gpm6a", "Bnc2", "Wt1"], "Cardiomyocyte (PV)": ["Myh6", "Myl7", "Myl4", "Tnnt2"],
    "Alveolar macrophage": ["Pparg", "Mrc1", "Chil3", "Itgax"], "Myeloid (mono/neut/IM)": ["F13a1", "Ccr2", "Csf3r", "Lyn"],
    "T/NK cell": ["Skap1", "Themis", "Bcl11b", "Cd247"], "B cell": ["Bank1", "Pax5", "Ebf1", "Cd79a"],
}

DOTPLOT_MARKERS = {
    "AT1": ["Rtkn2", "Col4a3", "Hopx"], "AT2": ["Lamp3", "Slc34a2", "Etv5"], "Club": ["Cyp2f2", "Scgb1a1"],
    "Cil": ["Cfap299", "Dnah12"], "NE": ["Calca", "Ascl1"],
    "gCap": ["Kit", "Gpihbp1"], "aCap": ["Car4", "Ednrb"], "Art": ["Bmx", "Gja5"], "Vein": ["Slc6a2", "Vwf"], "Lymph": ["Mmrn1", "Reln"],
    "AlvFb": ["Col13a1", "Fgf10"], "AdvFb": ["Col14a1", "Dcn"], "MyoFb": ["Hhip", "Aspn"], "Peri": ["Trpc6", "Pde5a"],
    "SMC": ["Acta2", "Myh11"], "Meso": ["Muc16", "Gpm6a"], "CM": ["Myh6", "Tnnt2"],
    "AM": ["Pparg", "Chil3"], "Myel": ["F13a1", "Csf3r"], "T/NK": ["Skap1", "Themis"], "B": ["Bank1", "Pax5"],
    "pan": ["Epcam", "Cdh5", "Col1a2", "Ptprc"],
}

# kidney: separate panels / annotation of its own frozen clustering
from common import TISSUE as _TISSUE  # noqa: E402
if _TISSUE == "kidney":
    from annotation_kidney import *  # noqa: E402,F401,F403
