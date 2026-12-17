"""Manual annotation of the Leiden clusters (resolution 1.0) of the mouse kidney snRNA-seq object.
Imported by annotation.py when SC_TISSUE=kidney.

Each assignment was made from (i) the top one-vs-rest marker genes, (ii) the fraction of nuclei expressing
canonical marker panels (code/markers_kidney.py) and (iii) pairwise Wilcoxon tests between similar clusters
(17 vs 15, 6 vs 16, 2 vs 12, 10 vs 19, 17 vs 24). The evidence is results_kidney/cluster/report_leiden_1.0.txt
and panel_gene_fraction_leiden_1.0.tsv of the run whose clustering is frozen in
code/frozen/kidney/cluster_assignments.tsv.gz (see 22_freeze_clustering.py).

Kidney ambient RNA is high: Slc34a1, Slc12a1 and Lrp2 are detected in 30-50 % of the nuclei of every cluster,
so a marker counts as evidence only when its detection rises clearly above that floor.
Panel fractions quoted below are the fraction of nuclei with >= 1 UMI.
"""

CLUSTER_KEY = "leiden_1.0"

CLUSTER_MAP = {
    "0": "CNT",                        # Calb1 0.70, Slc8a1 0.99, Scnn1b 0.55, Scnn1g 0.46 (connecting tubule / late DCT)
    "1": "DCT",                        # Slc12a3 1.00, Trpm6 0.82, Egf 0.83, Pvalb
    "2": "Fibroblast",                 # Cfh 0.71, Lama2 0.64, Fbln5 0.51, Pdgfrb 0.33, Col14a1 (perivascular-type; vs 12: Col14a1, Fbln5, Mylk up)
    "3": "DROP: multiplet",            # median UMI 7,893 (3-4x neighbours), top doublet score; PT genes ~0.99 plus TAL (Slc12a1 0.85, Umod 0.59) and EC (Emcn 0.48, Flt1 0.46)
    "4": "DROP: low-information",      # lowest median UMI (670), highest mito fraction, no cluster-specific gene: Kap, Gpx3 (PT ambient), mt-Co1/2/3
    "5": "Pericyte / vSMC",            # Myh11 0.67, Notch3 0.54, Rgs5 0.48, Acta2 0.44, Ren1 0.15
    "6": "PT S1",                      # Slc5a12 0.91, Slc5a2 0.45; shallower nuclei of the same type as 16 (vs 16: only S1 genes lower, no gene specific to 6)
    "7": "Principal cell",             # Aqp2 0.41, Fxyd4 0.47, Scnn1b 0.60, Gata3 0.45, Aqp3 0.14
    "8": "Immune",                     # Ptprc 0.52, Cd74 0.29, Adgre1 0.20, Mrc1 0.13, Ccr2 0.11 (macrophage-rich; few T / B nuclei)
    "9": "Podocyte",                   # Ptpro 0.92, Podxl 0.82, Wt1 0.78, Nphs1 0.73, Nphs2 0.50
    "10": "TAL (cortical)",            # Slc12a1 1.00, Umod 0.78, Egf 0.95; vs 19: Casr, Enox1, Kcnj16 up
    "11": "DROP: multiplet",           # median UMI 6,600, top doublet score; PT genes ~0.9 plus DCT/CNT (Slc12a3 0.67, Calb1 0.53, Trpm6 0.50, Scnn1b 0.38)
    "12": "Fibroblast",                # Cfh 0.73, Lama2 0.59, Pdgfra 0.44, Col1a2 0.26, Itga8 0.31 (interstitial-type; vs 2: Igfbp5, Adamtsl1, Ltbp1 up)
    "13": "IC-B",                      # Slc26a4 0.96, Insrr 0.78, Atp6v1g3 0.74
    "14": "PT S2",                     # Slc13a3 0.89, Slc22a8 0.63, Slc22a6 0.46, Slc5a2 0.64 (S1/S2 border)
    "15": "PT S2",                     # Slc22a6 0.62, Slc13a3 0.92, Slc7a13 0.82 (S2/S3 border)
    "16": "PT S1",                     # Slc5a12 1.00, Slc5a2 0.87, Gatm, Nox4
    "17": "PT S2",                     # shallower nuclei of the same type as 15 (vs 15: S2 genes Acsm2, Slc22a30, Slc22a28 lower; no gene specific to 17)
    "18": "Endothelial",               # Flt1 0.76, Emcn 0.72, Pecam1 0.50, Podxl 0.33, Plvap 0.27, Kdr 0.26, Ehd3 0.13 (peritubular + glomerular EC)
    "19": "TAL (medullary)",           # Slc12a1 0.99, Umod 0.62, Ptger3 0.66; vs 10: Sgcz, Cacnb4, Ano4, Scel up
    "20": "Parietal epithelium",       # Wt1 0.39 (below podocyte 0.78), Cldn1 0.11, Ncam1, Cdh6, Akap12, Dcdc2a 0.48
    "21": "DTL",                       # Aqp1 0.37, Bst1 0.27, Fst 0.17, Slc14a2 0.24 (descending thin limb)
    "22": "IC-A",                      # Kit 0.72, Atp6v1g3 0.58, Aqp6 0.41, Slc4a1 0.29
    "23": "IMCD",                      # Slc14a2 0.82, Aqp2 0.38, Fxyd4 0.34, Gata3 0.45 (inner medullary collecting duct)
    "24": "PT S3",                     # Slc7a13 0.87, Cyp7b1 0.85, Slc22a7 0.27, Slc5a2 0.05
    "25": "DROP: multiplet",           # median UMI 8,692 (highest); S1 (Slc5a2 0.62) and S3 (Slc7a13 0.96, Slc22a7 0.31) genes together in the same nuclei
    "26": "Urothelium",                # Gata3 0.61, Upk1b 0.50, Upk3a 0.19, Krt5 0.06
    "27": "Mesangial",                 # Itga8 0.43, Pdgfrb 0.28, Rgs5 0.22, Gja5 0.15, Ren1 0.10, Agtr1a, Piezo2
    "28": "ATL",                       # Clcnka 0.42, Prox1 0.52, Reln 0.24, Col4a3-6 (ascending thin limb)
    "29": "Cycling",                   # Top2a 0.67, Mki67 0.60, Knl1 0.73, Cenpf 0.50 (mostly PT-derived: Lrp2 0.78, Cubn 0.61)
}
DROP_LABELS = [v for v in set(CLUSTER_MAP.values()) if v.startswith("DROP")]

LINEAGE = {
    "Podocyte": "Epithelial", "Parietal epithelium": "Epithelial", "PT S1": "Epithelial", "PT S2": "Epithelial", "PT S3": "Epithelial",
    "DTL": "Epithelial", "ATL": "Epithelial", "TAL (medullary)": "Epithelial", "TAL (cortical)": "Epithelial", "DCT": "Epithelial",
    "CNT": "Epithelial", "Principal cell": "Epithelial", "IMCD": "Epithelial", "IC-A": "Epithelial", "IC-B": "Epithelial",
    "Urothelium": "Epithelial", "Cycling": "Epithelial",
    "Endothelial": "Endothelial",
    "Fibroblast": "Mesenchymal", "Pericyte / vSMC": "Mesenchymal", "Mesangial": "Mesenchymal",
    "Immune": "Immune",
}
CELLTYPE_ORDER = list(LINEAGE)

CELLTYPE_COLORS = {
    "Podocyte": "#00441b", "Parietal epithelium": "#5aae61", "PT S1": "#1b9e77", "PT S2": "#66c2a5", "PT S3": "#b8e186",
    "DTL": "#80cdc1", "ATL": "#35978f", "TAL (medullary)": "#4d9221", "TAL (cortical)": "#a6d854", "DCT": "#01665e",
    "CNT": "#7fbc41", "Principal cell": "#c7eae5", "IMCD": "#8c96c6", "IC-A": "#3288bd", "IC-B": "#99d594",
    "Urothelium": "#e6f598", "Cycling": "#000000",
    "Endothelial": "#d73027",
    "Fibroblast": "#4575b4", "Pericyte / vSMC": "#abd9e9", "Mesangial": "#313695",
    "Immune": "#8c510a",
}

# Canonical marker genes cited as evidence for each label; 31_marker_evidence.py tests every one of them.
EVIDENCE_GENES = {
    "Podocyte": ["Nphs1", "Nphs2", "Ptpro", "Wt1", "Podxl"], "Parietal epithelium": ["Cldn1", "Ncam1", "Cdh6", "Akap12"],
    "PT S1": ["Slc5a2", "Slc5a12", "Gatm"], "PT S2": ["Slc22a6", "Slc13a3", "Slc22a8"], "PT S3": ["Slc7a13", "Cyp7b1", "Slc22a7"],
    "DTL": ["Aqp1", "Bst1", "Fst"], "ATL": ["Clcnka", "Prox1", "Reln"],
    "TAL (medullary)": ["Slc12a1", "Umod", "Ptger3"], "TAL (cortical)": ["Slc12a1", "Umod", "Egf", "Casr"],
    "DCT": ["Slc12a3", "Trpm6", "Pvalb"], "CNT": ["Calb1", "Slc8a1", "Scnn1g"],
    "Principal cell": ["Aqp2", "Fxyd4", "Scnn1b", "Aqp3"], "IMCD": ["Slc14a2", "Aqp2", "Fxyd4"],
    "IC-A": ["Kit", "Aqp6", "Slc4a1", "Atp6v1g3"], "IC-B": ["Slc26a4", "Insrr", "Atp6v1g3"],
    "Urothelium": ["Upk1b", "Upk3a", "Krt5", "Gata3"], "Cycling": ["Mki67", "Top2a", "Cenpf", "Knl1"],
    "Endothelial": ["Flt1", "Emcn", "Pecam1", "Kdr"],
    "Fibroblast": ["Pdgfra", "Cfh", "Lama2", "Col1a2"], "Pericyte / vSMC": ["Myh11", "Acta2", "Notch3", "Rgs5"],
    "Mesangial": ["Itga8", "Pdgfrb", "Gja5", "Ren1"],
    "Immune": ["Ptprc", "Cd74", "Adgre1", "Mrc1"],
}

DOTPLOT_MARKERS = {
    "Podo": ["Nphs1", "Ptpro"], "PEC": ["Cldn1", "Ncam1"], "S1": ["Slc5a2", "Slc5a12"], "S2": ["Slc22a6", "Slc13a3"],
    "S3": ["Slc7a13", "Cyp7b1"], "DTL": ["Bst1", "Fst"], "ATL": ["Clcnka", "Prox1"], "TAL": ["Slc12a1", "Umod"],
    "DCT": ["Slc12a3", "Trpm6"], "CNT": ["Calb1", "Scnn1g"], "PC": ["Aqp2", "Fxyd4"], "IMCD": ["Slc14a2"],
    "IC-A": ["Kit", "Aqp6"], "IC-B": ["Slc26a4", "Insrr"], "Uro": ["Upk1b", "Upk3a"], "Cyc": ["Mki67", "Top2a"],
    "EC": ["Flt1", "Emcn"], "Fib": ["Pdgfra", "Cfh"], "Peri/SMC": ["Myh11", "Notch3"], "Mes": ["Itga8", "Gja5"],
    "Imm": ["Ptprc", "Adgre1"],
    "pan": ["Epcam", "Cdh5", "Col1a2", "Ptprc"],
}

# Cell types drawn in the time-course figure (63): the abundant ones, one per main segment / lineage.
TIMECOURSE_CELLTYPES = ["PT S1", "PT S2", "PT S3", "TAL (cortical)", "DCT", "CNT", "Principal cell", "Podocyte",
                        "Endothelial", "Fibroblast", "Pericyte / vSMC", "Immune"]
