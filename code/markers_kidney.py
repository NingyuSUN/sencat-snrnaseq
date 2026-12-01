"""Canonical mouse kidney marker panels used for cluster annotation (nuclear-RNA friendly genes preferred).
Imported by markers.py when SC_TISSUE=kidney.

References: Kirita et al. 2020 (PNAS; mouse kidney snRNA-seq after ischaemia-reperfusion, PT segments and
injured / failed-repair PT), Park et al. 2018 (Science; mouse kidney cell atlas), Ransick et al. 2019 (Dev Cell;
nephron segment and collecting-duct markers).
"""

PANELS = {
    "PT S1": ["Slc5a12", "Slc5a2", "Slc34a1", "Lrp2", "Cubn"],
    "PT S2": ["Slc13a3", "Slc22a6", "Slc22a8", "Slc34a1"],
    "PT S3": ["Slc7a13", "Atp11a", "Cyp7b1", "Slc22a7"],
    "Injured PT": ["Havcr1", "Vcam1", "Dcdc2a", "Sox9", "Lcn2", "Krt20"],
    "Descending thin limb": ["Slc14a2", "Aqp1", "Bst1", "Fst"],
    "Ascending thin limb": ["Clcnka", "Prox1", "Cldn10"],
    "Thick ascending limb": ["Slc12a1", "Umod", "Egf", "Ptger3"],
    "Macula densa": ["Nos1", "Pappa2"],
    "Distal convoluted tubule": ["Slc12a3", "Pvalb", "Trpm6"],
    "Connecting tubule": ["Slc8a1", "Calb1", "Scnn1g"],
    "Principal cell": ["Aqp2", "Aqp3", "Fxyd4", "Scnn1b"],
    "Intercalated cell A": ["Atp6v1g3", "Slc4a1", "Aqp6", "Kit"],
    "Intercalated cell B": ["Slc26a4", "Insrr", "Atp6v1g3"],
    "Podocyte": ["Nphs1", "Nphs2", "Podxl", "Ptpro", "Wt1"],
    "Parietal epithelium": ["Cldn1", "Pax8", "Cfh"],
    "Urothelium": ["Upk1b", "Upk3a", "Krt5"],
    "Glomerular EC": ["Ehd3", "Emcn", "Plat", "Kdr"],
    "Peritubular capillary EC": ["Plvap", "Kdr", "Flt1", "Pecam1"],
    "Arterial EC": ["Sox17", "Gja5", "Fbln5"],
    "Vasa recta EC": ["Slc14a1", "Plvap", "Aqp1"],
    "Lymphatic EC": ["Prox1", "Mmrn1", "Reln", "Flt4"],
    "Fibroblast": ["Pdgfra", "Col1a1", "Dcn", "Lama2"],
    "Pericyte / vSMC": ["Pdgfrb", "Acta2", "Myh11", "Rgs5", "Notch3"],
    "Mesangial": ["Itga8", "Pdgfrb", "Gata3", "Pip5k1b"],
    "Juxtaglomerular": ["Ren1", "Akr1b7"],
    "Macrophage": ["Adgre1", "C1qa", "Cd74", "Mrc1", "Csf1r"],
    "Monocyte": ["Ly6c2", "Ccr2", "Plac8"],
    "Neutrophil": ["S100a8", "S100a9", "Retnlg", "Csf3r"],
    "T cell": ["Cd3e", "Skap1", "Themis", "Cd247", "Bcl11b"],
    "NK cell": ["Nkg7", "Gzma", "Klrb1c", "Ncr1"],
    "B cell": ["Cd79a", "Ms4a1", "Bank1", "Pax5"],
    "Cycling": ["Mki67", "Top2a", "Cenpf", "Knl1"],
    "Erythroid": ["Hbb-bs", "Hba-a1", "Alas2"],
    "Pan-epithelial": ["Epcam", "Cdh16", "Pax8", "Pax2"],
    "Pan-endothelial": ["Pecam1", "Cdh5", "Emcn"],
    "Pan-immune": ["Ptprc"],
    "Pan-mesenchymal": ["Col1a2", "Col3a1", "Pdgfrb"],
}
