"""Canonical mouse lung marker panels used for cluster annotation (nuclear-RNA friendly genes preferred).

References: Travaglini et al. 2020 (Nature), Tsukui et al. 2020 (Nat Commun; fibroblast subsets),
Gillich et al. 2020 (Nature; aCap / gCap), Tabula Muris Senis lung annotations.
"""

PANELS = {
    "AT1": ["Ager", "Rtkn2", "Clic5", "Hopx", "Col4a3", "Spock2", "Pdpn"],
    "AT2": ["Sftpc", "Lamp3", "Slc34a2", "Sftpb", "Etv5", "Abca3", "Lrp2"],
    "Club": ["Scgb1a1", "Scgb3a2", "Cyp2f2", "Muc5b"],
    "Ciliated": ["Foxj1", "Dnah5", "Cfap299", "Ccdc39", "Dnah12"],
    "gCap EC": ["Gpihbp1", "Plvap", "Cd93", "Ptprb", "Kit", "Sema3c"],
    "aCap EC": ["Car4", "Ednrb", "Fibin", "Apln", "Tbx2", "Kdr"],
    "Arterial EC": ["Gja5", "Bmx", "Dkk2", "Mgp", "Fbln5"],
    "Venous EC": ["Vwf", "Slc6a2", "Nr2f2", "Amigo2", "Vcam1"],
    "Lymphatic EC": ["Prox1", "Mmrn1", "Reln", "Ccl21a", "Flt4"],
    "Alveolar fibroblast": ["Col13a1", "Tcf21", "Npnt", "Inmt", "Fgf10", "Limch1", "Pdgfra"],
    "Adventitial fibroblast": ["Col14a1", "Pi16", "Dcn", "Col1a1", "Serpinf1", "Dpt"],
    "Myofibroblast": ["Hhip", "Aspn", "Lgr6", "Fgf18"],
    "Pericyte": ["Pdgfrb", "Trpc6", "Cspg4", "Higd1b", "Gucy1a1", "Notch3"],
    "Smooth muscle": ["Acta2", "Myh11", "Tagln", "Lmod1", "Cnn1"],
    "Mesothelial": ["Msln", "Wt1", "Upk3b", "Lrrn4"],
    "Alveolar macrophage": ["Marco", "Siglecf", "Itgax", "Mrc1", "Chil3", "Ear2", "Pparg"],
    "Interstitial macrophage": ["C1qa", "C1qb", "Cx3cr1", "Mafb", "Cd163", "F13a1"],
    "Monocyte": ["Ly6c2", "Ccr2", "Plac8", "Treml4", "Ace", "Csf1r"],
    "Neutrophil": ["S100a8", "S100a9", "Retnlg", "Csf3r", "Il1b"],
    "Dendritic cell": ["Flt3", "Itgae", "Xcr1", "Cd209a", "Ccr7", "H2-Ab1"],
    "B cell": ["Cd79a", "Cd79b", "Ms4a1", "Bank1", "Pax5", "Cd19"],
    "T cell": ["Cd3e", "Cd3g", "Skap1", "Themis", "Cd247", "Bcl11b"],
    "NK cell": ["Nkg7", "Gzma", "Klrb1c", "Ncr1", "Klrk1"],
    "Plasma cell": ["Jchain", "Mzb1", "Xbp1"],
    "Mast/basophil": ["Cpa3", "Mcpt8", "Ms4a2"],
    "Megakaryocyte": ["Ppbp", "Pf4", "Itga2b"],
    "Cycling": ["Mki67", "Top2a", "Cenpf", "Knl1"],
    "Cardiomyocyte (pulm. vein)": ["Myh6", "Tnnt2", "Ryr2", "Ttn"],
    "Neuroendocrine": ["Calca", "Ascl1", "Chga"],
    "Erythroid": ["Hbb-bs", "Hba-a1", "Alas2"],
    "Pan-endothelial": ["Pecam1", "Cdh5", "Egfl7"],
    "Pan-epithelial": ["Epcam", "Cdh1", "Nkx2-1"],
    "Pan-immune": ["Ptprc"],
    "Pan-mesenchymal": ["Col1a2", "Col3a1", "Pdgfrb"],
}

# kidney: separate panels / annotation of its own frozen clustering
from common import TISSUE as _TISSUE  # noqa: E402
if _TISSUE == "kidney":
    from markers_kidney import *  # noqa: E402,F401,F403
