# Reference list of housekeeping gene symbols (Drosophila and human naming,
# matched case-insensitively) and the functional category of each.

hk_symbols <- toupper(c(
  # Cytoplasmic ribosome: large subunit
  paste0("RpL", c(3:15, 17:19, 21:24, 26:32, 35, 36, 38:41)),
  paste0("RPL", c(3:15, 17:19, 21:24, 26:32, 35, 36, 38:41)),
  "RPL10A","RPL13A","RPL18A","RPL23A","RPL27A","RPL36AL","RPL22L1",
  # Cytoplasmic ribosome: small subunit
  paste0("RpS", c(2:11, 13:21, 23:30)),
  paste0("RPS", c(2:11, 13:21, 23:30)),
  "RPS15A","RPS27A","RPS27L","FAU",
  # Mitochondrial ribosome
  paste0("mRpL", c(1:4, 9:17, 19, 20, 22:24, 27, 28,
                   32, 33, 35:40, 44, 46, 48:55)),
  paste0("mRpS", c(5, 7, 9:12, 14:18, 21:31, 33:36)),
  paste0("MRPL", c(1:4, 9:17, 19, 20, 22:24, 27, 28,
                   32, 33, 35:40, 44, 46, 48:55)),
  paste0("MRPS", c(5, 7, 9:12, 14:18, 21:31, 33:36)),
  # Translation factors
  "eIF-2alpha","eIF2beta","eIF2gamma",
  paste0("eIF3-S", c(4, 6, 8, 9, 10)),
  "eIF4A","eIF4E-1","eIF4G","eIF5","eIF5B",
  "EF1alpha48D","EF1alpha100E","EF1beta","EF1gamma","EF2",
  "EIF2S1","EIF2S2","EIF2S3",
  paste0("EIF3", c("A","B","C","D","E","F","G","H","I","J","K","L","M")),
  "EIF4A1","EIF4A2","EIF4E","EIF4G1","EIF4G2","EIF5B",
  "EEF1A1","EEF1A2","EEF1B2","EEF1G","EEF2",
  # Oxidative phosphorylation
  "ND2","ND4","ND5",
  paste0("NDUFS", 1:8), paste0("NDUFV", 1:3),
  paste0("NDUFA", 1:13), paste0("NDUFB", 1:11), paste0("NDUFC", 1:2),
  "SdhA","SdhB","SdhC","SdhD","SDHA","SDHB","SDHC","SDHD",
  "CG3621","CG4169","UQCRC1","UQCRC2","UQCRB","UQCRFS1","UQCR10","UQCR11",
  "CoVa","CoVb","levy","cype",
  "COX4I1","COX4I2","COX5A","COX5B","COX6A1","COX6A2","COX6B1","COX6C",
  "COX7A1","COX7A2","COX7B","COX7C","COX8A",
  "ATPsynalpha","ATPsynbeta","ATPsyngamma","ATPsynd","ATPsyne",
  "ATPsynG","ATPsynCF6","ATPsyneps",
  "ATP5A1","ATP5B","ATP5C1","ATP5D","ATP5E",
  "ATP5F1","ATP5G1","ATP5G2","ATP5G3","ATP5H","ATP5I",
  "ATP5J","ATP5J2","ATP5L","ATP5O",
  "ATP5F1A","ATP5F1B","ATP5F1C","ATP5F1D","ATP5F1E",
  "ATP5MC1","ATP5MC2","ATP5MC3","ATP5MF","ATP5MG",
  "ATP5PB","ATP5PD","ATP5PF","ATP5PO",
  # Core metabolism: glycolysis
  "Gapdh1","Gapdh2","GAPDH","GAPD",
  "Pgk","PGK1","PGK2",
  "Eno","ENO1","ENO2","ENO3",
  "Pfk","PFKL","PFKM","PFKP",
  "Pgi","GPI","Pgm","PGM1","PGM2",
  "Ald","ALDOA","ALDOB","ALDOC",
  "Tpi","TPI1","Pyk","PKLR","PKM",
  # Core metabolism: TCA cycle
  "Cs","CS","Aco","ACO1","ACO2",
  "Idh","IDH1","IDH2","IDH3A","IDH3B","IDH3G",
  "sucA","sucB","SUCLG1","SUCLG2","SUCLA2",
  "Scs-alfa","Mdh1","Mdh2","MDH1","MDH2","Men","ME1","ME2",
  # Cytoskeleton
  "Act5C","Act42A","Act57B","Act79B","Act87E","Act88F",
  "ACTB","ACTG1","ACTA1","ACTA2",
  "alpha-Tub84B","alpha-Tub84D","beta-Tub56D","beta-Tub60D",
  "TUBA1A","TUBA1B","TUBA1C","TUBA4A",
  "TUBB","TUBB2A","TUBB2B","TUBB3","TUBB4A","TUBB4B","TUBB6",
  # Proteasome: 20S core
  paste0("Prosalpha", 1:7), paste0("Prosbeta", 1:7),
  paste0("PSMA", 1:7),      paste0("PSMB", 1:7),
  # Proteasome: 19S regulatory
  paste0("Rpn", c(1:3, 5:12)), paste0("Rpt", 1:6),
  paste0("PSMC", 1:6),
  paste0("PSMD", c(1:4, 6:8, 11:14)),
  "PSMD5","PSMD9","PSMD10",
  # Ubiquitin pathway
  "Ubi-p63E","Ubi-p5E","UBB","UBC","UBA52",
  "Ubc84D","Ubc87F","Ubc2","Ubc4","Ubc6",
  "UBE2A","UBE2B","UBE2C","UBE2D1","UBE2D2","UBE2D3",
  "UBE2E1","UBE2I","UBE2K","UBE2L3","UBE2N",
  # Chaperones
  "Hsc70-1","Hsc70-2","Hsc70-3","Hsc70-4","Hsp83","CG5525",
  "HSPA1A","HSPA1B","HSPA2","HSPA5","HSPA8","HSPA9",
  "HSP90AA1","HSP90AB1","HSP90B1","HSPD1","HSPE1",
  paste0("CCT", 2:8), "TCP1",
  # RNA processing / spliceosome
  "SmB","SmD1","SmD2","SmD3","SmE","SmF","SmG",
  "SNRPB","SNRPD1","SNRPD2","SNRPD3","SNRPE","SNRPF","SNRPG",
  "U2af38","U2af50","U2AF1","U2AF2",
  "Prp8","Prp31","PRPF8","PRPF31",
  "sf3a1","sf3b1","SF3A1","SF3B1","SF3B2","SF3B3",
  "CG6905",paste0("LSM", 2:8)
)) %>%
  unique()

# Functional category of each symbol.
hk_categories <- c(
  setNames(rep("Cytoplasmic ribosome (LSU)", length(grep("^RPL|^RpL", hk_symbols, value = TRUE))),
           grep("^RPL|^RpL", hk_symbols, value = TRUE)),
  setNames(rep("Cytoplasmic ribosome (SSU)", length(grep("^RPS|^RpS", hk_symbols, value = TRUE))),
           grep("^RPS|^RpS", hk_symbols, value = TRUE)),
  setNames(rep("Mitochondrial ribosome", length(grep("^MRPL|^MRPS|^MRpL|^MRpS", hk_symbols, value = TRUE))),
           grep("^MRPL|^MRPS|^MRpL|^MRpS", hk_symbols, value = TRUE)),
  setNames(rep("Translation factors", length(grep("^EIF|^EEF|^EF1|^eIF|^EF2", hk_symbols, value = TRUE))),
           grep("^EIF|^EEF|^EF1|^eIF|^EF2", hk_symbols, value = TRUE)),
  setNames(rep("Oxidative phosphorylation", length(grep("^NDUF|^COX|^ATP|^SDH|^UQCR|^ND[245]|ATPSYN|COVA|COVB|LEVY|CYPE|CG3621|CG4169", hk_symbols, value = TRUE))),
           grep("^NDUF|^COX|^ATP|^SDH|^UQCR|^ND[245]|ATPSYN|COVA|COVB|LEVY|CYPE|CG3621|CG4169", hk_symbols, value = TRUE)),
  setNames(rep("Core metabolism", length(grep("GAPDH|GAPD|^PGK|^ENO|^PFK|^GPI|^PGM|^ALD|^TPI|^PKM|PKLR|^CS$|^ACO|^IDH|^MDH|^MDH|SUCLG|SUCLA|SCS|^ME[12]$|^MEN$|^ACO|^CS$|^Cs$|^Aco$|^Pgk$|^Eno$|^Pfk$|^Pgi$|^Pgm$|^Ald$|^Tpi$|^Pyk$|GAPDH|Gapdh|^Mdh|^Idh", hk_symbols, value = TRUE))),
           grep("GAPDH|GAPD|^PGK|^ENO|^PFK|^GPI|^PGM|^ALD|^TPI|^PKM|PKLR|^CS$|^ACO|^IDH|^MDH|SUCLG|SUCLA|SCS|^ME[12]$|^MEN$|^ACO|^CS$|^Aco$|^Pgk$|^Eno$|^Pfk$|^Pgi$|^Pgm$|^Ald$|^Tpi$|^Pyk$|GAPDH|Gapdh|^Mdh|^Idh", hk_symbols, value = TRUE)),
  setNames(rep("Cytoskeleton", length(grep("^ACT|^TUB|^TUBA|^TUBB|TUB84|TUB56|TUB60", hk_symbols, value = TRUE))),
           grep("^ACT|^TUB|^TUBA|^TUBB|TUB84|TUB56|TUB60", hk_symbols, value = TRUE)),
  setNames(rep("Proteasome / Ubiquitin", length(grep("^PSM|^PROS|^RPN|^RPT|^UBB|^UBC|^UBA|^UBE|^UBI", hk_symbols, value = TRUE))),
           grep("^PSM|^PROS|^RPN|^RPT|^UBB|^UBC|^UBA|^UBE|^UBI", hk_symbols, value = TRUE)),
  setNames(rep("Chaperones", length(grep("^HSP|^CCT|^TCP1|^CG5525", hk_symbols, value = TRUE))),
           grep("^HSP|^CCT|^TCP1|^CG5525", hk_symbols, value = TRUE)),
  setNames(rep("RNA processing", length(grep("^SNRP|^SM[BDEFG]|^U2AF|^PRPF|^SF3|^LSM|^CG6905", hk_symbols, value = TRUE))),
           grep("^SNRP|^SM[BDEFG]|^U2AF|^PRPF|^SF3|^LSM|^CG6905", hk_symbols, value = TRUE))
)
