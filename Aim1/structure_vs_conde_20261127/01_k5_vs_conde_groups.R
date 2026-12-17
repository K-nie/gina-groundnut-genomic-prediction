# 01_k5_vs_conde_groups.R
# Author: Benjamin Narh-Madey
#
# Analysis 9: do our sNMF clusters correspond to the groups Condé et al. (2023)
# published for the same 1,049 accessions? Their per-accession assignments
# are not in the supplement (one zip with breeder-supplied variety information),
# so the comparison is against their written description of STRUCTURE K = 5:
# (1) hypogaea / Virginia; (2) and (3) fastigiata Spanish and Valencia;
# (4) Precol lines from interspecific crosses; (5) closely related, mostly
# ICRISAT lines from Mali related to JL-24.
# Each of our K = 5 sNMF clusters (argmax Q, Aim1/structure_2026/Q_K5.tsv) is
# profiled by country, by market type (300-set passport, Coresets.xlsx, the
# only accessions with that field), by name patterns (Preco, ICGV-IS, JL-24,
# 12CS) and by its K = 3 cluster.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
P   <- "."
OUT <- file.path(P, "Aim1", "structure_vs_conde_20261127")
q <- fread(file.path(P, "Aim1", "structure_2026", "Q_K5.tsv")); qc <- grep("^Q", names(q), value = TRUE)
q[, k5 := apply(as.matrix(.SD), 1, which.max), .SDcols = qc]; q[, qmax := apply(as.matrix(.SD), 1, max), .SDcols = qc]
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv")); q3[, k3 := apply(as.matrix(.SD), 1, which.max), .SDcols = 2:4]
q <- merge(q, q3[, .(name, k3)], by = "name")
m <- fread(file.path(P, "indiv_information.txt"), na.strings = "-"); q <- merge(q, m[, .(name = Genot_header, Country)], by = "name")
cs <- as.data.table(read.xlsx(file.path(P, "Coresets.xlsx"), sheet = "Coresets", check.names = FALSE)); setnames(cs, make.names(names(cs)))
q <- merge(q, cs[, .(name, market = tolower(trimws(Market.type)))], by = "name", all.x = TRUE)
q[, `:=`(precol = grepl("Preco", name), icgv_is = grepl("ICGV-?IS|ICGVIS", name), jl24 = grepl("JL-?24", name), cs12 = grepl("12CS", name))]
prof <- q[, .(n = .N, admixed_maxQ_lt_0.7 = sum(qmax < 0.7), precol = sum(precol), ICGV_IS = sum(icgv_is), JL24 = sum(jl24), CS12 = sum(cs12),
              K3_C1 = sum(k3 == 1), K3_C2 = sum(k3 == 2), K3_C3 = sum(k3 == 3),
              spanish = sum(market %in% "spanish"), valencia = sum(market %in% "valencia"), virginia = sum(market %in% "virginia")), by = k5][order(k5)]
cty <- dcast(q[, .N, by = .(k5, Country)], k5 ~ Country, value.var = "N", fill = 0)
fwrite(prof, file.path(OUT, "k5_cluster_profile.tsv"), sep = "\t"); fwrite(cty, file.path(OUT, "k5_by_country.tsv"), sep = "\t")
fwrite(q[, .(name, k5, qmax, k3, Country, market)], file.path(OUT, "k5_assignments.tsv"), sep = "\t")
print(prof); print(cty)
