suppressPackageStartupMessages({library(data.table); library(vegan)})
P <- "."
gf <- readRDS(file.path(P,"Aim1","reproducibility_2026","genotfinal.rds"))
M <- gf$genotfinal; nm <- gf$accessions
lk <- c(Gh1="Ghana",Gh2="Ghana",GhaII="Ghana",Mal="Mali",Mali="Mali",Mli="Mali",
        Mwi="Malawi",Mlw="Malawi",MZG="Mozambique",Mz="Mozambique",
        Nig="Niger",Ng="Niger",   Oug="Uganda",Ug="Uganda",
        Sen="Senegal",Sn="Senegal",Tog="Togo",Tg="Togo",Zam="Zambia")
getc <- function(x){lk[sub("^([A-Za-z]+).*$","\\1",sub("^[A-Za-z0-9]+_","",x))]}
country <- getc(nm)
# CORRECTED climate: Niger (was Nigeria 890mm); abs latitude
clim <- data.table(country=c("Ghana","Mali","Malawi","Mozambique","Niger","Uganda","Senegal","Togo","Zambia"),
  rainfall_mm=c(1000,1090,870,860,450,1290,580,1170,1020),
  mean_temp_C=c(28,28,21,24,28,22,28,27,21),
  latitude_deg=c(9.4,12.6,13.3,18.6,13.8,0.3,14.7,8.6,15.4))  # abs values
cd <- merge(data.table(name=nm,country=country),clim,by="country",all.x=TRUE,sort=FALSE)[match(nm,name)]
keep <- complete.cases(cd[,.(rainfall_mm,mean_temp_C,latitude_deg)])
Mk <- M[keep,,drop=FALSE]; ck <- cd[keep]
cat(sprintf("RDA input accessions: %d (Niger n=%d)\n",nrow(Mk),sum(ck$country=="Niger")))
cm <- colMeans(Mk,na.rm=TRUE); na <- which(is.na(Mk),arr.ind=TRUE); if(nrow(na)>0) Mk[na] <- cm[na[,2]]
Mk <- Mk[,apply(Mk,2,sd)>1e-8]
set.seed(20260608); if(ncol(Mk)>2000) Mk <- Mk[,sample.int(ncol(Mk),2000)]
Q3 <- fread(file.path(P,"Aim1","structure_2026","Q_K3.tsv"))[match(ck$name,name)]
Qm <- as.matrix(Q3[,.(Q1,Q2,Q3)])
env <- scale(as.matrix(ck[,.(rainfall_mm,mean_temp_C,latitude_deg)]))
rr <- rda(Mk ~ rainfall_mm+mean_temp_C+latitude_deg+Condition(Qm), data=as.data.frame(env))
set.seed(1); ad <- anova(rr, permutations=999)
pct <- 100*rr$CCA$tot.chi/rr$tot.chi
cat(sprintf("\n=== CORRECTED RDA (Niger) ===\nClimate-explained marker variance (constrained/total): %.3f%%\nOmnibus p (999 perm): %.4f   F=%.3f\n", pct, ad$`Pr(>F)`[1], ad$F[1]))
