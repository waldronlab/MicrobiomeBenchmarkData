suppressMessages(library(curatedMetagenomicData))
sm <- sampleMetadata
cat("cMD version:", as.character(packageVersion("curatedMetagenomicData")), " studies:", length(unique(sm$study_name)), "\n")
want <- c("PallejaA_2018","VincentC_2016","BackhedF_2015","OhJ_2014","RaymondF_2016","YassourM_2016","AsnicarF_2017","SuezJ_2018","ChuDM_2017","HMP_2012","ShaoY_2019","BrooksB_2017","OlmMR_2017","KosticAD_2015","HMP_2019_ibdmdb","FerrettiP_2018","YassourM_2018","LiSS_2016","HeQ_2017")
print(want[!want %in% sm$study_name])
cols <- c("antibiotics_current_use","antibiotics_family","feeding_practice","born_method","disease","body_site","body_subsite","days_from_first_collection","treatment")
for (s in intersect(want, sm$study_name)) {
  d <- sm[sm$study_name==s,]
  cat("\n==", s, "n=", nrow(d), "\n")
  for (cn in intersect(cols, names(d))) { t <- table(d[[cn]], useNA="no"); if (length(t) && length(t)<15) cat(" ", cn, ":", paste(names(t), t, sep="=", collapse="; "), "\n") }
}
# all studies with feeding practice & antibiotics family
cat("\nStudies with feeding_practice:\n"); print(table(sm$study_name[!is.na(sm$feeding_practice)]))
cat("\nStudies with antibiotics_family:\n"); print(table(sm$study_name[!is.na(sm$antibiotics_family)]))
cat("\nBV/vaginal:\n"); print(table(sm$study_name[sm$body_site=="vagina"]))
cat("\nskin subsites:\n"); print(table(sm$study_name[sm$body_site=="skin"], sm$body_subsite[sm$body_site=="skin"], useNA="ifany")[,1:5,drop=FALSE])
suppressMessages(library(curatedMetagenomicData)); sm <- sampleMetadata
print(grep("feed|birth|born|deliver|site|loc|anti|culture|nugent|bv|helico|pylori|difficile|load|count", names(sm), value=TRUE, ignore.case=TRUE))
for (s in c("OhJ_2014","HMP_2012","BackhedF_2015","ShaoY_2019","AsnicarF_2017","YassourM_2018")) { d <- sm[sm$study_name==s,]; nn <- names(d)[colSums(!is.na(d))>0]; cat("\n==",s,":", paste(nn, collapse=", "),"\n") }
d <- sm[sm$study_name=="OhJ_2014",]; for (cn in grep("site|loc", names(d), value=TRUE)) if (any(!is.na(d[[cn]]))) {cat(cn,"\n"); print(table(d[[cn]]))}
d <- sm[sm$study_name=="HMP_2012",]; for (cn in grep("site|loc", names(d), value=TRUE)) if (any(!is.na(d[[cn]]))) {cat(cn,"\n"); print(table(d[[cn]]))}
suppressMessages(library(curatedMetagenomicData)); sm <- sampleMetadata
d <- sm[!is.na(sm$neonatal_feeding_method),]; print(table(d$study_name, d$neonatal_feeding_method))
d <- sm[!is.na(sm$disease) & grepl("difficile|vaginosis|pylori|periodont|caries|cystic|urinary", sm$disease, ignore.case=TRUE),]; print(table(d$study_name, d$disease))
