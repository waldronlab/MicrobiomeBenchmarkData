## Check existing curatedMetagenomicData studies for annotations that could
## serve as non-sequencing ground truth (antibiotics, C. difficile, bacterial
## vaginosis, periodontitis, skin subsites, infant feeding).
##
## Run from this directory:
##   Rscript cmd-metadata-check.R > cmd-metadata-check.Rout 2>&1
## Run 2026-12-08 against curatedMetagenomicData 3.99.0; output and
## sessionInfo() are in cmd-metadata-check.Rout.

suppressPackageStartupMessages(library(curatedMetagenomicData))
sm <- sampleMetadata
cat("curatedMetagenomicData", as.character(packageVersion("curatedMetagenomicData")),
    "studies:", length(unique(sm$study_name)), "\n")

## Candidate studies suggested by Gemini Deep Research or known to be relevant
want <- c("PallejaA_2018", "VincentC_2016", "BackhedF_2015", "OhJ_2014",
          "RaymondF_2016", "YassourM_2016", "AsnicarF_2017", "SuezJ_2018",
          "ChuDM_2017", "HMP_2012", "ShaoY_2019", "BrooksB_2017", "OlmMR_2017",
          "KosticAD_2015", "HMP_2019_ibdmdb", "FerrettiP_2018", "YassourM_2018",
          "LiSS_2016", "HeQ_2017")
cat("\nNot in cMD:", setdiff(want, sm$study_name), "\n")

## Columns that could carry ground-truth annotations
cat("\nRelevant columns:\n")
print(grep("feed|born|deliver|site|anti|disease|treatment",
           names(sm), value = TRUE, ignore.case = TRUE))

cols <- c("antibiotics_current_use", "antibiotics_family", "treatment",
          "neonatal_feeding_method", "feeding_practice",
          "neonatal_delivery_procedure", "disease", "body_site",
          "body_site_details", "body_subsite", "days_from_first_collection")
for (s in intersect(want, sm$study_name)) {
    d <- sm[sm$study_name == s, ]
    cat("\n==", s, "n =", nrow(d), "\n")
    for (cn in cols) {
        tab <- table(d[[cn]], useNA = "no")
        if (length(tab) && length(tab) < 15)
            cat("  ", cn, ":", paste(names(tab), tab, sep = "=", collapse = "; "), "\n")
    }
}

## Infant feeding: feeding_practice is nearly empty; neonatal_feeding_method is used
cat("\nStudies with non-missing feeding_practice:\n")
print(table(sm$study_name[!is.na(sm$feeding_practice)]))
cat("\nneonatal_feeding_method by study:\n")
d <- sm[!is.na(sm$neonatal_feeding_method), ]
print(table(d$study_name, d$neonatal_feeding_method))

## Disease labels with culture- or clinic-based expectations
cat("\nStudies with C. difficile, BV, periodontitis, CF, H. pylori or UTI labels:\n")
d <- sm[!is.na(sm$disease) &
        grepl("difficile|vaginosis|pylori|periodont|cystic|urinary", sm$disease,
              ignore.case = TRUE), ]
print(table(d$study_name))

## Skin: which studies have skin samples, and is a subsite annotated?
cat("\nSkin samples, body_site_details by study:\n")
d <- sm[sm$body_site %in% "skin epidermis", ]
print(table(d$study_name, d$body_site_details, useNA = "ifany"))

cat("\n")
sessionInfo()
