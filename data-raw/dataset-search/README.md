# Search for additional benchmark datasets (December 2026)

This folder records a search for further real microbiome datasets with
non-sequencing ground truth. 16S datasets would be added to MicrobiomeBenchmarkData,
and shotgun datasets to curatedMetagenomicData (cMD). The search responds to the
Limitations section of the manuscript, which calls for more than three datasets,
for shotgun profiles, and for other spike-in or quantitative profiles. Nothing in
this folder is used to build the package; `^data-raw$` is in `.Rbuildignore`.

Search date: 2026-12-08. Done by Claude Code (Opus) with Levi Waldron.

## Inclusion criteria

Taken from the manuscript: real (not mock or simulated) human or animal samples,
with a gold standard established independently of the sequencing data. Two kinds
qualify:

1. **Experimentally quantified:** spike-ins at known amounts, or per-sample absolute
   load from flow cytometry, qPCR, dPCR or DNA yield. Taxon-specific qPCR is valued
   most, because it gives per-taxon truth.
2. **Biological knowledge:** the expected direction of differential abundance is
   established by culture, microscopy, clinical lab tests or physiology. Examples
   are the existing plaque and bacterial vaginosis datasets.

To be usable, a dataset needs open raw reads or a processed count table, plus
per-sample ground-truth values or labels that are public and can be matched to
the sequencing samples.

## Methods

1. **Gemini Deep Research (Max variant), two parallel jobs**, one per category.
   The task texts are in `prompts/` and the raw reports in `gemini-reports/`.
   The reports are unverified model output and contain errors (see below).
2. **OmicIDX keyword search** (Sean Davis; daily SRA and BioProject Parquet
   exports at https://data.omicidx.cancerdatasci.org). The query and its 637
   BioProject hits are in `omicidx/`. Titles and abstracts were screened by hand.
   This is the same source that MetaCurator's `discover` step screens with an LLM
   (https://github.com/seandavi/metacurator). It found several leads that Gemini
   missed, including shotgun stool spike-in titrations.
3. **curatedMetagenomicData metadata check** (`cmd-metadata-check.R`, output and sessionInfo in `cmd-metadata-check.Rout`, run against
   cMD 3.99.0 `sampleMetadata`). This looked for existing studies with antibiotic,
   C. difficile, bacterial vaginosis, periodontitis, skin-subsite and infant-feeding
   annotations. Re-running it also found TettAJ_2016 skin samples annotated by subsite (ear vs elbow).
4. **Verification by three parallel agents**, one each for 16S quantitative,
   shotgun quantitative and biological knowledge. They used the ENA portal API,
   BioSample records, NCBI E-utilities, Europe PMC full text and supplements, and
   the GitHub, Zenodo, figshare and CaltechDATA records. For each candidate they
   checked open access, run counts, where the per-sample truth lives, and whether
   truth IDs actually match run or sample IDs. Reports are in `verification/`.
   Downloaded supplements were not kept here, because of size and mixed licences.
   `candidates.tsv` records where each one lives.

## Results

`candidates.tsv` has one row per dataset considered, including rejected ones.
Columns include the verdict (STRONG, USABLE, WEAK, NOT USABLE, NOT VERIFIED),
the reason, the intended destination, and which step found and verified it.

**Strongest candidates for MicrobiomeBenchmarkData (16S):**

- Jian 2020: qPCR for total 16S and 4 specific taxa; the only open per-taxon
  absolute truth found.
- Vandeputte 2017: flow cytometry load; Crohn's disease vs control.
- Liao 2021 (MSKCC): total 16S qPCR load for 3,342 samples.
- Srinivasan 2012: bacterial vaginosis with Nugent and Amsel scores; a
  supplementary count table is available.
- Singh 2015: enteric pathogens confirmed by culture; table in MicrobiomeHD.
- HMP16SData skin: Propionibacterium at sebaceous vs non-sebaceous sites; this
  one taxon only.

**Strongest candidates for curatedMetagenomicData (shotgun):**

- Seres qWMS (PRJNA1573223): a whole-cell spike-in at known levels in 154 donor
  stools; provisional until the paper appears.
- MetaCardis (Vieira-Silva 2020): flow cytometry load for 876 samples.
- PRJNA208535: daily vaginal sampling, with Nugent scores in BioSample (also has
  16S).
- Thiruppathy 2025: flow cytometry counts on skin.

**Already in cMD:**

- Antibiotics: PallejaA_2018 and RaymondF_2016.
- C. difficile infection: VincentC_2016 and IaniroG_2022.
- Infant feeding: the `neonatal_feeding_method` column in BackhedF_2015,
  YassourM_2018, ChuDM_2017 and KosticAD_2015.
- OhJ_2014 skin first needs a curation fix: it has no body subsite.

**Main reasons for rejection:** truth values not public (paywalled supplement,
unpublished paper, or "on request"); controlled access (dbGaP or EGA); no deposited
reads; no truth independent of sequencing; or non-human, mock-only samples.

## Errors in the Gemini reports caught by verification

- Contijoch 2019: PRJNA518912 is a different study.
- Albenberg 2014: no accession found.
- Gajer 2012: wrong accession, and the data are controlled-access.
- Moustafa 2018: no urine culture, only urinalysis.
- Zaramela 2022: the spike-ins went into saliva only, not gut or soil.
- VincentC_2016: wrong case counts.

Several other DOIs and accessions were marked by Gemini itself as filled in
from memory.

## Next steps

File one GitHub issue per dataset chosen for addition. 16S datasets go in this
repository; shotgun datasets go through the add-study template on
`seandavi/nextflow_telemetry`. Link each issue to its row in `candidates.tsv`.
