-- Keyword search of OmicIDX SRA study and BioProject metadata for microbiome
-- datasets with spike-ins or absolute quantification. Run 2026-12-08 with
-- DuckDB 1.x, from this directory, after downloading:
--   curl -O https://data.omicidx.cancerdatasci.org/latest/sra_studies.parquet
--   curl -O https://data.omicidx.cancerdatasci.org/latest/bioprojects.parquet
-- (OmicIDX, Sean Davis, refreshed daily; the 2026-12-08 snapshot is also at
-- https://data.omicidx.cancerdatasci.org/v2026-12-08/.)
-- Output: hits-dedup.csv (637 BioProjects). Hits were screened by reading
-- titles and abstracts; the leads are listed in ../candidates.tsv.

CREATE TEMP TABLE t AS
SELECT accession AS acc, bioproject, title,
       coalesce(abstract, '') || ' ' || coalesce(description, '') AS txt
FROM 'sra_studies.parquet'
UNION ALL
SELECT accession, accession, title, coalesce(description, '')
FROM 'bioprojects.parquet';

CREATE TEMP TABLE hits AS
SELECT acc, bioproject, title, left(txt, 600) AS txt FROM t
WHERE regexp_matches(lower(title || ' ' || txt),
        '(spike-in|spike in|spiked|spikein|internal standard|absolute abundance|absolute quantif|quantitative microbiome profiling|microbial load|bacterial load|flow cytometr|ddpcr|digital pcr)')
  AND regexp_matches(lower(title || ' ' || txt), '(microbio|metagenom|16s|amplicon)')
  AND regexp_matches(lower(title || ' ' || txt),
        '(human|stool|fec|faec|gut|oral|saliva|vagin|skin|patient|infant|mouse|mice|intestin)');

COPY (
  SELECT bioproject, any_value(acc) AS acc, any_value(title) AS title, max(txt) AS txt
  FROM hits GROUP BY bioproject ORDER BY bioproject
) TO 'hits-dedup.csv' (HEADER);
