-- From the VS Code terminal: duckdb -bail celiac.duckdb < sql/fetch.sql
-- ChEMBL source for BindingDB entry 50023280 (PubMed 39708924).

INSTALL httpfs;
LOAD httpfs;

-- ChEMBL accepts GET but rejects the metadata request DuckDB normally uses.
SET force_download = true;

BEGIN TRANSACTION;

CREATE TEMP TABLE tg2_response AS
SELECT *
FROM read_json_auto(
    'https://www.ebi.ac.uk/chembl/api/data/activity.json?document_chembl_id=CHEMBL6114950&target_chembl_id=CHEMBL2730&standard_type=Ki&limit=100'
);

SELECT CASE
    WHEN count(*) = 1
        AND max(page_meta.total_count) > 0
        AND max(len(activities)) = max(page_meta.total_count)
    THEN 'Complete ChEMBL response'
    ELSE error('Expected one nonempty page containing all TG2 Ki records')
END AS import_check
FROM tg2_response;

CREATE OR REPLACE TABLE tg2_measurements AS
SELECT unnest(activity)
FROM (
    SELECT unnest(activities) AS activity
    FROM tg2_response
);

DROP TABLE tg2_response;

COMMIT;
RESET force_download;

SELECT count(*) AS imported_measurements FROM tg2_measurements;
