# Preliminary data-contract verification (not a scientific cycle)

- metadata rows: 100; files on disk: 100; exact filename match: True
- label counts: {False: 50, True: 50}
- metadata missing values: 0
- every repertoire file has exactly one column `junction_aa`: verified header on all files
- rows per file: distinct values [np.int64(25000)]
- unique sequences per repertoire: min 24977, median 24986, max 24994
- fraction of rows that are unique: min 0.999, median 0.999, max 1.000
- junction length (AA): global min 1, global max 29
- total sequence rows: 2500000
- invalid-character sequences: 0; empty: 0; containing '*': 0
- observed amino-acid alphabet: ACDEFGHIKLMNPQRSTVWY
- characters outside the 20 standard AA: none

No label-conditioned comparison was performed during this inspection.
