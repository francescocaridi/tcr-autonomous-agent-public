# Post-course DS1 cluster validation

Date: 2026-12-15
Independent follow-up after completion of the DTU Special Course.

Discovery source: V2, 320 repertoires.
Source repository commit: b98a9d6.
Frozen cluster: component 10833, 38 exact sequences.

Validation partition: original reserved 80 repertoires,
40 positive and 40 negative.

Primary endpoint: repertoire contains at least one
exact member of the frozen cluster.

Alternative hypothesis: carrier prevalence is higher
in positive repertoires.

Primary test: one-sided Fisher exact test.
Alpha: 0.05.
Number of primary tests: 1.

Report carrier counts, proportions, sample odds ratio,
conditional odds ratio and exact two-sided 95% confidence
interval for the conditional odds ratio.

Require 80 unique repertoire IDs and filenames,
no discovery overlap, and 25000 rows per repertoire.

No new sequence selection, clustering, threshold tuning,
or additional primary tests.

A positive result supports held-out association within DS1,
not proof of synthetic signal recovery or biological origin.

No historical project files will be modified.
