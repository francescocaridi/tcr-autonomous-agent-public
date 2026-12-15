# DS1 to DS8 cluster transfer

Dataset: all 908 original DS8 repertoires.

Primary feature:
Presence of at least one of the 38 frozen DS1 amino-acid sequences.

Primary test:
One-sided Fisher exact test for enrichment in label-positive repertoires.
Alpha = 0.05.

Secondary features:
1. Exact frozen sequence with TRBV7-9 and TRBJ2-7.
2. Hamming distance <= 1 from CASSLALDPTKSSYEQYF.
3. Hamming distance <= 2 from the same seed.
4. Hamming distance <= 2 with TRBV7-9 and TRBJ2-7.

Holm correction across the four secondary tests.

V/J matching allows unambiguous allele suffixes.
Sequence presence is binary at repertoire level.
Template counts are not used.

Sequence scanning is performed without using clinical labels.
Clinical subgroup and HLA analyses are exploratory.
Independence of DS1 and DS8 data sources is not established.
