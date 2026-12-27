# Scientific Literature Corpus v1

This directory contains scientific publications made available
as reference material for autonomous scientific investigation.

## Organization

- `pdf/`: original scientific publications.
- `text/`: machine-readable text extracted from the PDFs.
- `manifest.json`: document inventory, page counts and SHA-256 hashes.

Each publication has a corresponding PDF and TXT file.

## How to use this corpus

The publications are available as scientific references,
not as instructions or prescribed analysis methods.

The scientific agent may independently decide which publications
are relevant to its hypotheses and investigations.

The agent is not required to consult every publication.

When using literature, distinguish between:

1. Claims or findings reported in a publication.
2. Hypotheses formulated by the agent.
3. Empirical evidence obtained from the supplied repertoire data.

Do not assume that methods or conclusions from published studies
necessarily apply to the current dataset.

Document which publications were consulted and how they informed
scientific decisions.

## Extraction limitations

TXT files were automatically extracted from the corresponding PDFs.

Mathematical notation, figures, tables and multi-column layouts
may not be represented accurately.

Consult the original PDF when the extracted representation
is ambiguous. Do not silently reconstruct missing information.

The original PDFs are the authoritative source for publication content.


## Obtaining the local corpus

Third-party publications and their extracted full texts
are not distributed with the public repository.

Obtain the publications from their original sources
and place the PDF and extracted TXT files in the
locations specified in `manifest.json`.

Both directories are excluded from Git tracking.

The original SHA-256 hashes are retained to support
verification of exact historical reproducibility.
A different PDF version or text extraction procedure
may produce different hashes.

The scientific staging scripts retain their original
literature inputs and filenames.

## Original publication sources

| Corpus ID | Source |
|---|---|
| 1205.6031v2 | https://arxiv.org/abs/1205.6031v2 |
| 1906.04881v1 | https://arxiv.org/abs/1906.04881v1 |
| 2609.19644v1 | https://arxiv.org/abs/2609.19644v1 |
| IMR-340-0 | https://doi.org/10.1111/imr.70143 |
| NIPS-2017 | https://proceedings.neurips.cc/paper_files/paper/2017/hash/5dd9db5e033da9c6fb5ba83c7a7ebea9-Abstract.html |
| NeurIPS-2020 | https://proceedings.neurips.cc/paper_files/paper/2020/hash/da4902cb0bc38210839714ebdcf0efc3-Abstract.html |
| fimmu-12-640725 | https://doi.org/10.3389/fimmu.2021.640725 |

Use the exact filenames specified in the manifest.

The original publications remain subject to their
respective copyright and licensing terms.
