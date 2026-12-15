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
