import csv
import gzip
import json
from pathlib import Path
from collections import Counter

from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio

root = Path(__file__).resolve().parent
home = Path.home()
holdout = home / "tcr_airrml25_holdout_80"
discovery = home / "tcr_airrml25_discovery_320"

cluster = json.loads((root / "frozen_cluster.json").read_text())
members = set(cluster["members"])
assert cluster["comp_id"] == 10833
assert len(members) == 38

def metadata(folder):
    with gzip.open(folder / "metadata.csv.gz", "rt") as f:
        return list(csv.DictReader(f))

d = metadata(discovery)
h = metadata(holdout)

d_files = {r["filename"] for r in d}
h_files = {r["filename"] for r in h}
d_ids = {r["repertoire_id"] for r in d}
h_ids = {r["repertoire_id"] for r in h}

assert d_files == set(json.loads(
    (root / "discovery_files.json").read_text()
))
assert len(d_ids) == len(d_files) == 320
assert len(h) == len(h_ids) == len(h_files) == 80
assert not d_files & h_files
assert not d_ids & h_ids
assert Counter(r["label_positive"] for r in h) == {
    "True": 40, "False": 40
}

counts = Counter()
matched = set()
records = []

for r in h:
    with gzip.open(holdout / r["filename"], "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        assert "junction_aa" in reader.fieldnames
        seqs = [row["junction_aa"] for row in reader]

    assert len(seqs) == 25000

    hits = members.intersection(seqs)
    matched.update(hits)

    carrier = bool(hits)
    counts[(r["label_positive"], carrier)] += 1

    records.append({
        "repertoire_id": r["repertoire_id"],
        "label_positive": r["label_positive"],
        "carrier": int(carrier),
        "matched_members": len(hits)
    })

a = counts[("True", True)]
b = counts[("True", False)]
c = counts[("False", True)]
d = counts[("False", False)]

table = [[a, b], [c, d]]

test = fisher_exact(table, alternative="greater")
estimate = odds_ratio(table, kind="conditional")
ci = estimate.confidence_interval(confidence_level=0.95)

result = {
    "positive_carriers": a,
    "positive_noncarriers": b,
    "negative_carriers": c,
    "negative_noncarriers": d,
    "positive_prevalence": a / 40,
    "negative_prevalence": c / 40,
    "sample_odds_ratio": str(test.statistic),
    "conditional_odds_ratio": str(estimate.statistic),
    "exact_95ci": [str(ci.low), str(ci.high)],
    "fisher_one_sided_p": float(test.pvalue),
    "significant": bool(test.pvalue < 0.05),
    "distinct_frozen_members_recovered": len(matched)
}

with (root / "results/holdout_results.json").open("x") as f:
    json.dump(result, f, indent=2)

with (root / "results/per_repertoire.csv").open("x") as f:
    writer = csv.DictWriter(f, fieldnames=list(records[0]))
    writer.writeheader()
    writer.writerows(records)

print(json.dumps(result, indent=2))
