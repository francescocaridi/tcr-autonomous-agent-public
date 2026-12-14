"""Print per-fold numbers of selected sequences (full outer-train selections) from c2_cv_summary.json."""
import json

d = json.load(open("/workspace/results/statistics/c2_cv_summary.json"))
for v in d["n_selected"]:
    print(v, {k: x["full"] for k, x in d["n_selected"][v].items()})
    print("   inner mean up/dn:", round(sum(sum(x["inner"]) for k, x in d["n_selected"][v].items() if k.startswith("up")) / 25, 1),
          round(sum(sum(x["inner"]) for k, x in d["n_selected"][v].items() if k.startswith("dn")) / 25, 1))
print(d["recurrence_primary"], d["recurrence_other"])
print("peak MB", d["peak_rss_mb"], "runtime s", d["runtime_s"])
