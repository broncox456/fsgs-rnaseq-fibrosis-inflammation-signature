import csv
from pathlib import Path
p=Path("results/revision")
def rows(n):
 with (p/n).open(encoding="utf-8-sig") as f:return list(csv.DictReader(f,delimiter="\t"))
s=rows("summary.tsv")[0];e=rows("external_summary.tsv")[0];c=rows("case_only_cluster_quality.tsv");v=rows("case_only_feature_sensitivity.tsv")
assert int(s["cases"])==93 and int(s["controls"])==8 and int(s["DEGs"])==2402
assert int(e["FSGS"])==18 and int(e["controls"])==21 and int(e["external_available"])==1168
assert int(e["direction_concordant"])==929 and int(e["targeted_replication"])==541
assert c[0]["cluster_sizes"]=="42/51" and float(c[0]["mean_silhouette"])<.25
assert float(v[0]["ARI"])<.25
assert len(rows("case_only_stability.tsv"))==100
print("FSGS release consistency verified.")
