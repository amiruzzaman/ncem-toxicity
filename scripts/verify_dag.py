"""Verify a published toxicity DAG against its evidence, source snapshot, and optional rebuild."""
import argparse
import hashlib
import json
import platform
import sqlite3
import sys
from collections import Counter
from contextlib import closing
from decimal import Decimal, InvalidOperation, localcontext
from itertools import groupby, zip_longest
from operator import itemgetter
from pathlib import Path
from statistics import median
from tempfile import NamedTemporaryFile, TemporaryDirectory

import networkx as nx

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts import build_dag as dag
from scripts.download_toxcast import fingerprint
from scripts.import_toxcast import clean, csv_rows

DEFAULT_TARGET_MAP = Path(__file__).resolve().parents[1] / "tox21_target_map.json"
CSV_FILES = ("dag_nodes.csv", "dag_edges.csv")
COUNTS = ("active_count", "inactive_count", "non_interpretable_count", "total_observations")
CHECK_FIELDS = ("edge_id", "source_id", "target_id", "edge_type", "sources", "consensus_status",
                "has_flags", *COUNTS, *dag.POTENCY)
# This conversion and the statistics below are independent of the builder's potency functions.
UM = {k: Decimal(v) for k, v in zip(("pM", "nM", "uM", "µM", "mM", "M"),
                                     ("1e-6", "1e-3", "1", "1", "1e3", "1e6"))}
PREFIX_RANK = {prefix: rank for rank, (_, prefixes) in dag.RANKS.items() for prefix in prefixes}


def require(condition, message):
    """Stop at the first failed check. This also works with Python optimizations enabled."""
    if not condition:
        raise ValueError(message)


def read_json(path):
    """Report a missing manifest as a validation error."""
    require(path.is_file(), f"Missing file: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def check_locks(directory, snapshot, target_map):
    """Check both manifests against the files that are actually on disk."""
    manifest = read_json(directory / "dag_manifest.json")
    source = read_json(snapshot / "toxcast_import.json")
    require(manifest["schema_version"] == 1 and type(manifest["filtered_build"]) is bool,
            "Invalid DAG manifest version or filter setting")
    filter_hash = manifest["filter_chemicals_sha256"]
    require((isinstance(filter_hash, str) and len(filter_hash) == 64) if manifest["filtered_build"]
            else filter_hash is None, "Filter setting and filter hash disagree")
    require(manifest["release"] == source["release"], "Snapshot release mismatch")
    locked = {Path(k.replace("\\", "/")).as_posix(): v for k, v in source["output_sha256"].items()}
    expected = {name: locked.get(name) for name in dag.INPUTS}
    inputs = {Path(k.replace("\\", "/")).as_posix(): v for k, v in manifest["input_sha256"].items()}
    require(inputs == expected, "Snapshot manifest hash mismatch")
    for name, digest in expected.items():
        require(fingerprint(snapshot / name) == digest, f"Snapshot SHA-256 mismatch: {name}")
    require(manifest["target_map_sha256"] == fingerprint(target_map), "Target map SHA-256 mismatch")
    actual = {name: fingerprint(directory / name) for name in CSV_FILES}
    require(manifest["output_sha256"] == actual, "DAG CSV SHA-256 mismatch")
    return manifest, source


def edge_digest(source, target, kind):
    """Build the expected ID from the three fields that identify an arrow."""
    return hashlib.sha256(f"{source}|{target}|{kind}".encode()).hexdigest()


def rank_for(node_id):
    """Read the rank from the ID prefix. NetworkX will also check the actual endpoint nodes."""
    prefix = node_id.rpartition(":")[0] + ":"
    require(prefix in PREFIX_RANK, f"Unknown node prefix: {node_id}")
    return PREFIX_RANK[prefix]


def number(text):
    """Read a finite decimal. A missing or invalid number cannot contribute to potency."""
    try:
        value = Decimal(text)
    except (InvalidOperation, TypeError):
        return None
    return value if value.is_finite() else None


def check_experiment(row, potency_counts):
    """Check the edge on its own before comparing it with raw measurements."""
    key = row["edge_id"]
    a, i, other, total = (int(row[k]) for k in COUNTS)
    require(min(a, i, other) >= 0 and a + i >= 1 and a + i + other == total,
            f"Invalid experimental counts: {key}")
    status = "conflict" if a and i else ("active" if a else "inactive")
    require(row["has_flags"] in ("0", "1") and row["consensus_status"] == status,
            f"Invalid consensus or flags: {key}")
    if status != "active" or not row["best_potency_value"]:
        require(all(row[k] == "" for k in dag.POTENCY), f"Unexpected or incomplete potency: {key}")
        if status == "active":
            potency_counts["active_edges_without_numeric_potency"] += 1
        return
    best = number(row["best_potency_value"])
    unit = clean(row["potency_unit"])
    require(best is not None and best > 0 and unit and unit.lower() != "unknown"
            and row["relation"] in ("=", "<", "<="), f"Invalid best potency: {key}")
    if unit in UM:
        low, middle, activity = (number(row[k]) for k in dag.POTENCY[:3])
        require(low is not None and middle is not None and 0 < low <= middle and activity is not None,
                f"Invalid molar potency: {key}")
        potency_counts["active_edges_with_molar_um_potency"] += 1
    else:
        require(all(row[k] == "" for k in dag.POTENCY[:3]), f"Unexpected molar potency: {key}")
        potency_counts["active_edges_with_non_molar_potency"] += 1


def audit_csvs(directory, db, counts, metrics):
    """Scan once in CSV order. Save edge fields on disk for the later comparison in hash order."""
    with csv_rows(directory / CSV_FILES[0]) as (fields, rows):
        require(fields == tuple(dag.NODE_FIELDS), "Unexpected node header")
        previous = None
        for _, row in rows:
            rank = int(row["rank"])
            key = (rank, row["node_id"])
            dag.validate_node(key[1], row["node_type"], rank)
            require(previous is None or previous < key, f"Duplicate or unsorted node: {key}")
            previous = key
            counts["nodes_by_rank"][str(rank)] += 1
            counts["nodes_by_type"][row["node_type"]] += 1

    db.execute("CREATE TEMP TABLE edges (" + ",".join(CHECK_FIELDS) + ")")
    insert = "INSERT INTO edges VALUES (" + ",".join("?" for _ in CHECK_FIELDS) + ")"
    last_chemical = {}
    covered = Counter()
    with csv_rows(directory / CSV_FILES[1]) as (fields, rows):
        require(fields == dag.EDGE_FIELDS, "Unexpected edge header")
        previous = None
        for _, row in rows:
            u, v, kind = key = (row["source_id"], row["target_id"], row["edge_type"])
            require(previous is None or previous < key, f"Duplicate or unsorted edge: {key}")
            previous = key
            category = row["edge_category"]
            dag.validate_edge(category, kind, rank_for(u), rank_for(v))
            require(row["edge_id"] == edge_digest(*key), f"Invalid edge ID: {key}")
            counts["edges_by_category"][category] += 1
            counts["edges_by_type"][kind] += 1
            if category == "annotation":
                require(all(row[k] == "" for k in ("consensus_status", "has_flags", *COUNTS, *dag.POTENCY)),
                        f"Experimental fields on annotation: {key}")
            else:
                check_experiment(row, metrics)
                counts["edges_by_consensus_status"][row["consensus_status"]] += 1
                # The CSV is sorted by chemical, so we only need one previous ID per dataset.
                for dataset in row["sources"].split(";"):
                    if last_chemical.get(dataset) != u:
                        covered[dataset] += 1
                        last_chemical[dataset] = u
            db.execute(insert, tuple(row[k] for k in CHECK_FIELDS))
    # A disk-backed index checks hash uniqueness and makes the next scan sequential by ID.
    try:
        db.execute("CREATE UNIQUE INDEX temp.edge_ids ON edges(edge_id)")
    except sqlite3.IntegrityError as exc:
        raise ValueError("Duplicate CSV edge ID") from exc
    return covered


def check_group(edge, runs):
    """Recompute one edge from its distinct observations using their raw concentrations."""
    calls, sources, molar, other = Counter(), set(), [], []
    flagged = False
    for run in runs:
        require("chem:" + run["chemical_id"] == edge["source_id"] and run["assay_node_id"] == edge["target_id"],
                f"Evidence attached to wrong edge: {edge['edge_id']}")
        status = run["activity_status"]
        require(status in ("active", "inactive", "unfit", "negative_direction", "missing", "invalid"),
                f"Unexpected evidence status: {status}")
        calls[status] += 1
        sources.add(run["source_dataset"])
        flagged |= bool(clean(run["mc6_flags"]))
        if status != "active":
            continue
        raw = number(run["raw_potency_value"])
        unit = clean(run["potency_unit"])
        relation = run["relation"]
        if raw is None or raw <= 0 or not unit or unit.lower() == "unknown" or relation not in ("=", "<", "<="):
            continue
        # Scaling a decimal by a power of ten only changes its exponent.
        if unit in UM:
            parts = raw.as_tuple()
            value = Decimal((parts.sign, parts.digits, parts.exponent + UM[unit].as_tuple().exponent))
            bucket = molar
        else:
            value, bucket = raw, other
        bucket.append((value, run["screen"], run["result_id"], raw, unit, run["potency_type"], relation))
    a, i = calls["active"], calls["inactive"]
    status = "conflict" if a and i else ("active" if a else "inactive")
    expected = (a, i, calls.total() - a - i, calls.total())
    require((a or i) and tuple(int(edge[k]) for k in COUNTS) == expected
            and edge["consensus_status"] == status and edge["has_flags"] == str(int(flagged))
            and edge["sources"] == ";".join(sorted(sources)), f"Evidence counts, flags or calls disagree: {edge['edge_id']}")
    if status != "active":
        return
    if molar:
        best = min(molar)
        values = [r[0] for r in molar]
        with localcontext() as ctx:
            ctx.prec = max(ctx.prec, max(v.adjusted() for v in values) -
                           min(v.as_tuple().exponent for v in values) + 3)
            middle = median(values)
        activity = (Decimal(6) - best[0].log10()).quantize(Decimal("0.000001"))
        require(tuple(number(edge[k]) for k in dag.POTENCY[:3]) == (best[0], middle, activity),
                f"Evidence molar potency disagrees: {edge['edge_id']}")
    elif other and len({r[4] for r in other}) == 1:
        best = min(other)
    else:
        require(all(edge[k] == "" for k in dag.POTENCY), f"Unsupported edge potency: {edge['edge_id']}")
        return
    require((number(edge["best_potency_value"]), edge["potency_unit"], edge["potency_type"], edge["relation"])
            == best[3:], f"Evidence best potency disagrees: {edge['edge_id']}")


def reconcile_evidence(db, counts):
    """Match the two sorted streams. An extra edge in either stream is a failed check."""
    distinct = Counter()
    for dataset, screen, status, duplicate, n in db.execute("""
            SELECT source_dataset,screen,activity_status,is_duplicate_result,COUNT(*) FROM obs.observations
            GROUP BY source_dataset,screen,activity_status,is_duplicate_result"""):
        require(duplicate in (0, 1), "Invalid duplicate flag")
        counts["evidence_by_dataset"][dataset] += n
        counts["evidence_by_screen"][screen] += n
        counts["evidence_by_status"][status] += n
        if not duplicate:
            distinct[screen, status] += n
    bad_null = db.execute("""
        SELECT chemical_id FROM obs.observations WHERE chemical_id <> ''
        GROUP BY chemical_id,assay_node_id HAVING MAX(edge_id IS NULL)
        AND MAX(activity_status IN ('active','inactive')) LIMIT 1""").fetchone()
    require(bad_null is None, "Missing edge ID on evidence for an interpretable pair")
    bad_repeat = db.execute("""
        SELECT 1 FROM obs.observations d WHERE d.is_duplicate_result=1 AND d.edge_id IS NOT NULL
        AND NOT EXISTS (SELECT 1 FROM obs.observations r WHERE r.source_dataset=d.source_dataset
          AND r.screen=d.screen AND r.result_id=d.result_id AND r.is_duplicate_result=0
          AND r.chemical_id=d.chemical_id AND r.assay_node_id=d.assay_node_id AND r.edge_id=d.edge_id)
        LIMIT 1""").fetchone()
    require(bad_repeat is None, "Unmatched edge ID on duplicate evidence")
    # Scan the large evidence file in storage order and let SQLite sort on disk.
    rows = db.execute("""SELECT edge_id,chemical_id,assay_node_id,source_dataset,screen,result_id,
        activity_status,mc6_flags,raw_potency_value,potency_unit,potency_type,relation
        FROM obs.observations NOT INDEXED WHERE edge_id IS NOT NULL AND is_duplicate_result=0 ORDER BY edge_id""")
    edges = db.execute("SELECT * FROM edges WHERE edge_type IN ('TESTED_IN','REPORTED_TOXICITY') ORDER BY edge_id")
    for edge, group in zip_longest(edges, groupby(rows, itemgetter("edge_id"))):
        require(edge is not None and group is not None and edge["edge_id"] == group[0],
                "Experimental edge missing from CSV or SQLite")
        check_group(edge, group[1])
    return distinct


def reachability(graph):
    """Remember which ranks each assay can reach. Reuse that answer for every chemical."""
    downstream = {}
    tally = [{f"rank_{r}": 0 for r in range(2, 6)} for _ in range(2)]
    for u in reversed(list(nx.topological_sort(graph))):
        rank = graph.nodes[u]["rank"]
        if rank > 1:
            ranks = {rank}
            for v, attrs in graph[u].items():
                if attrs["edge_category"] == "annotation":
                    ranks.update(downstream[v])
            downstream[u] = ranks
            continue
        tested, active = set(), set()
        for v, attrs in graph[u].items():
            if attrs["edge_type"] == "TESTED_IN":
                tested.update(downstream[v])
                if attrs["consensus_status"] == "active":
                    active.update(downstream[v])
        for totals, hit in zip(tally, (tested, active)):
            for r in hit:
                totals[f"rank_{r}"] += 1
    return tally


def check_trace(path, graph, db):
    """Follow the benchmark from its MC source record through the assay to its gene."""
    trace = read_json(path)
    r = trace["observation"]
    u, v, w = "chem:" + r["chemical_id"], "toxcast:aeid:" + trace["assay"]["aeid"], "ncbigene:6554"
    require(r["aeid"] == trace["assay"]["aeid"] and r["m5id"] == r["result_id"] == "13523676"
            and any(t["target_type"] == "entrez_gene_id" and t["target_id"] == "6554" and t["name"] == "SLC10A1"
                    for t in trace["target_annotations"]), "Unexpected benchmark trace")
    require(graph.has_edge(u, v) and graph.has_edge(v, w) and graph.nodes[w]["label"] == "SLC10A1"
            and graph[v][w]["edge_type"] == "TARGETS", "Missing benchmark annotation")
    e = graph[u][v]
    require(e["edge_type"] == "TESTED_IN" and e["consensus_status"] == "active"
            and e["min_potency_um"] == 50 and e["has_flags"], "Benchmark edge mismatch")
    fields = ("activity_status", "raw_potency_value", "potency_unit", "mc6_flags", "spid", "raw_hitcall",
              "source_release", "source_file", "source_sheet", "source_row_number", "source_sha256")
    expected = (r["activity_status"], r["ac50"], r["potency_unit"], r["mc6_flags"], r["spid"],
                r["hitc"], r["source_release"], r["source_file"], r["source_sheet"],
                int(r["source_row_number"]), r["source_sha256"])
    result = db.execute("SELECT " + ",".join(fields) + """ FROM obs.observations WHERE source_dataset='ToxCast'
        AND screen='mc' AND result_id=? AND chemical_id=? AND assay_node_id=? AND edge_id=? AND is_duplicate_result=0""",
                        (r["m5id"], r["chemical_id"], v, edge_digest(u, v, "TESTED_IN"))).fetchall()
    require([tuple(row) for row in result] == [expected] and expected[0] == "active"
            and number(expected[1]) == 50 and expected[2] == "uM" and clean(expected[3]), "Benchmark evidence mismatch")


def check_snapshot(snapshot, source, counts, covered, distinct, graph):
    """Compare independently counted graph coverage with the upstream release totals."""
    m = source["metrics"]
    ranks = counts["nodes_by_rank"]
    checks = (
        (ranks["1"], m["expanded_catalog_covered_after"], "chemical coverage"),
        (covered["Tox21"], m["baseline_with_tox21"], "Tox21 coverage"),
        (covered["ToxCast"], m["toxcast_interpretable_chemicals"], "ToxCast coverage"),
        (ranks["2"], m["assay_endpoints_documented"] + m["assay_endpoints_missing_annotations"] + 12, "assays"),
        (sum(ranks[str(r)] for r in (3, 4, 5)), m["mapped_targets"], "targets"),
        (counts["edges_by_category"]["annotation"], m["assay_target_links"] + 12, "annotations"))
    for actual, expected, label in checks:
        require(actual == expected, f"Snapshot {label}: {actual} != {expected}")
    require("toxcast:aeid:1394" in graph and "aopwiki:ke:1394" in graph, "Missing distinct assay/key event 1394")
    tables = {t["output"]: t["rows"] for t in source["tables"]}
    with csv_rows(snapshot / dag.OBSERVATIONS["tox21"]) as (_, rows):
        tables[dag.OBSERVATIONS["tox21"]] = sum(1 for _ in rows)
    for screen, filename in dag.OBSERVATIONS.items():
        require(counts["evidence_by_screen"][screen] == tables[filename], f"Source row count mismatch: {screen}")
    for screen in ("mc", "sc"):
        for status in ("active", "inactive", "negative_direction", "unfit", "missing", "invalid"):
            metric = f"{screen}_{status}_results"
            require(distinct[screen, status] == m.get(metric, 0), f"Source result count mismatch: {metric}")


def validate_dag(dag_dir, snapshot_dir, target_map_path=DEFAULT_TARGET_MAP):
    """Run the independent checks and return a report only when all applicable checks pass."""
    directory, snapshot, target_map = map(Path, (dag_dir, snapshot_dir, target_map_path))
    manifest, source = check_locks(directory, snapshot, target_map)
    counts = {k: Counter() for k in ("nodes_by_rank", "nodes_by_type", "edges_by_type", "edges_by_category",
              "edges_by_consensus_status", "evidence_by_dataset", "evidence_by_screen", "evidence_by_status")}
    potency = dict.fromkeys(("active_edges_with_molar_um_potency", "active_edges_with_non_molar_potency",
                             "active_edges_without_numeric_potency"), 0)
    with TemporaryDirectory(prefix=".verify-dag-") as tmp, closing(sqlite3.connect(
            (Path(tmp) / "audit.sqlite").as_uri(), uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA temp_store=FILE")
        db.execute("PRAGMA temp.cache_size=-65536")
        db.execute("ATTACH DATABASE ? AS obs", ((directory / "dag_evidence.sqlite").resolve().as_uri() + "?mode=ro",))
        print("Auditing graph CSVs and source hashes", flush=True)
        covered = audit_csvs(directory, db, counts, potency)
        print("Reconciling every experimental edge with SQLite", flush=True)
        distinct = reconcile_evidence(db, counts)
        require(dict(manifest["counts"]) == {k: dict(v) for k, v in counts.items()}, "Manifest count mismatch")
        print("Checking compact graph topology and reachability", flush=True)
        graph = dag.load_dag_networkx(directory, compact=True)
        require(graph.number_of_nodes() == counts["nodes_by_rank"].total()
                and graph.number_of_edges() == counts["edges_by_type"].total(), "Graph size mismatch")
        require(nx.is_directed_acyclic_graph(graph) and all(graph.nodes[u]["rank"] < graph.nodes[v]["rank"]
                for u, v in graph.edges), "Cycle or backward edge")
        full = not manifest["filtered_build"]
        trace = full and (snapshot / "trace_example.json").exists()
        if full:
            check_snapshot(snapshot, source, counts, covered, distinct, graph)
        if trace:
            check_trace(snapshot / "trace_example.json", graph, db)
        tested, active = reachability(graph)
    metrics = dict(**counts, **potency, nodes=graph.number_of_nodes(), edges=graph.number_of_edges(),
                   evidence_rows=counts["evidence_by_screen"].total(), distinct_results=sum(distinct.values()),
                   tested_chemical_reachability=tested, active_chemical_reachability=active)
    return dict(release=manifest["release"], filtered_build=not full, python_version=platform.python_version(),
                networkx_version=nx.__version__, manifest_hashes_verified=True, csv_schema_and_order_verified=True,
                compact_dag_topology_verified=True, evidence_and_counts_reconciled=True,
                snapshot_metrics_verified=full, benchmark_trace_verified=trace, full_rerun_csv_byte_identical=False,
                implementation_sha256={"build_dag.py": fingerprint(Path(dag.__file__)),
                                       "verify_dag.py": fingerprint(Path(__file__)),
                                       "tox21_target_map.json": fingerprint(target_map)},
                independent_dag_metrics=metrics)


def run(dag_dir, snapshot_dir, target_map=DEFAULT_TARGET_MAP, compare=None, report=None):
    """Optionally compare a second build and publish the certificate outside the input directories."""
    directory = Path(dag_dir)
    if report is not None:
        report = Path(report).resolve()
        protected = [Path(p).resolve() for p in (dag_dir, snapshot_dir, compare) if p is not None]
        require(all(not report.is_relative_to(p) for p in protected), "Report must be outside the input directories")
    result = validate_dag(directory, snapshot_dir, target_map)
    if compare is not None:
        compare = Path(compare)
        require(compare.resolve() != directory.resolve(), "Comparison requires a second build")
        for name in ("dag_manifest.json", *CSV_FILES):
            require(fingerprint(directory / name) == fingerprint(compare / name), f"Rebuild differs: {name}")
        result["full_rerun_csv_byte_identical"] = True
    if report is not None:
        report.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=report.parent, delete=False) as tmp:
            path = Path(tmp.name)
        try:
            path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            path.replace(report)
        finally:
            path.unlink(missing_ok=True)
    return result


def main():
    """Read the paths, run verification, and print the certificate."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dag", type=Path, required=True)
    parser.add_argument("--snapshot", type=Path, required=True)
    parser.add_argument("--target-map", type=Path, default=DEFAULT_TARGET_MAP)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    try:
        result = run(args.dag, args.snapshot, args.target_map, args.compare, args.report)
    except (ValueError, OSError, KeyError, sqlite3.Error) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
