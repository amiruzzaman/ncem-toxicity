"""Fast DAG tests. All builds use temporary synthetic snapshots."""
import csv
import hashlib
import json
import sqlite3
import sys
import unittest
from collections import Counter
from contextlib import closing
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import networkx as nx

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts import build_dag as dag
from scripts import verify_dag as verifier
from scripts.download_toxcast import fingerprint


# Write a small input table with the column order the test asks for.
def write_csv(path, fields, records):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows(records)


# Read each output row as a dictionary so tests can check columns by name.
def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


# Make a sample ToxCast result. Each test can change just the fields it wants to check.
def cast(screen, rid, cid="A", assay="1394", hit="1", status="active", value="2", unit="uM",
         model="hill", flags=""):
    native = "m5id" if screen == "mc" else "s2id"
    row = {native: str(rid), "result_id": str(rid), "spid": "sample", "aeid": assay,
           "chemical_id": cid, "hitc": hit, "activity_status": status,
           "source_release": "fixture", "source_file": f"{screen}.csv", "source_sheet": "",
           "source_row_number": str(rid + 1), "source_sha256": "a" * 64,
           "potency_unit": unit if screen == "mc" else ""}
    if screen == "mc":
        row.update(ac50=value, modl=model, mc6_flags=flags, acc="", fitc="", bmd="", conc_unit=unit)
    return row


# Give chemical A one Tox21 result for one endpoint.
def tox21(record, endpoint, label):
    return dict(chemical_id="A", source_record_id=record, endpoint=endpoint,
                result=label, source_sha256="b" * 64, source_dataset="Tox21")


# Make a source row that links an assay to a gene, key event, or outcome.
def target(assay, kind, target_id, label="#N/A"):
    return dict(aeid=assay, target_type=kind, target_id=target_id, official_symbol=label,
                official_full_name="#N/A", ncbi_taxon_id="#N/A")


class DagTests(unittest.TestCase):
    # Give each test its own tiny snapshot. Cleanup also runs if the test fails.
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.snapshot = self.root / "snapshot"
        self.snapshot.mkdir()
        self.output = self.root / "dag"
        chemicals = [dict(chemical_id=k, dsstox_preferred_name="", standard_inchikey="",
                          representative_smiles="", identity_status="matched", dsstox_dtxsid="",
                          dsstox_casrn="") for k in ("A", "B", "C", "D")]
        chemicals[0]["dsstox_preferred_name"] = "Chemical A"
        chemicals[1]["standard_inchikey"] = "B-KEY"
        endpoints = [dict(aeid=k, assay_name="Catalog " + k, annotation_status="missing_released_annotation")
                     for k in ("1394", "2", "3", "4")]
        endpoints[0]["annotation_status"] = "documented"
        assays = [dict(aeid="1394", assay_component_endpoint_name="Reporter", assay_source_name="Tox21",
                       organism="human", tissue="", cell_short_name="cells", signal_direction="gain",
                       data_usability="1")]
        targets = [target("1394", "key_event", "1394"), target("1394", "key_event", "1771"),
                   target("1394", "aop", "1394"), target("1394", "entrez_gene_id", "367", "AR"),
                   target("1394", "key_event", "1394"), target("2", "aop", "22"),
                   target("4", "key_event", "#N/A"), target("4", "#N/A", "")]
        observations = [tox21("TOX3021", "NR-AR", "1"), tox21("TOX3021", "NR-ER", "0"),
                        tox21("TOX3022", "NR-AR", "0")]
        mc = [cast("mc", 1), cast("mc", 1), cast("mc", 2, "B", "2", flags="caution"),
              cast("mc", 3, "B", "2", model="none", status="unfit"),
              cast("mc", 4, "B", "2", hit="-1", status="negative_direction"),
              cast("mc", 5, "C", "3", model="nofit", status="unfit"),
              cast("mc", 6, "", "3"), cast("mc", 7, "C", "3", hit="", status="missing"),
              cast("mc", 8, "C", "3", hit="bad", status="invalid")]
        # The second MC row repeats the first measurement on a different line of the source file.
        mc[1]["source_row_number"] = "999"
        sc = [cast("sc", 1, hit="0", status="inactive"), cast("sc", 2, "D", "2")]
        for name, records in (
                (dag.MASTER, chemicals), (dag.ENDPOINTS, endpoints), (dag.ASSAYS, assays),
                (dag.TARGETS, targets), (dag.OBSERVATIONS["tox21"], observations),
                (dag.OBSERVATIONS["mc"], mc), (dag.OBSERVATIONS["sc"], sc)):
            self.table(name, records)
        self.lock()

    # Use the first row's keys as column names when building a test input.
    def table(self, name, records):
        write_csv(self.snapshot / name, list(records[0]), records)

    # Save the current input hashes so the builder can check this version of the test snapshot.
    def lock(self):
        # Test Windows-style relative paths even when running on POSIX.
        hashes = {".\\" + name: fingerprint(self.snapshot / name) for name in dag.INPUTS}
        (self.snapshot / "toxcast_import.json").write_text(
            json.dumps(dict(release="fixture", output_sha256=hashes)), encoding="utf-8")

    # Read the saved SQLite rows so we can compare the evidence with the graph.
    def evidence(self, query):
        with closing(sqlite3.connect(self.output / "dag_evidence.sqlite")) as db:
            return db.execute(query).fetchall()

    # Build twice from the same inputs. Check the CSVs match byte for byte and each arrow goes up in rank.
    def test_end_to_end_schema_topology_and_determinism(self):
        manifest = dag.build(self.snapshot, self.output)
        repeat = self.root / "repeat"
        dag.build(self.snapshot, repeat)
        for name in ("dag_nodes.csv", "dag_edges.csv"):
            self.assertEqual((self.output / name).read_bytes(), (repeat / name).read_bytes())
            self.assertEqual(manifest["output_sha256"][name], fingerprint(self.output / name))
        self.assertEqual(manifest, json.loads((self.output / "dag_manifest.json").read_text()))
        self.assertEqual(manifest["input_sha256"], {n: fingerprint(self.snapshot / n) for n in dag.INPUTS})
        self.assertFalse(manifest["filtered_build"])
        self.assertEqual(manifest["target_map_sha256"], fingerprint(dag.DEFAULT_TARGET_MAP))
        self.assertIsNone(manifest["filter_chemicals_sha256"])

        nodes = read_csv(self.output / "dag_nodes.csv")
        edges = read_csv(self.output / "dag_edges.csv")
        self.assertEqual(",".join(nodes[0]), "node_id,node_type,rank,label,origin_source,attributes_json")
        self.assertEqual(",".join(edges[0]), "edge_id,source_id,target_id,edge_category,edge_type,"
                         "consensus_status,min_potency_um,median_potency_um,p_activity,best_potency_value,"
                         "potency_unit,potency_type,relation,has_flags,active_count,inactive_count,"
                         "non_interpretable_count,total_observations,sources")
        node_order = [(int(n["rank"]), n["node_id"]) for n in nodes]
        # A set removes repeats. Sorting it gives the exact order we expect to see in the file.
        self.assertEqual(node_order, sorted(set(node_order)))
        edge_order = [(e["source_id"], e["target_id"], e["edge_type"]) for e in edges]
        self.assertEqual(edge_order, sorted(set(edge_order)))
        for row, key in zip(edges, edge_order):
            self.assertEqual(row["edge_id"], hashlib.sha256("|".join(key).encode()).hexdigest())
            if row["edge_category"] == "annotation":
                self.assertTrue(all(row[k] == "" for k in (*dag.POTENCY, "consensus_status", "has_flags",
                                                           "active_count", "inactive_count",
                                                           "non_interpretable_count", "total_observations")))
        counts = manifest["counts"]
        self.assertEqual(counts["nodes_by_rank"], Counter(n["rank"] for n in nodes))
        self.assertEqual(counts["nodes_by_type"], Counter(n["node_type"] for n in nodes))
        self.assertEqual(counts["edges_by_type"], Counter(e["edge_type"] for e in edges))
        self.assertEqual(counts["evidence_by_dataset"], {"ToxCast": 11, "Tox21": 3})
        self.assertEqual(counts["evidence_by_screen"], {"mc": 9, "sc": 2, "tox21": 3})
        self.assertEqual(counts["evidence_by_status"]["unfit"], 2)

        graph = dag.load_dag_networkx(self.output)
        self.assertTrue(nx.is_directed_acyclic_graph(graph))
        self.assertTrue(all(graph.nodes[u]["rank"] < graph.nodes[v]["rank"] for u, v in graph.edges))
        self.assertTrue(all(graph.nodes[u]["rank"] in (1, 2) for u, v in graph.edges))
        self.assertEqual(graph.nodes["toxcast:aeid:1394"],
                         dict(rank=2, node_type="AssayEndpoint", label="Reporter", origin_source="TOX21"))
        self.assertEqual(graph.nodes["toxcast:aeid:3"]["label"], "Catalog 3")
        self.assertEqual(graph.nodes["toxcast:aeid:3"]["origin_source"], "TOXCAST")
        self.assertIn("aopwiki:ke:1394", graph)
        self.assertIn("aopwiki:aop:1394", graph)
        self.assertIn("toxcast:aeid:4", graph)
        self.assertFalse(any("#N/A" in key for key in graph))
        self.assertEqual(graph.nodes["chem:B"]["label"], "B-KEY")
        self.assertEqual(graph.nodes["chem:D"]["label"], "D")
        self.assertEqual(graph.nodes["aopwiki:ke:1771"]["label"],
                         "Mitochondrial membrane potential disruption / cytotoxicity")
        self.assertEqual(graph["chem:B"]["toxcast:aeid:2"],
                         dict(edge_type="TESTED_IN", edge_category="experimental", consensus_status="active",
                              min_potency_um=2.0, has_flags=True))
        full = dag.load_dag_networkx(self.output, compact=False)
        self.assertEqual(full.nodes.keys(), graph.nodes.keys())
        self.assertEqual(full.edges.keys(), graph.edges.keys())
        self.assertEqual(full.nodes["chem:A"]["attributes_json"]["identity_status"], "matched")
        self.assertEqual(full["tox21:assay:SR-MMP"]["aopwiki:ke:1771"]["sources"], "curated_tox21_doc")
        self.assertEqual(full["toxcast:aeid:1394"]["aopwiki:ke:1771"]["sources"], "ToxCast")

    # Chemical A has two copies of an active MC result and one inactive SC result. That gives three rows, one conflict edge.
    def test_distinct_consensus_and_raw_evidence(self):
        dag.build(self.snapshot, self.output)
        graph = dag.load_dag_networkx(self.output, compact=False)
        for assay in ("toxcast:aeid:1394", "tox21:assay:NR-AR"):
            edge = graph["chem:A"][assay]
            self.assertEqual((edge["consensus_status"], edge["active_count"], edge["inactive_count"],
                              edge["total_observations"]), ("conflict", "1", "1", "2"))
            self.assertTrue(all(edge[k] == "" for k in dag.POTENCY))
        inactive = graph["chem:A"]["tox21:assay:NR-ER"]
        self.assertEqual(inactive["consensus_status"], "inactive")
        self.assertTrue(all(inactive[k] == "" for k in dag.POTENCY))
        active = graph["chem:B"]["toxcast:aeid:2"]
        self.assertEqual((active["consensus_status"], active["non_interpretable_count"],
                          active["total_observations"], active["has_flags"]), ("active", "2", "3", "1"))
        self.assertNotIn("chem:C", graph)
        self.assertNotIn("chem:", graph)
        rows = self.evidence("""SELECT raw_potency_value, potency_unit, is_duplicate_result,
            source_row_number, edge_id FROM observations WHERE screen='mc' AND result_id='1'
            ORDER BY evidence_row_id""")
        digest = graph["chem:A"]["toxcast:aeid:1394"]["edge_id"]
        self.assertEqual(rows, [("2", "uM", 0, 2, digest), ("2", "uM", 1, 999, digest)])
        self.assertEqual(self.evidence("SELECT COUNT(*) FROM observations WHERE edge_id IS NULL"), [(4,)])
        self.assertEqual(self.evidence("SELECT COUNT(*) FROM observations WHERE chemical_id=''"), [(1,)])
        self.assertEqual(self.evidence("""SELECT result_id FROM observations WHERE screen='tox21'
                                         AND result_id LIKE 'TOX3021:%' ORDER BY result_id"""),
                         [("TOX3021:NR-AR",), ("TOX3021:NR-ER",)])

    # Give each chemical and assay a different mix of units and check which values reach the edge.
    def test_molar_potency_and_shared_nonmolar_units(self):
        mc = []
        grids = {
            ("A", "2"): [("500", "nM"), ("5", "uM"), ("0.012", "mM")],
            ("B", "2"): [("50", ""), ("NA", "uM")],
            ("C", "2"): [("3", "CF"), ("1", "CF")],
            ("A", "3"): [("8", "mg/l"), ("4", "mg/l")],
            ("B", "3"): [("8", "mg/l"), ("1", "CF")],
            ("C", "3"): [("1.1", "uM"), ("1300", "nM")],
        }
        for (cid, assay), runs in grids.items():
            for value, unit in runs:
                mc.append(cast("mc", len(mc) + 1, cid, assay, value=value, unit=unit))
        self.table(dag.OBSERVATIONS["mc"], mc)
        self.lock()
        dag.build(self.snapshot, self.output)
        graph = dag.load_dag_networkx(self.output, compact=False)
        edge = graph["chem:A"]["toxcast:aeid:2"]
        self.assertEqual(tuple(edge[k] for k in dag.POTENCY),
                         ("0.5", "5", "6.30103", "500", "nM", "AC50", "="))
        for cid, aeid in (("B", "2"), ("B", "3")):
            self.assertTrue(all(graph["chem:" + cid]["toxcast:aeid:" + aeid][k] == "" for k in dag.POTENCY))
        for cid, aeid, value, unit in (("C", "2", "1", "CF"), ("A", "3", "4", "mg/l")):
            edge = graph["chem:" + cid]["toxcast:aeid:" + aeid]
            self.assertEqual(tuple(edge[k] for k in dag.POTENCY), ("", "", "", value, unit, "AC50", "="))
        self.assertEqual(graph["chem:C"]["toxcast:aeid:3"]["median_potency_um"], "1.2")

    # Check the conversion on its own, including missing values and bounds such as >1 uM.
    def test_normalize_units_relations_and_invalid_values(self):
        for unit, expected in (("pM", "0.000001"), ("nM", "0.001"), ("uM", "1"),
                               ("µM", "1"), ("mM", "1000"), ("M", "1000000")):
            for relation in ("=", "<", "<="):
                self.assertEqual(dag.normalize_molar_um("1", unit, relation), Decimal(expected))
        for unit in ("CF", "mg/l", "mg/L", "ug/mL", "mg/kg", ""):
            self.assertIsNone(dag.normalize_molar_um("1", unit))
        for value in ("NA", "", "-5", "0", "NaN", "Infinity", "invalid"):
            self.assertIsNone(dag.normalize_molar_um(value, "uM"))
        for relation in (">", ">=", "~", ""):
            self.assertIsNone(dag.normalize_molar_um("1", "uM", relation))

    # Select B and C. Both have evidence, but only B has a result that qualifies for an edge.
    def test_filtered_graph_and_evidence(self):
        path = self.root / "filter.csv"
        write_csv(path, ("chemical_id",), [{"chemical_id": k} for k in ("B", "", "B", "C")])
        manifest = dag.build(self.snapshot, self.output, filter_chemicals=path)
        self.assertTrue(manifest["filtered_build"])
        self.assertEqual(manifest["filter_chemicals_sha256"], fingerprint(path))
        graph = dag.load_dag_networkx(self.output)
        self.assertEqual(set(graph), {"chem:B", "toxcast:aeid:2", "aopwiki:aop:22"})
        self.assertEqual(self.evidence("SELECT chemical_id, COUNT(*) FROM observations GROUP BY chemical_id"),
                         [("B", 3), ("C", 3)])
        write_csv(path, ("chemical_id",), [{"chemical_id": ""}])
        empty = self.root / "empty"
        dag.build(self.snapshot, empty, filter_chemicals=path)
        self.assertEqual(len(dag.load_dag_networkx(empty)), 0)

    # Repeat the first row after 10,000 results. It should still count only once on the edge.
    def test_duplicate_across_evidence_batches(self):
        name = dag.OBSERVATIONS["mc"]
        first = cast("mc", 1, "B", "2", flags="caution")
        records = [first] + [cast("mc", i, "B", "2") for i in range(2, 10_001)]
        records.append(first | {"source_row_number": "10002"})
        self.table(name, records)
        self.lock()
        dag.build(self.snapshot, self.output)
        self.assertEqual(self.evidence("""SELECT COUNT(*), SUM(is_duplicate_result),
                   COUNT(DISTINCT edge_id), COUNT(edge_id) FROM observations WHERE screen='mc'"""),
                         [(10_001, 1, 1, 10_001)])
        graph = dag.load_dag_networkx(self.output, compact=False)
        self.assertEqual(graph["chem:B"]["toxcast:aeid:2"]["active_count"], "10000")
        with closing(sqlite3.connect(self.output / "dag_evidence.sqlite")) as db:
            # Ask SQLite which columns each index covers. Their order matters for lookups.
            indexes = {tuple(row[2] for row in db.execute(f"PRAGMA index_info({name})"))
                       for _, name, *_ in db.execute("PRAGMA index_list(observations)")}
        self.assertEqual(indexes, {("edge_id",), ("chemical_id", "assay_node_id"),
                                   ("source_dataset", "screen", "result_id")})

    # Change an input before the build and again during a fresh build. Both changes should stop publication.
    def test_hash_checks_and_output_protection(self):
        table = self.snapshot / dag.MASTER
        original = table.read_bytes()
        table.write_bytes(original + b" ")
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch before reading"):
            dag.build(self.snapshot, self.output)
        self.assertFalse(self.output.exists())
        table.write_bytes(original)
        write_graph = dag.write_graph

        # Let the real writer finish, then change one input byte before the builder checks it again.
        def mutate_after_read(*args):
            counts = write_graph(*args)
            table.write_bytes(original + b" ")
            return counts

        with patch.object(dag, "write_graph", side_effect=mutate_after_read):
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch after staging"):
                dag.build(self.snapshot, self.output)
        self.assertFalse(self.output.exists())
        self.assertEqual(list(self.root.glob(".dag-*")), [])
        with self.assertRaisesRegex(ValueError, "outside"):
            dag.build(self.snapshot, self.snapshot / "nested")
        self.output.mkdir()
        with self.assertRaises(FileExistsError):
            dag.build(self.snapshot, self.output)

    # Change one field at a time to check that inconsistent copies and bad activity labels raise errors.
    def test_reject_conflicting_duplicates_and_invalid_labels(self):
        mc_name = dag.OBSERVATIONS["mc"]
        rows = read_csv(self.snapshot / mc_name)
        for column, value in (("acc", "4"), ("ac50", "3"), ("spid", "other"), ("mc6_flags", "flag")):
            changed = rows.copy()
            changed[1] = changed[1] | {column: value}
            self.table(mc_name, changed)
            self.lock()
            with self.subTest(column=column), self.assertRaisesRegex(ValueError, "Conflicting values"):
                dag.build(self.snapshot, self.output)
            self.assertFalse(self.output.exists())
        rows[-1]["activity_status"] = "active"
        self.table(mc_name, rows)
        self.lock()
        with self.assertRaisesRegex(ValueError, "activity_status mismatch"):
            dag.build(self.snapshot, self.output)
        self.table(dag.OBSERVATIONS["tox21"], [tox21("T", "NR-AR", "conflict")])
        self.lock()
        with self.assertRaisesRegex(ValueError, "Invalid Tox21"):
            dag.build(self.snapshot, self.output)

    # Try the allowed ID prefixes and ranks, then deliberately mix them up to check the rules.
    def test_validation_helpers(self):
        for rank, node_type, key in ((2, "AssayEndpoint", "chembl:assay:123"),
                                     (3, "MolecularTarget", "uniprot:P12345"),
                                     (5, "ToxicityOutcome", "toxric:endpoint:example")):
            dag.validate_node(key, node_type, rank)
            with self.assertRaises(ValueError):
                dag.validate_node(key, node_type, 1)
        for key in ("ncbigene:", "ncbigene:#N/A", "toxcast:aeid:367"):
            with self.assertRaises(ValueError):
                dag.validate_node(key, "MolecularTarget", 3)
        dag.validate_edge("experimental", "REPORTED_TOXICITY", 1, 5)
        for ranks in ((2, 2), (2, 1), (3, 4), (1, 3)):
            with self.assertRaises(ValueError):
                dag.validate_edge("annotation", "TARGETS", *ranks)


    def prepare_verifier_snapshot(self):
        """Give the tiny snapshot the same coverage metrics as a published release."""
        rows = read_csv(self.snapshot / dag.TARGETS)
        mapped = {(r["target_type"], r["target_id"]) for r in rows}
        for entry in json.loads(dag.DEFAULT_TARGET_MAP.read_text())["endpoints"]:
            kind = "entrez_gene_id" if entry["target_rank"] == 3 else "key_event"
            key = (kind, entry["target_node_id"].split(":")[-1])
            if key not in mapped:
                rows.append(target("4", *key, entry["official_symbol"]))
                mapped.add(key)
        self.table(dag.TARGETS, rows)
        self.lock()
        path = self.snapshot / "toxcast_import.json"
        source = json.loads(path.read_text())
        source["metrics"] = dict(expanded_catalog_covered_after=3, baseline_with_tox21=1,
            toxcast_interpretable_chemicals=3, assay_endpoints_documented=1,
            assay_endpoints_missing_annotations=3, mapped_targets=13, assay_target_links=13,
            mc_active_results=3, mc_unfit_results=2, mc_negative_direction_results=1,
            mc_invalid_results=1, mc_missing_results=1, sc_active_results=1, sc_inactive_results=1)
        source["tables"] = [dict(output=dag.OBSERVATIONS["mc"], rows=9),
                            dict(output=dag.OBSERVATIONS["sc"], rows=2)]
        path.write_text(json.dumps(source))
        dag.build(self.snapshot, self.output)

    def test_verifier_full_filtered_and_compare(self):
        """The small release has three tested chemicals and two with an active edge."""
        self.prepare_verifier_snapshot()
        repeat = self.root / "repeat"
        dag.build(self.snapshot, repeat)
        report = self.root / "reports" / "validation.json"
        result = verifier.run(self.output, self.snapshot, compare=repeat, report=report)
        self.assertEqual(result, json.loads(report.read_text()))
        self.assertTrue(result["full_rerun_csv_byte_identical"])
        self.assertTrue(result["snapshot_metrics_verified"])
        metrics = result["independent_dag_metrics"]
        self.assertEqual(metrics["tested_chemical_reachability"], dict(rank_2=3, rank_3=1, rank_4=1, rank_5=3))
        self.assertEqual(metrics["active_chemical_reachability"], dict(rank_2=2, rank_3=0, rank_4=0, rank_5=2))
        for folder in (self.output, self.snapshot, repeat):
            with self.assertRaisesRegex(ValueError, "outside"):
                verifier.run(self.output, self.snapshot, compare=repeat, report=folder / "report")
        subset = self.root / "subset"
        selection = self.root / "selection.csv"
        write_csv(selection, ["chemical_id"], [dict(chemical_id="B")])
        dag.build(self.snapshot, subset, selection)
        filtered = verifier.validate_dag(subset, self.snapshot)
        self.assertFalse(filtered["snapshot_metrics_verified"])
        self.assertEqual(filtered["independent_dag_metrics"]["evidence_rows"], 3)
        (repeat / "dag_edges.csv").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "Rebuild differs"):
            verifier.run(self.output, self.snapshot, compare=repeat)

    def test_verifier_detects_csv_hash_changes(self):
        """An extra byte in either CSV invalidates the original fingerprint."""
        self.prepare_verifier_snapshot()
        for name in verifier.CSV_FILES:
            path = self.output / name
            original = path.read_bytes()
            path.write_bytes(original + b" ")
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                verifier.validate_dag(self.output, self.snapshot)
            path.write_bytes(original)

    def test_verifier_detects_rehashed_bad_edges(self):
        """A fresh checksum cannot hide a change to counts, potency, or edge direction."""
        self.prepare_verifier_snapshot()
        path = self.output / "dag_edges.csv"
        original = read_csv(path)
        manifest_path = self.output / "dag_manifest.json"
        manifest = json.loads(manifest_path.read_text())
        for source, change, error in (
                ("chem:B", dict(active_count="2", total_observations="4"), "Evidence counts"),
                ("chem:B", dict(median_potency_um="3"), "Evidence molar potency"),
                ("chem:A", dict(best_potency_value="2"), "Unexpected or incomplete potency"),
                ("chem:B", dict(source_id="toxcast:aeid:2", target_id="chem:B"), "Invalid edge")):
            rows = [r.copy() for r in original]
            row = next(r for r in rows if r["source_id"] == source and r["target_id"].startswith("toxcast:"))
            row.update(change)
            row["edge_id"] = verifier.edge_digest(row["source_id"], row["target_id"], row["edge_type"])
            rows.sort(key=lambda r: (r["source_id"], r["target_id"], r["edge_type"]))
            write_csv(path, dag.EDGE_FIELDS, rows)
            manifest["output_sha256"][path.name] = fingerprint(path)
            manifest_path.write_text(json.dumps(manifest))
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, error):
                verifier.validate_dag(self.output, self.snapshot)

    def test_verifier_detects_sqlite_edge_changes(self):
        """Edge IDs are checked on source rows even when the CSVs are untouched."""
        self.prepare_verifier_snapshot()
        with closing(sqlite3.connect(self.output / "dag_evidence.sqlite")) as db:
            db.execute("UPDATE observations SET edge_id=NULL WHERE is_duplicate_result=1")
            db.commit()
        with self.assertRaisesRegex(ValueError, "Missing edge ID"):
            verifier.validate_dag(self.output, self.snapshot)


if __name__ == "__main__":
    unittest.main()
