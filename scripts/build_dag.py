"""Build a toxicity DAG and its SQLite evidence store from a published snapshot."""
import argparse
import csv
import hashlib
import json
import sqlite3
import sys
from collections import Counter, defaultdict
from contextlib import closing
from decimal import Decimal, InvalidOperation, localcontext
from itertools import groupby
from operator import itemgetter
from pathlib import Path
from tempfile import TemporaryDirectory

import networkx as nx

# Running this file directly? Give Python the repo root so it can find scripts.
if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.download_toxcast import fingerprint
from scripts.import_toxcast import activity_status, clean, csv_rows, identifier
from scripts.build_sorted_masterchem import TOX21_ASSAYS

DEFAULT_TARGET_MAP = Path(__file__).resolve().parents[1] / "tox21_target_map.json"
MASTER = "master_chemicals.csv"
ENDPOINTS = "toxcast_endpoints.csv"
ASSAYS = "toxcast_assays.csv"
TARGETS = "toxcast_targets.csv"
OBSERVATIONS = {"tox21": "tox21_observations.csv", "mc": "toxcast_mc_observations.csv",
                "sc": "toxcast_sc_observations.csv"}
INPUTS = (MASTER, ENDPOINTS, ASSAYS, TARGETS, *OBSERVATIONS.values())
NODE_FIELDS = "node_id node_type rank label origin_source attributes_json".split()
POTENCY = ("min_potency_um", "median_potency_um", "p_activity", "best_potency_value",
           "potency_unit", "potency_type", "relation")
EDGE_FIELDS = ("edge_id", "source_id", "target_id", "edge_category", "edge_type",
               "consensus_status", *POTENCY, "has_flags", "active_count", "inactive_count",
               "non_interpretable_count", "total_observations", "sources")
RANKS = {
    1: ("Chemical", ("chem:",)),
    2: ("AssayEndpoint", ("tox21:assay:", "toxcast:aeid:", "chembl:assay:")),
    3: ("MolecularTarget", ("ncbigene:", "uniprot:")),
    4: ("KeyEvent", ("aopwiki:ke:",)),
    5: ("ToxicityOutcome", ("aopwiki:aop:", "toxric:endpoint:")),
}
EDGE_RULES = {
    "TESTED_IN": ("experimental", 1, 2), "REPORTED_TOXICITY": ("experimental", 1, 5),
    "TARGETS": ("annotation", 2, 3), "TRIGGERS_KEY_EVENT": ("annotation", 2, 4),
    "LINKED_TO_OUTCOME": ("annotation", 2, 5),
}
TARGET_KINDS = {"entrez_gene_id": (3, "ncbigene:", "TARGETS"),
                "key_event": (4, "aopwiki:ke:", "TRIGGERS_KEY_EVENT"),
                "aop": (5, "aopwiki:aop:", "LINKED_TO_OUTCOME")}
CHEM_ATTRS = ("standard_inchikey", "representative_smiles", "identity_status",
              "dsstox_dtxsid", "dsstox_casrn")
ASSAY_ATTRS = ("organism", "tissue", "cell_short_name", "signal_direction", "data_usability")
GENE_ATTRS = ("official_symbol", "official_full_name", "ncbi_taxon_id")
MOLAR_SCALE = {k: Decimal(v) for k, v in
               (("pM", "1e-6"), ("nM", "1e-3"), ("uM", "1"), ("µM", "1"),
                ("mM", "1e3"), ("M", "1e6"))}
RELATIONS = {"=", "<", "<="}


# Keep JSON keys in a fixed order so the same data always gives the same text.
def compact_json(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True, ensure_ascii=False)


# Check that the ID fits its rank. For example, a rank 3 gene can use ncbigene:367.
def validate_node(node_id, node_type, rank):
    expected, prefixes = RANKS.get(rank, (None, ()))
    if type(rank) is int and node_type == expected and isinstance(node_id, str):
        for prefix in prefixes:
            if node_id.startswith(prefix):
                suffix = node_id[len(prefix):]
                if not clean(suffix) or any(c.isspace() or c == ":" for c in suffix):
                    break
                if prefix in ("ncbigene:", "toxcast:aeid:", "aopwiki:aop:", "aopwiki:ke:"):
                    if not (suffix.isascii() and suffix.isdecimal()):
                        break
                return
    raise ValueError(f"Invalid rank, type or node ID: {rank}, {node_type}, {node_id!r}")


# Every allowed arrow goes to a higher rank. That keeps a path from looping back.
def validate_edge(category, edge_type, source_rank, target_rank):
    if source_rank >= target_rank or EDGE_RULES.get(edge_type) != (category, source_rank, target_rank):
        raise ValueError(f"Invalid edge: {category} {edge_type} {source_rank} -> {target_rank}")


# Make one node row. Pack the extra details into a single JSON column.
def node(node_id, rank, label, origin, attrs):
    node_type = RANKS[rank][0]
    validate_node(node_id, node_type, rank)
    return dict(node_id=node_id, node_type=node_type, rank=rank, label=label,
                origin_source=origin, attributes_json=compact_json(attrs))


# Give the same arrow the same ID on every build, even if its evidence count changes.
def edge(source, target, kind, sources):
    category = EDGE_RULES[kind][0]
    digest = hashlib.sha256(f"{source}|{target}|{kind}".encode("utf-8")).hexdigest()
    return dict(edge_id=digest, source_id=source, target_id=target, edge_type=kind,
                edge_category=category, sources=sources)


# Add the assay prefix so assay 1394 and key event 1394 have different IDs.
def cast_assay(row):
    return "toxcast:aeid:" + identifier(row["aeid"])


# Build ranks 2 through 5 from the catalogs. Chemical results come in later.
def scaffold(snapshot, target_map):
    nodes = {}
    links = defaultdict(set)
    descriptions = defaultdict(list)

    # Keep one arrow per mapping and remember each source that supplied it.
    def link(assay, target, rank, kind, origin, row):
        if assay not in nodes:
            raise ValueError(f"Target mapping has unknown assay: {assay}")
        validate_edge("annotation", kind, nodes[assay]["rank"], rank)
        validate_node(target, RANKS[rank][0], rank)
        links[assay, target, kind].add(origin)
        descriptions[target].append((rank, origin, {k: clean(row.get(k)) for k in GENE_ATTRS}))

    with csv_rows(snapshot / ASSAYS) as (_, rows):
        annotations = {cast_assay(r): r for _, r in rows}
    with csv_rows(snapshot / ENDPOINTS) as (_, rows):
        for _, row in rows:
            assay = cast_assay(row)
            # Keep the catalog endpoint even when its assay details are missing.
            detail = annotations.get(assay, {})
            attrs = {k: clean(detail.get(k)) for k in ASSAY_ATTRS}
            attrs["annotation_status"] = row["annotation_status"]
            label = (clean(detail.get("assay_component_endpoint_name")) or clean(row["assay_name"])
                     or clean(detail.get("assay_name")) or assay)
            if assay in nodes:
                raise ValueError(f"Duplicate catalog endpoint: {assay}")
            nodes[assay] = node(assay, 2, label, clean(detail.get("assay_source_name")).upper()
                                or "TOXCAST", attrs)

    with csv_rows(snapshot / TARGETS) as (_, rows):
        for _, row in rows:
            kind = clean(row["target_type"])
            if not kind or not clean(row["target_id"]):
                continue
            if kind not in TARGET_KINDS:
                raise ValueError(f"Unknown ToxCast target type: {kind}")
            rank, prefix, relation = TARGET_KINDS[kind]
            link(cast_assay(row), prefix + identifier(row["target_id"]), rank, relation, "ToxCast", row)

    mapping = json.loads(target_map.read_text(encoding="utf-8"))
    if mapping["schema_version"] != 1 or mapping["mapping_source"] != "curated_tox21_doc":
        raise ValueError("Unsupported Tox21 target map")
    # Counting each name catches a repeated endpoint as well as a missing one.
    if Counter(r["tox21_endpoint"] for r in mapping["endpoints"]) != Counter(TOX21_ASSAYS):
        raise ValueError("Tox21 target map must cover each of the 12 endpoints once")
    for row in mapping["endpoints"]:
        assay = row["assay_node_id"]
        rank = row["target_rank"]
        if assay != "tox21:assay:" + row["tox21_endpoint"] or rank not in (3, 4):
            raise ValueError(f"Invalid Tox21 mapping for {assay}")
        validate_node(row["target_node_id"], row["target_node_type"], rank)
        nodes[assay] = node(assay, 2, row["tox21_endpoint"], "TOX21", {})
        link(assay, row["target_node_id"], rank, row["edge_type"], mapping["mapping_source"], row)

    for target, records in descriptions.items():
        fallback = target.rsplit(":", 1)[1]
        attrs = {}
        for key in GENE_ATTRS:
            values = {d[key] for _, _, d in records if d[key]}
            if key in ("official_symbol", "official_full_name"):
                values.discard(fallback)
            # If two names survive, take the first in text order so file order cannot pick the label.
            attrs[key] = min(values, default="")
        label = attrs["official_symbol"] or attrs["official_full_name"] or fallback
        origins = ";".join(sorted({origin for _, origin, _ in records}))
        nodes[target] = node(target, records[0][0], label, origins, attrs)
    return nodes, links


# Read a positive number from the CSV. None means this value cannot be used for potency.
def positive_decimal(value):
    try:
        number = Decimal(clean(value))
    except InvalidOperation:
        return None
    return number if number.is_finite() and number > 0 else None


def normalize_molar_um(value_str, unit_str, relation="="):
    """Convert a positive molar value or upper bound to micromolar."""
    scale = MOLAR_SCALE.get(clean(unit_str))
    number = positive_decimal(value_str)
    if scale is None or number is None or relation not in RELATIONS:
        return None
    # Keep all the input digits when changing units, even for a long decimal.
    with localcontext() as ctx:
        ctx.prec = max(ctx.prec, len(number.as_tuple().digits))
        return number * scale


# Write a plain CSV number. For example, 2.500 becomes 2.5 and 500 stays 500.
def decimal_text(number):
    text = format(number, "f")
    return text.rstrip("0").rstrip(".") if "." in text else text


# Summarize the active runs for one chemical and assay. Keep the winning run's original unit.
def potency_summary(active_runs):
    molar, other = [], []
    for run in active_runs:
        unit = clean(run["potency_unit"])
        value = positive_decimal(run["raw_potency_value"])
        relation = run["relation"]
        if not unit or unit.lower() == "unknown" or value is None or relation not in RELATIONS:
            continue
        um = normalize_molar_um(value, unit, relation)
        # For tied minima, use screen and native result ID as stable secondary keys.
        candidate = (um if um is not None else value, run["screen"], run["result_id"], run)
        (molar if um is not None else other).append(candidate)
    result = {}
    if molar:
        molar.sort(key=itemgetter(0, 1, 2))
        minimum, _, _, best = molar[0]
        # For three values both indexes pick the middle one. For four they pick the middle two.
        lo = molar[(len(molar) - 1) // 2][0]
        hi = molar[len(molar) // 2][0]
        with localcontext() as ctx:
            ctx.prec = max(ctx.prec, hi.adjusted() - min(lo.as_tuple().exponent,
                                                         hi.as_tuple().exponent) + 3)
            median = (lo + hi) / 2
        # The 6 accounts for converting micromolar to molar before taking the negative log.
        p_activity = (Decimal(6) - minimum.log10()).quantize(Decimal("0.000001"))
        result.update(min_potency_um=decimal_text(minimum), median_potency_um=decimal_text(median),
                      p_activity=decimal_text(p_activity or Decimal(0)))
    elif other and len({run["potency_unit"] for _, _, _, run in other}) == 1:
        # All usable values here share one unit, so we can compare them directly.
        best = min(other, key=itemgetter(0, 1, 2))[3]
    else:
        return result
    result.update(best_potency_value=decimal_text(positive_decimal(best["raw_potency_value"])),
                  potency_unit=best["potency_unit"], potency_type=best["potency_type"],
                  relation=best["relation"])
    return result


# Create the evidence table. During the build, seen tracks repeats and tested tracks edge IDs.
def init_evidence(db):
    # A failed build discards this staging database, so we can skip recovery writes.
    db.executescript("""
        PRAGMA journal_mode=OFF;
        PRAGMA synchronous=OFF;
        PRAGMA temp_store=FILE;
        CREATE TABLE observations (
            evidence_row_id INTEGER PRIMARY KEY, edge_id TEXT, chemical_id TEXT, assay_node_id TEXT,
            source_dataset TEXT, screen TEXT, result_id TEXT, spid TEXT, activity_status TEXT,
            raw_hitcall TEXT, raw_potency_value TEXT, potency_unit TEXT, potency_type TEXT,
            relation TEXT, mc6_flags TEXT, is_duplicate_result INTEGER, source_release TEXT,
            source_file TEXT, source_sheet TEXT, source_row_number INTEGER, source_sha256 TEXT
        );
        CREATE TEMP TABLE seen (
            screen TEXT, result_key TEXT, signature TEXT, PRIMARY KEY(screen, result_key)
        ) WITHOUT ROWID;
        CREATE TEMP TABLE tested (
            chemical_id TEXT, assay_node_id TEXT, edge_id TEXT, PRIMARY KEY(chemical_id, assay_node_id)
        ) WITHOUT ROWID;
    """)


# Return 0 for a new result or 1 for a repeat. Stop if the same ID has different measurements.
def duplicate_result(db, screen, key, signature):
    if db.execute("INSERT OR IGNORE INTO seen VALUES (?,?,?)", (screen, key, signature)).rowcount:
        return 0
    # SQLite skipped the insert because this key exists. Look up what the first row said.
    previous, = db.execute("SELECT signature FROM seen WHERE screen=? AND result_key=?",
                           (screen, key)).fetchone()
    if previous != signature:
        raise ValueError(f"Conflicting values for {screen} processing ID {key}")
    return 1


# Read one observation at a time and put each source's fields in the same order for SQLite.
def evidence_rows(db, snapshot, nodes, selected):
    for screen, filename in OBSERVATIONS.items():
        with csv_rows(snapshot / filename) as (_, rows):
            for number, row in rows:
                cid = clean(row["chemical_id"])
                if screen == "tox21":
                    assay = "tox21:assay:" + row["endpoint"]
                    call = row["result"]
                    if call not in ("0", "1") or not clean(row["source_record_id"]):
                        raise ValueError(f"Invalid Tox21 record or label at {filename}:{number}")
                    status = "active" if call == "1" else "inactive"
                    # One Tox21 record can hold several tests. Include the endpoint to tell them apart.
                    rid = f"{row['source_record_id']}:{row['endpoint']}"
                    # The Tox21 builder treats both labels of a disputed record as evidence.
                    key = compact_json([cid, rid, call])
                    duplicate = duplicate_result(db, screen, key, "")
                    dataset, spid, value, unit, kind, relation, flags = "Tox21", "", "", "", "", "", ""
                    # Tox21 supplies its input hash and record ID, but no original row number.
                    provenance = (row.get("source_release", ""), row.get("source_file", "tox21.csv"),
                                  row.get("source_sheet", ""), row.get("source_row_number") or None,
                                  row["source_sha256"])
                else:
                    assay = cast_assay(row)
                    # Multiple-concentration (MC) and single-concentration (SC) results have separate ID systems.
                    native = "m5id" if screen == "mc" else "s2id"
                    rid = identifier(row[native])
                    if not rid or rid != identifier(row["result_id"]):
                        raise ValueError(f"Invalid {native} or result_id at {filename}:{number}")
                    status = activity_status(row, screen)
                    if status != row["activity_status"]:
                        raise ValueError(f"activity_status mismatch at {filename}:{number} ({rid})")
                    dataset, spid = "ToxCast", clean(row["spid"])
                    call = row.get("hitc", row.get("hitcall", ""))
                    unit, value = clean(row["potency_unit"]), row.get("ac50", "")
                    flags = row.get("mc6_flags", "")
                    kind, relation = ("AC50", "=") if screen == "mc" else ("", "")
                    # Compare the result fields when checking a repeat. Copies can have different source row numbers.
                    core = [cid, assay, spid, status, clean(call)]
                    if screen == "mc":
                        if "conc_unit" in row and clean(row["conc_unit"]) != unit:
                            raise ValueError(f"potency_unit mismatch at {filename}:{number}")
                        core.extend(clean(row.get(k)) for k in ("ac50", "acc", "bmd", "fitc", "modl", "mc6_flags"))
                        core.append(unit)
                    duplicate = duplicate_result(db, screen, rid, compact_json(core))
                    provenance = (row["source_release"], row["source_file"], row["source_sheet"],
                                  int(row["source_row_number"]), row["source_sha256"])
                if assay not in nodes:
                    raise ValueError(f"Unknown observation assay at {filename}:{number}: {assay}")
                # Check all rows above. The filter chooses which ones to save as evidence.
                if selected is None or cid in selected:
                    yield (cid, assay, dataset, screen, rid, spid, status, call, value, unit,
                           kind, relation, flags, duplicate, *provenance)


# Write evidence in batches so the whole CSV never has to fit in memory.
def store_evidence(db, snapshot, nodes, selected):
    # SQLite assigns the row ID. The edge ID stays empty until we know which pairs get an edge.
    insert = "INSERT INTO observations VALUES (NULL,NULL," + ",".join(["?"] * 19) + ")"
    batch = []
    for record in evidence_rows(db, snapshot, nodes, selected):
        batch.append(record)
        if len(batch) == 10_000:
            db.executemany(insert, batch)
            batch.clear()
    db.executemany(insert, batch)
    db.executescript("""
        DROP TABLE seen;
        CREATE INDEX obs_pair ON observations(chemical_id, assay_node_id);
        CREATE INDEX obs_result ON observations(source_dataset, screen, result_id);
    """)


# Build one TESTED_IN edge per chemical and assay that has an active or inactive result.
def experimental_edges(db):
    query = """SELECT chemical_id, assay_node_id, source_dataset, screen, result_id, activity_status,
               raw_potency_value, potency_unit, potency_type, relation, mc6_flags
               FROM observations WHERE chemical_id <> '' AND is_duplicate_result=0
               ORDER BY chemical_id, assay_node_id"""
    # groupby reads neighboring rows. The SQL sort puts each pair's results next to each other.
    for (cid, assay), runs in groupby(db.execute(query), itemgetter("chemical_id", "assay_node_id")):
        statuses, sources, active = Counter(), set(), []
        flagged = False
        for run in runs:
            status = run["activity_status"]
            statuses[status] += 1
            sources.add(run["source_dataset"])
            flagged |= bool(clean(run["mc6_flags"]))
            if status == "active":
                active.append(run)
        a, i = statuses["active"], statuses["inactive"]
        if not (a or i):
            continue
        # One active and one inactive call make a conflict. Other statuses only add to the counts.
        consensus = "conflict" if a and i else ("active" if a else "inactive")
        record = edge("chem:" + cid, assay, "TESTED_IN", ";".join(sorted(sources)))
        record.update(consensus_status=consensus, has_flags=int(flagged), active_count=a,
                      inactive_count=i, total_observations=statuses.total(),
                      non_interpretable_count=statuses.total() - a - i)
        # Only active edges get a potency summary. The evidence table keeps the original values.
        if consensus == "active":
            record.update(potency_summary(active))
        db.execute("INSERT INTO tested VALUES (?,?,?)", (cid, assay, record["edge_id"]))
        yield record


# Write the two graph CSVs, connect evidence to its edges, and count what went into the build.
def write_graph(db, snapshot, staging, nodes, links, filtered):
    counts = {k: Counter() for k in ("nodes_by_rank", "nodes_by_type", "edges_by_category",
              "edges_by_type", "edges_by_consensus_status", "evidence_by_dataset",
              "evidence_by_screen", "evidence_by_status")}
    chemicals, assays = set(), set()
    with (staging / "dag_edges.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, EDGE_FIELDS)
        writer.writeheader()
        previous = None

        # Check each arrow before writing it. Comparing with the last key catches repeats and sorting errors.
        def write_edge(row, source_rank):
            nonlocal previous
            key = (row["source_id"], row["target_id"], row["edge_type"])
            validate_edge(row["edge_category"], key[2], source_rank, nodes[key[1]]["rank"])
            if previous is not None and previous >= key:
                raise ValueError(f"Duplicate or out-of-order edge: {key}")
            previous = key
            writer.writerow(row)
            counts["edges_by_category"][row["edge_category"]] += 1
            counts["edges_by_type"][key[2]] += 1
            if "consensus_status" in row:
                counts["edges_by_consensus_status"][row["consensus_status"]] += 1

        # All chem: source IDs sort before tox21: and toxcast: annotation sources.
        for row in experimental_edges(db):
            chemicals.add(row["source_id"])
            assays.add(row["target_id"])
            write_edge(row, 1)
        # For a filtered graph, start at assays reached by a chemical, then follow their target links.
        reachable = assays.copy()
        for (source, target, kind), origins in sorted(links.items()):
            if not filtered or source in assays:
                write_edge(edge(source, target, kind, ";".join(sorted(origins))), nodes[source]["rank"])
                reachable.add(target)

    if filtered:
        nodes = {k: nodes[k] for k in reachable}
    with csv_rows(snapshot / MASTER) as (_, rows):
        for _, row in rows:
            cid = row["chemical_id"]
            key = "chem:" + cid
            if key in chemicals:
                if key in nodes:
                    raise ValueError(f"Duplicate master chemical: {cid}")
                attrs = {k: clean(row[k]) for k in CHEM_ATTRS}
                label = clean(row["dsstox_preferred_name"]) or attrs["standard_inchikey"] or cid
                nodes[key] = node(key, 1, label, "master_chemicals", attrs)
    if chemicals.difference(nodes):
        raise ValueError("An experimental edge references a chemical outside the master")
    with (staging / "dag_nodes.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, NODE_FIELDS)
        writer.writeheader()
        for row in sorted(nodes.values(), key=itemgetter("rank", "node_id")):
            writer.writerow(row)
            counts["nodes_by_rank"][str(row["rank"])] += 1
            counts["nodes_by_type"][row["node_type"]] += 1

    # Give every row for the pair the same edge ID, including its repeats.
    # A row can still be evidence when its pair has no edge. Its edge ID stays empty.
    db.executescript("""
        UPDATE observations AS o SET edge_id=t.edge_id FROM tested AS t
        WHERE o.chemical_id=t.chemical_id AND o.assay_node_id=t.assay_node_id;
        CREATE INDEX obs_edge ON observations(edge_id);
    """)
    for dataset, screen, status, count in db.execute("""
            SELECT source_dataset, screen, activity_status, COUNT(*) FROM observations
            GROUP BY source_dataset, screen, activity_status"""):
        counts["evidence_by_dataset"][dataset] += count
        counts["evidence_by_screen"][screen] += count
        counts["evidence_by_status"][status] += count
    return counts


# Compare file contents with their saved fingerprints. Report when a mismatch was found.
def verify_hashes(expected, phase):
    for path, digest in expected.items():
        if fingerprint(path) != digest:
            raise ValueError(f"SHA-256 mismatch {phase}: {path.name}")


# Check the inputs, build in a temporary folder, then publish the finished graph.
def build(snapshot, output, filter_chemicals=None, target_map=DEFAULT_TARGET_MAP):
    snapshot, output = Path(snapshot).resolve(strict=True), Path(output)
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    output = output.resolve()
    if output.is_relative_to(snapshot):
        raise ValueError("Output must be outside the input snapshot")
    target_map = Path(target_map)
    manifest_path = snapshot / "toxcast_import.json"
    provenance = {p: fingerprint(p) for p in (manifest_path, target_map)}
    if filter_chemicals is not None:
        filter_chemicals = Path(filter_chemicals)
        provenance[filter_chemicals] = fingerprint(filter_chemicals)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    locked = {Path(k.replace("\\", "/")).as_posix(): v for k, v in manifest["output_sha256"].items()}
    if set(INPUTS).difference(locked):
        raise ValueError("Missing required snapshot hash in toxcast_import.json")
    hashes = {name: locked[name] for name in INPUTS}
    files = {snapshot / name: digest for name, digest in hashes.items()}
    verify_hashes(files, "before reading")
    # None means include all chemicals. An empty filter set means the user selected zero.
    selected = None
    if filter_chemicals is not None:
        with csv_rows(filter_chemicals) as (fields, rows):
            if "chemical_id" not in fields:
                raise ValueError("Chemical filter requires a chemical_id column")
            selected = {cid for _, r in rows if (cid := clean(r["chemical_id"]))}

    with TemporaryDirectory(prefix=".dag-", dir=output.parent) as temp:
        staging = Path(temp) / "graph"
        staging.mkdir()
        nodes, links = scaffold(snapshot, target_map)
        with closing(sqlite3.connect(staging / "dag_evidence.sqlite")) as db:
            db.row_factory = sqlite3.Row
            init_evidence(db)
            store_evidence(db, snapshot, nodes, selected)
            counts = write_graph(db, snapshot, staging, nodes, links, selected is not None)
            db.commit()
        result = dict(schema_version=1, release=manifest["release"], filtered_build=selected is not None,
                      filter_chemicals_sha256=provenance.get(filter_chemicals),
                      target_map_sha256=provenance[target_map], input_sha256=hashes,
                      output_sha256={n: fingerprint(staging / n) for n in ("dag_nodes.csv", "dag_edges.csv")},
                      counts=counts)
        (staging / "dag_manifest.json").write_text(
            json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        # A file can change while we read it. Check again before the temporary folder gets its final name.
        verify_hashes(files | provenance, "after staging")
        if output.exists() or output.is_symlink():
            raise FileExistsError(output)
        staging.rename(output)
    return result


# Read the graph CSVs into Python. Compact mode keeps the fields used most often when following edges.
def load_dag_networkx(dag_dir, compact=True) -> nx.DiGraph:
    graph = nx.DiGraph()
    with csv_rows(Path(dag_dir) / "dag_nodes.csv") as (_, rows):
        for _, row in rows:
            key, rank = row["node_id"], int(row["rank"])
            validate_node(key, row["node_type"], rank)
            if key in graph:
                raise ValueError(f"Duplicate node: {key}")
            attrs = {k: row[k] for k in ("node_type", "label", "origin_source")} | {"rank": rank}
            if not compact:
                # Merge the CSV fields with the integer rank and turn the extra JSON details into a dictionary.
                attrs = row | attrs | {"attributes_json": json.loads(row["attributes_json"])}
            graph.add_node(key, **attrs)
    with csv_rows(Path(dag_dir) / "dag_edges.csv") as (_, rows):
        for _, row in rows:
            u, v = row["source_id"], row["target_id"]
            if u not in graph or v not in graph or graph.has_edge(u, v):
                raise ValueError(f"Missing node or duplicate edge: {u} -> {v}")
            validate_edge(row["edge_category"], row["edge_type"], graph.nodes[u]["rank"], graph.nodes[v]["rank"])
            if compact:
                attrs = {k: row[k] for k in ("edge_category", "edge_type", "consensus_status")}
                attrs.update(min_potency_um=float(row["min_potency_um"]) if row["min_potency_um"] else None,
                             has_flags=row["has_flags"] == "1")
            else:
                attrs = row
            graph.add_edge(u, v, **attrs)
    return graph


# Read the command-line options, run the build, and print its counts.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", required=True, type=Path, help="Published three-source snapshot")
    parser.add_argument("--output", required=True, type=Path, help="New directory outside the snapshot")
    parser.add_argument("--filter-chemicals", type=Path, help="CSV with a chemical_id column")
    parser.add_argument("--target-map", type=Path, default=DEFAULT_TARGET_MAP, help="Curated Tox21 target map")
    args = parser.parse_args()
    try:
        result = build(args.snapshot, args.output, args.filter_chemicals, args.target_map)
    except (OSError, ValueError, csv.Error, sqlite3.Error) as exc:
        parser.error(str(exc))
    print(json.dumps(result["counts"], indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
