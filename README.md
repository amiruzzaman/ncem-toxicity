# ncem-toxicity

`ncem-toxicity` harmonizes public chemical bioactivity releases—**Tox21**, **EPA DSSTox**, and **EPA ToxCast (`invitrodb v4.3`)**—into provenance-locked CSV tables and a five-rank **Directed Acyclic Graph (DAG)**, $G = (V, E)$, for fast multi-hop toxicological pathway analysis. ChEMBL ingestion, TOXRIC benchmark integration, and the agentic natural-language retrieval engine remain upcoming phases.

```mermaid
flowchart LR
    subgraph S1["Stage 1: Pinned Source Releases"]
        T21["Tox21 Challenge CSV<br/>77,946 observations (12 assays)"]
        DSS["EPA DSSTox CCD<br/>1,246,399 chemical records"]
        TC["EPA ToxCast invitrodb v4.3<br/>4,060,981 processed MC/SC results"]
    end

    subgraph S2["Stage 2: Harmonized Snapshot (tox21_dsstox_toxcast_v4_3/)"]
        MC["master_chemicals.csv<br/>1,252,222 chemical/substance identities"]
        COMP["Observation, Assay, Endpoint<br/>& Target Companion CSVs"]
    end

    subgraph S3["Stage 3: Five-Rank Toxicity DAG (dag_v1/)"]
        GRAPH["dag_nodes.csv (14,675 vertices)<br/>dag_edges.csv (2,856,598 edges)"]
        SQL["dag_evidence.sqlite<br/>4,138,927 provenance rows"]
        NX["NetworkX DiGraph<br/>Join-free bidirectional traversal"]
    end

    T21 --> MC
    DSS --> MC
    TC --> MC
    T21 --> COMP
    DSS --> COMP
    TC --> COMP
    MC --> GRAPH
    COMP --> GRAPH
    COMP --> SQL
    GRAPH --> NX
```

---

## Five-rank toxicity DAG ($G = (V, E)$)

Relational bioassay tables require multi-table joins across millions of rows to connect chemical structures, experimental readouts, gene targets, and pathway outcomes. Stage 3 compiles the verified three-source snapshot into a **simple directed acyclic graph** stored in `dag_nodes.csv` ($V$) and `dag_edges.csv` ($E$), paired with a complete relational audit store in `dag_evidence.sqlite`.

### Vertex ranks and domain concepts

Every vertex $v \in V$ belongs to one of five strict topological ranks (`1` to `5`) and carries a mandatory namespace prefix (CURIE) to prevent identifier collisions across source tables (for example, keeping ToxCast assay endpoint `toxcast:aeid:1394` distinct from pathway key event `aopwiki:ke:1394`).

| Rank | Vertex type | Prefix(es) | `dag_v1` count | Formal definition |
| :---: | --- | --- | ---: | --- |
| **1** | `Chemical` | `chem:` | **12,348** | A harmonized chemical structure or substance (`chemical_id` from `master_chemicals.csv`) with at least one interpretable experimental edge. |
| **2** | `AssayEndpoint` | `toxcast:aeid:`<br/>`tox21:assay:`<br/>`chembl:assay:` *(reserved)* | **1,676** | A specific experimental readout (`1,664` ToxCast endpoints and `12` Tox21 assays) measuring cellular or biochemical response under a defined protocol. |
| **3** | `MolecularTarget` | `ncbigene:`<br/>`uniprot:` *(reserved)* | **575** | A specific gene, receptor, or protein targeted or measured by an assay endpoint, keyed by NCBI Entrez Gene ID. |
| **4** | `KeyEvent` | `aopwiki:ke:` | **39** | A measurable cellular or tissue-level biological change linked to an assay endpoint in the Adverse Outcome Pathway (AOP) framework. |
| **5** | `ToxicityOutcome` | `aopwiki:aop:`<br/>`toxric:endpoint:` *(reserved)* | **37** | An Adverse Outcome Pathway record or organ/organism-level toxicity endpoint. |

```mermaid
flowchart LR
    R1["Rank 1: Chemical<br/>12,348 vertices<br/>(chem:UUID)"]
    R2["Rank 2: AssayEndpoint<br/>1,676 vertices<br/>(toxcast:aeid:*, tox21:assay:*)"]
    R3["Rank 3: MolecularTarget<br/>575 vertices<br/>(ncbigene:*)"]
    R4["Rank 4: KeyEvent<br/>39 vertices<br/>(aopwiki:ke:*)"]
    R5["Rank 5: ToxicityOutcome<br/>37 vertices<br/>(aopwiki:aop:*)"]

    R1 -->|"TESTED_IN (2,854,722)<br/>active | inactive | conflict"| R2
    R2 -->|"TARGETS (1,236)"| R3
    R2 -->|"TRIGGERS_KEY_EVENT (270)"| R4
    R2 -->|"LINKED_TO_OUTCOME (370)"| R5
    R1 -.->|"REPORTED_TOXICITY (reserved)<br/>Direct benchmark outcome"| R5
```

### Structural invariants and scientific rules

- **Strict topological acyclicity:** Every directed edge $(u, v) \in E$ must satisfy $\text{rank}(u) < \text{rank}(v)$. Because rank increases strictly along every directed step, cycles are impossible by construction. Rank-skipping edges (such as `2 -> 4`, `2 -> 5`, or reserved `1 -> 5` `REPORTED_TOXICITY` links) represent source annotations directly without inventing placeholder intermediate nodes.
- **No inferred `3 -> 4 -> 5` chains:** Source target tables link genes, key events, and AOPs to the assay endpoint (`Rank 2`), not directly to one another. Co-occurrence on the same assay never generates an inferred gene-to-event or event-to-outcome edge.
- **Simple-graph consensus vs. raw provenance:** Repeated runs for the same `(Chemical, AssayEndpoint)` pair collapse into a single `TESTED_IN` summary edge: `active` (`285,628` edges), `inactive` (`2,530,133` edges), or `conflict` (`38,961` edges when active and inactive calls both occur). Non-interpretable calls (`700,445` `negative_direction` and `25,692` `unfit` results) and unresolved records stay in `dag_evidence.sqlite` (`4,138,927` total rows) and never create noisy graph edges on their own.
- **Standardized potency and unit boundaries:** On confirmed `active` edges (`consensus_status = active`), positive exact (`=`) or upper-bounded (`<`, `<=`) molar concentrations (`pM`, `nM`, `uM`/`µM`, `mM`, `M`) scale to micromolar (`min_potency_um`, `median_potency_um`, and logarithmic `p_activity = 6 - log10(min_potency_um)`). **Under comparable assay conditions, a smaller `min_potency_um` (larger `p_activity`) indicates higher potency.** Lower bounds (`>`, `>=`), `conflict` edges, and blank-unit observations leave micromolar potency blank; shared non-molar units (`CF`, `mg/l`) stay in `best_potency_value` and `potency_unit` without conversion.
- **Cross-project overlap tagging:** ToxCast re-publishes `309` Tox21-origin endpoints, which carry `origin_source = "TOX21"` on Rank 2 nodes so downstream analyses can separate overlapping screens from independent evidence.

### Verified DAG coverage and reachability

Each cell below counts distinct Rank 1 `Chemical` vertices (`12,348` total) with at least one directed path to a vertex at the target rank. **Tested reachability** traverses any `TESTED_IN` edge (`active`, `inactive`, or `conflict`); **Confirmed active reachability** restricts the `Rank 1 -> Rank 2` step to `consensus_status = active` edges before following source annotations. Reachability to Rank 5 indicates linkage to an AOP annotation through an assay, not standalone proof of an in vivo adverse outcome.

| Destination rank | Vertex class | Tested chemicals | Confirmed active chemicals |
| --- | --- | ---: | ---: |
| **Rank 2** | `AssayEndpoint` | 12,348 (100.0%) | 9,360 (75.8%) |
| **Rank 3** | `MolecularTarget` | 12,204 (98.8%) | 8,865 (71.8%) |
| **Rank 4** | `KeyEvent` | 11,383 (92.2%) | 5,989 (48.5%) |
| **Rank 5** | `ToxicityOutcome` | 9,529 (77.2%) | 5,704 (46.2%) |

Full column definitions, SQLite indexes, and ChEMBL/TOXRIC adapter specifications are documented in the [DAG schema guide](docs/dag-schema.md) and certified in [reports/dag/validation.json](reports/dag/validation.json).

---

## What is in MasterChemCSV?

The harmonized chemical catalog is `tox21_dsstox_toxcast_v4_3/master_chemicals.csv`: **1,252,222 chemical/substance entries and 27 columns**. Each row represents an internal chemical identity or a substance-only entry awaiting structure resolution. The reviewed two-source baseline remains in `tox21_key_review/master_chemicals_reviewed.csv`.

| Group | Count | Column names, in CSV order |
| --- | ---: | --- |
| Internal identity and structure | 4 | `chemical_id`, `standard_inchikey`, `representative_smiles`, `identity_status` |
| Nuclear receptor assays | 7 | `NR-AR`, `NR-AR-LBD`, `NR-AhR`, `NR-Aromatase`, `NR-ER`, `NR-ER-LBD`, `NR-PPAR-gamma` |
| Stress response assays | 5 | `SR-ARE`, `SR-ATAD5`, `SR-HSE`, `SR-MMP`, `SR-p53` |
| DSSTox names and identifiers | 5 | `dsstox_inchikey`, `dsstox_preferred_name`, `dsstox_casrn`, `dsstox_dtxsid`, `dsstox_dtxcid` |
| DSSTox formula and masses | 3 | `dsstox_molecular_formula`, `dsstox_average_mass`, `dsstox_monoisotopic_mass` |
| ToxCast coverage counts | 3 | `toxcast_mc_result_count`, `toxcast_sc_result_count`, `toxcast_endpoint_count` |

The 12 Tox21 columns use `1` for active, `0` for inactive, blank for no available result, and `conflict` for disagreement between source observations. These labels are specific to each assay. A nonstandard DSSTox InChIKey stays in `dsstox_inchikey`.

The three ToxCast columns count distinct MC results (`m5id`), SC results (`s2id`), and assay endpoints (`aeid`) linked to each chemical. MC means multiple-concentration screening; SC means single-concentration screening. **A zero count means no linked result, not an inactive or safe chemical.** Detailed measurements, units, and flags are in the companion CSVs.

---

## How the snapshot CSV files connect

The files below live inside **`tox21_dsstox_toxcast_v4_3/`**. Arrows show relational lookup keys between tables prior to DAG construction; they do not imply that every master entry has a result in every source.

```mermaid
flowchart TD
    M["master_chemicals.csv<br/>1,252,222 entries<br/>One row per internal chemical_id"]
    O["tox21_observations.csv<br/>77,946 observations<br/>Original Tox21 labels"]
    D["dsstox_records.csv<br/>1,246,399 source records<br/>Names, structures and identifiers"]
    X["toxcast_chemicals.csv<br/>Source identity crosswalk<br/>DTXSID, chid and supplied names"]
    C["toxcast_mc_observations.csv<br/>3,527,285 source rows<br/>m5id, aeid, spid, potency and flags"]
    S["toxcast_sc_observations.csv<br/>533,696 source rows<br/>s2id, aeid, spid and hit calls"]
    E["toxcast_endpoints.csv<br/>Complete endpoint catalog<br/>Marks missing annotations"]
    A["toxcast_assays.csv<br/>Released assay annotations<br/>Protocol and biological context"]
    T["toxcast_targets.csv<br/>Gene, AOP and key-event mappings<br/>target_type and target_id"]
    R["toxcast_sc_replicates.csv<br/>1,542,841 replicate/control rows"]

    M -->|chemical_id| O
    M -->|chemical_id| D
    M -->|chemical_id| X
    M -->|chemical_id| C
    M -->|chemical_id| S
    C -->|aeid| E
    S -->|aeid| E
    E -.->|aeid, when supplied| A
    E -.->|aeid, one-to-many| T
    S -.->|spid and aeid, one-to-many| R
```

| Lookup | Key | What to expect |
| --- | --- | --- |
| Master → observations, DSSTox records, or ToxCast identity crosswalk | `chemical_id` | One master entry can have many source records and results. `source_record_id` identifies an original Tox21 record. |
| ToxCast result → complete endpoint catalog → assay context | `aeid` | The catalog includes endpoints with missing annotations; available context describes the assay, organism, tissue, and response. |
| Endpoint → targets | `aeid` | Zero or more mappings. Keep `target_type` with `target_id` to distinguish genes, adverse outcome pathways (AOPs), and key events. |
| SC summary → SC1 replicates/controls | `spid` **and** `aeid` | Multiple rows; these do not add processed-result coverage. |
| Distinct ToxCast results | MC: `m5id`; SC: `s2id` | These are native processing IDs. They are not chemical IDs. |

Use left joins when preserving the chemical catalog or observations. An endpoint can map to several targets, so a join can expand the row count. **Count distinct processing IDs and chemical IDs, not joined rows.** Rows with blank `chemical_id` remain in the source tables and review queue; never match blank IDs to one another.

Seventeen endpoints lack rows in the released annotations. Their observations remain in the data; `toxcast_endpoints.csv` marks the gap and `toxcast_assay_review.csv` gives source examples. No target or protocol is inferred to fill it.

Quality information is in `toxcast_analytical_qc.csv`, `toxcast_cytotoxicity.csv`, and `quality/`; processing definitions are in `methods/`. Supplemental model outputs are under `derived/` and do not count as experimental coverage. See the [ToxCast guide](docs/toxcast-import.md) for the full output inventory and interpretation rules.

### Following two traceable examples

`trace_example.json` records a complete benchmark pathway from raw source coordinates into the DAG, while `94c966d3-e7b1-56b4-9e8c-757804e199c7` illustrates how conflicting source runs are preserved without potency fabrication:

```mermaid
flowchart LR
    subgraph EX1["Benchmark Active Trace (Cyfluthrin)"]
        C1["chem:8ee07e3b-1a7d-563e-97d9-584fc4ad38e7<br/>Cyfluthrin (DTXSID5035957)"]
        A1["toxcast:aeid:1394<br/>LTEA_HepaRG_SLC10A1"]
        G1["ncbigene:6554<br/>SLC10A1"]
        C1 -->|"TESTED_IN: active<br/>min_potency_um = 50 uM<br/>m5id = 13523676, mc6_flags = 6,9"| A1
        A1 -->|"TARGETS"| G1
    end

    subgraph EX2["Tox21 Disagreement Trace (NR-ER)"]
        C2["chem:94c966d3-e7b1-56b4-9e8c-757804e199c7"]
        A2["tox21:assay:NR-ER"]
        G2["ncbigene:2099<br/>ESR1"]
        C2 -->|"TESTED_IN: conflict<br/>TOX4994 = 1, TOX6178 = 0<br/>potency suppressed"| A2
        A2 -->|"TARGETS"| G2
    end
```

---

## Data sources and identity matching

| Input | Contribution | Import matching rule |
| --- | --- | --- |
| `tox21.csv` | Structures and binary labels for 12 endpoints. | Full Standard InChIKey generated from SMILES with RDKit; original `mol_id` retained for provenance. |
| `tox21_target_map.json` | Curated target annotations for the 12 Tox21 endpoints. | Links 11 receptor/stress endpoints to NCBI Entrez Gene IDs (`ncbigene:*`) and `SR-MMP` to `aopwiki:ke:1771`. |
| EPA `DSSToxCCDdump.csv` | Chemical identities, structures, names, formulas, and masses. | Exact full supplied InChIKey reuses an existing `chemical_id`. New keys add rows; missing keys retain provisional identities. |
| EPA `invitrodb v4.3` | ToxCast MC/SC results, assay/target annotations, quality information, and modeled supplements. | DTXSID must map unambiguously through all linked DSSTox source records. New valid DTXSIDs receive stable substance-only IDs. |

InChIKeys and DTXSIDs establish import matches; the resulting `chemical_id` links published chemical evidence. Native `chid` is an `invitrodb` identifier, not our internal ID. Names and CAS numbers are metadata, not merge keys.

Use the full DSSTox export from `DSSTox_CCD_dump_12092025_CSVs.zip`; its numbered CSVs are partitions. The two original input fingerprints are:

| Input | SHA-256 |
| --- | --- |
| `tox21.csv` | `7d7e7facd853a63e79ddce4e9c3fcb7a0d83a1c300b603031c0f2c64fbe77761` |
| `DSSToxCCDdump.csv` | `e69f56b35ce9d626810c6df2b5c79c48d0c3bb50ccde399da30687c6dd6d6a1b` |

ToxCast release URLs, sizes, and hashes are pinned in [toxcast_sources.json](toxcast_sources.json). Source background: [Tox21 Data Challenge](https://tripod.nih.gov/tox21/challenge/data.jsp) and [EPA ToxCast downloads](https://www.epa.gov/comptox-tools/exploring-toxcast-data).

---

## Repository layout

| Path | Contents |
| --- | --- |
| `scripts/` | CLI builders, importers, exporters, and independent verifiers (`build_master_tox21.py`, `import_dsstox.py`, `review_dsstox_keys.py`, `download_toxcast.py`, `import_toxcast.py`, `verify_toxcast.py`, `build_sorted_masterchem.py`, `build_dag.py`, `verify_dag.py`, `summary_tox21.py`). |
| `docs/` | Technical guides: [ToxCast v4.3 import guide](docs/toxcast-import.md) and [Toxicity DAG v1 schema guide](docs/dag-schema.md). |
| `reports/` | Versioned verification certificates: [reports/toxcast/validation.json](reports/toxcast/validation.json) and [reports/dag/validation.json](reports/dag/validation.json). |
| `requirements/` | Pinned Python package requirements (`toxcast.txt` for `openpyxl==3.1.5`; `dag.txt` for `networkx==3.5`). |
| `tests/` | Automated `unittest` suites covering header validation, DSSTox key review, ToxCast ingestion, sorted export, and DAG construction/verification. |
| `toxcast_sources.json` | SHA-256 locks, byte sizes, and URLs for EPA `invitrodb v4.3` source archives. |
| `tox21_target_map.json` | Curated biological target mappings connecting the 12 Tox21 endpoints into Ranks 3 and 4 of the DAG. |

Large downloaded archives, generated snapshot directories (`tox21_dsstox_toxcast_v4_3/`, `dag_v1/`), and local sharing briefs stay Git-ignored; code, tests, locks, dependency pins, documentation, and validation certificates remain version-controlled.

---

## Set up, build, verify, and traverse

Use Python 3.11 or later, with [RDKit](https://www.rdkit.org/docs/Install.html) for the Tox21 builder and DSSTox key review, `openpyxl==3.1.5` for ToxCast workbooks, and `networkx==3.5` for DAG construction and traversal. **Every build command requires an unused output path.**

### 1. Install dependencies

```sh
python3 -c "from rdkit import rdBase; print(rdBase.rdkitVersion)"
.venv/bin/python -m pip install -r requirements/toxcast.txt -r requirements/dag.txt
```

### 2. Build and verify the three-source CSV snapshot

Run from the repository root with `tox21.csv` and the extracted `DSSToxCCDdump.csv` in the repository root. Allow roughly 25 GB of free disk space for downloaded inputs, staging, and the published snapshot. [Detailed ToxCast rebuild guide](docs/toxcast-import.md)

```sh
python3 scripts/build_master_tox21.py tox21.csv tox21_initial
python3 scripts/import_dsstox.py tox21_initial DSSToxCCDdump.csv tox21_dsstox_complete
python3 scripts/review_dsstox_keys.py tox21_dsstox_complete tox21_key_review
.venv/bin/python scripts/download_toxcast.py --source-dir sources/toxcast/invitrodb_v4_3
.venv/bin/python scripts/import_toxcast.py --base-snapshot tox21_dsstox_complete --key-review tox21_key_review --source-dir sources/toxcast/invitrodb_v4_3 --output tox21_dsstox_toxcast_v4_3
.venv/bin/python scripts/verify_toxcast.py --snapshot tox21_dsstox_toxcast_v4_3 --reviewed-master tox21_key_review/master_chemicals_reviewed.csv
```

To export a coverage-filtered chemical table ($\ge 6$ agreeing endpoints in Tox21 or ToxCast):

```sh
.venv/bin/python scripts/build_sorted_masterchem.py --snapshot tox21_dsstox_toxcast_v4_3 --output SortedMasterChem.csv
```

### 3. Build, verify, and traverse the five-rank toxicity DAG

If `dag_v1` already exists locally, run the verification command directly or specify a fresh output directory. Pass `--filter-chemicals <csv>` to build a compact subset graph for rapid testing. [Detailed DAG schema guide](docs/dag-schema.md)

```sh
.venv/bin/python scripts/build_dag.py --snapshot tox21_dsstox_toxcast_v4_3 --output dag_v1
.venv/bin/python scripts/verify_dag.py --dag dag_v1 --snapshot tox21_dsstox_toxcast_v4_3
```

Load the compact `networkx.DiGraph` in Python to traverse downstream (`G.successors`) and upstream (`G.predecessors`) without SQL joins:

```python
from scripts.build_dag import load_dag_networkx

G = load_dag_networkx("dag_v1", compact=True)

# Upstream lookup: find all chemicals with confirmed active (< 10 uM) hits on ESR1-linked assays
esr1_assays = set(G.predecessors("ncbigene:2099"))
potent_hits = {
    chem
    for assay in esr1_assays
    for chem in G.predecessors(assay)
    if G[chem][assay]["consensus_status"] == "active"
    and G[chem][assay]["min_potency_um"] is not None
    and G[chem][assay]["min_potency_um"] < 10.0
}
print(f"Potent ESR1-active chemicals (< 10 uM): {len(potent_hits)}")
```

### 4. Run automated test suites

```sh
.venv/bin/python -m unittest -v tests.test_build_dag tests.test_build_sorted_masterchem
python3 -m unittest discover -s tests -v
```

---

## Review queues, validation certificates, and limitations

The original DSSTox import contains `93,332` missing-key review records. The reviewed baseline applied **5 locally derived keys** from explicit source SMILES, preserving internal IDs and original DSSTox keys while leaving **93,327 unresolved entries** and a **353-record priority queue** (`key_review/`). `dsstox_review.csv` is a subset of `dsstox_records.csv`, not additional chemical evidence. ToxCast identity/call issues remain in `toxcast_review.csv`, and missing endpoint annotations remain in `toxcast_assay_review.csv`. The `4,000` substance-only entries added during ToxCast import have no interpretable experimental results and receive no inferred structures.

| Verified milestone measure | Count |
| --- | ---: |
| Reviewed Tox21 + DSSTox baseline entries | 1,248,222 |
| Expanded three-source master entries | **1,252,222** |
| Original Tox21 observations (`7,829` chemicals) | 77,946 |
| Distinct ToxCast MC + SC processed results (`9,755` interpretable chemicals) | **4,060,981** |
| Baseline chemicals newly gaining interpretable coverage | **4,519** |
| Total covered chemicals / Rank 1 DAG `Chemical` vertices | **12,348 (0.9892% of baseline)** |
| Unresolved ToxCast processed results retained in audit tables | 10,415 |
| Total DAG vertices ($|V|$) across Ranks 1–5 | **14,675** |
| Total DAG directed edges ($|E|$: `2,854,722` experimental + `1,876` annotation) | **2,856,598** |
| Experimental consensus breakdown (`active` / `inactive` / `conflict`) | **285,628 / 2,530,133 / 38,961** |
| Reconciled `dag_evidence.sqlite` source rows | **4,138,927** |

Independent twin rebuilds produced byte-identical outputs for both the three-source CSV snapshot ([reports/toxcast/validation.json](reports/toxcast/validation.json)) and the five-rank toxicity DAG ([reports/dag/validation.json](reports/dag/validation.json)).

Automated validation confirms structural integrity, hash locks, acyclicity, and count reconciliation; scientific interpretation still requires researcher judgment. Assay-to-target and assay-to-AOP edges represent source annotations rather than standalone proof of organism-level harm, `mc6_flags` caution indicators remain visible on active results, and modeled supplements (`derived/` and `1000 uM` cytotoxicity defaults) remain strictly separated from experimental bioactivity coverage.
