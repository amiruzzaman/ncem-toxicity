# Toxicity DAG v1

| Plain-English concept | Graph theory in $G=(V,E)$ | Toxicology term | Schema object |
|---|---|---|---|
| One item | Vertex in $V$ | Chemical, assay, or annotation | One row in `dag_nodes.csv` |
| An arrow between items | Directed edge in $E$ | Experiment or source annotation | One row in `dag_edges.csv` |
| Level | Topological rank | Level of chemical or assay information | `rank` from 1 to 5 |
| Substance tested | Rank 1 vertex | Chemical identity | `Chemical` |
| Test readout | Rank 2 vertex | Assay endpoint | `AssayEndpoint` |
| What the assay targets | Rank 3 vertex | Molecular target | `MolecularTarget` |
| Biological change | Rank 4 vertex | Pathway key event | `KeyEvent` |
| Pathway record | Rank 5 vertex | Adverse outcome pathway (AOP) | `ToxicityOutcome` |
| One arrow per ordered pair | Simple directed graph | Summary of distinct results | `nx.DiGraph` |
| Several arrows per ordered pair | Multigraph | One could represent each measurement as an arrow | v1 keeps individual observations in SQLite |
| One step upstream or downstream | Predecessor or successor | Chemical that entered an assay, or target linked from it | `G.predecessors(v)`, `G.successors(v)` |
| Do the calls agree? | Edge attribute | Activity across distinct results | `consensus_status` |
| Lowest usable active concentration | Numeric edge attribute | A smaller concentration indicates greater potency for a comparable assay and response | `min_potency_um` |

## Node IDs and permitted arrows

A CURIE combines a prefix with a local ID. Each suffix must be present and contain no spaces, other whitespace, or colons. The four numeric prefixes below require ASCII decimal digits.

| Rank | Allowed prefixes | Numeric prefixes |
|---|---|---|
| 1 | `chem:` | None |
| 2 | `tox21:assay:`, `toxcast:aeid:`, `chembl:assay:` | `toxcast:aeid:` |
| 3 | `ncbigene:`, `uniprot:` | `ncbigene:` |
| 4 | `aopwiki:ke:` | `aopwiki:ke:` |
| 5 | `aopwiki:aop:`, `toxric:endpoint:` | `aopwiki:aop:` |

```mermaid
flowchart LR
    C["1 Chemical"] -->|TESTED_IN| A["2 AssayEndpoint"]
    C -.->|REPORTED_TOXICITY| O["5 ToxicityOutcome"]
    A -->|TARGETS| T["3 MolecularTarget"]
    A -->|TRIGGERS_KEY_EVENT| K["4 KeyEvent"]
    A -->|LINKED_TO_OUTCOME| O
```

Every arrow must satisfy `rank(source) < rank(target)`. Following arrows always increases the rank. A path therefore cannot return to its starting node. The dashed arrow is valid in the schema and reserved for future data.

The builder copies direct assay mappings from the source tables. Two annotations on one assay give two outgoing arrows. A rank 3 → 4 → 5 chain would require independent evidence for each step. The prefix also keeps assay `toxcast:aeid:1394` separate from event `aopwiki:ke:1394`.

## Node CSV

| Column, in file order | Meaning |
|---|---|
| `node_id` | Unique prefixed ID |
| `node_type` | One of the five types above |
| `rank` | Integer level |
| `label` | Display name. A chemical uses its preferred name, then its InChIKey, then its ID. |
| `origin_source` | Origin of the node. Multiple target sources use a semicolon separator. |
| `attributes_json` | Extra fields in a JSON object, such as chemical identifiers, assay tissue, or gene symbol |

The file sorts nodes by rank and ID. The full build keeps the assay and target catalogs. It includes chemicals that have an experimental edge. The filtered build keeps the downstream nodes that the selected chemicals can reach.

## Edge CSV

| Column, in file order | Meaning |
|---|---|
| `edge_id` | SHA-256 of the UTF-8 text `source_id\|target_id\|edge_type` with literal pipe separators |
| `source_id` | Node at the start of the arrow |
| `target_id` | Node at the end of the arrow |
| `edge_category` | `experimental` or `annotation` |
| `edge_type` | Relationship shown on the arrow in the diagram |
| `consensus_status` | Combined activity call for the pair |
| `min_potency_um` | Lowest usable active molar value, in micromolar |
| `median_potency_um` | Middle active molar value after sorting. For an even count, use the mean of the two middle values. |
| `p_activity` | Logarithmic potency from the minimum |
| `best_potency_value` | Selected active value in its source unit |
| `potency_unit` | Unit of the selected value |
| `potency_type` | Measurement type, such as `AC50` |
| `relation` | Comparison operator for the selected value |
| `has_flags` | 1 if any distinct result in the pair has MC flags, else 0 |
| `active_count` | Distinct active results |
| `inactive_count` | Distinct inactive results |
| `non_interpretable_count` | Distinct results with other calls |
| `total_observations` | Sum of the three distinct-result counts |
| `sources` | Sorted source names separated by semicolons |

Edges sort by source ID, target ID, and edge type. Annotation edges leave the experimental fields blank. For each chemical and assay, the builder combines distinct results across screens. Active calls alone give `active`. Inactive calls alone give `inactive`. At least one of each gives `conflict`. Other statuses do not vote. For example, one active MC call and one inactive SC call give a single conflict edge. All seven potency fields stay blank on that edge because the calls disagree. Inactive edges also leave potency blank.

ToxCast supplies 309 endpoints with `origin_source = "TOX21"`. Use this tag when counting evidence across projects. The ToxCast dataset name alone cannot establish that a result is independent of Tox21.

## SQLite evidence

The `observations` table contains 4,138,927 rows in the full build. It keeps source rows with blank chemical IDs and calls of `unfit`, `negative_direction`, `missing`, or `invalid`. Such rows preserve the audit trail. They cannot create an edge by themselves. A non-interpretable row can share the edge ID of an interpretable result for the same pair.

| Column, in table order | Meaning |
|---|---|
| `evidence_row_id` | Integer primary key for one stored row |
| `edge_id` | Related experimental edge. SQL NULL means the pair has no edge. |
| `chemical_id` | Internal chemical ID without the graph prefix |
| `assay_node_id` | Prefixed assay ID |
| `source_dataset` | Tox21 or ToxCast |
| `screen` | `tox21`, multiple-concentration `mc`, or single-concentration `sc` |
| `result_id` | MC `m5id`, SC `s2id`, or Tox21 record ID plus endpoint |
| `spid` | Supplied sample ID |
| `activity_status` | Call for this result |
| `raw_hitcall` | Source activity value |
| `raw_potency_value` | Original potency text |
| `potency_unit` | Source unit |
| `potency_type` | Type of potency measurement |
| `relation` | Operator for the measurement |
| `mc6_flags` | Source warnings for the MC result |
| `is_duplicate_result` | 1 for a repeat. The edge counts the first occurrence. |
| `source_release` | Source release when available |
| `source_file` | Original filename |
| `source_sheet` | Workbook sheet when applicable |
| `source_row_number` | Source row number when available |
| `source_sha256` | Fingerprint of the source file or its pinned archive |

## Potency rules

Use finite, positive values from active runs on active edges. Convert pM, nM, uM or µM, mM, and M to uM with factors of 0.000001, 0.001, 1, 1000, and 1000000 respectively (uM and µM share the same factor). Accept exact values (`=`) and upper bounds (`<`, `<=`). Exclude lower bounds (`>`, `>=`). Keep the relation on the selected result so an upper bound stays identifiable.

Calculate `p_activity = 6 - log10(min_potency_um)`. Round to six decimal places. For example, 500 nM gives 0.5 uM and a p_activity of 6.30103. A smaller concentration means greater potency under comparable conditions. Signal amplitude and whole-organism toxicity require separate evidence.

If no molar value qualifies, compare usable values only when they share one known unit, such as CF or mg/l. Keep the lowest value and that unit. Leave the molar fields blank. Skip missing units and values such as NA. If no value qualifies, or the remaining non-molar units differ, leave all potency fields blank.

## Future source adapters

A ChEMBL adapter can link a chemical to `chembl:assay:<id>` and map the assay to `ncbigene:<id>` or `uniprot:<acc>`. It must keep the measurement type, relation, source unit, and record locator. An active result in nM can use the existing molar conversion.

A TOXRIC adapter can link rank 1 directly to `toxric:endpoint:<slug>` with `REPORTED_TOXICITY`. Keep a dose in its native mg/kg. Each adapter needs ingestion code, source-specific interpretation rules, tests, and verification against its release before publication.

## Rebuild and verify

Run from the repository root in the project Python environment. Choose fresh output directories. The example uses new names so the published dag_v1 and its certificate stay available. For the subset command, supply a CSV with a chemical_id column.

```sh
.venv/bin/python -m pip install -r requirements/dag.txt
.venv/bin/python scripts/build_dag.py --snapshot tox21_dsstox_toxcast_v4_3 --output dag_rebuild
.venv/bin/python scripts/build_dag.py --snapshot tox21_dsstox_toxcast_v4_3 --output dag_repeat
.venv/bin/python scripts/verify_dag.py --dag dag_rebuild --snapshot tox21_dsstox_toxcast_v4_3 --compare dag_repeat --report reports/dag/recheck.json
.venv/bin/python scripts/build_dag.py --snapshot tox21_dsstox_toxcast_v4_3 --output dag_subset --filter-chemicals chemicals.csv
.venv/bin/python -m unittest -v tests.test_build_dag tests.test_build_sorted_masterchem
```

Load the compact graph to find the assays that connect the benchmark chemical to the gene. The set intersection keeps assay IDs present in both neighbor lists.

```python
from scripts.build_dag import load_dag_networkx

G = load_dag_networkx("dag_v1", compact=True)
chemical = "chem:8ee07e3b-1a7d-563e-97d9-584fc4ad38e7"
tested_assays = set(G.successors(chemical))
gene_assays = set(G.predecessors("ncbigene:6554"))
for assay in sorted(tested_assays & gene_assays):
    print(assay, G[chemical][assay]["consensus_status"])
```

## Verified full build

| Measure | Count |
|---|---:|
| Nodes | 14,675 |
| Chemicals / assays / molecular targets / key events / outcomes | 12,348 / 1,676 / 575 / 39 / 37 |
| Edges | 2,856,598 |
| Experimental / annotation edges | 2,854,722 / 1,876 |
| Active / inactive / conflict edges | 285,628 / 2,530,133 / 38,961 |
| Active edges with molar / other numeric / no numeric potency | 259,000 / 776 / 25,852 |
| Evidence rows | 4,138,927 |

Each cell below counts distinct chemicals with at least one path to the indicated rank. Tested paths accept any TESTED_IN consensus. Active paths require an active consensus on the first edge. Later edges follow source annotations. Rank 5 reachability measures access to an outcome record through the assay.

| Destination | Tested chemicals | Active chemicals |
|---|---:|---:|
| Rank 2 assay | 12,348 | 9,360 |
| Rank 3 molecular target | 12,204 | 8,865 |
| Rank 4 key event | 11,383 | 5,989 |
| Rank 5 outcome | 9,529 | 5,704 |

The independent verifier checked all experimental edges against SQLite. The twin builds produced byte-identical node CSVs, edge CSVs, and manifests. [Validation certificate](../reports/dag/validation.json)
