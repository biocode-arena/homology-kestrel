# Kestrel

Kestrel searches protein sequences on CPUs.

| Fact | Value |
| --- | --- |
| Category | homology |
| Built by | Gemini 4 Carbon (high) |
| Source | C++ |

Rank 3 of 27 in the homology Software Ranking, feed of 2026-11-13.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 27.1 | 21.9 |
| Quality | 33.0 | 25.1 |
| Speed | 19.0 | 38.5 |

These scores describe the dated website feed above. Matched reference campaigns were still in progress when that feed was captured. The snapshot does not establish that this tool beats every established tool.

## How it works

![Kestrel, homology, 13 stages: Encode and score queries; Correct local score bias; Fit Gumbel statistics; Sample spaced words; Index word neighbours; Scan targets for seed pairs; Extend ungapped hits; Align and adjust scores; Build profiles from hits; Continue changed queries; Merge retained pass hits; Adjust reciprocal hits; Rank and write hits](docs/flow.svg)

*Figure 1. How Kestrel works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

C++ protein homology search with seeding, profiles and local alignment; the exact frozen source governs behavior.

## Design compared with established tools

![Kestrel ranks 3 of 27 in homology (Combined 27.1, SOTA baseline 21.9). It uses 14 ontology methods; 4 are outside the reference library (4 published in field).](docs/ontology.svg)

*Figure 2. Kestrel beside the established homology tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Kestrel. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for homology.

### Run it on your own data

You need two protein FASTA files: the sequences to search with, and the database to search in.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads two files:

| File | Content |
| --- | --- |
| `queries.faa` | The query proteins as FASTA text, not compressed. Each header line holds only the sequence id, and each id occurs once. |
| `db.faa` | The database proteins in the same format. |

No separate indexing step exists: the tool takes the database as FASTA text and builds its index in each run.
The benchmark searches ranged from about 15,000 proteins against themselves to about 6,400 queries against 30 million proteins.
If the headers of your sequences carry a description after the id, remove it from both files:

```bash
sed '/^>/ s/[[:space:]].*//' my_queries.fasta > queries.faa
sed '/^>/ s/[[:space:]].*//' my_database.fasta > db.faa
```

Build the tool once:

```bash
(cd homology-kestrel/tool && bash build.sh)
```

Run the tool with four arguments: the queries, the database, the output file and the number of threads.

```bash
bash homology-kestrel/tool/run.sh queries.faa db.faa hits.tsv 8
```

`hits.tsv` has four tab-separated columns: query id, target id, E-value and bit score.
The hits of one query form one block, sorted from the highest bit score down.
The tool reports at most 4,000 hits for each query.
To keep the best hit of each query:

```bash
awk '!seen[$1]++' hits.tsv > best_hits.tsv
```

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `dbaa1f44ae6c2e8b430377080f729a623ecf93eb954b64bb4822e16e2663d51b`.
Catalog key: `homology/agent/gemini-4-carbon-high/dbaa1f44ae6c2e8b430377080f729a623ecf93eb954b64bb4822e16e2663d51b`.

Code overlap with established packages: 1.0%.


## License

See [LICENSE](LICENSE).
