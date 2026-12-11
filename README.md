# SnakeLLM — LLM Core

> AI-powered Snakemake pipeline generator — LLM Core module  

---

## Architecture: Dual RAG

```
User Prompt
    │
    ├──────────────────────────────────────┐
    ▼                                      ▼
PLAN RAG                             EXECUTE RAG
"What tools, in what order?"        "Exact container URI + CLI?"
  ↓ Workflow patterns                  ↓ BioContainers registry
  ↓ Tool relationships                 ↓ Pinned image tags
  ↓ File format chains                 ↓ Resource benchmarks
    │                                      │
    └──────────────┬───────────────────────┘
                   ▼
            LLM (Claude)
                   ▼
           PipelineSpec JSON
           (validated by pydantic)
                   ▼
            → pipeline/assembler.py
              renders Snakefile + config.yaml
```

---

## Quick Start

### 1. Install dependencies
```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Set your API key
```bash
export ANTHROPIC_API_KEY=sk-ant-...
```

### 3. First-time setup (run once)
```bash
# Generates workflow docs + fetches BioContainers + builds vector indexes
python main.py setup
```

### 4. Generate a pipeline
```bash
python main.py generate "run differential expression analysis on paired-end RNA-seq data using DESeq2"

python main.py generate "ATAC-seq chromatin accessibility pipeline with peak calling and motif analysis"

python main.py generate "WGS variant calling with GATK4 best practices for 10 samples"
```

### 5. Test RAG without API call
```bash
python main.py demo
```

---

## Project Structure

```
snakellm/
├── core/
│   └── schema.py              # PipelineSpec pydantic models (the LLM ↔ assembler contract)
├── llm/
│   ├── plan_rag.py            # Plan RAG: workflow patterns + tool relationships
│   ├── execute_rag.py         # Execute RAG: BioContainers container URIs
│   ├── biocontainers_indexer.py  # Fetches + indexes BioContainers registry
│   └── inference.py           # Main generation engine (two-call LLM pipeline)
├── data/
│   ├── workflows/             # Workflow pattern .md docs (Plan RAG knowledge base)
│   ├── tools/                 # Tool profile .md docs (Plan RAG) — currently empty, planned
│   ├── biocontainers/         # BioContainers JSON records (Execute RAG)
│   └── chroma/                # ChromaDB vector stores (auto-generated)
├── pipeline/
│   ├── assembler.py           # PipelineSpec → Snakefile + config.yaml (Jinja2)
│   └── templates/             # snakefile.j2, config.j2
├── benchmark/                 # Evaluation framework (see benchmark/README.md)
├── tests/                     # pytest suite (schema, assembler, snakemake dry-run)
├── generate_snakefile.py      # Standalone spec → Snakefile CLI
├── main.py                    # CLI entry point
└── requirements.txt
```

---

## Output

`generate` produces a `pipeline_spec.json` — a `PipelineSpec` (defined in `core/schema.py`):

```json
{
  "pipeline_type": "rna-seq-de",
  "description": "...",
  "tools": [...],
  "rules": [...],
  "dag_edges": [["trim_reads", "align_star"], ...],
  "config_params": {...},
  "wildcards": ["sample"]
}
```

Render it into a runnable workflow with:
```bash
python generate_snakefile.py pipeline_spec.json   # → output/<name>/Snakefile + config.yaml
```

---

## Re-indexing BioContainers

To add new tools to the Execute RAG knowledge base:
```bash
# Add specific tools
python -m llm.biocontainers_indexer --tools cellranger spaceranger

# Re-index from scratch
python main.py setup
```

---

## Testing

```bash
pip install pytest pydantic jinja2 snakemake
pytest                     # 74 tests; the dry-run tests need `snakemake` on PATH
pytest -m "not dry_run"    # skip the snakemake dry-run tests
```

The dry-run tests assemble a Snakefile from `tests/fixtures/rna_seq_pe.json` and
check that `snakemake --dry-run` accepts it (valid syntax, resolvable wildcards,
acyclic DAG). CI runs the same suite on every push (`.github/workflows/tests.yml`).

## Evaluation

To measure RAG quality across models and RAG conditions, use the benchmark
framework (needs API keys; see [`benchmark/README.md`](benchmark/README.md)):
```bash
python -m benchmark.runner --dry-run   # preview the run matrix, no API calls
python -m benchmark.runner             # full benchmark
python -m benchmark.analyse            # summary tables
```
