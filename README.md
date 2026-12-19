# TREMER

TREMER is a fast, privacy-first Y-DNA phylogenetic tree builder written in C and compiled to WebAssembly. It combines hard biological evidence (Big Y SNPs and documented genealogical anchors) with up to **838 Y-STR markers** to construct accurate, chronologically scaled trees and synchronized diagnostic tables.

TREMER runs locally on your machine or directly inside your web browser via WebAssembly—so your genetic data stays completely private and is never uploaded to third-party servers.

**Live Web App (with one-click sample demo):** https://bonkachen.com/tremer/admin/

![Example TREMER Phylogenetic Tree](docs/tremer_sample_tree.png)

## Key Capabilities
- **Strict Biological Skeletons:** Performs full upward/downward SNP imputation and locks SNP and `/GENDATA` hierarchies first so STR convergence never overrides proven positive/negative SNP calls or documented lineages.
- **Exact Sankoff Dynamic Programming Modals:** Replaces local majority-vote heuristics with globally optimal Stepwise Mutation Model (`|a - b|`) parsimony across the entire tree, resisting clade-size sampling bias and handling missing (`N`) Big Y STRs neutrally.
- **Stability-Weighted & Directional Stepwise Branching:** Prioritizes slow, reliable markers (such as FTY loci) over hyper-mutable markers (`CDY`, `DYS449`, `DYS464`), applies the Rule of Two in strict mode to suppress private noise, and recognizes single-copy directional chains (e.g., `29 -> 30` and `29 -> 31` sharing `29 -> 30`).
- **Poisson Molecular-Clock Age Estimation:** Estimates ages for inferred `STR` nodes between bounding SNP/genealogical anchors using stability-weighted upstream vs. downstream STR divergence with Beta(0.5, 0.5) regularization.
- **Heuristic Discovery Mode (`-relaxed`):** Optional relaxed clustering mode for exploratory discovery alongside strict mode.
- **Automated Data Pipelines:** Includes C utilities (`strmerge` with automatic highest-STR deduplication, and `strdata`) plus live FTDNA Discover SNP age updates (`tools/update_tremer_ages.py`).

## How TREMER Improves on Classic SAPP

TREMER maintains SAPP input-format compatibility while upgrading the mathematical engine, Big Y-700 scalability, and execution model:

| Capability | Classic SAPP | TREMER |
| :--- | :--- | :--- |
| **Ancestral STR Modals** | Local heuristic / majority-vote rules | **Exact Sankoff DP** under the Stepwise Mutation Model (`\|a - b\|`), solved globally across the entire tree |
| **Uneven Clade Sampling** | Heavily tested subclades can skew the root modal and invert mutations | Topology-aware global parsimony resists clade-size bias, reducing parallel mutations and false branches |
| **Big Y-700 Scale (838 STRs)** | Built primarily around Y-111; mixing Y-37/Y-111 with 700+ Big Y STRs can distort modals | Native **838-STR** engine; treats missing (`N`) Big Y markers neutrally without falsely extrapolating onto older ancestors |
| **Multi-Step STR Jumps** | Groups exact derived allele matches only | **Directional stepwise grouping** recognizes that 1-step and 2-step alleles in the same direction share the intermediate step |
| **Marker Mutation Rates** | Limited / flat weighting across markers | **Biological stability weighting** prioritizes slow FTY/STR markers over fast markers and treats multi-copy loci as single units |
| **Inferred STR Node Ages** | Coarse or unweighted estimates | **Poisson molecular clock** calibrated between SNP and genealogical anchors using upstream vs. downstream weighted divergence |
| **Diagnostic Auditability** | Static text/HTML summaries | Synchronized SVG tree + full `_s*.html` + variant-only `_b*.html` + `_g*.html` matrix distinguishing explicit (`+`/`-`) from imputed (`(+)`/`(-)`) calls |
| **Speed & Privacy** | Remote third-party server (queues, external upload) | **Pure C / WebAssembly** running in milliseconds locally in your browser or CLI with zero external data upload |

For detailed algorithmic documentation, see `admin/tree_logic.html` and `admin/about.html`.

## Getting Started (Web Interface)
1. Open `admin/index.html` in your web browser (or serve the workspace locally).
2. Upload a SAPP-compatible project `.txt` file (or raw FTDNA `.csv` files).
3. Optionally enable **Heuristic Discovery Mode** or enter a specific **Kit/Node ID** for a targeted variant table.
4. Click **Generate Tree** to compute and preview the SVG tree and HTML tables locally in your browser.

## Getting Started (Command Line)

### 1. Compile the Project
```bash
make tremer_rewrite strmerge strdata
```
To compile the browser WebAssembly engine (requires Emscripten):
```bash
make wasm
```

### 2. Generate Trees
Run TREMER against a project input file:
```bash
./tremer_rewrite Project_s1.txt
```
To run in **Relaxed / Heuristic Discovery Mode**:
```bash
./tremer_rewrite -relaxed Project_s1.txt
```
To generate a targeted variant table for a specific kit or node:
```bash
./tremer_rewrite -n KitID Project_s1.txt
```

### 3. Automated Maintenance Pipeline
- **`make build`**: Merges FTDNA STR `.csv` exports via `strmerge` (automatically keeping the highest-STR record per kit ID) and injects updated STR rows via `strdata` without overwriting manual SNP or genealogy edits.
- **`make update`**: Runs `tools/update_tremer_ages.py` to refresh SNP age estimates from FTDNA Discover.

## Anonymous Sample Data
See the `samples/` directory for mock 111-STR CSV exports, merged STR data, and a complete sample project input file.

## Outputs
Each run produces synchronized outputs built from the same final Sankoff ancestral modals:
- `tree[Group].txt`: Plain-text hierarchical phylogenetic tree with mutations and node dates.
- `[Project]_s[Group].svg`: Chronologically scaled Scalable Vector Graphic tree.
- `[Project]_s[Group].html`: Full STR table across all kits and markers with the Sankoff root modal, including a toggle to hide markers with fewer than 2 variant kits.
- `[Project]_b[Group].html`: Focused variant-only STR table highlighting markers deviating from the baseline modal, showing shared variants (≥2 kits) by default with a one-click toggle to reveal single-kit (private) variants.
- `[Project]_g[Group].html`: SNP and genealogical status matrix differentiating explicit (`+`/`-`) and imputed (`(+)`/`(-)`) calls.

## Attribution, License & Citation

TREMER was created and is maintained by **Stephen Neely** and is released under the [MIT License](LICENSE). Its block-tagged text input format maintains compatibility with the SAPP format originally introduced by John Cleary.

If you publish or share trees, STR tables, or SNP matrices generated by TREMER on a DNA project page, blog, or research report, please credit the tool:

> Neely, S. (2026). *TREMER: A Client-Side Y-DNA Phylogenetic Tree Builder*. Web application: https://bonkachen.com/tremer/admin/ | Source code: https://github.com/neeste/tremer

```bibtex
@software{neely2026tremer,
  author  = {Neely, Stephen},
  title   = {TREMER: A Client-Side Y-DNA Phylogenetic Tree Builder},
  year    = {2026},
  url     = {https://github.com/neeste/tremer}
}
```
