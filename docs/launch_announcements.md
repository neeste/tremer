# TREMER Launch Kit for FTDNA Group Administrators

> **Quick Check Before Sending:** Verify that the live URL below (`https://bonkachen.com/tremer/admin/`) matches your preferred public address, and sign each message with your name / project role.

**Included Visual Attachments (100% synthetic/anonymized data):**
- `docs/tremer_sample_tree.png` — Chronologically scaled SVG tree from `Sample_s1.txt` (multi-level SNPs, merged `/GENDATA`, and inferred `STR01.1883` branch)
- `docs/tremer_sample_snp_matrix.png` — Diagnostic `_g1.html` SNP & genealogical matrix highlighting explicit (`+`/`-`) vs. imputed (`(+)`/`(-)`) calls

---

## 1. Phase 2: Soft-Launch Email (2–3 Trusted Group Administrators)

**Subject:** Would you be willing to test a browser-based Y-DNA tree builder (SAPP-compatible)?

Hi [Name],

I've been building an open-source Y-DNA phylogenetic tree builder called **TREMER** and would love your honest feedback before announcing it more broadly to FTDNA Group Administrators.

It accepts standard SAPP-formatted text files (as well as FTDNA STR CSV exports) and generates a chronologically scaled SVG tree, full and variant-only STR tables, and an explicit-vs-imputed SNP matrix. A few things that make it useful for group admins:

- **100% local & private:** Compiled from C to WebAssembly, so it runs in milliseconds inside your browser—your project files never leave your computer.
- **No queues or panel limits:** Supports Y-12 through full 838-STR Big Y-700 panels.
- **Upgraded tree math:** Uses exact Sankoff dynamic programming for ancestral STR modals (preventing cascading false mutations), stability-weighted directional STR branching, and a Poisson molecular clock for inferred STR node ages.
- **Instant demo:** There is a **Try Sample Data** button on the main page so you can see all five outputs in one click before uploading anything.

You can try it here: https://bonkachen.com/tremer/admin/  
Source code & documentation: https://github.com/neeste/tremer

If you have 5 minutes to run one of your existing SAPP files (or a few FTDNA CSVs) through it, I'd really appreciate hearing:
1. Whether the tree and STR mutations match what you expect for your group (or catch anything interesting).
2. Anything confusing in the UI, docs, or output tables.

Thanks very much—no rush at all!

Best,  
[Your Name]

---

## 2. Phase 3: FTDNA Project Administrators / Y-DNA Group Announcement Post

*(Recommended attachments: `docs/tremer_sample_tree.png` and `docs/tremer_sample_snp_matrix.png`)*

**Title:** Free, Browser-Based Y-DNA Tree Builder for Group Admins (SAPP-Compatible, Runs 100% Locally)

Fellow FTDNA Group Administrators,

I'm sharing **TREMER**, a free, open-source Y-DNA phylogenetic tree builder designed for surname and haplogroup project admins who use—or want an alternative alongside—SAPP.

**Try it right now (no install or login required):**  
https://bonkachen.com/tremer/admin/  
*(Click **Try Sample Data** to generate an example tree and tables in one click before uploading your own files.)*

### Why I built it & how it helps project admins
- **Zero data uploads (100% client-side):** TREMER is written in C and compiled to WebAssembly, so every run executes locally in your browser in milliseconds. Your participants' STR, SNP, and genealogy data never touch a remote server.
- **Drop-in SAPP compatibility + direct FTDNA CSV support:** Upload an existing SAPP-style block-tagged `.txt` file (`/MARKERS`, `/MODAL`, `/SNPTREE`, `/SNPDATA`, `/STRDATA`, `/GENDATA`, `/GROUPS`) or drop in FTDNA STR `.csv` exports directly. Supports Y-12 through full 838-STR Big Y-700 panels.
- **Exact Sankoff parsimony for ancestral modals:** Computes globally optimal ancestral STR states under the Stepwise Mutation Model (`|a - b|`) rather than independent local majority votes, eliminating phantom/cascading STR mutations and double-counted back-mutations.
- **Stability-weighted directional STR branching:** Uses empirical marker stability weights and tracks directional multi-step progressions (`29->30` and `29->31`) to infer STR-only sub-branches (`STR01`, `STR02`, ...), with an optional **Heuristic Discovery Mode** for exploratory grouping.
- **Molecular-clock age estimates for inferred STR nodes:** Estimates dates for STR-only branches using a Beta-regularized Poisson molecular clock calibrated between surrounding SNP and genealogical anchors.
- **Five synchronized outputs:** Generates a plain-text tree, a scaled **SVG phylogenetic tree** (first image attached), a full STR table, a **variant-only STR table** (also filterable to a single kit or branch), and a **GEN/SNP status matrix** that clearly separates explicit calls (bold **`+`** / **`-`**) from phylogenetically imputed calls (gray `(+)` / `(-)`) (second image attached).

### Links
- **Web App:** https://bonkachen.com/tremer/admin/
- **How TREMER Compares to Classic SAPP:** https://bonkachen.com/tremer/admin/about.html
- **Technical Tree Logic:** https://bonkachen.com/tremer/admin/tree_logic.html
- **Source Code, CLI Build & Issue Tracker:** https://github.com/neeste/tremer

If you test it on one of your project groups and run into an edge case, unexpected mutation call, or formatting quirk, please reply here or open an issue on GitHub—feedback from working admins is the best way to make it stronger.

---

## 3. Short Blurb (Directories, Replies, or Social Posts)

**TREMER** is a free, open-source Y-DNA phylogenetic tree builder for FTDNA Group Administrators. It accepts SAPP-compatible input files and FTDNA STR CSVs (Y-12 through Big Y-700 / 838 STRs), uses exact Sankoff dynamic programming and stability-weighted directional branching to build scaled SVG trees and diagnostic STR/SNP tables, and runs 100% locally in your browser via WebAssembly with zero external data upload.  
Web app (with one-click sample demo): https://bonkachen.com/tremer/admin/  
GitHub: https://github.com/neeste/tremer

---

## 4. Rollout Checklist

- [ ] **Verify live site:** Open `https://bonkachen.com/tremer/admin/` in a fresh private window and click **Try Sample Data** to confirm all 5 outputs render cleanly.
- [ ] **Phase 2 (Soft Launch — 1 week):** Send Template 1 to 2–3 fellow group admins (ideally with diverse projects: Y-37/Y-111 heavy vs. Big Y-700 heavy) and fix any edge cases they report.
- [ ] **Phase 3 (Public Announcement):** Post Template 2 with `docs/tremer_sample_tree.png` and `docs/tremer_sample_snp_matrix.png` in the FTDNA Project Administrators forum/Facebook group and relevant Y-DNA genetic genealogy groups.
- [ ] **Phase 4 (Follow-Up):** Track bug reports and feature requests on [GitHub Issues](https://github.com/neeste/tremer/issues) and share a brief update post after the first round of community-driven improvements.
