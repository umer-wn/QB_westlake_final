# tools: the literature fetcher and the essay build

Copied from the `research-essay` skill so this project reproduces on its own.

## Literature

- **`resolve.py titles.txt`**: one paper title per line. Prints the Crossref DOI with a match score,
  first author, year and venue. Use it instead of guessing DOIs.
- **`fetch.py jobs.tsv outdir`**: jobs are `outname<TAB>id<TAB>verify_phrase`, where `id` is `doi:…`,
  `pmc:PMC…`, `arxiv:…`, or `url:…`. For bioRxiv or medRxiv, use `doi:10.1101/…` or a verified URL.
  DOI fallback order: EuropePMC, Unpaywall, OpenAlex, Semantic Scholar, CORE, the EuropePMC full-text
  list, and bioRxiv/medRxiv direct. This is not the full source-preference ladder: check preferred
  publisher, preprint, author, and institutional copies first.
  Supply a nonempty verification phrase for every job. The helper checks PDF bytes, size, and the
  phrase in the first three pages extracted by `pdftotext`. Rejected candidates are deleted.
  Use a fresh destination when investigating a mismatch with an existing file.
- **`pmcget.py PMCID out.pdf`**: handles the PMC viewer's proof-of-work challenge when present.
  `fetch.py` calls it automatically. A direct download still needs identity verification and reading.

Set `LIT_EMAIL` to provide the contact address requested by the lookup APIs. Otherwise the scripts
use `git config user.email`. Python uses only its standard library; PDF verification needs `pdftotext`.

Rungs the scripts do not cover: author copies, institutional repositories, the Internet Archive, and
your own authorized institutional access. Record blocked important items in `literature/NEEDED.md`,
including the routes actually tried. Log verified files and their provenance in `literature/INDEX.md`.

```bash
python3 tools/resolve.py titles.txt
mkdir -p literature
python3 tools/fetch.py jobs.tsv literature/
```

## The essay

- **`renumber.py src/`** (or `renumber.py essay.html`): rewrites every `<sup class="c">` citation number
  from the order of the reference list. Run it before every build.
- **`build.py src/ [out.html]`**: concatenates `src/part*.html` and `src/refs.html`, inlines
  `figures/*.svg` at each `<!--FIG:name … -->` placeholder with theme-aware colours and namespaced ids,
  numbers the figures, then reports dangling anchors, uncited references and missing PDFs.
- **`check.py essay.html`**: the quality gate on the finished file: citation numbering, anchors,
  duplicate ids, literature links, SVG labels outside their viewBox, external resources, the theme
  blocks, tag balance, em dashes, and a structure summary. Exit status 1 on a hard failure.
  Review warnings, including missing literature directories and NEEDED badges. Source-level checks
  do not replace reading the evidence or inspecting the rendered page in a browser.

```bash
python3 tools/renumber.py src/
python3 tools/build.py src/ essay.html
python3 tools/check.py essay.html
```

Use the project's actual output name in place of `essay.html`. Inspect every fetch status line;
the fetcher can finish even when individual jobs fail.
