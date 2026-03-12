# Local vs GitHub Gap Summary

This note captures important context that may exist locally but not yet on GitHub.

## Why this matters

Codex Online often sees only GitHub state. Some required assets and intermediate products may only exist on local filesystems.

## High-impact local-only categories

1. **HMM and build assets** used for corrected domain-detection reruns
2. **Fallback genome/GFF assets** for coordinate mapping steps
3. **Tree QC input/start tree artifacts** supporting phylogeny reruns
4. **Uncommitted root-level assets** not yet tracked in version control
5. **Nested repository context** that can cause confusion if assumed to be in the same git history

## Biological interpretation caveat to carry forward

A representative confirmation panel supports that four biology-facing *S. endobioticum* targets are valid biological anchors. However, current evidence still does **not** support a truly gene-specific genomic PCR order recommendation.

## Package distinction to preserve

Keep this distinction explicit in any future summary:

- older **TPX47919.1 unique-locus** package
- newer **representative confirmation panel**

Do not merge these into a single claim of gene-specific orderability.

## Where exact path-level details live

See `codex_online_handover/LOCAL_ONLY_PATHS.tsv` for exact local locations, what each path contains, and what Codex Online should do with each.

