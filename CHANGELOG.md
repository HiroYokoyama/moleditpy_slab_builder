# Changelog

Earlier releases are documented in the GitHub release notes.

## 0.10.4 — 2026-12-18

### Wrong results

- Structures read from a CIF (pinned moleditpy-periodic-shared 1.5.0). ICSD
  exports write 0 as `.`, and those sites were dropped without a word: every
  atom at the origin or on a coordinate plane vanished (KMnF3 read as a lone
  K). A site labelled `Wat` was read as tungsten instead of oxygen. Reread any
  ICSD CIF and regenerate the inputs written from it.
- A site whose coordinates cannot be read (`?`) now stops the read with its
  label instead of being left out. A cell tag inside a one-row `loop_` is
  read, and primitive reduction no longer refuses a rhombohedral cell written
  with rounded coordinates or a cell with an atom just off a centring
  position.

## 0.10.3 — 2026-12-14

- Metadata release: added `CITATION.cff` naming Hiromichi Yokoyama as the sole author, so Zenodo archives the release with the correct creator. No functional changes.

## 0.10.2 — 2026-12-14

- Metadata release: README now carries the Zenodo concept DOI badge, so the shipped package README does too. No code or behaviour changes.

## 0.10.1 — 2026-12-14

- Metadata release: Zenodo DOI archiving enabled. No code or behaviour changes.
