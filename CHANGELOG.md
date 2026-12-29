# Changelog

Earlier releases are documented in the GitHub release notes.

## 0.10.7 — 2026-12-29

### Fixed

- MoleditPy now knows that the bonds of a cell drawn from its atoms come from the
  distances alone: it no longer offers to optimize such a preview, and its analysis
  takes the properties from the atoms (moleditpy-periodic-shared 1.6.3).

## 0.10.6 — 2026-12-23

### Wrong results

- A slab of a crystal of which only the asymmetric unit could be read lost its
  warning when it was shown in 3D and read from there by an input generator.
  Affects 0.10.5. The generators need their versions of the same date or later.

## 0.10.5 — 2026-12-23

The findings of a scan of the whole plugin (issue #13).

### Wrong results

Each affected 0.10.4 and earlier.

- **An atomic plane split between both faces.** A cut that fell on a plane could
  send part of it to the top of the slab and leave the rest at the bottom, with
  no warning. It happened with rounded coordinates (1/3 written as 0.33333: ZnO,
  hcp metals, MoS2, graphite and Al2O3 cut along (2 -1 0), (1 -2 0) or
  (-1 2 0)) and with relaxed structures on any surface. The cut now moves just
  below the plane. Check slabs made from such files and cut them again.
- **Bulk with missing atoms.** A bulk of which only the asymmetric unit was read
  (no symmetry operations in the CIF, or "Expand" unticked) was cut without a
  word, and the saved P 1 file hid it from the input generators. The dialog
  warns in red, asks before saving and writes the warning into the CIF. Other
  problems of the bulk structure are shown too.
- **(hkil) in a cell that is not hexagonal** with gamma = 120, for example after
  "Reduce the bulk to its primitive cell", cut a different plane. It is an
  error now.
- **Save CIF and Copy CIF wrote the previous crystal** when the file had changed
  on disk or another structure had been opened in the CIF Viewer. Save, Copy
  and Show in 3D view read the bulk again, loading the same file again works,
  and the CIF source has a Reload button.

- Bulk structures read from a CIF (pinned moleditpy-periodic-shared 1.6.0).
  Magnetic CIFs were read as the asymmetric unit only and lost atoms without a
  warning; they are expanded now. A symmetry operation or atom row that cannot
  be read stops with an error instead of being skipped. Mixed sites from the CIF
  Viewer keep every element, and sites without a type symbol (HO1, CD1, Vac1)
  are no longer read as the wrong element when the file gives the formula.
- "Reduce the bulk to its primitive cell" removed real distortions of up to
  0.1 A. The tolerance is 0.02 A now, so a cell with coordinates of only three
  decimals may stay unreduced.
- A slab shown in the 3D view became an isolated cluster in a vacuum box when an
  input generator read it. The preview now carries its cell.

### Added

- The summary names the composition of both faces, counts the atomic planes
  (Layers counts repeats of the surface cell) and shows the primitive cell that
  (h k l) refers to.
- Warnings when the cut splits a buckled layer or takes a single layer apart,
  with a better termination shift, and when a slab without vacuum has atoms too
  close across the boundary.

### Fixed

- Slab settings were erased from a project that was opened and saved without
  opening the dialog, and settings of the previous project could remain after
  loading another.
- Opening the dialog or loading a project no longer replaces the molecule in the
  3D view or marks the project as modified. The slab is drawn automatically
  only after you change something.
- The slab thickness for a c repeat above 1 included the vacuum. It is that of
  one slab now, and the summary says that the cell holds separate slabs.
- "Show automatically" and "Bonds" are remembered and act at once; Copy CIF is
  disabled when there is no slab; `.mmcif` files, which cannot be read, are no
  longer accepted by drop; changing a setting no longer reads the CIF again.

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
