# Kickoff slides (2026-10-20)

- Live deck (Claude Slides artifact, private): https://claude.ai/artifact/JnyBcXMCqD1WjDuNjNaP8z — export PPTX/PDF from the page's Share menu for the Canvas upload.
- Source of the deck: `deck/project/deck.json` (index) + `deck/project/slides/*.html` (one 1920×1080 slide each, inline styles). Figures referenced as uploaded assets; originals in `docs/figures/`.
- Outline: `outline.md`.

## Where the deck is

- **Files to upload / present**: `docs/slides/kickoff_2026-10-20.pptx` (one full-slide image per slide + the speaker notes in the
  notes pane) and `docs/slides/kickoff_2026-10-20.pdf`. Rendered 2026-10-19 from the source below at 3840 x 2160.
- **Editable source**: the claude.ai Slides artifact (JnyBcXMCqD1WjDuNjNaP8z, version 11) — edit there and export PPTX/PDF from
  its Share menu for an editable deck; the HTML of every slide is mirrored in `docs/slides/deck/project/slides/*.html`
  (order in `deck.json`, speaker notes in each slide's `<aside>`).
- **Regenerate the files from the HTML**: serve the slide pages over HTTP with the deck's three images, screenshot each page
  with headless Chrome at 1920x1080 (device scale 2), then assemble with python-pptx / Pillow — the recipe used on 2026-10-19
  is in the session notes; it takes about a minute.
