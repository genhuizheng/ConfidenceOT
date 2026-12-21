# Figure 2 panel a redesign (user 2026-12-21): rounds and choice

The script is `figure2_splatter/panel_a_design.py`. It is a schematic only: it reads no data and leaves panels b-h unchanged. Every depicted condition was checked against:
- `20_generate_n5000.R` (splatter_default, paired);
- `benchmark/20_build_conditions.py` (cases);
- `l6_cellnumber_20261216/build_l6.py` (L6 subsampling is stratified by population, so that side's composition is unchanged).

Outputs are in `out_panel_a_20261221/{round1,round2,round3,final}` (gitignored).

## Round 1: three layouts

| | Layout | Own review |
|---|---|---|
| A | Case cards in one row; level tiles in one row under a cumulative arrow | Clear split between the regions. Case subtitles collide with the Source/Target labels; the L6 bars overlap |
| B | Cases in a 2 x 2 grid; levels as a vertical ladder | Ladder reads well; the case grid uses too much space; 3.7 in tall |
| C | Cases as rows (populations as columns, vertical truth links); levels in a 4 + 3 grid | Correspondence easiest to read; tiles mostly empty; floating S/T letters |

## Round 2: independent subagent review, then revision

Scores (accuracy / clarity / no caption needed): A 4/2/3, B 4/1/2, C 4/3/4. The reviewer recommended a hybrid on C. Changes made:
- full "Source"/"Target" row labels;
- larger solid population discs, without the dot texture;
- a thick red ring plus a solid red cross badge for "no counterpart";
- L4 shows the moved target G1, ringed, with its original place dashed: the population is kept;
- L5 uses composition bars with written Source/Target labels (same cell number, different proportions);
- L6 uses dot grids with 100 / 75 / 50 / 25 % of the cells in the same proportions, labelled "source or target". L5 and L6 now use different visual languages;
- L3 shows every target population shifted by one offset, with the unshifted positions in grey;
- L1 puts "× 0.5" above the target bar;
- the cumulative cue fills the eighth grid cell;
- the case region was narrowed so the level icons fill their tiles;
- height 3.0 in.

## Round 3: in the full Figure 2 at real size

The preview places panel a + the method legend as its own strip + panels b-h unchanged. That figure is 11.33 in tall against a 9.72 in page, so it prints at 0.86. Fixes made:
- the smallest panel-a text was raised to 6.0 pt (5.15 pt printed);
- the L3 arrow was moved off the clusters;
- L4's moved G1 was placed in empty space (it had landed on G4);
- the key's reject glyph now matches the case glyph.

Open point for the user: with the new panel a and a separate legend strip, Figure 2 exceeds one page. Panels b-h would print at 0.86, which puts their tick labels near 4.5 pt. Panels b-h were not changed in this task.

## Final

`out_panel_a_20261221/final/Figure2_panel_a.{png,pdf,svg}` is the round-3 version: the C-based hybrid, 7.2 x 3.0 in.

Why this design:
- population correspondence is read column by column, with no caption;
- the unmatched populations carry their own red cue;
- L5 (proportions) and L6 (cell number) differ in kind;
- it is the most compact of the readable candidates.
