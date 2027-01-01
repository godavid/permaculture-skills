# Keyline rules behind the IDs

The code, its messages and its configuration cite rules by ID (`T-12`, `M-E4`, `H-24`, `experiment 6`). This file says what each one means, where it comes from and how sure it is.

## Keyline in plain words

Rain that falls on sloping land runs off the **ridges** (the raised ground that sheds water) and gathers in the **valleys** (the hollows between them). A small valley is usually steep at its top and gentler lower down. The **keypoint** is the place, walking down the valley floor, where it first flattens noticeably. The **keyline** is the contour (a level line) through that point.

Above the keypoint the valley floor is steeper than the ridge beside it; below the keypoint it is flatter. Now copy the keyline downhill, keeping the same horizontal distance everywhere (a **parallel offset**). The copy is no longer level: it drops by roughly that distance times the local slope. Below the keypoint the ridge is the steeper part, so the copy drops more on the ridge than in the valley. Water in a furrow or ripper slot along it therefore drifts from the valley toward the ridge. Above the keypoint the same happens with copies made uphill. Rows of trees, cultivation passes and subsoiler rips laid out this way are the **keyline pattern**.

**When it fails.** The labels "valley" and "ridge" do not decide where water goes; the slope along the starting line does. Water drifts toward the steeper band in downhill copies and toward the flatter band in uphill copies. In many valleys the steepest band is the valley side, so water gathers there and never reaches the ridge. In a narrow V-shaped valley head, uphill copies can drain back into the valley. Rows get steeper the farther they are from the starting line, sharp valley curves turn into corners, and patterns from neighbouring landforms may not meet. So measure every row on the terrain model, then check it in the field with a level.

## How far to trust it

- **Well supported.** The sources largely agree that the keypoint is the first main flattening below the valley head, that the keyline is the contour through it, and that rows below it run parallel, downhill. The geometry of offsets is also checked numerically here, on smooth synthetic surfaces only.
- **Disputed.** Whether the keypoint is the flattening or the inflection point of the profile; how far the keyline runs; level or gently falling starting line; what the pattern does across ridges; channel gradients; curved or angular lines.
- **Not established.** None of the sources used provides controlled measurements of the effect on soil water or yield, and some of them say so. Yeomans reports his own farm experience; some practitioners report that the pattern failed for them. No source gives a number for the keypoint threshold or the allowed row gradient. The sources are mostly Australian and North American, and transfer to other climates and soils is unproven.

Treat a generated plan as a design hypothesis to stake out and monitor.

## Reading the tables

**Citations.** `KP p. N` = Yeomans 1954, `RW p. N` = Regrarians eHandbook, `NM p. N` = New Mexico guide; N is the page of the PDF file, not the printed page. Codes such as `D1 50:33` are a video and a time stamp. Full details are under [Sources](#sources).

**Basis.** *Agreed*: two or more sources say it (they are not always independent). *Single source*. *Disputed*: sources differ. *Inference*: derived here, no source states it. *Experiment*: measured on synthetic terrain. In the configuration a default may be marked `Inference` or `Experiment` even when it cites a published rule, because the rule gives the idea and not the number.

**Prefixes.** `T` terrain reading, `TV` disputes about it, `S` order of design, `M` row pattern, `M-E` checks you can measure, `V` water, `F` belts, rows and roads, `H` open disputes and gaps.

## Reading terrain

| ID | Rule | Basis | Uncertain |
|---|---|---|---|
| T-1 | Shape, not height, tells ridge from valley: a ridge is convex and sheds water (contours bulge downhill); a valley is concave and gathers it (contours point uphill). | Agreed: K1 10:06; M1 2:41 | Small ripples have the same shapes; see T-9. |
| T-3 | A primary ridge is a first ridge branching off the main ridge, between two neighbouring primary valleys. | Agreed: D1 19:34; M2 1:03; RW p. 12–13 | RW names it only in figures. |
| T-4 | A primary valley lies between two primary ridges, starts below the main ridge and drains into a secondary valley. | Agreed: D1 19:34; RW p. 12–13; KP p. 62 | On a DEM the extent depends on a flow threshold (H-31). |
| T-5 | A primary valley is a first-order stream in the Horton–Strahler ordering. | Single source (Shepard): S2 10:21; S3 30:39 | Stream order changes with the chosen flow threshold. |
| T-6 | A secondary valley starts where two primary valleys join and collects them. | Agreed: D1 1:26:31; S3 36:49 | Named only as a figure label in RW. |
| T-7 | The planning unit is the catchment of one primary valley, from ridge axis to ridge axis, main ridge to secondary valley. Count the part outside the property too. | Agreed: D1 20:04; M2 3:39 | The terrain model must extend beyond the boundary; the buffer width is a code choice. |
| T-8 | The valley head is where contours first crowd closer on the valley centre line than on either side of it. | Single source: KP p. 11, 52 | No measurable margin; the minimum contributing area used by the code is a choice. |
| T-9 | Landform classes depend on scale. Follow only primary valleys and primary or main ridges; a pattern that follows every ripple is unworkable. | Agreed: M2 0:32; S1 15:02; G1 5:44 | No threshold for "ripple"; smoothing widths are code choices. |
| T-11 | Ridges, saddles and keypoints step down in height moving away from the main ridge. | Agreed: D1 26:24; D2 14:07; M3 2:36; S1 10:24 | The code orders valleys by valley-head height as a stand-in for this. |
| T-12 | At the keypoint the valley–shoulder relation flips: within one contour band the valley is narrower and steeper than the ridges above it, wider and flatter below it, usually for the rest of the valley. | Single source: KP p. 10–11 | Depends on contour interval and on where the shoulders are sampled. |
| T-13 | The keypoint is the critical change of fall on the valley floor: going down, the floor flattens considerably and the next contour is much farther away. | Agreed: KP p. 11, 36; D1 25:17; K1 12:13; M3 1:03 | "Considerably" has no number (H-21). |
| T-14 | Field test: the first point on the valley floor that is as flat as, or flatter than, the ridges beside it. | Single source: KP p. 52, 63 | Needs a choice of which ridge points to compare. |
| T-16 | The keypoint is not the convex-to-concave inflection point; it lies below it, on the concave part. | Agreed: D1 24:45; NM p. 10 | Some teachers use the inflection point (H-1). |
| T-17 | The first significant flattening below the valley head is the keypoint; smaller ones farther down do not replace it. | Agreed: KP p. 36, 63; D1 49:29 | "Significant" is undefined. The code's ratio limit comes from a noise test on synthetic terrain. |
| T-19 | A keypoint may coincide with the junction of two or more valleys. | Single source: KP p. 11 | Treating it as one keypoint is an inference. |
| T-22 | Field signs at a keypoint: water slows, soil is deeper with more clay, the spot is wetter and greener; often a spring or a field–woodland edge. | Agreed: D2 3:44; S1 13:29; K1 13:15; NM p. 10 | Common, not required. |
| T-23 | Read the valley downhill: the keypoint is a change from steep to flat. Read uphill, the same point looks like a sudden steepening. | Agreed: KP p. 5, 11; S1 11:25 | Where a valley runs out onto a plain, the flattening is not a keypoint (code inference). |
| T-26 | On the keyline the valley floor and the neighbouring ridge slopes are equally steep; the line separates the two valley–ridge relations. | Single source: KP p. 11, 14 | The source concludes that uphill rows above it drain toward the ridge; experiment 2 contradicts this for V-shaped valley heads. |
| T-27 | The keyline stays inside the valley shape and ends where the contour turns from concave to convex. | Disputed: D1 50:33; S1 16:05; against T-28 | See H-22. |
| T-28 | A keyline may be extended. If the extension cuts neighbouring valleys near their own keypoint level, it becomes a common keyline for them. | Disputed: KP p. 33, 63 | Doherty rejects a common keyline running from valley to valley (D1 7:58). |
| T-29 | A common keyline ends where it clearly crosses a valley below that valley's own keyline; start a new keypoint and keyline there. | Disputed with T-27: KP p. 33, 63 | No tolerance given. Yeomans' example lines differ by 40 ft (12.2 m); see H-29. |
| T-31 | In difficult country a common keyline should be good overall and not bent to fit one problem spot; a small adjustment may let one line serve three valleys. | Single source: KP p. 63, 72–73 | A matter of judgement. |
| T-34 | Many properties lie below the keylines and have none. Work them parallel, downhill from the highest suitable guideline. | Single source: KP p. 55–56 | "Highest suitable" is a judgement. |
| T-35 | The guide point, used where there is no keypoint, is where outside runoff enters, usually the lowest point of the uppermost boundary fence. It may be moved slightly inward; 20 ft (6.1 m) leaves room for a farm road. | Single source: KP p. 55–56 | The code also requires it to be in the top third of the boundary's height range. KP gives the top third for the dam site, not for the guide point. |
| T-44 | Slopes up to 1:3 (33%, 18.4°) can be developed with a wheeled tractor on the keyline system. | Single source: KP p. 51 | 1954 equipment. Check your own machine's limit. |
| T-48 | Above 10° (17.6%) take care with machinery; on rough, rocky ground avoid land above 10–12°. | Agreed: G1 2:05; D1 28:29 | Depends on machine and ground. |
| T-49 | Doherty's slope classes: under 5° (8.7%) easy; ridge roads not advised above 15–20° (27–36%); no tractor work above 35° (70%). | Single source: D1 29:31, 42:12 | A practitioner's scale. |
| T-50 | Land-use limits after Pierce (1987), not keyline rules: up to 5% sustainable cropping; above 5% no annual ploughed crops; above 10% forest. Erosion peaks at 10–25%. | Single source: RW p. 9 | Pierce was not read directly. |
| T-54 | Contour interval for planning maps: about 20 ft for strongly rolling, 10 ft for gently rolling, 5 ft for flatter land. | Single source: KP p. 11, 62 | The code uses 0.5–2 m, finer, to suit modern terrain models (inference). |
| T-56 | A badly interpolated contour is useless; the ground around valleys must be shown accurately. | Single source: KP p. 72 | The required data coverage share in the code is a choice. |
| T-57 | Survey a dam site at a resolution of at least 0.5 m, finer on flat land. | Single source: RW p. 25 | Unclear whether cell size or contour interval, and it concerns dam sites. The default 1 m working grid is coarser. |
| TV-5 | Where is the slope limit for machine work? Figures run from 17.6% to 70%. | Disputed: KP p. 51; RW p. 65; G1 2:05; D1 28:29, 42:12 | They answer different questions (safety, rough ground, absolute limit). The code warns at 17.6% and excludes above 33% (inference). |

## Order of design

| ID | Rule | Basis | Uncertain |
|---|---|---|---|
| S-20 | The map only places design lines approximately. Stake and adjust them in the field; the final line is made there, then mapped as built. | Agreed: KP p. 62–63; S3 1:09:52; D1 53:14 | How large an adjustment is acceptable is not stated. |
| S-23 | Stakeout order: keypoint (or chosen start point), then the contour with a level or laser level, then the first machine pass on it, then all others parallel. | Agreed: KP p. 63; K1 41:50; K2 4:53 | No stake spacing or accuracy figure. The spacing and the 0.05 m contour tolerance in the code are its own choices. |
| S-25 | The keyline is the only line that has to be marked for cultivation. A lasting mark can be a stake row with an uncultivated strip, a farm road or a ditch. | Single source: KP p. 15, 34 | Guidelines also need marking where there is no keyline. |
| S-27 | Some things only the field can settle: soil and clay at a dam site, geotechnics, how water actually runs. A designed level does not guarantee function. | Agreed: D1 53:14; RW p. 25, 27; NM p. 35, 40 | Check and adjust after rain. |
| S-31 | Terrain data for dam siting should be no coarser than 0.5 m, finer on flat land; videos work with 0.3–1 m data. | Agreed in practice: RW p. 25; D3 0:30; K1 58:01; G1 16:12 | RW does not say cell size or contour interval. The default 1 m grid is coarser than these figures. |
| S-41 | If the property has a keypoint, design from the keyline; if not, from a guide point and general guideline. | Agreed: KP p. 55; K1 41:50 | Sources name the substitute start point differently. |
| S-44 | The keyline may be a true contour or a ditch falling 0.5% (1:200), its fall direction set by the gradient of the creek below. | Disputed: KP p. 37, 63; Shepard starts at 1% (S1 42:15) | See H-6. |
| S-46 | With too much water lay lines that drain; with too little, lines that hold. On a flood plain the aim is drainage. | Single source: D1 1:54:34, 2:13:05 | Which case applies is a site judgement. |
| S-49 | Before drawing a pattern, mark the land excluded from machine work. | Agreed: KP p. 51; G1 2:05; RW p. 65 | The limits differ (TV-5). |

## Row pattern

| ID | Rule | Basis | Uncertain |
|---|---|---|---|
| M-1 | Keyline cultivation runs parallel to the starting line: the keyline, or a guideline where there is none. | Agreed: KP p. 13, 55; NM p. 10; K1 25:16; K3 3:41 | None on the definition. |
| M-2 | "Parallel" means a constant horizontal offset: the same row spacing everywhere. | Agreed: K3 3:41; K1 49:42; D1 1:07:04; G1 48:56; Q1 9:53 | Yeomans does not say so explicitly (H-23). |
| M-6 | Rows spread from the keyline: upward above it, downward below it. | Agreed: KP p. 14–15, 33; D1 55:56 | Which way to work also depends on the aim (M-10, M-11). |
| M-7 | On both sides a row runs higher in the valley than on the ridge, so furrow water moves from valley to ridge. | Agreed: KP p. 5 (1993 addition), 14–15; K1 45:26; M3 7:25; D1 1:04:55 | Experiments 1 and 2: true only under conditions. |
| M-10 | On valley country without a keyline, and on a uniform one-way slope, always offset downward from the highest suitable, long enough guideline. | Single source: KP p. 55, 58 | Disputed by a mid-slope guideline (M-29). |
| M-11 | From a marked contour, offset toward its inner side: downhill in a valley, uphill on a ridge. | Agreed: D1 1:00:10; S1 17:38; S2 23:50 | In a valley it holds at and below the keyline; above it rows can drain into the valley. |
| M-15 | Row gradient grows with distance from the starting line, roughly in proportion on an even slope. | Observation: K1 29:51; KP p. 56; experiment 6 | Proportionality is an inference. Beside a curved keyline it rose only to 40–60 m offset, then fell. |
| M-17 | Carry parallel rows up and down to the boundary. Cultivate the leftover patches in any convenient way; the author says this does no harm. | Single source: KP p. 14–15, 58–59 | Minimum row length and area in the code are choices. |
| M-18 | On a long slope, start a new guideline, usually a true contour, about a quarter mile (400 m) or much farther down, and offset downward from it. | Single source: KP p. 15, 55 | 400 m is an example, not a limit, although the code uses it as the largest offset. |
| M-21 | Where rows get too sharp or two sets meet, break the pattern: infill rows, a track on the ridge, a headland, a pond, or a new contour. | Agreed on breaking it: K1 46:30; G1 11:01, 59:45; S1 47:58; D1 1:15:31 | Disputed how. |
| M-22 | Where the direction of fall turns, end the pattern and start a new guideline, with a headland between (example 10 m). | Single source: G1 11:01, 57:08 | No angle given; the code's angle is a choice. |
| M-23 | The pattern should follow only the primary valley and the primary or main ridge. | Single source: G1 5:44 | Same idea as T-9; no size threshold. |
| M-25 | When an angular line is offset, each kink moves along the bisector of its angle (a mitred offset). | Single source: G1 8:54 | The mitre description is an inference. |
| M-26 | Place the kinks of an angular guideline so that the fall line of the primary valley or ridge bisects each angle. | Single source: G1 10:30, 24:10, 47:21 | A drafting method, not tested here. |
| M-27 | Angular patterns are easy to draft and stake, and machines round the corners anyway. | Single source: G1 12:03 | Disputed: Yeomans follows the contour's curve. Experiment 7: an angular line is not level itself. |
| M-28 | Row-length efficiency in one landscape, same spacing and headlands: rectangular grid 100%, keyline pattern 96%, contour rows 83%. | Single source, one example: D1 1:07:04 | Measures row length, not water. "Long row" thresholds in the code are choices. |
| M-29 | Put the guideline mid-slope, leaving room both ways, and accept 70–80% technical accuracy. | Single source: G1 38:58 | Disputed with M-10. |
| M-30 | Gradient of the starting line: level, or 0.5% as a ditch (Yeomans); 1% (Shepard); slightly over 1% (Powers). | Disputed: KP p. 10, 33, 36–37, 55; S1 42:15; MP 5:12 | Default is level. See H-6. |
| M-33 | Upper values for comparison: 1% for Shepard's ditches, 2% for a spreader ditch, 4% for USDA contour farming as Shepard reports it. | Inference from S1 36:00, 36:33; NM p. 34 | None was set for cultivation rows; the limit is your decision. |
| M-38 | Do rows cross the valley floor? Yeomans crosses with every pass; Shepard lifts the ripper in primary valleys; Pavlov keeps secondary valleys out with headlands. | Disputed: KP p. 53; S1 59:31; G1 20:26 | Width of any excluded strip is a choice. |
| M-E1 | Check the starting line: along a level line, height must stay within the terrain model's vertical accuracy; a ditch keyline falls 0.5% with no reverse fall. | Inference; gradient from KP p. 37 | The tolerance is site-specific. M-E12 and M-E13 report it for a finished plan. |
| M-E2 | Check spacing: at every point of every row, measure the distance to the neighbouring row and starting line; expect one spacing (or a multiple), within tolerance. | Inference from M-2 | Intentional infill rows must be marked. Sharp corners give larger vertex distances by geometry. |
| M-E3 | Predict water direction before drawing: compare the slope of the band beside the starting line in valley and ridge; downhill copies drain toward the steeper part, uphill copies toward the flatter. | Inference; experiment 4 | Reliable for about the first 10–25 m of offset. |
| M-E4 | Measure water direction on each row profile: (1) the valley crossing is a local high; (2) no rise from there to the next ridge or shoulder; (3) on a ridge-based set, the ridge crossing is a local low; (4) on a one-sided slope, the row falls toward the chosen side. Report the share of row length falling the right way. | Inference; expected share 100% (KP p. 14–15) or 70–80% (G1 40:33) | Experiment 1: condition 2 fails even in a textbook pattern, so do not treat it as an automatic error. Condition 3 needs a flat crest. |
| M-E5 | Report gradient by short segments (maximum and mean per row) and flag rows over your limit; 1, 2 and 4% are comparison levels. | Inference; levels from M-33 | No source gives an upper limit. |
| M-E6 | Rows must not cross themselves, and their curve radius must suit the machine. Expect a corner where an inward offset reaches the starting line's radius of curvature. | Inference; experiment | No source gives a turning radius; take it from your equipment. |
| M-E7 | Row ends lie on the pattern boundary; no row crosses a headland, excluded zone or another pattern. Two keyline areas divide along a ridge. | Inference; KP p. 33, 51; G1 18:17 | Depends on which exclusions you choose. |
| M-E8 | For every valley a common keyline crosses, measure the height difference between crossing and that valley's own keypoint; a large one calls for a new keyline area. | Inference from KP p. 33 | No threshold (H-29). |
| M-E10 | Report coverage (area farther than half a spacing from any row is leftover) and total row length against a rectangular grid. | Inference from M-17, M-28 | Comparison figure comes from one example. |
| M-E11 | At each guideline kink compare the bisector with the local fall line; where the fall direction turns for good, start a new pattern. | Inference from M-22 | The angle tolerance is a parameter. |
| M-E12 | Report how far each drawn row leaves its level (`measure_level`). A guide row (`k` = 0) is compared with its planned level, on the skewed surface when the starting line falls on purpose; departure = ground height − planned height. Rows are sampled at every step and at their end. Every other row is compared with its own median height, as context only. The report is informational and changes no verdict. | Inference from M-E1, S-23, H-41. The 0.05 m tolerance, the 2 m sampling step and the median as the reference of an offset row are conventions of the code | Measured on the terrain model, so the model's vertical error adds to every figure (M-E13). The raw contour is not stored: this is not the distance from the original contour. |
| M-E13 | Report what a stated vertical accuracy of the terrain model can resolve (`terrain_accuracy`): sideways uncertainty of a level line = accuracy ÷ slope; gradient noise over a window W = √2 × accuracy ÷ W; a gradient threshold below twice that noise is "within noise", and the p90 and maximum limits are judged also minus `bundle.design_margin_pct`, as the design cuts by them. The accuracy is a standard error (RMSE) given by the user with its source; there is no default. The report is informational and changes no verdict. | Inference: no source used here gives these formulas. The factor 2 and the 0.5% slope floor, below which the sideways figure is undefined, are conventions of the code | The gradient noise assumes independent errors at the two ends of the window, so from an absolute accuracy it is an upper estimate; a relative accuracy, when known, is read as the RMSE of the height difference between two cells one window apart and replaces √2 × accuracy. Not compared with field levels. |

## Water

| ID | Rule | Basis | Uncertain |
|---|---|---|---|
| V-4 | A keyline ditch falls 5 ft in 1000 ft (0.5%, 1:200). | Single source: KP p. 37 | Soil erodibility is not considered. |
| V-12 | A diversion channel feeding a dam falls 1:200 (0.5%). | Agreed: KP p. 39; RW p. 26 | The RW figure is only in a figure caption, and RW follows Yeomans. |
| V-14 | An irrigation channel falls 1:300 to 1:250 (0.33–0.40%), running across the slope away from the dam, without a bank. | Single source: RW p. 52–53 | Taken from figure text. |
| V-16 | A reinforced spreader ditch falls at most 2% (1:50) from source to end. Survey the route so it is not too steep. | Single source: NM p. 34–35 | Written for wetland restoration; a ceiling, not a design value. |

## Roads and tree belts

| ID | Rule | Basis | Uncertain |
|---|---|---|---|
| F-3 | A keyline tree belt is half to one chain wide (about 10–20 m). | Single source: KP p. 45, 47, 70 | The book's ranges differ slightly (9–21 m overall). The 15 m default is a choice within them. |
| F-4 | Further belts follow on the contour at a regular vertical interval about 10% less than tree height (interval ≈ 0.9 × height). | Single source: KP p. 46–47 | Unclear between which edges it is measured; developed for Australian conditions. |
| F-34 | Machinery sets row spacing: the implement or tractor that works between the rows, often a multiple of its width. | Agreed: KP p. 48; S1 40:09; Q1 2:04 | Tree density and light may also matter. |
| F-35 | Once a primary pattern is chosen, row spacing stays the same throughout. | Agreed: K3 3:41; K1 45:57 | Infill and meeting zones are exceptions (M-21). |
| F-36 | A headland is 2–4 times the width of the largest machine with trailer, usually twice; keep one between patterns and beside roads. | Single source: G1 18:17, 57:08; G2 9:37 | The code multiplies the larger of machine width and turning radius, which goes beyond the source. |
| F-40 | Lines may be simplified or smoothed; straight segments are acceptable because machines round them. | Agreed: G1 12:03; Q1 12:27; D1 1:52:29 | Experiment 7: coarse simplification adds gradient. The code's small tolerance is a choice. |
| F-50 | A ridge road receives only the rain that falls on it and is the most stable route; above about 15–20° (27–36%) even a ridge road is not advised. | Agreed: M4 1:04; D3 25:33; K1 54:20; D1 29:31 | Shepard finds ridges steep or wet in his own system. The code takes the lower bound. |
| F-51 | A collector road follows the contour direction but not exactly level, falling gently toward a dam, about 0.25–0.5%. | Agreed on falling: D1 34:18, 1:39:18; D3 7:52; P1 6:13 | Gradient disputed; some values come from unclear captions. |
| F-68 | Keep watercourses and secondary valleys out of the pattern, as permanent planting or a fenced riparian strip. | Agreed (modern): D3 1:02; G1 20:26; M5 0:31; D1 35:20 | Yeomans lets keyline belts cross valleys. Strip width is your decision. |
| F-70 | Patches the pattern does not cover are cultivated in any convenient way. | Single source: KP p. 14–15, 59 | The sources do not say whether to plant them; a dense belt or grass is a design choice. |

## Open questions and gaps

| ID | Question and working answer | Basis | Uncertain |
|---|---|---|---|
| H-1 | Keypoint: inflection point or flattening? Use the flattening; keep the inflection point as a reference mark only. | Disputed: KP p. 11, 36, 63; NM p. 10 against D2 4:17, K1 5:19. For an alternative based on mapped hollows see OZ pp. 567–568. | That the inflection point always lies above the keypoint is an inference. In OZ the proximity test against five reservoirs was inconclusive (p = 0.31, p. 570). It did not test where the valley profile flattens. |
| H-6 | Starting line level or falling? Level by default; a 0.5% one-way fall for a ditch; tilting up to 1% down toward both ridges only as a fallback when rows drain into the valley. | Disputed: KP p. 10, 33, 37; NM p. 10; D1 55:56; S1 42:15 | The fallback role is an inference. |
| H-10 | Channel gradients range 0.25–2%. Diversion about 0.5%, irrigation 0.33–0.40%, 2% only as an erosion ceiling; no reverse fall. | Disputed numbers, agreed 0.25–0.5%: KP p. 37, 39; RW p. 52; NM p. 34 | Depends on soil and purpose. |
| H-13 | Contour timber belts or tree rows on the pattern? Both exist: wide belts on contour or keyline, narrow rows on the pattern lines. | Disputed: KP p. 45–48; M5 1:33; K1 24:13; D3 35:35 | That they serve different functions is an inference. |
| H-14 | Curved or angular lines? Offset the curved contour, then simplify within a tolerance. The code also offers a straight-row mode. | Disputed: KP p. 14; Q1 12:58; G1 12:03 | Neither side compares field results. No source tests the straight mode. |
| H-19 | Slope limits differ because they measure different things. Warn above 17.6%, exclude above 33%. | Disputed: KP p. 51; RW p. 9, 65; D1 28:29; G1 2:05 | The two thresholds are an inference. |
| H-21 | No measurable keypoint threshold exists. Rank candidates by how much the fall eases, test valley against shoulders, walk the site. The code also asks that the drop in gradient stand above the noise of the profile (experiment 8, not a source rule). | Gap. A hand reading of Yeomans' first map (KP p. 10) gives a fall of about 0.43 times that above | 0.43 is read off a drawing, not a rule. |
| H-22 | Where does the keyline end? Where the contour's plan curvature changes sign (valley to ridge); verify in the field. | Inference from D1 51:06; KP p. 63 surveys on to the boundary | Sensitive to DEM noise and smoothing. |
| H-23 | What exactly is "parallel", and what happens when offsets fold or cross? Use constant distance, remove self-intersections, keep a minimum radius. | Inference from KP p. 14, 53; K3 3:41; D1 1:02:18 | No source gives a rule for folded rows. |
| H-24 | What row gradient is allowed? Experimental default: 90th percentile at most 1% and maximum at most 2% over 30 m windows. | Gap. Nearest figures are for ditches: 1% (S1 36:33), 2% (NM p. 34) | Not validated in the field. Terrain noise raises measured gradients; M-E13 compares the limits with that noise. |
| H-26 | Row spacing? Decide from machine widths. Video examples: 9, 12, 15 and 60 m; Yeomans gives only ripper tine spacing (0.3–0.9 m). | Gap: KP p. 24, 28, 48; K3; D3; G1; D1 1:53:33; S1 40:09 | Project decision. |
| H-27 | When to start a new line? When gradient exceeds the limit, fall reverses, the radius is below the machine's, or the fall direction turns. | Inference from KP p. 15, 55; G1 57:08; K1 46:30; D1 1:05:59 | Only Yeomans gives a distance (about 400 m). Distance can be estimated as in experiment 6. |
| H-28 | What happens where two row sets meet on a ridge? Default to a headland or passage. | Disputed: KP p. 33; K1 46:30; S1 47:58; G1 59:45 | A design choice. |
| H-29 | How far off may a common keyline be from a valley's own keypoint? A parameter; 12.2 m is certainly too much. | Gap: KP p. 33 | The code's default is a choice. |
| H-31 | What counts as a primary valley on a DEM? A calibrated flow-accumulation threshold on a smoothed surface, ignoring small ripples. | Gap: S2 10:21; D1 1:26:31; G1 5:44 | Results change with the threshold, so you choose it. |
| H-41 | A designed level is not the same as a working one. Treat the DEM plan as a concept; set out and check every guideline with a level. | Agreed: NM p. 40; S3 1:09:52; KP p. 63, 72 | How much the model differs from the ground is site-specific. M-E12 and M-E13 describe the plan on the model only; neither replaces the level on site. |

## Experiments

One computational study of parallel offsets on three analytic surfaces (1 m grid; contour extracted, offset with rounded joins, or mitred for angular lines; heights sampled every 2 m; gradient over 30 m windows):

- **a**, a valley with a keypoint: main fall 8%, valley axis to ridge 120 m, hollow 4 m (gentle) or 10 m (strong) deep, V-shaped head opening to a U below;
- **b**, a 9% plane, as control;
- **c**, a slope with straight starting contour that is steeper on one side.

`synthetic_terrain.py` rebuilds these surfaces. `experiment N` in the code means result N below; numbers 1–3 also cover the design advice drawn from the study under the same number.

| ID | Result | Basis | Uncertain |
|---|---|---|---|
| experiment 1 | Downhill from the keyline, water leaves the valley axis but collects 26–41 m out, on the steepest part of the side, not on the ridge. **Advice:** measure direction row by row (heights every 2 m, 30 m window, 0.02% deadband, check 25 m either side of the valley axis) and report where water collects. | Experiment, surface a | True only under conditions; one valley shape. |
| experiment 2 | Uphill from the keyline in a V-shaped head, water flows back to the valley axis up to 75 m offset; in a wide head it flows outward. **Advice:** the starting line's slope profile predicts direction for the first 10–25 m; beyond that, measure. | Experiment, surface a | Depends on valley-head width. |
| experiment 3 | Uphill from a low contour on a ridge, water moves to the ridge axis only if the crest is flatter than its flanks. **Advice:** as trial limits use 90th percentile gradient at most 1% and maximum at most 2% over 30 m. | Experiment; limits are a proposal | The limits are not from a source or a field trial. |
| experiment 4 | General local rule: downhill copies drain toward the steeper band, uphill copies toward the flatter. Sign agreed with prediction in 96.5–100% of cases at 10 m, 86–100% at 25 m. | Experiment, surfaces a and c | Fails at large offsets (0% at 150 m above the keyline). |
| experiment 5 | Offsetting the "wrong" way sends water to the valley; the matching ridge claim held only in some cases. | Experiment, surface a | Conditional on ridge shape. |
| experiment 6 | Gradient accumulates with offset. On the uneven slope it is linear: 90th percentile ≈ offset × q90, where q90 is the 90th-percentile rate of change of slope along the starting line. So a new line is needed at about limit ÷ q90. Beside a curved keyline 1% is reached at 10–20 m; on uneven straight slopes at 50–120 m. | Experiment; offsets tested in 5 m steps | First-order estimate; underestimates distance for limits above 1% on curved lines. Measure to confirm. |
| experiment 7 | An angular (polyline) keyline is not level: 90th percentile 2.4–3.5% with three kinks. Offset downhill it keeps the outward flow but is often much steeper than curved rows; offset uphill, mitred corners reverse the direction compared with curved rows. | Experiment, surface a | Long segments only; more kinks lower the gradient but do not remove it. |
| experiment 8 | On a gentle, even valley floor the ratio of the gradients alone calls noise a flattening: false significant candidates in 282, 200 and 28 of 400 profiles at 0.2, 0.5 and 1% fall. Requiring also a drop of 3 standard errors, with the noise estimated from the profile (MAD of the residual of a local quadratic fit), gave 25, 23 and 10, and no fewer finds of real breaks (1% to 0.5% at 300 of 600 m: 396 of 400, as before). A floor from the spread of the drops themselves lost real breaks on 200 m valleys. Not a source rule. | Experiment, long profiles | 1-D profiles, synthetic noise, one noise spectrum, no field data. |

Limits of experiments 1–7: smooth surfaces with no micro-relief or terrain-model noise, one valley shape, and geometry only. Soil, furrow depth and rainfall intensity are not modelled.

## Sources

The books and transcripts are under copyright and are not included; the rules above are paraphrases. All links below answered a plain HTTP request. A dash in the year column means the year was not recorded.

### Written

| Key | Author | Year | Title | Link |
|---|---|---|---|---|
| KP | P. A. Yeomans | 1954 | *The Keyline Plan*. Self-published, Sydney; digitised by the Soil and Health Library with a 1993 introduction by Allan Yeomans. | none recorded |
| RW | Doherty, Jeeves & Pavlov | 2015 | *Regrarians eHandbook, 3. Water*. Regrarians Ltd. (Some evidence suggests a later revision.) | none recorded |
| NM | M. Walton, J. W. Jansens, J. Adams, M. Tatro, T. E. Gadzia | 2019 | *Applying Keyline Design Principles to Slope Wetland Restoration in a Headwater Ecosystem*. New Mexico Environment Department, Santa Fe. | none recorded |
| OZ | K. Özgün | 2026 | *Automating Keyline Planning for Urban Landscapes: A Computational Workflow for Water-Sensitive Design*. Journal of Digital Landscape Architecture 11, pp. 564–573. | [Paper](https://gispoint.de/fileadmin/user_upload/paper_gis_open/DLA_2026/537770054.pdf) |

### Videos

Time stamps come from the videos' captions, mostly automatic, so figures heard there can be garbled. On-screen drawings are not captured.

| Key | Presenter or channel | Year | Title | Link |
|---|---|---|---|---|
| D1 | Darren J. Doherty (Regrarians) | 2017 | R2.5.1 – Keyline Geographic Analysis | https://www.youtube.com/watch?v=ARYdPzKtFws |
| D2 | Darren Doherty (Far Out Farms) | 2008 | Yeomans' Keyline Design at the Beach with Darren Doherty | https://www.youtube.com/watch?v=9My2aX-Th1Q |
| D3 | Darren J. Doherty and Dan Palmer | – | 140 acre Farm Planning in 40 mins | https://www.youtube.com/watch?v=WnI0-jz-X44 |
| G1 | Georgi Pavlov (Regrarians) | – | Keyline Patterning in Google Earth, Part 1 | https://www.youtube.com/watch?v=boDRZz7GJv8 |
| G2 | Georgi Pavlov (Regrarians) | – | Keyline Patterning in Google Earth, Part 2 | https://www.youtube.com/watch?v=yrXaVh2Ojzc |
| K1 | Mark Krawczyk (KeylineVermont) | 2024 | Keyline Fundamentals, AFT 2024 | https://www.youtube.com/watch?v=oCA9DkRADQ4 |
| K2 | Mark Krawczyk | – | Keyline Design Workshop, Part 1 | https://www.youtube.com/watch?v=0-df_NIGUI4 |
| K3 | Mark Krawczyk | – | Keyline Design Workshop, Part 2 | https://www.youtube.com/watch?v=X1Vk3qS5bTQ |
| M1 | Andrew Millison | – | Keyline in the AR Sandbox #1: Contour Lines and Water Flow | https://www.youtube.com/watch?v=yKGvj50r_6w |
| M2 | Andrew Millison | – | AR Sandbox #2: Landform Water Divides | https://www.youtube.com/watch?v=pwAym-We1_s |
| M3 | Andrew Millison | – | AR Sandbox #3: Design for Water | https://www.youtube.com/watch?v=xhLh81QdYZs |
| M4 | Andrew Millison | – | AR Sandbox #4: Design for Access | https://www.youtube.com/watch?v=22APzxnvleg |
| M5 | Andrew Millison | – | AR Sandbox #5: Design for Trees | https://www.youtube.com/watch?v=xFsHKYKweTo |
| MP | Matt Powers | – | Keyline Design Introduction + Applying Keyline Geometry to Evaluate Sites | https://www.youtube.com/watch?v=w-Q4ZHVViNw |
| P1 | Richard Perkins | – | P. A. Yeomans's Scale of Permanence | https://www.youtube.com/watch?v=8coPmuWpUP8 |
| P2 | Richard Perkins | – | Taming sheep, … Midsummer and Keyline planning | https://www.youtube.com/watch?v=8mfa-iGl7kI |
| Q1 | Land and Water Solutions | – | QGIS Keyline Silvopasture Layout for Accurate Tree Counts | https://www.youtube.com/watch?v=FMJwS53pYiU |
| Q2 | TopoDrain | – | Keyline Design in QGIS using TopoDrain (description only used) | https://www.youtube.com/watch?v=pholrkGzV9c |
| S1 | Mark Shepard (Diego Footer) | – | Mark Shepard on Managing Water on Your Farm | https://www.youtube.com/watch?v=qnnOec8m3gM |
| S2 | Mark Shepard (Acres USA) | – | Water Management, Ep. 20 | https://www.youtube.com/watch?v=YKZBeK9mbRY |
| S3 | Mark Shepard (Takota Coen) | – | #11: Water For Any Farm | https://www.youtube.com/watch?v=3nzFuQEiBFs |
| S4 | Mark Shepard (Regenerative Skills) | – | Field manual for hydrological restoration on any farm | https://www.youtube.com/watch?v=JpozXuJZCpw |

### Software and works not read

- TopoDrain QGIS plugin, source code: https://github.com/wickit7/topo-drain-plugin
- Not read, although they bear on the open questions: P. A. Yeomans, *The Challenge of Landscape* (1958), *Water for Every Farm* and *The City Forest* (1971); J. Macdonald Holmes, *The Geographical Basis of Keyline* (1960); the geography and keyline cultivation chapters of the Regrarians handbook; Pierce (1987), known here only through RW.
