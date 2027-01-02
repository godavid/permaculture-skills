# Permaculture skills

**Skills that teach your AI assistant to help you design land. The first ones plan tree rows that follow the shape of your
land: ask in plain words, and get a measured map that you can take out to the field.**

![A hillside seen from the air, with yellow tree rows curving around it and blue lines where water runs](docs/images/liget-tree-rows.webp)

*This is Liget, our pasture in northern Hungary: a real drone survey, shown in 3D with the height exaggerated and the
colours brightened. Blue: where rainwater gathers. Yellow: the tree rows we plan to plant.*

## Why rows that curve?

Rain that falls on a slope does not stay where it lands. It runs into the small valleys and rushes off, while the ridges
between them dry out. Straight rows ignore this.

**Keyline design** works with it. The Australian farmer P. A. Yeomans developed it in the 1950s. You find the spot in each
valley where the steep part flattens out, the *keypoint*, and lay out the rows from there. The rows stay almost level. On
suitable ground their slight fall leads water from the wet valley towards the drier ridge. Not every hill behaves so, which
is why each row is checked. To keep the alleys even for machines, we draw the rows parallel, so parts of them leave the
level line. The map marks where that is too steep or leads water the wrong way. Trees, grazing animals and machines then
share the same field.

Drawing such a plan by hand takes training, a good height map and a lot of patience. These skills let you start with
an outline of your land and a few plain questions.

## From a photo to a plan

| 1. The land today | 2. Where the water goes | 3. The tree rows |
|---|---|---|
| ![Liget from above: open grassland on a hillside](docs/images/liget-1-photo.webp) | ![The same land with blue valley lines and three orange keypoints](docs/images/liget-2-water.webp) | ![The same land with 62 yellow tree rows](docs/images/liget-3-rows.webp) |
| 31.5 hectares of open pasture, photographed by drone in November 2026. | The skill reads the height map and finds the valleys (blue) and the keypoints (orange). The one on the left sits high up, where its valley is still too faint to draw. | 62 rows, 8.75 km in all, 25 m apart, so that the hay machines still fit. Room for about 2,200 trees. |

Liget is where we use the skills ourselves. These rows are a plan, not planted yet. [More about Liget](https://liget.remeny.farm)
(in Hungarian).

## What you get

- **Parallel rows at one fixed distance**, so machines get alleys of one width. If you prefer, rows that are cut for the water.
- **Plans to compare**, with a recommendation and the reason for it. If none is good enough, it says so.
- **A map** that marks the risky stretches: too steep, or leading water the wrong way.
- **Files for the field**: for your phone, for a GPS, for mapping software, and a list of points to mark out with stakes.
- **If you ask for them**: guidance lines for a tractor (not yet tested on a real display), a drawing to print at a true
  scale, a list of your species for the nursery, and two reports on how level the rows are and what your height map can
  resolve.
- **Every row measured**, not drawn by eye: its slope, its curves, and whether your tractor can follow it.

You do not need to know keyline design. If you do, you can override every step.

## Try it

You need an AI assistant that can run programs on your computer, such as [Claude Code](https://claude.com/claude-code) or
Codex. A *skill* is an add-on that teaches your assistant one job. Install [Node.js](https://nodejs.org), open a terminal (a
window for typed commands) and paste:

```bash
npx skills add godavid/permaculture-skills
```

Then ask, in any language:

> Make a keyline plan for my land. Here is the outline.

It asks what the land is for, how wide your machines are and what must stay clear. If you do not know an answer, it
suggests one.

**Have these ready:**

- **The outline of your land.** Draw it in [Google Earth](https://earth.google.com) and save it as KML. GeoJSON and
  GeoPackage work too.
- **A detailed height map** of the bare ground, with a height at least every metre. The skill downloads it in the Netherlands
  and parts of the United States. Elsewhere your assistant looks for
  [a national source](skills/keyline-design/references/terrain-sources.md); not every country has a free one. A drone survey
  works too. With coarser data you get a sketch of valleys and ridges, but no rows.
- **[`uv`](https://docs.astral.sh/uv/)**, a free tool that runs the calculations. Your assistant can help you install it.

## The skills

Keyline design is the first subject. Skills for other parts of land design will join this table as they are ready.

| Skill | What it does |
|---|---|
| [`keyline-design`](skills/keyline-design/SKILL.md) | Turns the outline of your land into measured row plans, with a map and files for the field. |
| [`keyline-simulation`](skills/keyline-simulation/SKILL.md) | Lets a rainstorm fall on the finished plans in a computer model, and compares how much water soaks in and how evenly. Runs only when you ask. Also needs Linux or macOS and a C++17 compiler (`c++`). |

You do not have to install them all. To install only one, add its name:

```bash
npx skills add godavid/permaculture-skills --skill keyline-design
```

You can also copy a folder from `skills/` into your assistant's own skills folder.

## What it cannot promise

The keyline skills are **experimental**. The plans are measured against clear geometric rules, but nobody has shown yet that
they are better than what a good designer draws by hand, or that they save any water on a real field.

Before you dig or plant, check the levels on site, look for buried pipes and cables, and ask about permits. Try one group of
rows first.

## Similar projects

The tools below start from a height map and answer different questions about the same hillside.

| If you want to... | Try |
|---|---|
| Trace a line at a chosen grade between a valley and a ridge in QGIS | [TopoDrain](https://github.com/wickit7/topo-drain-plugin) |
| Compare starting lines, generate offsets and export points for a GNSS receiver in QGIS | [Basdonax Keyline from DEM](https://github.com/asoto59g/basdonax_keyline_from_dem) |
| Compare contour and parallel planting strips, then track field observations against model predictions | [Contour Alley Designer](https://github.com/viridisconservation/contour-alley-designer) |
| Explore possible starting contours along valleys or ridges in R | [Rkeyline](https://github.com/Lenaelu/Rkeyline) |
| Inspect terrain quality and explore keypoints on a web map | [Keyline Studio](https://github.com/jose2505207-eng/keyline-studio) |

When comparing layouts, use the same boundary and exclusions. Check the gaps between rows, the tightest bends
and where each row slopes towards a valley. A level starting line can have steep parallel rows.

## Help us make it better

You do not have to be a programmer. A place where the plan came out wrong is as useful as code:
[open an issue](https://github.com/godavid/permaculture-skills/issues) with a picture and say what you would draw instead.
Issues are public, so share only land you are happy for everyone to see.
Better drawing rules, a better water model and height maps from more countries are welcome too, and so are ideas for a new
skill. [CONTRIBUTING.md](CONTRIBUTING.md) explains how to add one and how a change is tested.

## Sources and licence

The keyline method follows P. A. Yeomans' keyline plan and later practice. [rules.md](skills/keyline-design/references/rules.md)
lists the rules, where they come from and what is disputed. Code and text: [MIT](LICENSE). Terrain data keep their own
licences.
