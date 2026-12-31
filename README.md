# Permaculture skills

Skills for coding agents (Claude Code, Codex and others that read `SKILL.md`) that help people design land.

> **Experimental.** The plans are measured against clear geometric rules, but nobody has shown yet that they are better
> than what a good designer draws by hand. Check every level on site before you dig or plant.

| Skill | What it does |
|---|---|
| [`keyline-design`](skills/keyline-design/SKILL.md) | From a property outline to two or three measured keyline row plans, with a map and files for GPS and GIS. No keyline knowledge needed; experts can override every step. |
| [`keyline-simulation`](skills/keyline-simulation/SKILL.md) | Lets rain fall on finished plans and compares how much water soaks in, and how evenly. Runs only when you ask for it. |

## Install

```bash
npx skills add godavid/permaculture-skills
```

Or copy a folder from `skills/` into your agent's skills folder. Both skills need [`uv`](https://docs.astral.sh/uv/);
the simulation also needs a C++17 compiler (`clang++` or `g++`).

Then ask your agent, in any language: *"Make a keyline plan for my land"*, and give it the outline of the land.

## What you need

- **An outline of the land**: KML from Google Earth, GeoJSON or GeoPackage.
- **A terrain model with cells of 1 m or finer.** The skill downloads one where an open survey exists (automatic for the
  United States and the Netherlands, [a list for other countries](skills/keyline-design/references/terrain-sources.md)).
  Elsewhere a drone survey will do. With coarser data you get a sketch of valleys, ridges and possible keypoints, not rows.

## Improve it

Better drawing rules, a better water model, more terrain sources, a test site from your country: all welcome.
[CONTRIBUTING.md](CONTRIBUTING.md) says how a change is measured.

## Sources and licence

The method follows P. A. Yeomans' keyline plan and later practice; [rules.md](skills/keyline-design/references/rules.md)
lists the rules, their sources and what is disputed. Code and text: [MIT](LICENSE). Terrain data keep their own licences.
