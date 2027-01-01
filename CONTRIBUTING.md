# Contributing

Improvements to the skills, their data sources and the texts are welcome, and so are new skills. You do not need to be a
programmer: a site where the plan came out wrong is as useful as code.

## Report a bad result

Open an issue with the map or a screenshot, what is wrong, and what you would do instead. Share the outline of the land
only if you are happy for everyone to see it. A public place with similar terrain works too.

## Propose a new skill

A skill belongs here when it helps people plan, plant or look after land: water, soil, trees, crops, animals, paths. Open an
issue before you write it, and say who would use it, what they have to bring, what they get, and how you would notice a
wrong answer.

One skill does one job and lives in one folder:

```
skills/<name>/SKILL.md       what the assistant reads first
skills/<name>/references/    optional: rules, data sources, longer explanations
skills/<name>/scripts/       optional: programs, started through run.sh
skills/<name>/tests/         required when there are scripts
```

- **Name.** Lowercase words with hyphens, the same in the folder and in `SKILL.md`. Skills from many projects end up in one
  folder on the user's computer, so the name has to make sense there: `keyline-design`, not `design`.
- **Header.** `name`, `description` and `license: MIT`, as YAML. Put a description that contains `: ` or ` #` in quotes.
  The assistant picks the skill by its description, so write when to use it, in the words people ask with.
- **Nothing outside the folder.** Every skill can be installed alone. It does not read files or link to pages of another
  skill. It may use the files that another skill wrote for the user.
- **Calculate, do not guess.** What can be measured or computed goes into a script with tests.
  `bash skills/<name>/scripts/run.sh --test` runs them, and CI finds them without a change to the workflow.
- **Say what it does not know.** Name the sources, mark what is disputed, and tell the user what to check on site before they
  dig, plant, build or spend money.
- **A row in the README table.**

`uv run tests/test_skills.py` installs every skill into an empty folder, as a user would, and checks the header, the links and
the README row. It needs `uv` and Node.js 22.20 or newer.

If results can get better or worse without a test failing, add a benchmark under `benchmarks/<subject>/`. The
[keyline design notes](docs/keyline.md) show how the first skills were planned.

## Send a change

1. Keep one idea per pull request and say what it should improve.
2. Run the tests of the skill that you changed, and the check of all folders:
   ```bash
   bash skills/<name>/scripts/run.sh --test
   uv run tests/test_skills.py
   ```
3. Add a test that fails without your change.

### Changes to the keyline skills

If the change can alter a drawing or the water model, run the benchmark on `main` and on your branch, and paste both tables
into the pull request:

```bash
bash benchmarks/keyline/run.sh
```

A change to the drawing rules is kept when no plan loses a geometry check and the plans get better on the measures that the
pull request names. A change to the water model has to keep the water balance closed and explain itself with physics, not
with a better-looking result. One site can mislead, so a gain on one benchmark and a loss on another needs a reason.

## Rules

- English everywhere: code, comments, file names, texts.
- No private data: no outlines, names or terrain of land whose owner has not agreed.
- Give the source and the licence of data and rules. Do not add data under a non-commercial licence.
- Mark a claim without a source as an inference or an experiment.
- Do not commit terrain models. Add the source and the download step.

A maintainer reads every pull request, runs the measurement again and decides. Tests run without secrets, and for a first
contribution they start after a maintainer's approval.
